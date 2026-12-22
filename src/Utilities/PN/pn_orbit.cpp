#include "pn_orbit.hpp"

#include <cmath>
#include <utility>

#include "nrpypn_orbit.hpp"

namespace Kadath::bco_utils {

PN_orbit pn_orbit(PN_binary const& binary, double const r) {
    // NRPyPN: total mass 1, the first object is the lighter one
    double m_light = binary.m1;
    double m_heavy = binary.m2;
    double chi_light = binary.chi1;
    double chi_heavy = binary.chi2;
    if (m_light > m_heavy) {
        std::swap(m_light, m_heavy);
        std::swap(chi_light, chi_heavy);
    }
    double const M = m_light + m_heavy;
    nrpypn::Orbit const o = nrpypn::quasicircular_orbit(m_heavy / m_light,
                                                        chi_light,
                                                        chi_heavy,
                                                        r / M);
    // L = r p_t: pn_orbit_theory.md eq. (1)
    return {o.omega / M, -o.dr_dt, r * o.p_t * M};
}

std::optional<double> pn_matched_separation(PN_binary const& binary,
                                            double const j_adm,
                                            double const omega,
                                            double const distance) {
    double const spins = binary.chi1 * binary.m1 * binary.m1 +
                         binary.chi2 * binary.m2 * binary.m2;
    // derived, pn_orbit_theory.md eq. (2); increases with r
    auto const excess = [&](double const r) {
        PN_orbit const o = pn_orbit(binary, r);
        return spins + o.angular_momentum * omega / o.omega - j_adm;
    };

    double lower = (1. - default_max_separation_shift) * distance;
    double upper = (1. + default_max_separation_shift) * distance;
    // also rejects non-finite input; without rotation nothing depends on r
    if (!(omega > 0. && excess(lower) <= 0. && excess(upper) >= 0.))
        return std::nullopt;

    constexpr double relative_tolerance = 1e-13;
    while (upper - lower > relative_tolerance * distance) {
        double const middle = 0.5 * (lower + upper);
        (excess(middle) < 0. ? lower : upper) = middle;
    }
    return 0.5 * (lower + upper);
}

}  // namespace Kadath::bco_utils
