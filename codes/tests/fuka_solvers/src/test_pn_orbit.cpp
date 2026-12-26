/**
 * @file test_pn_orbit.cpp
 * @brief Post-Newtonian orbit of a binary (pn_orbit.hpp): NRPyPN's trusted
 * tangential momenta, the cubic-in-spin term, independently computed
 * reference values, leading orders of the nonspinning orbit and of the
 * spin-orbit term, exchange of the objects, scaling with the total mass, and
 * the PN separation matched to an ADM angular momentum.
 *
 * usage: test_pn_orbit
 */
#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>

#include "pn_orbit.hpp"

using namespace Kadath::bco_utils;

namespace {
int failures = 0;

void check(bool ok, std::string const& what) {
    if (!ok)
        ++failures;
    std::cout << (ok ? "PASS " : "FAIL ") << what << std::endl;
}

void check_close(double const value,
                 double const reference,
                 double const relative_tolerance,
                 std::string const& what) {
    double const difference = value / reference - 1.;
    std::stringstream ss;
    ss << what << ", relative difference " << difference;
    check(std::abs(difference) < relative_tolerance, ss.str());
}

/// Total mass 1, m2 / m1 = q.
PN_binary unit_mass_binary(double const q,
                           double const chi1,
                           double const chi2) {
    return {1. / (1. + q), q / (1. + q), chi1, chi2};
}

/// Coefficient C of the correction C p_t / r^4 of the Hamiltonian at total mass
/// 1: pn_orbit_theory.md, section 1.
double cubic_spin_correction(PN_binary const& b) {
    double const s1 = b.chi1 * b.m1 * b.m1;
    double const s2 = b.chi2 * b.m2 * b.m2;
    return 0.75 * s1 * s2 * (s1 + s2) / (b.m1 * b.m2);
}

void test_trusted_momenta() {
    struct Trusted {
        double q, r, chi1, chi2, p_t;
    };

    // nrpypn 2.0.1, eval_p_t_and_p_r.test_results_against_trusted, which has the
    // misprinted cubic-in-spin term
    for (Trusted const& t : {Trusted{8., 11., 0.5, 0.5, 0.0345503689803291},
                             {1.5, 10.8, -0.6, 0.6, 0.0868556558764586},
                             {4., 11., -0.8, 0.8, 0.0558077537453816},
                             {1., 12., 0., 0., 0.0850940927209620}}) {
        PN_binary const b = unit_mass_binary(t.q, t.chi1, t.chi2);
        PN_orbit const o = pn_orbit(b, t.r);
        // pn_orbit_theory.md, section 1
        double const correction = -2.5 * b.m1 * b.m2 *
                                  cubic_spin_correction(b) / std::pow(t.r, 4);
        check_close(o.angular_momentum / t.r,
                    t.p_t + correction,
                    1e-13,
                    "trusted p_t at q " + std::to_string(t.q));
    }
}

void test_reference_orbits() {
    struct Reference {
        PN_binary binary;
        double r, omega, angular_momentum, drdt;
    };

    // evaluated without NRPyPN's closed forms: orbit from the Hamiltonian with
    // the cubic-in-spin potential arXiv:1410.2601 eq. (3.10), flux as in
    // pn_orbit_theory.md, section 1
    for (Reference const& e : {Reference{{0.5, 0.5, 0., 0.},
                                         10.,
                                         0.0276835827386063501,
                                         0.962578089026658048,
                                         -0.00281728432052302366},
                               Reference{{36. / 65., 29. / 65., 0.31, -0.46},
                                         10.,
                                         0.0276978792893963957,
                                         0.953259307527856925,
                                         -0.00281033392694011097},
                               Reference{{0.5, 0.5, 0.9, 0.9},
                                         10.,
                                         0.0272009422544197724,
                                         0.904143608194661741,
                                         -0.00214298618710478009},
                               Reference{{0.4, 0.6, -0.3, 0.5},
                                         12.,
                                         0.0214400654900030849,
                                         0.969666734703806692,
                                         -0.00145886917919161451},
                               Reference{{0.2, 0.8, 0.8, -0.6},
                                         14.,
                                         0.0173971339492415933,
                                         0.703775537679608358,
                                         -0.000719698139410572055}}) {
        PN_orbit const o = pn_orbit(e.binary, e.r);
        std::string const at = " at m1 " + std::to_string(e.binary.m1) +
                               ", chi1 " + std::to_string(e.binary.chi1);
        check_close(o.omega, e.omega, 1e-12, "reference Omega" + at);
        check_close(o.angular_momentum,
                    e.angular_momentum,
                    1e-12,
                    "reference L" + at);
        check_close(o.drdt, e.drdt, 1e-12, "reference dr/dt" + at);
    }
}

void test_leading_orders() {
    double const q = 1.3;
    double const nu = q / (1. + q) / (1. + q);
    double const r = 1e4;
    PN_orbit const o = pn_orbit(unit_mass_binary(q, 0., 0.), r);
    double const kepler = std::pow(r, -1.5);
    // 1PN: Omega = r^(-3/2) (1 - (3 - nu) / (2 r))
    check_close((1. - o.omega / kepler) * r,
                0.5 * (3. - nu),
                1e-3,
                "nonspinning Omega at 1PN");
    // quadrupole formula
    check_close(o.drdt,
                -64. / 5. * nu / std::pow(r, 3),
                1e-3,
                "nonspinning dr/dt at leading order");
    check_close(o.angular_momentum,
                nu * std::sqrt(r),
                1e-3,
                "nonspinning L at leading order");

    double const chi1 = 0.4;
    double const chi2 = -0.2;
    PN_orbit const s = pn_orbit(unit_mass_binary(q, chi1, chi2), r);
    double const m1 = 1. / (1. + q);
    double const m2 = q / (1. + q);
    // 1.5PN spin-orbit term, relative to Kepler, times r^(3/2)
    double const spin_orbit = -0.25 * (chi1 * m1 * (4. * m1 + 3. * m2) +
                                       chi2 * m2 * (4. * m2 + 3. * m1));
    check_close((s.omega - o.omega) / kepler * std::pow(r, 1.5),
                spin_orbit,
                0.01,
                "spin-orbit term of Omega at 1.5PN");
}

void test_matched_separation(PN_binary const& binary) {
    double const spins = binary.chi1 * binary.m1 * binary.m1 +
                         binary.chi2 * binary.m2 * binary.m2;
    double const distance = 10.;
    double const separation = 9.944;
    PN_orbit const o = pn_orbit(binary, separation);
    for (double const factor : {0.98, 1., 1.02}) {
        auto const r =
            pn_matched_separation(binary,
                                  spins + factor * o.angular_momentum,
                                  factor * o.omega,
                                  distance);
        check(r && std::abs(*r - separation) < 1e-10,
              "separation recovered at " + std::to_string(factor) +
                  " of the circular frequency");
    }
    check(!pn_matched_separation(binary,
                                 spins + 1.5 * o.angular_momentum,
                                 o.omega,
                                 distance),
          "no separation for a far too large angular momentum");
    check(!pn_matched_separation(binary,
                                 std::numeric_limits<double>::quiet_NaN(),
                                 o.omega,
                                 distance),
          "no separation without an angular momentum");
    check(!pn_matched_separation(binary, spins, 0., distance),
          "no separation for a head-on binary");
}
}  // namespace

int main() {
    test_trusted_momenta();
    test_reference_orbits();
    test_leading_orders();

    PN_binary const binary{0.446153846154, 0.553846153846, -0.46, 0.31};
    PN_orbit const o = pn_orbit(binary, 10.);
    test_matched_separation(binary);

    PN_orbit const exchanged =
        pn_orbit({binary.m2, binary.m1, binary.chi2, binary.chi1}, 10.);
    check(exchanged.omega == o.omega && exchanged.drdt == o.drdt &&
              exchanged.angular_momentum == o.angular_momentum,
          "exchange of the objects");

    double const M = 2.8;
    PN_orbit const scaled =
        pn_orbit({M * binary.m1, M * binary.m2, binary.chi1, binary.chi2},
                 M * 10.);
    check_close(scaled.omega, o.omega / M, 1e-13, "Omega scales as 1 / M");
    check_close(scaled.drdt, o.drdt, 1e-13, "dr/dt independent of M");
    check_close(scaled.angular_momentum,
                o.angular_momentum * M * M,
                1e-13,
                "L scales as M^2");

    std::cout << (failures == 0 ? "ALL PASS" : "FAILURES") << std::endl;
    return failures == 0 ? 0 : 1;
}
