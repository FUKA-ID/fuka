/**
 * @file spectral_refinement.hpp
 * @author Samuel Tootle
 * @brief Solution-driven refinement of spectral orders: coefficient spectra
 * of solution fields, truncation (tail) estimates and the choice of orders
 * per group of domains sharing their orders.
 *
 * Depends only on the Kadath core; spaces are described by groups of domain
 * indices built by the caller.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "bco_utilities.hpp"
#include "kadath.hpp"

/** \addtogroup Solver_utils
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers::refinement {

/// Normalized coefficient spectra of one domain: [direction][mode index] the
/// largest |c| with that index (maximum over fields and the other indices).
using Domain_spectra = std::array<std::vector<double>, 3>;

/// Directions of a spherical domain.
enum Direction : int { R_DIR = 0, THETA_DIR = 1, PHI_DIR = 2 };

/// Smallest spectral coefficient taken (logarithms of the spectra stay
/// finite).
inline constexpr double spectrum_min = 1e-300;
/// Envelope below which a spectrum is at round-off: its decay is not
/// measured (decay_ratio 1, algebraic_exponent infinite).
inline constexpr double spectrum_roundoff = 1e-13;

/// Smallest order a refinement considers, below the approved resolutions.
inline constexpr int smallest_order = 7;
/// Default cap of the refined orders. NS star globals converge
/// algebraically: 25 -> 33 gains no more than 21 -> 25 at 1.5x the cost.
inline constexpr int default_cap = 25;
/// Default cap of the angular orders (N_theta; N_phi one below).
inline constexpr int default_angular_cap = 25;
/// Default largest radial order of a splittable shell: a shell that needs a
/// higher order is split (thin shells resolve the steep fields near a horizon
/// or a stellar surface at lower orders than one wide shell).
inline constexpr int default_shell_cap = 17;
/// Default smallest outer / inner radius ratio of each half of a split shell;
/// a thinner shell is raised instead.
inline constexpr double default_min_split_ratio = 1.25;
/// Outer / inner radius ratio of the shell added in front of a compactified
/// domain that is split (refine_chain: the shells' split rule).
inline constexpr double outer_shell_ratio = 2.;
/// Default relative tail tolerance.
inline constexpr double default_tolerance = 1e-7;
/// An order beyond the next ladder step is taken only if it lowers the
/// estimated tail by at least this factor.
inline constexpr double default_min_gain = 4.;
/// The top theta mode is a null mode of Kadath's discrete Laplacian and is
/// not used in tail estimates.
inline constexpr int theta_skip_top = 1;

/**
 * @brief Orders a refinement may choose: smallest_order followed by the
 * approved resolutions (bco_utils::approved_resolutions).
 */
inline std::vector<int> const& resolution_ladder() {
    static std::vector<int> const ladder = [] {
        std::vector<int> l{smallest_order};
        for (int n : bco_utils::approved_resolutions())
            if (n > smallest_order)
                l.push_back(n);
        return l;
    }();
    return ladder;
}

/**
 * @brief Largest |value| of each field over the given domains (domains where
 * a field is identically zero are skipped); 1 for a field that vanishes
 * everywhere.
 *
 * @param fields fields to measure
 * @param domains measured domains (e.g. without the excised ones)
 * @param groups if given, a group index per field: fields of one group (the
 * components of a vector) share the largest scale of the group, so that a
 * component that vanishes analytically is not normalized by its round-off
 * @return the scale of each field
 */
inline std::vector<double> field_scales(
    std::vector<Scalar const*> const& fields,
    std::vector<int> const& domains,
    std::vector<int> const* groups = nullptr) {
    std::vector<double> scales;
    scales.reserve(fields.size());
    for (Scalar const* f : fields) {
        double m = 0.;
        for (int const d : domains) {
            Val_domain const& v = (*f)(d);
            if (v.check_if_zero())
                continue;
            Index pos(f->get_space().get_domain(d)->get_nbr_points());
            do
                m = std::max(m, std::fabs(v(pos)));
            while (pos.inc());
        }
        scales.push_back(m);
    }
    if (groups) {
        auto shared = scales;
        for (std::size_t k = 0; k < fields.size(); ++k)
            for (std::size_t j = 0; j < fields.size(); ++j)
                if ((*groups)[j] == (*groups)[k])
                    shared[k] = std::max(shared[k], scales[j]);
        scales = shared;
    }
    for (double& m : scales)
        if (!(m > 0.))
            m = 1.;
    return scales;
}

/**
 * @brief Add the normalized coefficient spectra of fields in the given
 * domains to spec (maximum over the fields). Fields that vanish in a domain
 * are skipped.
 *
 * @param fields fields to analyse
 * @param domains measured domains
 * @param spec spectra per domain index, resized as needed
 * @param scales if given, the scale of each field (field_scales): its spectra
 * are normalized by it instead of by the field's largest coefficient in each
 * domain, which would magnify a field where it is tiny
 */
inline void accumulate_spectra(std::vector<Scalar const*> const& fields,
                               std::vector<int> const& domains,
                               std::vector<Domain_spectra>& spec,
                               std::vector<double> const* scales = nullptr) {
    for (int const d : domains)
        if (int(spec.size()) <= d)
            spec.resize(d + 1);
    for (int const d : domains)
        for (std::size_t k = 0; k < fields.size(); ++k) {
            Val_domain const& v = (*fields[k])(d);
            if (v.check_if_zero())
                continue;
            v.coef();
            Array<double> const cf = v.get_coef();
            Dim_array const& dims = cf.get_dimensions();
            double cmax = 0.;
            Index pos(dims);
            do
                cmax = std::max(cmax, std::fabs(cf(pos)));
            while (pos.inc());
            if (cmax <= 0.)
                continue;
            if (scales)
                cmax = (*scales)[k];
            for (int dir = 0; dir < 3; ++dir)
                if (spec[d][dir].size() < std::size_t(dims(dir)))
                    spec[d][dir].resize(dims(dir), 0.);
            Index p(dims);
            do {
                double const a = std::fabs(cf(p)) / cmax;
                for (int dir = 0; dir < 3; ++dir)
                    spec[d][dir][p(dir)] = std::max(spec[d][dir][p(dir)], a);
            } while (p.inc());
        }
}

/**
 * @brief Truncation estimate when a spectrum is cut to n_keep modes: the
 * largest discarded coefficient. Beyond the available modes the decay of the
 * last three retained modes is extrapolated (geometric convergence of a
 * smooth field); if they do not decay, the last one is returned.
 *
 * @param s normalized spectrum of one direction
 * @param n_keep number of retained modes
 * @param skip_top top modes excluded (theta_skip_top for theta)
 * @return estimated relative truncation; 1 if fewer than three modes
 */
[[nodiscard]] inline double spectral_tail(std::vector<double> const& s,
                                          int const n_keep,
                                          int const skip_top) {
    int const last = int(s.size()) - skip_top;  // exclusive
    if (n_keep < last) {
        double t = 0.;
        for (int n = n_keep; n < last; ++n)
            t = std::max(t, s[n]);
        return t;
    }
    if (last < 3)
        return 1.;
    double const a = std::max(s[last - 1], spectrum_min);
    double const b = std::max(s[last - 3], spectrum_min);
    double const rate = 0.5 * std::log(a / b);  // per mode, < 0 if decaying
    if (rate >= 0.)
        return a;
    return a * std::exp(rate * (n_keep - (last - 1)));
}

/**
 * @brief Amplitude per azimuthal number m of a phi spectrum. Kadath stores
 * cos / sin pairs (index k: m = k / 2) with identically zero slots (sin 0,
 * sin of the top m), which would break the decay extrapolation.
 *
 * @param s normalized phi spectrum (index k of the cos / sin pairs)
 * @return the largest amplitude of each m
 */
[[nodiscard]] inline std::vector<double> per_m_amplitude(
    std::vector<double> const& s) {
    std::vector<double> a((s.size() + 1) / 2, 0.);
    for (std::size_t k = 0; k < s.size(); ++k)
        a[k / 2] = std::max(a[k / 2], s[k]);
    return a;
}

/**
 * @brief A group of consecutive domains sharing their orders, with its
 * tails and orders before and after refinement.
 */
struct Refine_group {
    std::string name;          ///< name in the refinement table
    int dom_min = 0;           ///< first domain
    int dom_max = 0;           ///< last domain (inclusive)
    std::array<int, 3> res{};  ///< current orders (N_r, N_theta, N_phi)
    /// the domains need N_r = N_theta (e.g. bispheric: pointwise matching,
    /// eta_first swaps the first two directions)
    bool equal_r_theta = false;
    /// phi points of the domains beyond N_phi (bispheric: 1)
    int phi_extra = 0;
    /// largest order of this group (0: the common cap)
    int cap = 0;
    /// not refined (e.g. after a reverted refinement)
    bool frozen = false;

    std::array<int, 3> new_res{};      ///< refined orders
    std::array<double, 3> tail{};      ///< estimated tail at res
    std::array<double, 3> new_tail{};  ///< estimated tail at new_res (NaN:
                                       ///< measured by the next pass)
    std::array<int, 3> worst_dom{};    ///< domain of the largest tail at res
    /// radial order asked for when the domain is split instead (0: no split);
    /// the order a failed split tried, for the look-ahead
    int split_request = 0;
};

/// Cap, tolerance and step rules of a refinement.
struct Refine_settings {
    /// Largest order of a group without its own Refine_group::cap.
    int cap = default_cap;
    /// Relative tail at or below which a direction is resolved.
    double tol = default_tolerance;
    /// Smallest factor by which the chosen order must lower the estimated
    /// tail below the current one; otherwise the direction takes the next
    /// ladder order (default_min_gain).
    double min_gain = default_min_gain;
    /// Slow-decay rule (0: off): a direction whose failing domains include a
    /// spectrum that is not geometric (decay_ratio below this) takes single
    /// ladder steps instead of extrapolated jumps.
    double slow_decay_ratio = 0.;
    /// Angular groups (refine_spherical_layout): largest N_theta (0: cap),
    /// raised one ladder step per pass.
    int angular_cap = default_angular_cap;
    /// Algebraic exponent of the theta spectrum below which an angular group
    /// is Gibbs-limited (0: none is).
    double angular_q_gibbs = 0.;
    /// Largest N_theta of a Gibbs-limited angular group (0: no such limit).
    int angular_gibbs_cap = 0;
    /// Splittable shells (refine_chain): largest radial order (0: cap); a
    /// shell whose tails ask for more is split instead.
    int shell_cap = default_shell_cap;
    /// Smallest outer / inner radius ratio of each half of a split shell.
    double min_split_ratio = default_min_split_ratio;
};

/**
 * @brief Envelope of a spectrum: the largest |c| from each mode on (mode 0
 * and the skip_top top modes excluded, entry 0 unused), at least
 * spectrum_min.
 *
 * @param s normalized spectrum of one direction
 * @param skip_top top modes excluded
 * @return the envelope, indexed by mode
 */
[[nodiscard]] inline std::vector<double> spectrum_envelope(
    std::vector<double> const& s,
    int const skip_top) {
    int const last = int(s.size()) - skip_top - 1;
    std::vector<double> env(std::max(last + 1, 0), 0.);
    double m = 0.;
    for (int n = last; n >= 1; --n) {
        m = std::max(m, s[n]);
        env[n] = std::max(m, spectrum_min);
    }
    return env;
}

/**
 * @brief Ratio of the decay rate per mode of the upper half of a spectrum to
 * that of its lower half, on the envelope (spectrum_envelope). About 1 for a
 * geometric (exponentially converging) spectrum; well below 1 for an
 * algebraic one (finite differentiability, e.g. at a stellar surface); a
 * plateau gives ~0.
 *
 * @param s normalized spectrum of one direction
 * @param skip_top top modes excluded
 * @return the ratio; 1 if the spectrum is too short or already at round-off
 */
[[nodiscard]] inline double decay_ratio(std::vector<double> const& s,
                                        int const skip_top) {
    std::vector<double> const env = spectrum_envelope(s, skip_top);
    int const last = int(env.size()) - 1;
    if (last < 4)
        return 1.;
    int const mid = (1 + last) / 2;
    double const low = std::log(env[1] / env[mid]) / double(mid - 1);
    double const high = std::log(env[mid] / env[last]) / double(last - mid);
    if (!(low > 0.) || env[mid] < spectrum_roundoff)
        return 1.;
    return high / low;
}

/**
 * @brief Algebraic decay exponent q of a spectrum: minus the slope of
 * log(envelope) against log(n) (spectrum_envelope), least squares over the
 * upper half of the modes. A spectrum falling like n^-q belongs to a field
 * about q - 1 times differentiable (a stellar surface gives q ~ 3-5); a
 * geometric spectrum gives a q that grows with the order (BH shells: 6-10).
 *
 * @param s normalized spectrum of one direction
 * @param skip_top top modes excluded
 * @return q; infinity if the spectrum is too short or at round-off
 */
[[nodiscard]] inline double algebraic_exponent(std::vector<double> const& s,
                                               int const skip_top) {
    std::vector<double> const env = spectrum_envelope(s, skip_top);
    int const last = int(env.size()) - 1;
    if (last < 4)
        return std::numeric_limits<double>::infinity();
    int const mid = (1 + last) / 2;
    if (env[mid] < spectrum_roundoff)
        return std::numeric_limits<double>::infinity();
    double xm = 0., ym = 0.;
    int const np = last - mid + 1;
    for (int n = mid; n <= last; ++n) {
        xm += std::log(double(n)) / np;
        ym += std::log(env[n]) / np;
    }
    double sxx = 0., sxy = 0.;
    for (int n = mid; n <= last; ++n) {
        double const dx = std::log(double(n)) - xm;
        sxx += dx * dx;
        sxy += dx * (std::log(env[n]) - ym);
    }
    return sxx > 0. ? -sxy / sxx : std::numeric_limits<double>::infinity();
}

/// Decay ratio of one domain and direction (phi: amplitude per m).
[[nodiscard]] inline double domain_decay_ratio(Domain_spectra const& d,
                                               int const dir) {
    if (dir == PHI_DIR)
        return decay_ratio(per_m_amplitude(d[PHI_DIR]), 0);
    return decay_ratio(d[dir], dir == THETA_DIR ? theta_skip_top : 0);
}

/**
 * @brief Estimated tail of a group in one direction at order n (phi: n phi
 * points, the tail of the amplitude per m), maximum over its domains.
 *
 * @param spec spectra indexed by domain
 * @param g group (its domains and phi_extra are used)
 * @param dir direction
 * @param n order
 * @param worst if given, set to the domain of the largest tail
 * @return the estimated tail; 0 if no domain of the group has a spectrum
 */
[[nodiscard]] inline double group_tail(std::vector<Domain_spectra> const& spec,
                                       Refine_group const& g,
                                       int const dir,
                                       int const n,
                                       int* worst = nullptr) {
    double e = 0.;
    for (int d = g.dom_min; d <= g.dom_max; ++d) {
        if (d >= int(spec.size()) || spec[d][dir].empty())
            continue;
        double const t =
            (dir == PHI_DIR)
                ? spectral_tail(per_m_amplitude(spec[d][PHI_DIR]),
                                (n + g.phi_extra) / 2 + 1,
                                0)
                : spectral_tail(spec[d][dir],
                                n,
                                dir == THETA_DIR ? theta_skip_top : 0);
        if (t > e) {
            e = t;
            if (worst)
                *worst = d;
        }
    }
    return e;
}

/**
 * @brief Candidate orders of one direction: the current one, then the
 * ladder orders above it up to cap (phi: order - 1 points).
 *
 * @param dir direction
 * @param now current order of the direction
 * @param cap largest ladder order
 * @return the candidates, in increasing order
 */
[[nodiscard]] inline std::vector<int> ladder_candidates(int const dir,
                                                        int const now,
                                                        int const cap) {
    std::vector<int> c{now};
    for (int n : resolution_ladder()) {
        int const m = (dir == PHI_DIR) ? n - 1 : n;
        if (m > now && n <= cap)
            c.push_back(m);
    }
    return c;
}

/**
 * @brief Refine the orders of each group from the spectra of its solution.
 *
 * Per group and direction, the estimated tail at each candidate order (the
 * current one and the ladder above it, up to the cap): the smallest with
 * tail <= tol; else the one with the smallest tail if it is min_gain times
 * below the current tail; else (no predicted gain: the top of the spectrum
 * does not decay, so the extrapolation cannot tell how far to go) the next
 * ladder order, whose tail the next pass measures (new_tail NaN). With
 * settings.slow_decay_ratio > 0, a direction where an unresolved domain has a
 * slowly (not geometrically) decaying spectrum also takes the next ladder
 * order only. Orders only grow. Groups with equal_r_theta take the larger of
 * their N_r and N_theta for both. Frozen groups keep their orders.
 *
 * @param groups groups with name, domains and current orders; new_res,
 * tails and worst_dom are set
 * @param spec spectra indexed by domain
 * @param settings cap, tolerance and step rule
 */
inline void refine_group_orders(std::vector<Refine_group>& groups,
                                std::vector<Domain_spectra> const& spec,
                                Refine_settings const& settings) {
    for (auto& g : groups) {
        int const cap = g.cap > 0 ? g.cap : settings.cap;
        g.new_res = g.res;
        for (int dir = 0; dir < 3; ++dir) {
            g.tail[dir] =
                group_tail(spec, g, dir, g.res[dir], &g.worst_dom[dir]);
            g.new_tail[dir] = g.tail[dir];
            if (g.frozen)
                continue;
            auto const cand = ladder_candidates(dir, g.res[dir], cap);
            int best = g.res[dir];
            double best_tail = g.tail[dir];
            if (g.tail[dir] > settings.tol)
                for (int n : cand) {
                    double const t = group_tail(spec, g, dir, n);
                    if (t <= settings.tol) {
                        best = n;
                        best_tail = t;
                        break;
                    }
                    if (t < best_tail) {
                        best = n;
                        best_tail = t;
                    }
                }
            // slowly decaying spectra: the geometric extrapolation is not
            // reliable, one ladder step, measured again by the next pass
            bool slow = false;
            if (settings.slow_decay_ratio > 0.)
                for (int d = g.dom_min; d <= g.dom_max; ++d)
                    if (d < int(spec.size()) && !spec[d][dir].empty() &&
                        group_tail(
                            spec,
                            Refine_group{"", d, d, g.res, false, g.phi_extra},
                            dir,
                            g.res[dir]) > settings.tol &&
                        domain_decay_ratio(spec[d], dir) <
                            settings.slow_decay_ratio)
                        slow = true;
            bool const no_gain = best_tail > settings.tol &&
                                 best_tail * settings.min_gain > g.tail[dir];
            bool const beyond_next = cand.size() > 1 && best > cand[1];
            if (no_gain ||
                (slow && (beyond_next || best_tail > settings.tol))) {
                best = cand.size() > 1 ? cand[1] : g.res[dir];
                best_tail = std::nan("");
            }
            g.new_res[dir] = best;
            g.new_tail[dir] = best_tail;
        }
        if (g.equal_r_theta && g.new_res[R_DIR] != g.new_res[THETA_DIR]) {
            int const n = std::max(g.new_res[R_DIR], g.new_res[THETA_DIR]);
            for (int dir = 0; dir < 2; ++dir)
                if (g.new_res[dir] != n) {
                    g.new_res[dir] = n;
                    g.new_tail[dir] = group_tail(spec, g, dir, n);
                }
        }
    }
}

/**
 * @brief Print the refinement table of the groups (rank 0 callers only).
 *
 * @param title heading of the table
 * @param groups refined groups (refine_group_orders)
 * @param tol tail tolerance, printed in the heading
 * @param out output stream
 */
inline void print_refinement(std::string const& title,
                             std::vector<Refine_group> const& groups,
                             double const tol,
                             std::ostream& out = std::cout) {
    out << title << " (tolerance " << tol
        << "): group, domains, orders (N_r, N_theta, N_phi) -> refined, tails "
           "r / theta / phi (worst domain) -> refined (\"next\": measured "
           "by the next pass)"
        << std::endl;
    std::ios_base::fmtflags const f(out.flags());
    std::streamsize const prec = out.precision();
    for (auto const& g : groups) {
        out << std::setw(10) << g.name << " [" << g.dom_min << "-" << g.dom_max
            << "]  (" << g.res[0] << ", " << g.res[1] << ", " << g.res[2]
            << ") -> (" << g.new_res[0] << ", " << g.new_res[1] << ", "
            << g.new_res[2] << ")  " << std::scientific << std::setprecision(1);
        for (int dir = 0; dir < 3; ++dir)
            out << g.tail[dir] << " (" << g.worst_dom[dir] << ")"
                << (dir < 2 ? " / " : "");
        out << " -> ";
        for (int dir = 0; dir < 3; ++dir)
            // NaN: the extrapolation cannot predict this order
            (std::isnan(g.new_tail[dir]) ? out << "next"
                                         : out << g.new_tail[dir])
                << (dir < 2 ? " / " : "");
        out << (g.frozen ? "  [frozen]" : "") << std::endl;
        out.flags(f);
        out.precision(prec);
    }
}

}  // namespace Kadath::FUKA_Solvers::refinement

/** @}*/
