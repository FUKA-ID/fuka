/**
 * @file test_refinement_layout.cpp
 * @brief Isolated-space layouts of the solution-driven refinement: the
 * layout of a BH space, the domain map of a refined layout, the carry over
 * of fields (refinement::transfer_fields) to higher orders, to a layout with
 * a split shell, to one with an outer shell added in front of the
 * compactified domain and to per-domain radial orders, which must reproduce the
 * old fields at arbitrary points (the old expansions are summed exactly),
 * a per-domain space through save and load, per-domain angular orders (the
 * adapted pair shares them: a space with different ones is rejected) and the
 * angular groups of refine_spherical_layout and its angular step rule (single
 * ladder steps, angular cap, Gibbs-limited cap, look-ahead past a tried order:
 * no step when nothing beyond it fits under the cap, N_phi follows N_theta),
 * the radial rule of shells (split or raise) and of the compactified domain
 * (an outer shell is added), the radial order a failed split asked for
 * (radial_order) and the radial look-ahead past it, and the resolution floor
 * of a space (space_floor_order), the FFTW3 admissibility of orders
 * (bco_utils::admissible_points) and of refined layouts.
 *
 * usage: test_refinement_layout
 */
#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "FUKA_Solvers/utilities/refinement/refinement_driver.hpp"
#include "FUKA_Solvers/utilities/refinement/spherical_layout.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"
#include "kadath_adapted_bh.hpp"

using namespace Kadath;
namespace rf = Kadath::FUKA_Solvers::refinement;

namespace {
int failures = 0;

void check(bool const ok, std::string const& what) {
    if (!ok)
        ++failures;
    std::cout << (ok ? "PASS " : "FAIL ") << what << std::endl;
}

/// Smooth, non-symmetric test field: 1 + 1/(2r) + x z / r^3 outside the
/// excision (zero inside, as the BH solutions).
void set_test_field(Scalar& f) {
    Space const& space = f.get_space();
    for (int d = 0; d < space.get_nbr_domains(); ++d) {
        if (d < 2) {
            f.set_domain(d).annule_hard();
            continue;
        }
        Domain const* dom = space.get_domain(d);
        f.set_domain(d).allocate_conf();
        Index pos(dom->get_nbr_points());
        do {
            double const x = dom->get_cart(1)(pos);
            double const z = dom->get_cart(3)(pos);
            double const r = dom->get_radius()(pos);
            f.set_domain(d).set(pos) =
                std::isinf(r) ? 1. : 1. + 0.5 / r + x * z / (r * r * r);
        } while (pos.inc());
    }
    f.std_base();
}

/// Parents and same flags of a domain map, for failure messages.
std::string map_string(rf::Domain_map const& m) {
    std::string out;
    for (std::size_t d = 0; d < m.parent.size(); ++d)
        out += " " + std::to_string(m.parent[d]) + (m.same[d] ? "s" : "");
    return out;
}

/// Largest relative difference of two fields at sample points outside the
/// excision, including far points of the compactified domain.
double max_difference(Scalar const& a, Scalar const& b) {
    double worst = 0.;
    for (double r : {0.45, 0.6, 0.9, 1.3, 1.9, 2.5, 4., 30., 1e4})
        for (double th : {0.2, 0.9, 1.4})
            for (double ph : {0.1, 2.3, 4.4}) {
                Point p(3);
                p.set(1) = r * std::sin(th) * std::cos(ph);
                p.set(2) = r * std::sin(th) * std::sin(ph);
                p.set(3) = r * std::cos(th);
                double const va = a.val_point(p), vb = b.val_point(p);
                worst =
                    std::max(worst,
                             std::fabs(va - vb) / std::max(1., std::fabs(vb)));
            }
    return worst;
}
}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    Point center(3);
    Dim_array res(3);
    res.set(0) = 11;
    res.set(1) = 11;
    res.set(2) = 10;
    std::vector<double> const bounds{0.25, 0.4, 2.5};
    Space_adapted_bh space(CHEB_TYPE, center, res, bounds);
    Scalar f(space);
    set_test_field(f);

    rf::Spherical_layout const L = rf::layout_of_space(space);
    check(L.orders == std::vector<rf::Domain_orders>(4, {11, 11, 10}) &&
              L.ndom() == 4 && L.shared_angular() &&
              std::fabs(L.bounds[1] - 0.4) < 1e-14 &&
              std::fabs(L.bounds[2] - 2.5) < 1e-14,
          "layout_of_space: orders, domains and radii");

    // higher orders, same radii
    rf::Spherical_layout higher = L;
    for (auto& o : higher.orders)
        o = {17, 13, 12};
    auto const m1 = rf::map_domains(L, higher);
    bool same = true;
    for (int d = 0; d < higher.ndom(); ++d)
        same = same && m1.parent[d] == d && m1.same[d];
    check(same, "map_domains: higher orders keep every domain");
    Space_adapted_bh space_h(CHEB_TYPE,
                             center,
                             higher.dim_arrays(),
                             higher.bounds);
    Scalar fh(space_h);
    rf::transfer_fields(m1, {&f}, {&fh});
    fh.std_base();
    double const e1 = max_difference(fh, f);
    check(e1 < 1e-12 && rf::count_nonfinite(fh) == 0,
          "transfer to higher orders reproduces the field (" +
              std::to_string(e1) + ")");

    // a split horizon shell
    rf::Spherical_layout split = L;
    split.bounds = {0.25, 0.4, 1.0, 2.5};
    split.orders.push_back(split.orders.back());
    auto const m2 = rf::map_domains(L, split);
    check(m2.parent == std::vector<int>{0, 1, 2, 2, 3} && m2.same[1] &&
              !m2.same[2] && !m2.same[3] && m2.same[4],
          "map_domains: split shell");
    Space_adapted_bh space_s(CHEB_TYPE,
                             center,
                             split.dim_arrays(),
                             split.bounds);
    Scalar fs(space_s);
    rf::transfer_fields(m2, {&f}, {&fs});
    fs.std_base();
    double const e2 = max_difference(fs, f);
    check(e2 < 1e-12 && rf::count_nonfinite(fs) == 0,
          "transfer to a split layout reproduces the field (" +
              std::to_string(e2) + ")");

    // an outer shell added in front of the compactified domain (2.5 .. 5):
    // the new compactified domain is mapped through 1 / r (exact for the test
    // field, a polynomial in 1 / r there); the shell resolves 1 / r over a
    // radius ratio 2 with 11 points
    rf::Spherical_layout outer = L;
    outer.bounds = {0.25, 0.4, 2.5, 5.0};
    outer.orders.push_back(outer.orders.back());
    auto const m_o = rf::map_domains(L, outer);
    check(m_o.parent == std::vector<int>{0, 1, 2, 3, 3} && m_o.same[2] &&
              !m_o.same[3] && !m_o.same[4],
          "map_domains: outer shell added in front of the compactified "
          "domain (parents / same:" +
              map_string(m_o) + ")");
    Space_adapted_bh space_o(CHEB_TYPE,
                             center,
                             outer.dim_arrays(),
                             outer.bounds);
    Scalar fo(space_o);
    rf::transfer_fields(m_o, {&f}, {&fo});
    fo.std_base();
    double const e_o = max_difference(fo, f);
    check(e_o < 1e-7 && rf::count_nonfinite(fo) == 0,
          "transfer to a layout with an added outer shell reproduces the "
          "field (" +
              std::to_string(e_o) + ")");

    // per-domain radial orders (shared angular orders) with a split shell
    rf::Spherical_layout mixed = split;
    mixed.orders = {{9, 13, 12},
                    {9, 13, 12},
                    {17, 13, 12},
                    {11, 13, 12},
                    {7, 13, 12}};
    auto const m3 = rf::map_domains(L, mixed);
    Space_adapted_bh space_m(CHEB_TYPE,
                             center,
                             mixed.dim_arrays(),
                             mixed.bounds);
    Scalar fm(space_m);
    rf::transfer_fields(m3, {&f}, {&fm});
    fm.std_base();
    double const e3 = max_difference(fm, f);
    check(e3 < 1e-12 && rf::layout_of_space(space_m).orders == mixed.orders &&
              rf::count_nonfinite(fm) == 0,
          "transfer to per-domain radial orders reproduces the field (" +
              std::to_string(e3) + ")");

    // save and load keep the per-domain orders and the field
    std::string const file = "test_refinement_layout.dat";
    FILE* out = fopen(file.c_str(), "w");
    space_m.save(out);
    fm.save(out);
    fclose(out);
    FILE* in = fopen(file.c_str(), "r");
    Space_adapted_bh loaded(in);
    Scalar fl(loaded, in);
    fclose(in);
    std::remove(file.c_str());
    double const e4 = max_difference(fl, f);
    check(rf::layout_of_space(loaded).orders == mixed.orders && e4 < 1e-12,
          "per-domain space and field survive save / load");

    // per-domain angular orders; the adapted pair (domains 1, 2) shares them
    rf::Spherical_layout angular = L;
    angular.orders = {{11, 9, 8}, {9, 13, 12}, {13, 13, 12}, {11, 17, 16}};
    check(!angular.shared_angular(), "layout with per-domain angular orders");
    Space_adapted_bh space_a(CHEB_TYPE,
                             center,
                             angular.dim_arrays(),
                             angular.bounds);
    Scalar fa(space_a);
    rf::transfer_fields(rf::map_domains(L, angular), {&f}, {&fa});
    fa.std_base();
    double const e5 = max_difference(fa, f);
    check(e5 < 1e-12 && rf::layout_of_space(space_a).orders == angular.orders,
          "transfer to per-domain angular orders reproduces the field (" +
              std::to_string(e5) + ")");
    bool rejected = false;
    try {
        rf::Spherical_layout bad = angular;
        bad.orders[2] = {13, 17, 16};
        Space_adapted_bh space_bad(CHEB_TYPE,
                                   center,
                                   bad.dim_arrays(),
                                   bad.bounds);
    } catch (std::invalid_argument const&) {
        rejected = true;
    }
    check(rejected, "adapted shells with different angular orders rejected");

    // resolution floor of a space: the smallest of N_r, N_theta, N_phi + 1
    check(rf::space_floor_order(space) == 11 &&
              rf::space_floor_order(space_m) == 7 &&
              rf::space_floor_order(space_a) == 9,
          "space_floor_order: uniform 11, per-domain radial (7), per-domain "
          "angular (9)");

    // angular groups: the pair 1-2 and the compactified domain; a frozen
    // group keeps its orders, the other is refined one ladder step (13 -> 17)
    // and the nucleus follows it. The test field is band-limited in angle
    // (l <= 2): domain 2 gets a theta spectrum e^{-1.5 n} that asks for more.
    std::vector<rf::Domain_spectra> spec;
    rf::accumulate_spectra({&fa}, {1, 2, 3}, spec);
    for (std::size_t n = 0; n < spec[2][rf::THETA_DIR].size(); ++n)
        spec[2][rf::THETA_DIR][n] =
            std::max(spec[2][rf::THETA_DIR][n], std::exp(-1.5 * double(n)));
    rf::Spherical_layout refined = rf::layout_of_space(space_a);
    rf::Refine_settings settings;
    settings.tol = 1e-14;
    rf::Refine_freeze freeze;
    freeze.angular = {false, false, false, true};
    freeze.radial = {true, true, true, true};
    auto const rec =
        rf::refine_spherical_layout(refined, spec, {1, 1}, settings, freeze);
    check(rec.angular.size() == 2 &&
              rec.angular_key == std::vector<int>{1, 3} &&
              rec.angular[0].dom_min == 1 && rec.angular[0].dom_max == 2 &&
              refined.orders[1][1] == 17 &&
              refined.orders[1][1] == refined.orders[2][1] &&
              refined.orders[3][1] == 17 && refined.orders[3][2] == 16 &&
              refined.orders[0][1] == refined.orders[1][1],
          "refine_spherical_layout: angular groups (pair, frozen domain)");

    // angular step rule on synthetic theta spectra of the pair (domains 1, 2;
    // radial orders frozen): one ladder step per pass, the angular cap, and the
    // Gibbs cap for an algebraically decaying spectrum; tried: N_theta of the
    // pair tried without success (look-ahead)
    auto angular_orders = [&](int const n_theta,
                              bool const algebraic,
                              rf::Refine_settings const& st,
                              int const tried = 0) {
        rf::Spherical_layout sl;
        sl.bounds = {0.25, 0.4, 2.5};
        sl.orders = {{11, n_theta, 10},
                     {11, n_theta, 10},
                     {11, n_theta, 10},
                     {11, n_theta, 10}};
        std::vector<rf::Domain_spectra> sp(4);
        for (int d = 1; d < 4; ++d) {
            sp[d][rf::R_DIR].assign(11, 0.);
            sp[d][rf::THETA_DIR].assign(n_theta, 0.);
            for (int n = 0; n < n_theta; ++n)
                sp[d][rf::THETA_DIR][n] = d == 3 ? 0.
                                          : algebraic
                                              ? std::pow(double(n + 1), -4.)
                                              : std::exp(-1.5 * n);
        }
        rf::Refine_freeze fr;
        fr.radial = {true, true, true, true};
        fr.angular_tried.assign(4, 0);
        fr.angular_tried[rf::angular_group_of(1)] = tried;
        rf::refine_spherical_layout(sl, sp, {1, 1}, st, fr);
        return sl.orders[1];
    };
    auto angular_step = [&](int const n_theta,
                            bool const algebraic,
                            rf::Refine_settings const& st) {
        return angular_orders(n_theta, algebraic, st)[rf::THETA_DIR];
    };
    rf::Refine_settings jump;
    jump.cap = 33;
    jump.angular_cap = 33;
    jump.tol = 1e-14;
    // the extrapolated tail asks for 25 from 11 (geometric, q > 6)
    check(angular_step(11, false, jump) == 13,
          "angular groups take one ladder step (11 -> 13, extrapolation asks "
          "for 25)");
    rf::Refine_settings capped = jump;
    capped.angular_cap = 25;
    check(angular_step(25, false, capped) == 25 &&
              angular_step(21, false, capped) == 25,
          "angular cap 25");
    rf::Refine_settings gibbs = jump;
    gibbs.angular_q_gibbs = 6.;
    gibbs.angular_gibbs_cap = 17;
    check(angular_step(17, true, gibbs) == 17 &&
              angular_step(13, true, gibbs) == 17 &&
              angular_step(17, false, gibbs) == 21,
          "Gibbs-limited angular group stops at 17 (geometric continues)");
    // look-ahead: the step to a tried N_theta goes to the next ladder order,
    // N_phi following (n, n - 1); none when nothing beyond it fits under the
    // angular cap (the orders are kept)
    check(angular_orders(13, false, jump, 17) == rf::Domain_orders{11, 21, 20},
          "angular look-ahead past a tried 17: 13 -> 21, N_phi 20");
    check(angular_orders(21, false, capped, 25) ==
              rf::Domain_orders{11, 21, 10},
          "angular look-ahead at the cap (tried 25, cap 25): no step");

    // star nucleus floor: a nucleus coarser in angle than its adapted pair
    // takes the pair's angular orders (even when frozen); it is never lowered
    auto star_chain = [&](rf::Domain_orders const nucleus, bool const floor) {
        std::vector<rf::Domain_orders> orders{nucleus,
                                              {11, 13, 12},
                                              {11, 13, 12},
                                              {11, 13, 12},
                                              {11, 13, 12}};
        std::vector<double> radii{0.,
                                  1.,
                                  1.5,
                                  3.,
                                  6.,
                                  std::numeric_limits<double>::infinity()};
        std::vector<rf::Domain_spectra> sp(5);
        for (int d = 0; d < 5; ++d) {
            sp[d][rf::R_DIR].assign(orders[d][rf::R_DIR], 0.);
            sp[d][rf::THETA_DIR].assign(orders[d][rf::THETA_DIR], 0.);
        }
        rf::Refine_freeze fr;
        fr.angular = {true, true, true, true, true};
        rf::Spherical_domains doms{0, 2, -1, floor};
        rf::refine_chain(orders, radii, sp, doms, rf::Refine_settings{}, fr);
        return orders;
    };
    auto const raised = star_chain({11, 9, 8}, true);
    auto const kept = star_chain({11, 9, 8}, false);
    auto const finer = star_chain({11, 17, 16}, true);
    check(raised[0] == rf::Domain_orders{11, 13, 12} &&
              kept[0] == rf::Domain_orders{11, 9, 8} &&
              finer[0] == rf::Domain_orders{11, 17, 16} &&
              raised[1] == rf::Domain_orders{11, 13, 12},
          "star nucleus floor: a coarser nucleus takes the adapted pair's "
          "angular orders, a finer one keeps its own");

    // a star's inner adapted shell is Gibbs-limited radially: a request at
    // N_r 17 raises it only without the Gibbs cap
    auto inner_shell_n_r = [&](int const gibbs_cap) {
        std::vector<rf::Domain_orders> orders{{11, 13, 12},
                                              {17, 13, 12},
                                              {11, 13, 12},
                                              {11, 13, 12}};
        std::vector<double> radii{0.,
                                  1.,
                                  1.5,
                                  3.,
                                  std::numeric_limits<double>::infinity()};
        std::vector<rf::Domain_spectra> sp(4);
        for (int d = 0; d < 4; ++d) {
            sp[d][rf::R_DIR].assign(orders[d][rf::R_DIR], 0.);
            sp[d][rf::THETA_DIR].assign(orders[d][rf::THETA_DIR], 0.);
        }
        rf::Refine_freeze fr;
        fr.angular = {true, true, true, true};
        fr.radial_requested = {false, true, false, false};
        rf::Refine_settings st;
        st.angular_gibbs_cap = gibbs_cap;
        rf::refine_chain(orders,
                         radii,
                         sp,
                         rf::Spherical_domains{0, 2, -1, true},
                         st,
                         fr);
        return orders[1][rf::R_DIR];
    };
    check(inner_shell_n_r(17) == 17 && inner_shell_n_r(0) == 21,
          "star inner adapted shell: radial order stops at the Gibbs cap 17 "
          "(21 without it)");

    // radial rule for shells: a shell whose tails or sampled constraints ask
    // for more than the shell cap is split; without the cap the raise is
    // cheaper than two halves at 17 (17 -> 21); a shell too thin to split is
    // raised; the record of the last call is kept (radial_rec), tried: N_r of
    // domain 1 tried without success
    rf::Spherical_refinement radial_rec;
    auto radial_step = [&](double const r_out,
                           rf::Refine_settings const& st,
                           int const requested = -1,
                           int const compact_n_r = 9,
                           int const tried = 0) {
        std::vector<rf::Domain_orders> orders{{9, 9, 8},
                                              {17, 9, 8},
                                              {9, 9, 8},
                                              {compact_n_r, 9, 8}};
        std::vector<double> radii{0.,
                                  0.1,
                                  r_out,
                                  2.,
                                  std::numeric_limits<double>::infinity()};
        std::vector<rf::Domain_spectra> sp(4);
        for (int d = 1; d < 4; ++d) {
            int const n_r = orders[d][rf::R_DIR];
            sp[d][rf::R_DIR].assign(n_r, 0.);
            sp[d][rf::THETA_DIR].assign(9, 0.);
            if (d == 1)
                for (int n = 0; n < n_r; ++n)
                    sp[d][rf::R_DIR][n] = std::exp(-1.2 * n);
        }
        rf::Refine_freeze fr;
        fr.angular = {true, true, true, true};
        fr.radial_requested.assign(4, false);
        if (requested >= 0)
            fr.radial_requested[requested] = true;
        fr.radial_tried.assign(4, 0);
        fr.radial_tried[1] = tried;
        radial_rec = rf::refine_chain(orders, radii, sp, {1, 1, 2}, st, fr);
        return std::make_pair(orders, radii);
    };
    rf::Refine_settings shells;
    shells.tol = 1e-12;
    auto const [o_split, r_split] = radial_step(0.4, shells);
    check(o_split.size() == 5 && o_split[1][rf::R_DIR] == 17 &&
              o_split[2][rf::R_DIR] == 17 &&
              std::fabs(r_split[2] - 0.2) < 1e-14,
          "shell asking for more than the shell cap (17) is split at the "
          "geometric mean of its radii");
    // the split records the order the tails asked for (e^{-1.2 n} at 1e-12:
    // 25); radial_order returns it, so a reverted split is tried beyond it
    rf::Spherical_layout const chain_layout{};  // radial_order ignores it
    int const split_asked = rf::radial_order(radial_rec, chain_layout, 1);
    check(radial_rec.split == std::vector<int>{1} &&
              radial_rec.radial[0].dom_min == 1 &&
              radial_rec.radial[0].split_request == 25 && split_asked == 25 &&
              rf::radial_order(radial_rec, chain_layout, 2) == 9,
          "a split records the radial order it asked for (25); radial_order "
          "returns it (an unsplit domain: its new order)");
    rf::Refine_settings shells_33 = shells;
    shells_33.cap = 33;
    auto const [o_ahead, r_ahead] =
        radial_step(0.4, shells_33, -1, 9, split_asked);
    check(o_ahead.size() == 5 && radial_rec.radial[0].split_request == 33 &&
              rf::radial_order(radial_rec, chain_layout, 1) == 33,
          "radial look-ahead past the order a failed split asked for (25 -> "
          "33)");
    auto const [o_capped, r_capped] = radial_step(0.4, shells_33, -1, 9, 33);
    check(o_capped.size() == 4 && o_capped[1][rf::R_DIR] == 17 &&
              !radial_rec.domain_changed(1),
          "radial look-ahead at the cap (tried 33, cap 33): no step, the "
          "failed order is not proposed again");

    // stall rules: a refined solve that failed (not for memory) freezes the
    // groups it changed, so the same step is not proposed again
    {
        radial_step(0.4, shells);
        auto const old =
            rf::Spherical_layout::make_uniform({9, 9, 8}, {0.1, 0.4, 2.});
        rf::detail::Stopping_state st(4);
        rf::Sample_points pts;
        pts.regions = {"domain 1 bulk", "domain 2 bulk"};
        pts.domains = {1, 2};
        rf::Solution_metrics cur;
        cur.components = {"Ham"};
        cur.max = {{1e-5}, {1e-5}};
        cur.rms = cur.max;
        cur.rel_rms = cur.max;
        rf::Refine_verdict v{false, "refined solve failed"};
        rf::detail::Refined_solve const failed{false, true, "failed"};
        rf::Refinement_config const cfg;
        rf::detail::apply_stall_rules(st,
                                      radial_rec,
                                      old,
                                      old,
                                      cur,
                                      rf::Solution_metrics{},
                                      pts,
                                      failed,
                                      cfg,
                                      v);
        check(st.frozen_radial[1] && st.tried_radial[1] == 0 &&
                  !st.frozen_radial[2],
              "stall rules: a failed refined solve freezes its changed "
              "groups");
    }
    // the same for a Gibbs-limited group below the strict order, which a
    // plain stall (no gain) only freezes after two failed passes
    {
        std::vector<rf::Domain_orders> orders(4, rf::Domain_orders{9, 9, 8});
        std::vector<double> radii{0.,
                                  0.1,
                                  0.4,
                                  2.,
                                  std::numeric_limits<double>::infinity()};
        std::vector<rf::Domain_spectra> sp(4);
        for (int d = 1; d < 4; ++d) {
            sp[d][rf::R_DIR].assign(9, 0.);
            sp[d][rf::THETA_DIR].assign(9, 0.);
        }
        for (int n = 0; n < 9; ++n)
            sp[1][rf::R_DIR][n] = std::exp(-1.2 * n);
        rf::Refine_settings low = shells;
        low.tol = 1e-6;
        rf::Refine_freeze fr;
        fr.angular = {true, true, true, true};
        fr.radial_requested.assign(4, false);
        fr.radial_tried.assign(4, 0);
        auto const rec =
            rf::refine_chain(orders, radii, sp, {1, 1, 2}, low, fr);
        auto const old =
            rf::Spherical_layout::make_uniform({9, 9, 8}, {0.1, 0.4, 2.});
        int const order = rf::radial_order(rec, old, 1);
        rf::detail::Stopping_state st(4);
        st.q_radial[1] = 3.;  // Gibbs-limited (below the default q_gibbs)
        rf::Sample_points pts;
        pts.regions = {"domain 1 bulk", "domain 2 bulk"};
        pts.domains = {1, 2};
        rf::Solution_metrics cur;
        cur.components = {"Ham"};
        cur.max = {{1e-5}, {1e-5}};
        cur.rms = cur.max;
        cur.rel_rms = cur.max;
        rf::Refine_verdict v{false, "refined solve failed"};
        rf::detail::Refined_solve const failed{false, true, "failed"};
        rf::Refinement_config const cfg;
        rf::detail::apply_stall_rules(st,
                                      rec,
                                      old,
                                      old,
                                      cur,
                                      rf::Solution_metrics{},
                                      pts,
                                      failed,
                                      cfg,
                                      v);
        check(order > 9 && order < cfg.strict_from && st.frozen_radial[1] &&
                  st.tried_radial[1] == 0,
              "stall rules: a failed refined solve freezes a Gibbs-limited "
              "group below the strict order (no second try)");
    }
    // look-ahead of a split sampled domain: the largest order its pieces
    // tried, not that of its first piece
    {
        std::vector<rf::Domain_orders> orders(5, rf::Domain_orders{9, 9, 8});
        std::vector<double> radii{0.,
                                  0.1,
                                  0.25,
                                  0.4,
                                  2.,
                                  std::numeric_limits<double>::infinity()};
        std::vector<rf::Domain_spectra> sp(5);
        for (int d = 1; d < 5; ++d) {
            sp[d][rf::R_DIR].assign(9, 0.);
            sp[d][rf::THETA_DIR].assign(9, 0.);
        }
        for (int n = 0; n < 9; ++n) {
            sp[1][rf::R_DIR][n] = std::exp(-1.2 * n);
            sp[2][rf::R_DIR][n] = std::exp(-0.9 * n);
        }
        rf::Refine_settings low = shells;
        low.tol = 1e-6;
        rf::Refine_freeze fr;
        fr.angular = {true, true, true, true, true};
        fr.radial_requested.assign(5, false);
        fr.radial_tried.assign(5, 0);
        auto const rec =
            rf::refine_chain(orders, radii, sp, {1, 1, 3}, low, fr);
        auto const old =
            rf::Spherical_layout::make_uniform({9, 9, 8}, {0.1, 0.25, 0.4, 2.});
        int const first = rf::radial_order(rec, old, 1);
        int const second = rf::radial_order(rec, old, 2);
        // the pieces 1 and 2 of sampled domain 1 (an accepted split)
        rf::detail::Stopping_state st(4);
        st.origin = {0, 1, 1, 2, 3};
        st.q_radial[1] = 3.;
        rf::Sample_points pts;
        pts.regions = {"domain 1 bulk", "domain 2 bulk"};
        pts.domains = {1, 2};
        rf::Solution_metrics cur;
        cur.components = {"Ham"};
        cur.max = {{1e-5}, {1e-5}};
        cur.rms = cur.max;
        cur.rel_rms = cur.max;
        rf::Refine_verdict v{false, "no gain"};
        rf::Refinement_config cfg;
        cfg.strict_from = 33;  // both pieces lenient: one failure looks ahead
        rf::detail::apply_stall_rules(st,
                                      rec,
                                      old,
                                      old,
                                      cur,
                                      cur,
                                      pts,
                                      rf::detail::Refined_solve{},
                                      cfg,
                                      v);
        check(first > 9 && second > first && !st.frozen_radial[1] &&
                  st.tried_radial[1] == second,
              "look-ahead of a split sampled domain from the largest order "
              "of its pieces");
    }
    // tolerance a few modes below the tail: the tails ask for 21 (one raised
    // domain is cheaper than two halves at 17)
    rf::Refine_settings no_shell_cap = shells;
    no_shell_cap.shell_cap = 0;
    no_shell_cap.tol = 1e-10;
    auto const [o_raise, r_raise] = radial_step(0.4, no_shell_cap);
    check(o_raise.size() == 4 && o_raise[1][rf::R_DIR] > 17,
          "without the shell cap the shell is raised (two halves cost more)");
    auto const [o_thin, r_thin] = radial_step(0.15, shells);
    check(o_thin.size() == 4 && o_thin[1][rf::R_DIR] > 17,
          "a shell thinner than the split ratio allows (0.1 -> 0.15) is "
          "raised");
    // tails resolved: only the sampled constraints ask for the next order
    rf::Refine_settings resolved = shells;
    resolved.tol = 1e-3;
    auto const [o_req, r_req] = radial_step(0.4, resolved, 1);
    check(o_req.size() == 5 && o_req[1][rf::R_DIR] == 17 &&
              o_req[2][rf::R_DIR] == 17,
          "a constraint request above the shell cap splits the shell");
    rf::Refine_settings resolved_no_cap = resolved;
    resolved_no_cap.shell_cap = 0;
    auto const [o_req_raise, r_req_raise] =
        radial_step(0.4, resolved_no_cap, 1);
    check(o_req_raise.size() == 4 && o_req_raise[1][rf::R_DIR] == 21,
          "without the shell cap a constraint request raises the shell one "
          "ladder step");
    // the compactified domain follows the shells' rule: a request below the
    // shell cap raises it; above the cap an outer shell from its inner radius
    // r to outer_shell_ratio * r is split off in front of it
    auto const [o_far_raise, r_far_raise] = radial_step(0.4, resolved, 3);
    check(o_far_raise.size() == 4 && o_far_raise[3][rf::R_DIR] == 11,
          "a constraint request in the compactified domain below the shell "
          "cap raises it one ladder step");
    auto const [o_far, r_far] = radial_step(0.4, resolved, 3, 17);
    check(o_far.size() == 5 && o_far[3] == o_far[4] &&
              o_far[4][rf::R_DIR] == 17 &&
              std::fabs(r_far[4] - rf::outer_shell_ratio * 2.) < 1e-14 &&
              std::isinf(r_far[5]),
          "a constraint request in the compactified domain above the shell "
          "cap adds an outer shell");

    // pass verdict: harm, value and trade-off rules (two regions, Ham max /
    // rms; floor 0.1 x worst rms before = 1e-6)
    {
        rf::Sample_points pts;
        pts.regions = {"a", "b"};
        auto metrics = [](double const a, double const b) {
            rf::Solution_metrics m;
            m.components = {"Ham"};
            m.max = {{a}, {b}};
            m.rms = {{a}, {b}};
            return m;
        };
        auto const before = metrics(1e-5, 1e-5);
        auto verdict = [&](double const a, double const b) {
            return rf::judge_refinement(before, metrics(a, b), pts, 2.).accept;
        };
        check(verdict(1e-6, 1e-5) && verdict(5e-7, 1.5e-5) &&
                  !verdict(1e-5, 1e-5) && !verdict(6e-6, 1.5e-5) &&
                  !verdict(1e-7, 2.5e-5),
              "pass verdict: a gain is needed; a growth g needs a gain of at "
              "least g^2; growth beyond the accept factor reverts");
        // an unchanged solution has no gain; a gain of 10 has
        check(rf::judge_refinement(before, metrics(1e-5, 1e-5), pts, 2.)
                      .no_gain &&
                  !rf::judge_refinement(before, metrics(1e-6, 1e-5), pts, 2.)
                       .no_gain,
              "pass verdict: no significant gain is flagged (its refined "
              "groups are frozen)");
        // non-finite constraint values are left out of the norms: new ones
        // in a region are harm, never gain
        auto with_nonfinite = metrics(1e-7, 1e-7);
        with_nonfinite.nonfinite_region = {0, 3};
        auto before_nf = before;
        before_nf.nonfinite_region = {0, 0};
        auto const nf =
            rf::judge_refinement(before_nf, with_nonfinite, pts, 2.);
        check(!nf.accept && nf.region == 1 && !nf.no_gain,
              "pass verdict: new non-finite constraint values in a region "
              "revert the pass and blame that region");
    }

    // binary memory estimate: silent without a calibration; warns when the
    // initial grid or the fully refined guess exceeds the usable memory
    {
        auto text = [](double const cost) {
            std::stringstream ss;
            rf::print_binary_memory_estimate(cost, ss);
            return ss.str();
        };
        bool const silent = text(1e6).empty();
        rf::memory_calibration() = {1e-3, 1000.};
        auto const fits = text(5e4), refined = text(1e5), initial = text(2e6);
        rf::memory_calibration() = {};
        auto has = [](std::string const& s, char const* w) {
            return s.find(w) != std::string::npos;
        };
        check(silent && has(fits, "memory estimate") && !has(fits, "WARNING") &&
                  has(refined, "refinement may run out of memory") &&
                  has(refined, "about 2x") &&
                  has(initial, "initial binary grid is not expected to fit") &&
                  has(initial, "about 3x"),
              "binary memory estimate: no calibration, fits, refinement "
              "warning, initial-grid warning");
    }

    // FFTW3 admissibility: 2^a 3^b 5^c + 1 points in r, theta and bispheric
    // phi, 2^a 3^b 5^c in periodic phi; the ladder and the resolution
    // sequence stay on admissible orders, a refinement may not leave them
    {
        using bco_utils::admissible_points;
        bool ladder = true;
        for (int const n : rf::resolution_ladder())
            ladder &= admissible_points(n, false) &&
                      admissible_points(n - 1, true);
        check(ladder && admissible_points(19, false) &&
                  !admissible_points(15, false) &&
                  !admissible_points(23, false) &&
                  admissible_points(12, true) && !admissible_points(11, true) &&
                  !admissible_points(14, true),
              "FFTW3 admissible points: ladder, r / theta, periodic phi");
        check(bco_utils::next_resolution(15, 33) == 17 &&
                  bco_utils::next_resolution(13, 33) == 17 &&
                  bco_utils::next_resolution(21, 33) == 25 &&
                  bco_utils::next_resolution(25, 21) == 25 &&
                  bco_utils::next_resolution(33, 33) == 33,
              "next approved order under a cap (the order itself when none "
              "fits)");
        rf::Spherical_layout ok =
            rf::Spherical_layout::make_uniform({13, 13, 12}, {1., 2.});
        rf::Spherical_layout bad = ok;
        bad.orders[1] = {15, 13, 12};
        rf::Spherical_layout bad_phi = ok;
        bad_phi.orders[2] = {13, 13, 13};
        bool thrown = false;
        try {
            rf::require_admissible_refinement(ok, bad);
        } catch (std::logic_error const&) {
            thrown = true;
        }
        rf::require_admissible_refinement(bad, bad);  // the user's start
        check(thrown && bad.inadmissible_domains() == std::vector<int>{1} &&
                  bad_phi.inadmissible_domains() == std::vector<int>{2} &&
                  ok.inadmissible_domains().empty(),
              "inadmissible orders found; a refinement may not add them");
    }

    std::cout << (failures == 0 ? "ALL PASS" : "FAILURES") << std::endl;

    MPI_Finalize();
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
