/**
 * @file test_bin_ns_layout.cpp
 * @brief Space_bin_ns with orders per domain: the bounds constructor with one
 * nr equals the per-domain constructor with the same orders (with and without
 * shells inside a star), save / load and copy keep per-domain orders,
 * inconsistent orders are rejected, and a Poisson problem with an exact
 * solution (two uniform balls filling the stars, the stellar surfaces held
 * fixed by a surface condition) is solved on a layout whose star and outer
 * domains have angular orders different from their neighbours
 * (import-matched interfaces) as accurately as on the uniform one.
 * The layout of a space (refinement::Binary_layout, bns_layout.hpp) rebuilds
 * it; fields carried over to a refined layout (higher orders, split star and
 * outer shells, a split inner adapted shell) on a space whose stellar surfaces
 * are deformed reproduce the old ones at arbitrary points, and the new adapted
 * pairs follow the old surfaces. binary_domains and refine_binary_layout on
 * synthetic spectra (adapted pairs keep equal angular orders); the initial
 * layout of a binary from isolated (refined) stars
 * (initial_layout_from_isolated). A binary config keeps its stars' shell
 * counts (NINSHELLS, NSHELLS) when it takes an isolated star's parameters,
 * its bounds (set_arb_boundsv3) hold the inner shells, and the uniform binary
 * space then has those inner shells
 * (binary_setup::copy_companion_parameters, uniform_binary_space,
 * uses_isolated_layouts). A converged solution is reused only with the same
 * shell counts, an unset count (a hole's NINSHELLS) being 0
 * (binary_setup::same_shell_counts).
 *
 * Domains of the test layout (no shells inside the stars):
 *   0 nucleus 1, 1-2 adapted pair 1, 3 shell 1,
 *   4 nucleus 2, 5-6 adapted pair 2, 7 shell 2,
 *   8-12 bispheric (OUTER = 8), 13 outer shell, 14 compactified.
 *
 * usage: mpirun -np <n> test_bin_ns_layout
 */
#include <mpi.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "Configurator/config_bco.hpp"
#include "Configurator/config_binary.hpp"
#include "FUKA_Solvers/utilities/binary/binary_setup.hpp"
#include "FUKA_Solvers/utilities/refinement/bns_layout.hpp"
#include "kadath_bin_ns.hpp"

using namespace Kadath;
namespace rf = Kadath::FUKA_Solvers::refinement;

namespace {
int failures = 0;
int my_rank = 0;

void check(bool const ok, std::string const& what) {
    if (!ok)
        ++failures;
    if (my_rank == 0)
        std::cout << (ok ? "PASS " : "FAIL ") << what << std::endl;
}

double const dist = 10.;
/// nucleus, stellar surface (outer adapted shell), inner adapted shell, shell
std::vector<double> const ns1{0.5, 1.0, 1.5, 2.5};
std::vector<double> const ns2{0.5, 1.0, 1.5, 2.5};
std::vector<double> const outer{12., 20.};
double const rstar = 1.0;
std::array<double, 2> const mass{0.5, 0.3};

Dim_array orders(int const nr, int const nt, int const np) {
    Dim_array r(3);
    r.set(0) = nr;
    r.set(1) = nt;
    r.set(2) = np;
    return r;
}

/// Orders of the bounds constructor with one nr.
std::vector<Dim_array> uniform(int const ndom,
                               int const outer_dom,
                               int const nr) {
    std::vector<Dim_array> res;
    for (int d = 0; d < ndom; ++d) {
        bool const bi = d >= outer_dom && d < outer_dom + 5;
        res.push_back(orders(nr, nr, bi ? nr : nr - 1));
    }
    return res;
}

/// Whether two spaces have the same points (coordinates, non-finite ones at
/// infinity).
bool same_points(Space const& a, Space const& b, double const tol) {
    if (a.get_nbr_domains() != b.get_nbr_domains())
        return false;
    for (int d = 0; d < a.get_nbr_domains(); ++d) {
        Domain const* da = a.get_domain(d);
        Domain const* db = b.get_domain(d);
        if (!(da->get_nbr_points() == db->get_nbr_points()))
            return false;
        Index pos(da->get_nbr_points());
        do
            for (int c = 1; c <= 3; ++c) {
                double const u = da->get_cart(c)(pos), v = db->get_cart(c)(pos);
                bool const ok = (!std::isfinite(u) && !std::isfinite(v)) ||
                                std::fabs(u - v) <=
                                    tol * std::max(1., std::fabs(v));
                if (!ok)
                    return false;
            }
        while (pos.inc());
    }
    return true;
}

/// Potential of two uniform balls of radius rstar (masses mass[k]) centred
/// on the stars, 1 at infinity: Lap = -3 m / rstar^3 inside a ball, 0 outside.
double exact(double const x,
             double const y,
             double const z,
             std::array<Point, 2> const& c) {
    if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
        return 1.;
    double f = 1.;
    for (int k = 0; k < 2; ++k) {
        double const r =
            std::sqrt((x - c[k](1)) * (x - c[k](1)) + y * y + z * z);
        f += r < rstar ? mass[k] * (3. * rstar * rstar - r * r) /
                             (2. * rstar * rstar * rstar)
                       : mass[k] / r;
    }
    return f;
}

/// Smooth field everywhere (no singularity inside the stars), symmetric in z
/// (as the spherical domains assume), 1 at infinity.
void set_smooth_field(Space_bin_ns const& space, Scalar& f) {
    std::array<Point, 2> const c{space.get_domain(space.NS1)->get_center(),
                                 space.get_domain(space.NS2)->get_center()};
    for (int d = 0; d < space.get_nbr_domains(); ++d) {
        Domain const* dom = space.get_domain(d);
        f.set_domain(d).allocate_conf();
        Index pos(dom->get_nbr_points());
        do {
            double const x = dom->get_cart(1)(pos), y = dom->get_cart(2)(pos),
                         z = dom->get_cart(3)(pos);
            double v = 1.;
            if (std::isfinite(x) && std::isfinite(y) && std::isfinite(z)) {
                double const r2 = x * x + y * y + z * z;
                v += 2. * x * z * z / std::pow(1. + r2, 2.);
                for (int k = 0; k < 2; ++k)
                    v += mass[k] /
                         std::sqrt(1. + (x - c[k](1)) * (x - c[k](1)) + y * y +
                                   z * z);
            }
            f.set_domain(d).set(pos) = v;
        } while (pos.inc());
    }
    f.std_base();
}

/// Deform the stellar surface of the adapted pair starting at ad to
/// rstar (1 + 0.04 cos^2(theta) + 0.03 sin^2(theta) cos(2 phi)) (symmetric
/// in z, as the domains assume).
void deform_surface(Space_bin_ns const& space, int const ad) {
    Point const c = space.get_domain(ad)->get_center();
    for (int const d : {ad, ad + 1}) {
        Domain const* dom = space.get_domain(d);
        Val_domain mapping = dom->get_radius();
        Index pos(dom->get_nbr_points());
        do {
            double const x = dom->get_cart(1)(pos) - c(1),
                         y = dom->get_cart(2)(pos), z = dom->get_cart(3)(pos);
            double const r = std::sqrt(x * x + y * y + z * z);
            double const ct = z / r, st2 = 1. - ct * ct;
            double const c2p = st2 > 0. ? (x * x - y * y) / (r * r * st2) : 1.;
            mapping.set(pos) = rstar * (1. + 0.04 * ct * ct + 0.03 * st2 * c2p);
        } while (pos.inc());
        mapping.std_base();
        if (d == ad)
            dynamic_cast<Domain_shell_outer_adapted const*>(dom)->set_mapping(
                mapping);
        else
            dynamic_cast<Domain_shell_inner_adapted const*>(dom)->set_mapping(
                mapping);
    }
}

/// Largest relative difference of two fields at points inside and outside
/// the stars (close to the surfaces too) and far away.
double max_difference(Scalar const& a,
                      Scalar const& b,
                      std::array<Point, 2> const& c) {
    double worst = 0.;
    std::vector<std::array<double, 3>> pts{{0., 0., 0.},
                                           {0., 3., 1.},
                                           {-3., 1.5, 0.},
                                           {3.5, 0., -1.},
                                           {8., 4., 2.},
                                           {-9., -6., 3.},
                                           {0., 15., 0.},
                                           {14., 8., -3.},
                                           {40., 0., 25.},
                                           {-100., 50., 0.},
                                           {1e4, 0., 1e3}};
    for (int k = 0; k < 2; ++k)
        for (auto const& q :
             std::vector<std::array<double, 3>>{{0., 0., 0.},
                                                {0.3, 0.4, 0.2},
                                                {0., 0., 0.97},
                                                {0.7, 0.68, 0.},
                                                {0., 1.02, 0.1},
                                                {-1.2, 0.3, 0.4},
                                                {1.45, 0.2, 0.},
                                                {1.8, -0.9, 0.6},
                                                {0., 0., -2.3}})
            pts.push_back({c[k](1) + q[0], q[1], q[2]});
    for (auto const& q : pts) {
        Point p(3);
        for (int i = 0; i < 3; ++i)
            p.set(i + 1) = q[i];
        double const va = a.val_point(p), vb = b.val_point(p);
        worst =
            std::max(worst, std::fabs(va - vb) / std::max(1., std::fabs(vb)));
    }
    return worst;
}

/// Domains inside star k (nucleus to the outer adapted shell).
bool in_star(Space_bin_ns const& space, int const d, int const k) {
    return k == 0 ? (d >= space.NS1 && d <= space.ADAPTED1)
                  : (d >= space.NS2 && d <= space.ADAPTED2);
}

/// Solve Lap(f) = src with f = 1 at infinity; the stellar surfaces (unknowns
/// of the adapted pairs) are held at rstar by hs = rstar^2 - r^2 = 0, as the
/// solver's enthalpy condition holds them. Largest error against the exact
/// solution at points inside and outside the stars.
double solve_poisson(Space_bin_ns& space) {
    int const ndom = space.get_nbr_domains();
    std::array<Point, 2> const c{space.get_domain(space.NS1)->get_center(),
                                 space.get_domain(space.NS2)->get_center()};
    Scalar f(space), src(space), hs(space);
    f = 1.;
    for (int d = 0; d < ndom; ++d) {
        Domain const* dom = space.get_domain(d);
        int const k = in_star(space, d, 0) ? 0 : in_star(space, d, 1) ? 1 : -1;
        if (k < 0) {
            src.set_domain(d).annule_hard();
            hs.set_domain(d).annule_hard();
            continue;
        }
        src.set_domain(d) = -3. * mass[k] / (rstar * rstar * rstar);
        hs.set_domain(d).allocate_conf();
        Index pos(dom->get_nbr_points());
        do {
            double r2 = 0.;
            for (int i = 1; i <= 3; ++i)
                r2 += std::pow(dom->get_cart(i)(pos) - c[k](i), 2);
            hs.set_domain(d).set(pos) = rstar * rstar - r2;
        } while (pos.inc());
    }
    f.std_base();
    src.std_base();
    hs.std_base();

    System_of_eqs syst(space, 0, ndom - 1);
    syst.add_var("f", f);
    syst.add_cst("src", src);
    syst.add_cst("hs", hs);
    space.add_eq(syst, "Lap(f) = src", "f", "dn(f)");
    syst.add_eq_bc(space.ADAPTED1, OUTER_BC, "hs = 0");
    syst.add_eq_bc(space.ADAPTED2, OUTER_BC, "hs = 0");
    syst.add_eq_bc(ndom - 1, OUTER_BC, "f = 1");
    double error = 1.;
    for (int it = 0; it < 4 && !syst.do_newton(1e-12, error); ++it) {}

    double worst = 0.;
    std::vector<std::array<double, 3>> pts{{0., 0., 0.},
                                           {0., 3., 1.},
                                           {-3., 1.5, 0.},
                                           {3.5, 0., -1.},
                                           {-5., 2.5, 0.},
                                           {5., 0., 2.7},
                                           {8., 4., 2.},
                                           {-9., -6., 3.},
                                           {0., 15., 0.},
                                           {14., 8., -3.},
                                           {40., 0., 25.},
                                           {-100., 50., 0.},
                                           {c[0](1), 0., 0.},
                                           {c[0](1) + 0.3, 0.4, 0.2},
                                           {c[0](1) - 0.6, 0., 0.5},
                                           {c[1](1), 0.1, 0.},
                                           {c[1](1) + 0.7, 0.2, -0.3},
                                           {c[1](1) - 1.2, 0.5, 0.}};
    for (auto const& q : pts) {
        Point p(3);
        p.set(1) = q[0];
        p.set(2) = q[1];
        p.set(3) = q[2];
        worst =
            std::max(worst,
                     std::fabs(f.val_point(p) - exact(q[0], q[1], q[2], c)));
    }
    return worst;
}
}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    int const nr = 11;
    Space_bin_ns const space_nr(CHEB_TYPE, dist, ns1, ns2, outer, nr);
    int const ndom = space_nr.get_nbr_domains();
    int const outer_dom = 8;  // 2 x (nucleus, adapted pair, shell)
    check(ndom == 15 && space_nr.OUTER == outer_dom && space_nr.NS2 == 4 &&
              space_nr.ADAPTED1 == 1 && space_nr.ADAPTED2 == 5,
          "test layout: 15 domains, NS1 0, ADAPTED1 1, NS2 4, ADAPTED2 5, "
          "OUTER 8");
    Space_bin_ns const space_u(CHEB_TYPE,
                               dist,
                               ns1,
                               ns2,
                               outer,
                               uniform(ndom, outer_dom, nr));
    check(same_points(space_nr, space_u, 0.),
          "per-domain constructor with uniform orders == nr constructor");

    // a shell inside star 1 (between nucleus and adapted pair)
    std::vector<double> const ns1_in{0.3, 0.5, 1.0, 1.5, 2.5};
    Space_bin_ns const
        space_in_nr(CHEB_TYPE, dist, ns1_in, ns2, outer, nr, 1, 0);
    Space_bin_ns const space_in_u(CHEB_TYPE,
                                  dist,
                                  ns1_in,
                                  ns2,
                                  outer,
                                  uniform(ndom + 1, outer_dom + 1, nr),
                                  1,
                                  0);
    check(
        space_in_nr.get_nbr_domains() == ndom + 1 &&
            space_in_nr.ADAPTED1 == 2 && space_in_nr.NS2 == 5 &&
            same_points(space_in_nr, space_in_u, 0.),
        "with a shell inside star 1: per-domain constructor == nr constructor");

    // star 1: nucleus with other angular orders than its adapted pair, shell
    // with other orders; star 2: adapted pair with other angular orders,
    // shell radial only; outer shell and compactified domain other angular
    // orders
    std::vector<Dim_array> res = uniform(ndom, outer_dom, nr);
    res[0] = orders(11, 13, 12);
    res[3] = orders(13, 13, 12);
    res[5] = orders(13, 13, 12);
    res[6] = orders(11, 13, 12);
    res[7] = orders(15, 11, 10);
    res[outer_dom + 5] = orders(11, 13, 12);
    res[outer_dom + 6] = orders(9, 9, 8);
    Space_bin_ns space_p(CHEB_TYPE, dist, ns1, ns2, outer, res);
    bool kept = true;
    for (int d = 0; d < ndom; ++d)
        kept = kept && space_p.get_domain(d)->get_nbr_points() == res[d];
    check(kept, "per-domain orders in the domains");

    std::string const file = "test_bin_ns_layout_" + std::to_string(my_rank) +
                             ".dat";
    FILE* out = fopen(file.c_str(), "w");
    space_p.save(out);
    fclose(out);
    FILE* in = fopen(file.c_str(), "r");
    Space_bin_ns const loaded(in);
    fclose(in);
    std::remove(file.c_str());
    Space_bin_ns const copied(space_p);
    check(same_points(loaded, space_p, 0.) && same_points(copied, space_p, 0.),
          "save / load and copy keep the per-domain orders and points");

    auto rejects = [&](int const d, Dim_array const& o) {
        std::vector<Dim_array> bad = res;
        bad[d] = o;
        try {
            Space_bin_ns const s(CHEB_TYPE, dist, ns1, ns2, outer, bad);
        } catch (std::invalid_argument const&) {
            return true;
        }
        return false;
    };
    check(rejects(outer_dom + 2, orders(13, 13, 13)),
          "bispheric domains with different orders rejected");
    std::vector<Dim_array> chi_eta = res;
    for (int d = outer_dom; d < outer_dom + 5; ++d)
        chi_eta[d] = orders(11, 13, 11);
    bool rejected_chi = false;
    try {
        Space_bin_ns const s(CHEB_TYPE, dist, ns1, ns2, outer, chi_eta);
    } catch (std::invalid_argument const&) {
        rejected_chi = true;
    }
    check(rejected_chi, "bispheric domains with N_chi != N_eta rejected");
    check(rejects(2, orders(11, 13, 12)) && rejects(5, orders(13, 13, 10)),
          "adapted shells with different angular orders rejected");
    bool rejected_size = false;
    try {
        std::vector<Dim_array> shorter(res.begin(), res.end() - 1);
        Space_bin_ns const s(CHEB_TYPE, dist, ns1, ns2, outer, shorter);
    } catch (std::invalid_argument const&) {
        rejected_size = true;
    }
    check(rejected_size, "wrong number of Dim_arrays rejected");

    // layout of a space: rebuilds the space
    rf::Binary_layout const L = rf::layout_of_space(space_p);
    bool orders_ok = true;
    for (int d = 0; d < ndom; ++d)
        orders_ok = orders_ok && L.dim_arrays()[d] == res[d];
    auto close = [](std::vector<double> const& a,
                    std::vector<double> const& b) {
        bool ok = a.size() == b.size();
        for (std::size_t i = 0; ok && i < a.size(); ++i)
            ok = std::fabs(a[i] - b[i]) < 1e-12;
        return ok;
    };
    check(std::fabs(L.dist - dist) < 1e-12 && L.ndom() == ndom &&
              close(L.object[0], ns1) && close(L.object[1], ns2) &&
              close(L.outer, outer) && orders_ok &&
              same_points(rf::make_space<Space_bin_ns>(CHEB_TYPE, L),
                          space_p,
                          1e-12),
          "layout_of_space: orders, radii, distance; make_space rebuilds "
          "the space");
    bool no_layout = false;
    try {
        rf::layout_of_space(space_in_nr);
    } catch (std::invalid_argument const&) {
        no_layout = true;
    }
    check(no_layout && !rf::has_layout(space_in_nr) && rf::has_layout(space_p),
          "layout_of_space rejects shells inside a star");

    // deformed stellar surfaces; refined layout: star 1 shell split, star 2
    // inner adapted shell split, star 1 adapted pair with higher angular
    // orders, bispheric 13, outer shell split
    Space_bin_ns space_d(CHEB_TYPE, dist, ns1, ns2, outer, res);
    deform_surface(space_d, space_d.ADAPTED1);
    deform_surface(space_d, space_d.ADAPTED2);
    std::array<Point, 2> const cs{
        space_d.get_domain(space_d.NS1)->get_center(),
        space_d.get_domain(space_d.NS2)->get_center()};
    rf::Binary_layout const Ld = rf::layout_of_space(space_d);
    using Region = rf::Binary_layout::Region;
    rf::Binary_layout R = Ld;
    R.object[0].insert(R.object[0].begin() + 3, std::sqrt(1.5 * 2.5));
    R.orders.insert(R.orders.begin() + 3, rf::Domain_orders{13, 13, 12});
    R.orders[1] = {13, 15, 14};
    R.orders[2] = {11, 15, 14};
    int const s2 = R.first(Region::object2);
    R.object[1].insert(R.object[1].begin() + 2, 1.25);
    R.orders.insert(R.orders.begin() + s2 + 3, rf::Domain_orders{13, 13, 12});
    for (int d = R.first(Region::bispheric); d < R.first(Region::outer); ++d)
        R.orders[d] = {13, 13, 13};
    int const o = R.first(Region::outer);
    R.outer.insert(R.outer.begin() + 1, std::sqrt(R.outer[0] * R.outer[1]));
    R.orders.insert(R.orders.begin() + o, rf::Domain_orders{13, 13, 12});
    auto const map = rf::map_domains(Ld, R);
    // new domains: 0-2 star 1 (nucleus, pair), 3-4 its split shell, 5-9 star 2
    // (nucleus, pair, split inner adapted piece 7, shell), 10-14 bispheric,
    // 15-16 split outer shell, 17 compactified
    check(R.ndom() == ndom + 3 && map.same[1] && map.same[2] &&
              map.parent[3] == 3 && !map.same[3] && map.parent[4] == 3 &&
              map.parent[6] == 5 && map.same[6] && map.parent[7] == 6 &&
              !map.same[7] && map.parent[8] == 6 && map.parent[9] == 7 &&
              map.same[9] && map.parent[o] == o - 2 && !map.same[o],
          "map_domains: split star shell, split inner adapted shell, split "
          "outer shell, bispheric block kept");
    Space_bin_ns space_r(rf::make_space<Space_bin_ns>(CHEB_TYPE, R));
    rf::map_star_surfaces(space_d, space_r);
    // star 2 keeps its angular orders: same surface nodes
    auto const a2 = bco_utils::get_rmin_rmax(space_d, space_d.ADAPTED2);
    auto const b2 = bco_utils::get_rmin_rmax(space_r, space_r.ADAPTED2);
    double const surf =
        std::max(std::fabs(a2[0] - b2[0]), std::fabs(a2[1] - b2[1]));
    Scalar f_old(space_d);
    set_smooth_field(space_d, f_old);
    Scalar f_new(space_r);
    rf::transfer_fields(map, {&f_old}, {&f_new});
    f_new.std_base();
    double const e_t = max_difference(f_new, f_old, cs);
    long const nonfinite = rf::count_nonfinite(f_new);
    std::ostringstream msg_t;
    msg_t << std::scientific << std::setprecision(2)
          << "transfer to the refined layout (deformed surfaces) reproduces "
             "the field ("
          << e_t << "), star 2 surface kept at its nodes (" << surf
          << "), non-finite values " << nonfinite;
    // exact up to round-off except in the pieces of the split inner adapted
    // shell: their radial coordinate is the old one rescaled by
    // 1 / (r_out - R(theta, phi)), not a polynomial in the angles (angular
    // truncation, 3e-7 for this 7 % deformation; the re-solve removes it)
    check(surf < 1e-12 && e_t < 1e-6 && nonfinite == 0, msg_t.str());

    // measured domains and refinement on synthetic spectra
    rf::Binary_layout const Lu = rf::layout_of_space(space_u);
    auto const meas =
        rf::measured_domains(Lu, rf::binary_domains<Space_bin_ns>(Lu));
    check(
        meas ==
            std::vector<int>{0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14},
        "binary_domains: every domain measured");
    auto synthetic = [](rf::Domain_orders const& od,
                        std::array<double, 3> const& rate) {
        rf::Domain_spectra sp;
        for (int dir = 0; dir < 3; ++dir)
            for (int n = 0; n < od[dir]; ++n)
                sp[dir].push_back(std::exp(-rate[dir] * n));
        return sp;
    };
    std::vector<rf::Domain_spectra> sp(Lu.ndom());
    for (int d = 0; d < Lu.ndom(); ++d)
        sp[d] = synthetic(Lu.orders[d], {3., 3., 3.});
    sp[1] = synthetic(Lu.orders[1],
                      {3., 0.8, 3.});  // star 1 outer adapted shell: theta
    sp[4] = synthetic(Lu.orders[4], {3., 0.8, 3.});  // star 2 nucleus: theta
    rf::Refine_settings st;
    st.tol = 1e-10;
    rf::Binary_layout B = Lu;
    auto const rec =
        rf::refine_binary_layout(B,
                                 sp,
                                 rf::binary_domains<Space_bin_ns>(Lu),
                                 st);
    if (my_rank == 0) {
        rf::print_refinement("synthetic", rec, st.tol);
        rf::print_layout("refined", B);
    }
    bool const tied = B.orders[1][1] == B.orders[2][1] &&
                      B.orders[1][2] == B.orders[2][2] &&
                      B.orders[5][1] == B.orders[6][1] &&
                      B.orders[5][2] == B.orders[6][2];
    bool builds = true;
    try {
        Space_bin_ns const sb(rf::make_space<Space_bin_ns>(CHEB_TYPE, B));
        rf::map_domains(Lu, B);
    } catch (std::exception const&) {
        builds = false;
    }
    // star 1's nucleus follows its raised pair (nucleus floor)
    check(
        rec.changed() && tied && B.orders[1][1] > nr &&
            B.orders[0][1] == B.orders[1][1] &&
            B.orders[0][2] == B.orders[1][2] && B.orders[4][1] > nr &&
            B.orders[5][1] == nr && builds,
        "refine_binary_layout with binary_domains: star 1 adapted pair raised "
        "together (its nucleus follows), star 2 "
        "nucleus alone (pair kept); the space builds");

    rf::Constraint_matter cm;
    cm.present = true;
    cm.domains = {0, 1, 4, 5};
    rf::Sample_points pts;
    pts.domains = {0, 2, 5, 9};
    rf::mark_matter_regions(pts, cm);
    check(cm.holds(4) && !cm.holds(2) &&
              pts.matter == std::vector<bool>{true, false, true, false},
          "Constraint_matter domain list and matter regions of sample points");

    Space_bin_ns space_uu(CHEB_TYPE, dist, ns1, ns2, outer, nr);
    double const e_u = solve_poisson(space_uu);
    double const e_p = solve_poisson(space_p);
    // truncation error of N = 11 in the bispheric domains is ~4e-4; a broken interface gives O(1) errors
    check(e_u < 1e-3 && e_p < 1e-3 && e_p < 10. * e_u,
          "Poisson with two balls, fixed surfaces: uniform error " +
              std::to_string(e_u) + ", per-domain (import-matched) " +
              std::to_string(e_p));

    // initial layout from isolated (refined) stars: star 1 (nucleus 0.5,
    // surface 1.0, adapted pair, shell to 2.5) from an isolated star with a
    // smaller nucleus (radii compared as they are, not in nucleus units), a
    // nucleus with higher angular orders and an adapted pair that differs in
    // angle; star 2 from a uniform res-9 star
    {
        rf::Binary_layout const Lu = rf::layout_of_space(space_nr);
        rf::Spherical_layout iso1;
        iso1.bounds = {0.4, 1.0, 1.5, 3.0};
        iso1.orders = {{13, 15, 14},
                       {17, 13, 12},
                       {13, 11, 10},
                       {11, 9, 8},
                       {9, 9, 8}};
        auto const iso2 =
            rf::Spherical_layout::make_uniform({9, 9, 8}, {0.5, 1.0, 1.5, 3.0});
        auto const B0 = rf::initial_layout_from_isolated(Lu,
                                                         {iso1, iso2},
                                                         {true, true},
                                                         nr);
        if (my_rank == 0)
            rf::print_layout("initial from isolated", B0);
        bool ok = B0.object[0] == Lu.object[0] && B0.outer == Lu.outer;
        std::vector<rf::Domain_orders> const want{{13, 15, 14},
                                                  {17, 13, 12},
                                                  {13, 13, 12},
                                                  {11, 11, 10}};
        for (int d = 0; d < 4; ++d)
            ok = ok && B0.orders[d] == want[d];
        for (int d = 4; d < B0.ndom(); ++d)
            ok = ok && B0.orders[d] == Lu.orders[d];
        bool builds = true;
        try {
            Space_bin_ns const s(rf::make_space<Space_bin_ns>(CHEB_TYPE, B0));
        } catch (std::exception const&) {
            builds = false;
        }
        check(ok && builds,
              "initial_layout_from_isolated: star chain from the isolated "
              "layout (radii compared as they are), adapted pair shares the "
              "larger angular orders, nucleus at least the pair's and its "
              "own, at least res elsewhere; the space builds");
    }

    // a binary with shells inside the stars keeps them through the setup:
    // the companion parameters, the bounds (set_arb_boundsv3, as the setup
    // and the uniform regrid build them) and the uniform binary space
    {
        namespace bs = Kadath::FUKA_Solvers::binary_setup;
        using namespace Kadath::FUKA_Config;
        kadath_config_boost<BIN_INFO> bconfig;
        bconfig.initialize_binary({"ns", "ns"});
        bconfig.set_defaults();
        bconfig.set(BIN_PARAMS::DIST) = dist;
        bconfig.set(BIN_PARAMS::BIN_RES) = 9;
        bconfig.set(BIN_PARAMS::REXT) = outer[0];
        bconfig.set(BIN_PARAMS::OUTER_SHELLS) = 0;
        std::array<NODES, 2> const node{NODES::BCO1, NODES::BCO2};
        std::array<int, 2> const inner{2, 1};
        for (int k = 0; k < 2; ++k) {
            bconfig.set(BCO_PARAMS::NINSHELLS, node[k]) = inner[k];
            bconfig.set(BCO_PARAMS::NSHELLS, node[k]) = 1;
        }
        bconfig.control(CONTROLS::REFINE) = true;

        kadath_config_boost<BCO_NS_INFO> nsconfig;
        nsconfig.set_defaults();
        nsconfig.set(BCO_PARAMS::NINSHELLS) = 0;
        nsconfig.set(BCO_PARAMS::NSHELLS) = 0;
        nsconfig.set(BCO_PARAMS::MADM) = 1.4;
        bs::copy_companion_parameters(bconfig, nsconfig, NODES::BCO1);
        bool const kept = bconfig(BCO_PARAMS::NINSHELLS, NODES::BCO1) == 2 &&
                          bconfig(BCO_PARAMS::NSHELLS, NODES::BCO1) == 1 &&
                          bconfig(BCO_PARAMS::MADM, NODES::BCO1) == 1.4;

        // a flat field and a first shell at 1.855 RMID beyond ROUT / 1.855:
        // no shells outside the surface (RIN 0.5, RMID 1, ROUT 2.5), so the
        // bounds are RIN, the inner shells, RMID, ROUT
        Space_bin_ns const space_f(CHEB_TYPE, dist, ns1, ns2, outer, 9);
        // allocated values: get_boundary_val reads them directly, a Scalar
        // set to 0 has none
        Scalar flat(space_f);
        for (int d = 0; d < space_f.get_nbr_domains(); ++d) {
            flat.set_domain(d).allocate_conf();
            Index pos(space_f.get_domain(d)->get_nbr_points());
            do
                flat.set_domain(d).set(pos) = 0.;
            while (pos.inc());
        }
        flat.std_base();
        std::array<std::vector<double>, 2> bounds;
        bool radii = true;
        for (int k = 0; k < 2; ++k) {
            bconfig.set(BCO_PARAMS::RIN, node[k]) = ns1[0];
            bconfig.set(BCO_PARAMS::RMID, node[k]) = ns1[1];
            bconfig.set(BCO_PARAMS::ROUT, node[k]) = ns1[3];
            bconfig.set(BCO_PARAMS::MIN_SHELL_DR, node[k]) = 1.855;
            bounds[k] = bco_utils::set_arb_boundsv3(bconfig,
                                                    flat,
                                                    space_f.ADAPTED1 + 1,
                                                    node[k]);
            radii = radii && int(bounds[k].size()) == 3 + inner[k] &&
                    bconfig(BCO_PARAMS::NSHELLS, node[k]) == 0 &&
                    std::is_sorted(bounds[k].begin(), bounds[k].end()) &&
                    bounds[k][inner[k] + 1] == ns1[1];
        }

        Space_bin_ns const s(
            bs::uniform_binary_space<Space_bin_ns>(bconfig,
                                                   CHEB_TYPE,
                                                   bounds,
                                                   {false, false}));
        auto const c = rf::companions(s);
        // the surface shell (outer adapted) follows the nucleus and the inner
        // shells; 12 domains without any shells (OUTER_SHELLS 0: the outer
        // bounds come from the config), plus the inner shells
        bool const shells = c[0].surface - c[0].nucleus == 2 + 1 &&
                            c[1].surface - c[1].nucleus == 1 + 1 &&
                            s.get_nbr_domains() == 12 + 2 + 1;
        std::ostringstream msg_i;
        msg_i << "inner shells: the binary config keeps NINSHELLS / NSHELLS "
                 "when it takes an isolated star's parameters ("
              << kept
              << "), the bounds hold the inner shells between RIN and "
                 "RMID, NSHELLS counts only the shells outside ("
              << radii << "), the uniform binary space has them (" << shells
              << ": surfaces " << c[0].surface << ", " << c[1].surface << ", "
              << s.get_nbr_domains()
              << " domains), and such a space has no "
                 "layout (no isolated layouts with REFINE) ("
              << rf::has_layout(s) << ", "
              << bs::uses_isolated_layouts(bconfig, {false, false}) << ")";
        check(kept && radii && shells && !rf::has_layout(s) &&
                  !bs::uses_isolated_layouts(bconfig, {false, false}),
              msg_i.str());
    }

    // a converged binary solution is reused only with the same shell
    // counts; a hole has no NINSHELLS (unset), which counts as 0
    {
        namespace bs = Kadath::FUKA_Solvers::binary_setup;
        using namespace Kadath::FUKA_Config;
        auto make = [] {
            kadath_config_boost<BIN_INFO> c;
            c.initialize_binary({"ns", "bh"});
            c.set_defaults();
            c.set(BCO_PARAMS::NSHELLS, NODES::BCO1) = 1;
            c.set(BCO_PARAMS::NINSHELLS, NODES::BCO1) = 1;
            c.set(BCO_PARAMS::NSHELLS, NODES::BCO2) = 2;
            return c;
        };
        auto a = make();
        auto b = make();
        bool const unset =
            std::isnan(a.set(BCO_PARAMS::NINSHELLS, NODES::BCO2)) &&
            bs::shell_count(a, BCO_PARAMS::NINSHELLS, NODES::BCO2) == 0;
        bool const same = bs::same_shell_counts(a, b);
        b.set(BCO_PARAMS::NINSHELLS, NODES::BCO2) = 0;
        bool const zero_is_unset = bs::same_shell_counts(a, b);
        b.set(BCO_PARAMS::NINSHELLS, NODES::BCO1) = 2;
        bool const inner_differs = !bs::same_shell_counts(a, b);
        auto c = make();
        c.set(BCO_PARAMS::NSHELLS, NODES::BCO2) = 3;
        bool const shells_differ = !bs::same_shell_counts(a, c);
        std::ostringstream msg_c;
        msg_c << "shell counts of a reused solution: an unset hole NINSHELLS "
                 "is 0 ("
              << unset << "), equal configs agree (" << same
              << "), unset == 0 (" << zero_is_unset
              << "), other inner-shell or shell counts differ ("
              << inner_differs << ", " << shells_differ << ")";
        check(unset && same && zero_is_unset && inner_differs && shells_differ,
              msg_c.str());
    }

    if (my_rank == 0)
        std::cout << (failures == 0 ? "ALL PASS" : "FAILURES") << std::endl;
    MPI_Finalize();
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
