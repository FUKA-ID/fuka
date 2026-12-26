/**
 * @file test_bin_bh_layout.cpp
 * @brief Space_bin_bh with orders per domain: the bounds constructor with one
 * nr equals the per-domain constructor with the same orders, save / load keep
 * per-domain orders, inconsistent orders are rejected, and a Laplace problem
 * with an exact harmonic solution (two point sources) is solved on a layout
 * whose hole shells and outer shell have angular orders different from their
 * neighbours (import-matched interfaces) as accurately as on the uniform one.
 * The layout of a space (refinement::Binary_layout) rebuilds the space, and
 * fields carried over to a refined layout (higher orders, split hole and outer
 * shells) reproduce the old ones at arbitrary points. The resolution floor
 * and raise of a layout, and refine_binary_layout on synthetic spectra (splits,
 * angular groups, the bispheric block, an outer shell added in front of the
 * compactified domain and the fields carried over to it). Sample points of the
 * measured domains (bispheric ones drawn in space) and the sampled constraints
 * of a harmonic field there. Copies of spaces with unequal numbers of shells
 * around the holes.
 *
 * usage: mpirun -np <n> test_bin_bh_layout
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

#include "FUKA_Solvers/utilities/refinement/bbh_layout.hpp"
#include "kadath_bin_bh.hpp"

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
std::vector<double> const bh1{0.25, 0.5, 1.0, 2.0};
std::vector<double> const bh2{0.25, 0.5, 1.0, 2.0};
std::vector<double> const outer{12., 20.};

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

/// 1 + 0.5 / |x - c1| + 0.3 / |x - c2|: harmonic outside the holes, 1 at infinity.
double exact(double const x,
             double const y,
             double const z,
             Point const& c1,
             Point const& c2) {
    if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
        return 1.;
    double const r1 = std::sqrt((x - c1(1)) * (x - c1(1)) + y * y + z * z);
    double const r2 = std::sqrt((x - c2(1)) * (x - c2(1)) + y * y + z * z);
    return 1. + 0.5 / r1 + 0.3 / r2;
}

/// Solve Lap(f) = 0 with f exact on both excision spheres and 1 at infinity;
/// largest error against the exact solution at sample points outside the
/// holes.  The excision radius of each hole is an unknown of the system (one
/// per inner homothetic shell): it is fixed by the area integral of 1 over the
/// excision sphere.
double solve_laplace(Space_bin_bh& space) {
    int const ndom = space.get_nbr_domains();
    int const bh2_dom = space.BH2;
    Point const c1 = space.get_domain(0)->get_center();
    Point const c2 = space.get_domain(bh2_dom)->get_center();
    Scalar fe(space);
    Scalar f(space);
    for (int d = 0; d < ndom; ++d) {
        // excised domains: zero (fixed by f = 0 below)
        bool const excised = d == 0 || d == 1 || d == bh2_dom ||
                             d == bh2_dom + 1;
        if (excised) {
            f.set_domain(d).annule_hard();
            fe.set_domain(d).annule_hard();
            continue;
        }
        f.set_domain(d) = 1.;
        Domain const* dom = space.get_domain(d);
        fe.set_domain(d).allocate_conf();
        Index pos(dom->get_nbr_points());
        do {
            fe.set_domain(d).set(pos) = exact(dom->get_cart(1)(pos),
                                              dom->get_cart(2)(pos),
                                              dom->get_cart(3)(pos),
                                              c1,
                                              c2);
        } while (pos.inc());
    }
    fe.std_base();
    f.std_base();
    Scalar one(space);
    one = 1.;
    one.std_base();
    auto area = [&](int const d) {
        Index pos(space.get_domain(d)->get_nbr_points());
        double const r = space.get_domain(d)->get_radius()(pos);
        return 4. * M_PI * r * r;
    };
    double a1 = area(2), a2 = area(bh2_dom + 2);

    System_of_eqs syst(space, 0, ndom - 1);
    syst.add_var("f", f);
    syst.add_cst("fe", fe);
    syst.add_cst("one", one);
    syst.add_cst("a1", a1);
    syst.add_cst("a2", a2);
    space.add_eq(syst, "Lap(f) = 0", "f", "dn(f)");
    // the excised domains are held at zero, as in the BBH solver
    for (int d : {0, 1, bh2_dom, bh2_dom + 1})
        syst.add_eq_full(d, "f = 0");
    space.add_bc_sphere_one(syst, "f = fe");
    space.add_bc_sphere_two(syst, "f = fe");
    space.add_eq_int_sphere_one(syst, "integ(one) - a1 = 0");
    space.add_eq_int_sphere_two(syst, "integ(one) - a2 = 0");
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
                                           {-100., 50., 0.}};
    for (auto const& q : pts) {
        Point p(3);
        p.set(1) = q[0];
        p.set(2) = q[1];
        p.set(3) = q[2];
        worst = std::max(worst,
                         std::fabs(f.val_point(p) -
                                   exact(q[0], q[1], q[2], c1, c2)));
    }
    return worst;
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

/// Whether the copy of a space with n1 and n2 shells around the holes, each with
/// its own radial order, has the domains (orders, coordinates) of the original.
bool copy_equals_original(int const n1, int const n2) {
    auto bounds = [](int const n_shells) {
        std::vector<double> b{0.25, 0.5};
        for (int i = 0; i <= n_shells; ++i)
            b.push_back(1. + double(i) / n_shells);
        return b;
    };
    int const outer_dom = 6 + n1 + n2;
    std::vector<Dim_array> res = uniform(outer_dom + 7, outer_dom, 9);
    for (int i = 0; i < n1; ++i)
        res[3 + i] = orders(11 + 2 * i, 9, 8);
    for (int i = 0; i < n2; ++i)
        res[6 + n1 + i] = orders(13 + 2 * i, 9, 8);
    Space_bin_bh const space(CHEB_TYPE,
                             dist,
                             bounds(n1),
                             bounds(n2),
                             outer,
                             res);
    Space_bin_bh const copy(space);
    return copy.BH2 == space.BH2 && copy.OUTER == space.OUTER &&
           same_points(copy, space, 0.);
}

/// Smooth field outside the holes: the two sources plus a non-symmetric part
/// decaying at infinity; zero in the excised domains.
void set_smooth_field(Space_bin_bh const& space, Scalar& f) {
    Point const c1 = space.get_domain(space.BH1)->get_center();
    Point const c2 = space.get_domain(space.BH2)->get_center();
    for (int d = 0; d < space.get_nbr_domains(); ++d) {
        if (d == space.BH1 || d == space.BH1 + 1 || d == space.BH2 ||
            d == space.BH2 + 1) {
            f.set_domain(d).annule_hard();
            continue;
        }
        Domain const* dom = space.get_domain(d);
        f.set_domain(d).allocate_conf();
        Index pos(dom->get_nbr_points());
        do {
            double const x = dom->get_cart(1)(pos), y = dom->get_cart(2)(pos),
                         z = dom->get_cart(3)(pos);
            double const r2 = x * x + y * y + z * z;
            f.set_domain(d).set(pos) =
                exact(x, y, z, c1, c2) +
                (std::isfinite(r2) ? 2. * x * z / std::pow(1. + r2, 1.5) : 0.);
        } while (pos.inc());
    }
    f.std_base();
}

/// The harmonic field exact() (zero in the excised domains): its Hamiltonian
/// constraint with N = 1 and no shift is its Laplacian, zero up to truncation.
void set_harmonic_field(Space_bin_bh const& space, Scalar& f) {
    Point const c1 = space.get_domain(space.BH1)->get_center();
    Point const c2 = space.get_domain(space.BH2)->get_center();
    for (int d = 0; d < space.get_nbr_domains(); ++d) {
        if (d == space.BH1 || d == space.BH1 + 1 || d == space.BH2 ||
            d == space.BH2 + 1) {
            f.set_domain(d).annule_hard();
            continue;
        }
        Domain const* dom = space.get_domain(d);
        f.set_domain(d).allocate_conf();
        Index pos(dom->get_nbr_points());
        do
            f.set_domain(d).set(pos) = exact(dom->get_cart(1)(pos),
                                             dom->get_cart(2)(pos),
                                             dom->get_cart(3)(pos),
                                             c1,
                                             c2);
        while (pos.inc());
    }
    f.std_base();
}

/// Largest relative difference of two fields at sample points outside the
/// holes (all regions, including far points).
double max_difference(Scalar const& a, Scalar const& b) {
    double worst = 0.;
    std::vector<std::array<double, 3>> pts{{0., 0., 0.},
                                           {0., 3., 1.},
                                           {-3., 1.5, 0.},
                                           {3.5, 0., -1.},
                                           {-5.7, 0., 0.3},
                                           {4.2, 0.4, 0.},
                                           {-6.5, 0.2, 1.1},
                                           {5., 1.5, 0.},
                                           {5., 0., 2.7},
                                           {8., 4., 2.},
                                           {-9., -6., 3.},
                                           {0., 15., 0.},
                                           {14., 8., -3.},
                                           {25., 10., -5.},
                                           {40., 0., 25.},
                                           {-100., 50., 0.},
                                           {1e4, 0., 1e3}};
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
}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    int const nr = 11;
    Space_bin_bh const space_nr(CHEB_TYPE, dist, bh1, bh2, outer, nr);
    int const ndom = space_nr.get_nbr_domains();
    int const outer_dom = 6 + 2;  // 6 + n_shells1 + n_shells2
    Space_bin_bh space_u(CHEB_TYPE,
                         dist,
                         bh1,
                         bh2,
                         outer,
                         uniform(ndom, outer_dom, nr));
    bool same = space_u.get_nbr_domains() == ndom;
    for (int d = 0; same && d < ndom; ++d) {
        Domain const* a = space_nr.get_domain(d);
        Domain const* b = space_u.get_domain(d);
        same = a->get_nbr_points() == b->get_nbr_points();
        Index pos(a->get_nbr_points());
        do
            for (int c = 1; c <= 3; ++c) {
                double const u = a->get_cart(c)(pos), v = b->get_cart(c)(pos);
                same = same &&
                       (u == v || (!std::isfinite(u) &&
                                   !std::isfinite(v)));  // points at infinity
            }
        while (same && pos.inc());
    }
    check(same,
          "per-domain constructor with uniform orders == nr constructor "
          "(points, coordinates)");

    // hole 1: outer shell with other angular orders; hole 2: radial order only;
    // outer shell and compactified domain with other angular orders
    std::vector<Dim_array> res = uniform(ndom, outer_dom, nr);
    res[3] = orders(13, 13, 12);
    res[7] = orders(15, 11, 10);
    res[outer_dom + 5] = orders(11, 13, 12);
    res[outer_dom + 6] = orders(9, 9, 8);
    Space_bin_bh space_p(CHEB_TYPE, dist, bh1, bh2, outer, res);
    bool kept = true;
    for (int d = 0; d < ndom; ++d)
        kept = kept && space_p.get_domain(d)->get_nbr_points() == res[d];
    check(kept, "per-domain orders in the domains");

    std::string const file = "test_bin_bh_layout_" + std::to_string(my_rank) +
                             ".dat";
    FILE* out = fopen(file.c_str(), "w");
    space_p.save(out);
    fclose(out);
    FILE* in = fopen(file.c_str(), "r");
    Space_bin_bh const loaded(in);
    fclose(in);
    std::remove(file.c_str());
    bool loaded_ok = loaded.get_nbr_domains() == ndom;
    for (int d = 0; loaded_ok && d < ndom; ++d)
        loaded_ok = loaded.get_domain(d)->get_nbr_points() == res[d];
    check(loaded_ok, "save / load keep the per-domain orders");

    auto rejects = [&](int const d, Dim_array const& o) {
        std::vector<Dim_array> bad = res;
        bad[d] = o;
        try {
            Space_bin_bh const s(CHEB_TYPE, dist, bh1, bh2, outer, bad);
        } catch (std::invalid_argument const&) {
            return true;
        }
        return false;
    };
    check(rejects(outer_dom + 2, orders(13, 13, 13)),
          "bispheric domains with different orders rejected");
    check(rejects(2, orders(11, 13, 12)),
          "homothetic shells with different angular orders rejected");

    // layout of a space: rebuilds the space
    rf::Binary_layout const L = rf::layout_of_space(space_p);
    bool orders_ok = true;
    for (int d = 0; d < ndom; ++d)
        orders_ok = orders_ok && L.dim_arrays()[d] == res[d];
    check(std::fabs(L.dist - dist) < 1e-12 && L.ndom() == ndom &&
              L.object[0].size() == bh1.size() &&
              L.outer.size() == outer.size() && orders_ok &&
              same_points(rf::make_space<Space_bin_bh>(CHEB_TYPE, L),
                          space_p,
                          1e-12),
          "layout_of_space: orders, radii, distance; make_space rebuilds the "
          "space");

    // refined layout: higher orders, a split hole shell (hole 1), a split outer
    // shell, other bispheric orders (N_chi = N_eta)
    using Region = rf::Binary_layout::Region;
    rf::Binary_layout R = L;
    double const r_split = std::sqrt(L.object[0][2] * L.object[0][3]);
    R.object[0].insert(R.object[0].begin() + 3, r_split);
    R.orders.insert(R.orders.begin() + 3, rf::Domain_orders{13, 13, 12});
    R.orders[4] = {15, 13, 12};
    for (int d = R.first(Region::bispheric); d < R.first(Region::outer); ++d)
        R.orders[d] = {13, 13, 13};
    int const o = R.first(Region::outer);
    R.outer.insert(R.outer.begin() + 1, std::sqrt(R.outer[0] * R.outer[1]));
    R.orders.insert(R.orders.begin() + o, rf::Domain_orders{13, 13, 12});
    R.orders[o + 1] = {13, 13, 12};
    auto const map = rf::map_domains(L, R);
    check(map.parent[3] == 3 && !map.same[3] && map.parent[4] == 3 &&
              !map.same[4] && map.same[2] && map.parent[5] == 4 &&
              map.same[5] && map.parent[o] == o - 1 && !map.same[o] &&
              map.parent[R.ndom() - 1] == ndom - 1 && map.same[R.ndom() - 1],
          "map_domains: split hole shell, split outer shell, bispheric block "
          "kept");
    Space_bin_bh space_r(rf::make_space<Space_bin_bh>(CHEB_TYPE, R));
    Scalar f_old(space_p);
    set_smooth_field(space_p, f_old);
    Scalar f_new(space_r);
    rf::transfer_fields(map, {&f_old}, {&f_new});
    f_new.std_base();
    double const e_t = max_difference(f_new, f_old);
    check(e_t < 1e-12 && rf::count_nonfinite(f_new) == 0,
          "transfer to the refined layout reproduces the field (" +
              std::to_string(e_t) + ")");
    bool rejected = false;
    try {
        rf::Binary_layout moved = L;
        moved.dist = 11.;
        rf::map_domains(L, moved);
    } catch (std::invalid_argument const&) {
        rejected = true;
    }
    check(rejected, "map_domains rejects a different bispheric region");

    // resolution floor (BIN_RES) and raising a layout to a resolution
    rf::Binary_layout const Lu = rf::layout_of_space(space_u);
    rf::Binary_layout raised = L;
    raised.raise_to(13);
    bool raised_ok = raised.floor_order() == 13 && raised.max_order() == 15 &&
                     raised.orders[7] == rf::Domain_orders{15, 13, 12} &&
                     raised.orders[outer_dom] == rf::Domain_orders{13, 13, 13};
    for (int d = 0; d < ndom; ++d)
        for (int i = 0; i < 3; ++i)
            raised_ok = raised_ok && raised.orders[d][i] >= L.orders[d][i];
    check(Lu.uniform() && Lu.floor_order() == 11 && !L.uniform() &&
              L.floor_order() == 9 && L.max_order() == 15 && raised_ok,
          "floor_order / uniform; raise_to(13) keeps higher orders");

    // refinement on synthetic spectra (tolerance 1e-10): geometric decay
    // e^{-3n} is resolved, e^{-0.8n} asks for N ~ 25
    auto synthetic = [](rf::Domain_orders const& o,
                        std::array<double, 3> const& rate) {
        rf::Domain_spectra sp;
        for (int dir = 0; dir < 3; ++dir)
            for (int n = 0; n < o[dir]; ++n)
                sp[dir].push_back(std::exp(-rate[dir] * n));
        return sp;
    };
    std::array<double, 3> const fast{3., 3., 3.};
    auto resolved_spec = [&](rf::Binary_layout const& B) {
        std::vector<rf::Domain_spectra> sp(B.ndom());
        for (int d = 0; d < B.ndom(); ++d)
            if (B.region(d) == Region::bispheric ||
                B.region(d) == Region::outer ||
                d - B.first(B.region(d)) >= 2)  // nothing inside the horizons
                sp[d] = synthetic(B.orders[d], fast);
        return sp;
    };
    rf::Refine_settings st;
    st.tol = 1e-10;
    int const b0 = Lu.first(Region::bispheric), o0 = Lu.first(Region::outer);
    {
        auto sp = resolved_spec(Lu);
        rf::Binary_layout B = Lu;
        auto const rec =
            rf::refine_binary_layout(B,
                                     sp,
                                     rf::binary_domains<Space_bin_bh>(Lu),
                                     st);
        check(!rec.changed() && B == Lu,
              "refine_binary_layout: resolved spectra keep the layout");
    }
    auto sp = resolved_spec(Lu);
    sp[3] = synthetic(Lu.orders[3],
                      {0.8, 3., 3.});  // hole 1 outermost shell: radial
    sp[6] =
        synthetic(Lu.orders[6], {3., 0.8, 3.});  // hole 2 horizon shell: theta
    sp[7] = synthetic(Lu.orders[7],
                      {3., 3., 3.});  // hole 2 outermost shell: resolved
    sp[b0 + 2] = synthetic(Lu.orders[b0 + 2],
                           {3., 0.8, 3.});  // one bispheric domain: theta
    sp[o0] = synthetic(Lu.orders[o0], {0.8, 3., 3.});  // outer shell: radial
    sp[o0 + 1] = synthetic(Lu.orders[o0 + 1],
                           {3., 3., 0.8});  // compactified domain: phi only
    rf::Binary_layout B = Lu;
    auto const rec =
        rf::refine_binary_layout(B,
                                 sp,
                                 rf::binary_domains<Space_bin_bh>(Lu),
                                 st);
    if (my_rank == 0) {
        rf::print_refinement("synthetic", rec, st.tol);
        rf::print_layout("refined", B);
    }
    std::vector<int> const
        origin{0, 1, 2, 3, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 13, 14};
    bool ok = rec.origin == origin && B.ndom() == 17 &&
              B.object[0] ==
                  std::vector<double>{0.25, 0.5, 1.0, std::sqrt(2.), 2.0} &&
              B.object[1] == Lu.object[1] &&
              B.outer == std::vector<double>{12., std::sqrt(240.), 20.};
    for (int d = 0; ok && d < 17; ++d) {
        rf::Domain_orders want{11, 11, 10};
        if (d >= 5 && d <= 7)
            want = {
                11,
                13,
                10};  // hole 2: nucleus, homothetic pair follow the horizon shell
        if (d == 3 || d == 4 || d == 8 || d == 14 || d == 15)
            want = {
                11,
                13,
                12};  // next to the bispheric block: its angular order (resolved spectra)
        if (d >= 9 && d <= 13)
            want = {13, 13, 13};  // bispheric block, one ladder step
        if (d == 16)
            want = {
                11,
                11,
                12};  // compactified domain: own angular group, phi asks, only N_phi grows
        ok = B.orders[d] == want;
    }
    bool builds = true;
    try {
        Space_bin_bh const s(rf::make_space<Space_bin_bh>(CHEB_TYPE, B));
        rf::map_domains(Lu, B);
    } catch (std::exception const&) {
        builds = false;
    }
    check(ok && builds,
          "refine_binary_layout: split outermost hole shell and outer shell, "
          "hole angular pair with the "
          "excised domains, N_theta and N_phi refined independently, bispheric "
          "step 11 -> 13, its neighbours "
          "follow its angular order, outer angular groups per domain; the "
          "space builds");

    // the compactified domain asks for a radial order above the shell cap: an
    // outer shell [20, outer_shell_ratio 20] is added in front of it; both are
    // parented by the old compactified domain, the new one mapped through 1 / r
    {
        auto spc = resolved_spec(Lu);
        int const c0 = Lu.ndom() - 1;
        spc[c0] = synthetic(Lu.orders[c0], {0.8, 3., 3.});
        rf::Refine_freeze keys;
        for (int d = 0; d < Lu.ndom(); ++d)
            keys.angular_key.push_back(rf::angular_key_of(Lu, d));
        rf::Binary_layout C = Lu;
        auto const rc = rf::refine_layout(C,
                                          spc,
                                          rf::binary_domains<Space_bin_bh>(Lu),
                                          st,
                                          keys);
        std::vector<int> want_origin(Lu.ndom());
        for (int d = 0; d < Lu.ndom(); ++d)
            want_origin[d] = d;
        want_origin.push_back(c0);
        bool const layout_ok =
            rc.chain[2].split == std::vector<int>{1} &&
            rc.origin == want_origin && C.ndom() == Lu.ndom() + 1 &&
            C.outer.size() == 3 && C.outer[0] == Lu.outer[0] &&
            C.outer[1] == Lu.outer[1] &&
            std::fabs(C.outer[2] - rf::outer_shell_ratio * Lu.outer[1]) <
                1e-12 &&
            C.orders[c0] == Lu.orders[c0] &&
            C.orders[c0 + 1] == Lu.orders[c0] &&
            rf::radial_order(rc, Lu, c0) == 25;
        auto const mc = rf::map_domains(Lu, C);
        bool const map_ok = mc.parent[c0 - 1] == c0 - 1 && mc.same[c0 - 1] &&
                            mc.parent[c0] == c0 && !mc.same[c0] &&
                            mc.parent[c0 + 1] == c0 && !mc.same[c0 + 1];
        Space_bin_bh space_c(rf::make_space<Space_bin_bh>(CHEB_TYPE, C));
        Scalar f_u(space_u);
        set_smooth_field(space_u, f_u);
        Scalar f_c(space_c);
        rf::transfer_fields(mc, {&f_u}, {&f_c});
        f_c.std_base();
        double const e_c = max_difference(f_c, f_u);
        check(layout_ok && map_ok && e_c < 1e-6 &&
                  rf::count_nonfinite(f_c) == 0,
              "refine_layout: compactified domain asking above the shell cap "
              "gets an outer shell (asked order 25 recorded); map_domains "
              "parents both on the old compactified domain; transfer "
              "reproduces the field (" +
                  std::to_string(e_c) + ")");
    }

    // the bispheric block steps on its tails only: constraint requests of its
    // domains (driver freeze) do not move it
    auto bispheric_after = [&](rf::Refine_freeze const& fz,
                               bool const tails_ask) {
        auto spr = resolved_spec(Lu);
        if (tails_ask)
            spr[b0 + 2] = synthetic(Lu.orders[b0 + 2], {3., 0.8, 3.});
        rf::Binary_layout Bb = Lu;
        rf::refine_layout(Bb,
                          spr,
                          rf::binary_domains<Space_bin_bh>(Lu),
                          st,
                          fz);
        return Bb.orders[b0][0];
    };
    rf::Refine_freeze req;  // every domain requested, nothing frozen
    for (int d = 0; d < Lu.ndom(); ++d) {
        req.angular_key.push_back(rf::angular_key_of(Lu, d));
        req.radial_requested.push_back(true);
    }
    rf::Refine_freeze ahead = req;
    ahead.angular_tried.assign(Lu.ndom(), 0);
    ahead.angular_tried[rf::angular_key_of(Lu, b0)] = 13;
    rf::Refine_freeze frozen = req;
    frozen.angular.assign(Lu.ndom(), false);
    frozen.angular[rf::angular_key_of(Lu, b0)] = true;
    check(bispheric_after(req, false) == 11 &&
              bispheric_after(req, true) == 13 &&
              bispheric_after(ahead, true) == 17 &&
              bispheric_after(frozen, true) == 11,
          "bispheric block: requests with resolved tails keep 11, tails step "
          "11 -> 13, look-ahead past a tried 13 "
          "(-> 17), frozen");

    // initial layout from refined isolated holes: hole 1 (radii 0.25 0.5 1 2,
    // horizon 0.5) from an isolated hole with horizon 0.3 (scale 0.6): the
    // horizon shell [0.3, 0.6] overlaps isolated domains 2, 3, the shell
    // [0.6, 1.2] domains 3, 4; hole 2 from a uniform res-9 hole
    {
        rf::Spherical_layout iso1;
        iso1.bounds = {0.2, 0.3, 0.45, 0.7, 1.6};
        iso1.orders = {{9, 9, 8},
                       {9, 9, 8},
                       {13, 9, 8},
                       {15, 9, 8},
                       {17, 13, 12},
                       {13, 9, 8}};
        auto const iso2 =
            rf::Spherical_layout::make_uniform({9, 9, 8}, {0.2, 0.3, 0.6, 1.5});
        auto const B0 = rf::initial_layout(space_u, {iso1, iso2}, 11);
        if (my_rank == 0)
            rf::print_layout("initial from isolated", B0);
        bool ok0 = B0.object[0] == Lu.object[0] && B0.outer == Lu.outer;
        std::vector<rf::Domain_orders> const want{{11, 11, 10},
                                                  {11, 11, 10},
                                                  {15, 11, 10},
                                                  {17, 13, 12}};
        for (int d = 0; d < 4; ++d)
            ok0 = ok0 && B0.orders[d] == want[d];
        for (int d = 4; d < B0.ndom(); ++d)
            ok0 = ok0 && B0.orders[d] == Lu.orders[d];
        bool builds0 = true;
        try {
            Space_bin_bh const s(rf::make_space<Space_bin_bh>(CHEB_TYPE, B0));
        } catch (std::exception const&) {
            builds0 = false;
        }
        check(ok0 && builds0,
              "initial_layout: hole chains from the isolated layouts "
              "(overlap in horizon units, homothetic "
              "pair and nucleus follow the horizon shell's angular orders), at "
              "least res elsewhere; the space builds");
    }

    // measured domains and sample points of a binary space
    {
        auto const meas =
            rf::measured_domains(Lu, rf::binary_domains<Space_bin_bh>(Lu));
        int const nb = 200;
        auto const sp = rf::make_binary_sample_points(space_u, Lu, meas, nb);
        auto domain_of = [&](Point const& p) {
            for (int l = ndom - 1; l >= 0; --l)
                if (space_u.get_domain(l)->is_in(p))
                    return l;
            return -1;
        };
        std::array<Point, 2> const centre{
            space_u.get_domain(space_u.BH1)->get_center(),
            space_u.get_domain(space_u.BH2)->get_center()};
        bool in_domain = true, edges_ok = true, outer_edge = false;
        std::array<bool, 2> near_object{false, false};
        std::vector<int> bulk(ndom, 0);
        for (std::size_t g = 0; g < sp.regions.size(); ++g) {
            int const d = sp.domains[g];
            std::string const& name = sp.regions[g];
            bool const bi = Lu.region(d) == Region::bispheric;
            in_domain = in_domain &&
                        std::find(meas.begin(), meas.end(), d) != meas.end();
            if (name.find("bulk") != std::string::npos)
                bulk[d] = int(sp.points[g].size());
            for (Point const& p : sp.points[g]) {
                if (bi || name.find("bulk") != std::string::npos)
                    in_domain = in_domain && domain_of(p) == d;
                for (int o = 0; o < 2; ++o)
                    if (name.find("object " + std::to_string(o + 1)) !=
                        std::string::npos) {
                        double r = 0.;
                        for (int i = 1; i <= 3; ++i)
                            r += (p(i) - centre[o](i)) * (p(i) - centre[o](i));
                        r = std::sqrt(r);
                        double const R = Lu.object[o].back();
                        edges_ok = edges_ok && r >= R * (1. - 1e-12) &&
                                   r <= R * (1. + rf::sample_edge_width) *
                                            (1. + 1e-12);
                        near_object[o] = true;
                    }
            }
            outer_edge = outer_edge ||
                         (bi && name.find("outer") != std::string::npos);
        }
        bool filled = true;
        for (int const d : meas)
            filled = filled && bulk[d] == nb;
        check(meas == std::vector<int>{2, 3, 6, 7, 8, 9, 10, 11, 12, 13, 14} &&
                  in_domain && filled && edges_ok && near_object[0] &&
                  near_object[1] && outer_edge,
              "binary sample points: measured domains (no excised ones), every "
              "point in its domain, " +
                  std::to_string(nb) +
                  " bulk points per domain, edge sets at both objects and the "
                  "outer sphere");

        // sampled Hamiltonian constraint of a harmonic conformal factor
        // (truncation only) falls with the bispheric order
        auto worst_bispheric = [&](Space_bin_bh const& space) {
            Scalar P(space), N(space), b(space);
            set_harmonic_field(space, P);
            N = 1.;
            N.std_base();
            b.annule_hard();
            b.std_base();
            auto const n = rf::sample_constraints({&P, &N, &b, &b, &b},
                                                  rf::Constraint_matter{},
                                                  rf::excised_domains(space),
                                                  sp);
            double w = 0.;
            for (std::size_t g = 0; g < sp.regions.size(); ++g)
                if (Lu.region(sp.domains[g]) == Region::bispheric)
                    w = std::max(w, n.rms[g][0]);
            return w;
        };
        rf::Binary_layout L15 = Lu;
        L15.raise_to(15);
        double const h11 = worst_bispheric(space_u);
        double const h15 =
            worst_bispheric(rf::make_space<Space_bin_bh>(CHEB_TYPE, L15));
        std::ostringstream msg;
        msg << std::scientific << std::setprecision(2)
            << "sampled Ham of a harmonic field in the bispheric domains falls "
               "with the order: 11 "
            << h11 << ", 15 " << h15;
        check(std::isfinite(h11) && h15 < 0.1 * h11, msg.str());
    }

    double const e_u = solve_laplace(space_u);
    double const e_p = solve_laplace(space_p);
    // truncation error of N = 11 in the bispheric domains is ~4e-4; a broken interface gives O(1) errors
    check(e_u < 1e-3 && e_p < 1e-3 && e_p < 10. * e_u,
          "Laplace with two sources: uniform error " + std::to_string(e_u) +
              ", per-domain (import-matched) " + std::to_string(e_p));

    check(copy_equals_original(1, 3), "copy of a space with shells (1, 3)");
    check(copy_equals_original(3, 1), "copy of a space with shells (3, 1)");

    if (my_rank == 0)
        std::cout << (failures == 0 ? "ALL PASS" : "FAILURES") << std::endl;
    MPI_Finalize();
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
