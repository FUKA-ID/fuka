/**
 * @file test_bhns_layout.cpp
 * @brief Space_bhns with orders per domain: the bounds constructor with one nr
 * equals the per-domain constructor with the same orders (with and without
 * inner star shells), save / load keep per-domain orders, inconsistent orders
 * are rejected, and a Laplace problem with an exact harmonic solution (a
 * source and a dipole inside the hole, regular in the star) is solved on a
 * layout whose star nucleus, shells and outer domains have angular orders
 * different from their neighbours (import-matched interfaces) as accurately
 * as on the uniform one. The stellar surface is held fixed by a condition on
 * the adapted shell. The layout of a space (refinement::Binary_layout, star
 * first) rebuilds the space; fields carried over to a refined layout (split
 * star and outer shells, raised orders) with a deformed stellar surface mapped
 * onto the new space reproduce the old ones; resolution floor / raise;
 * binary_domains and refine_binary_layout on synthetic spectra, including the
 * star nucleus following its raised adapted pair (nucleus floor).
 *
 * Test layout (n_inner_shells 0, one star shell, one hole shell, one outer
 * shell), 15 domains:
 *   0 star nucleus (NS), 1 outer adapted (ADAPTEDNS), 2 inner adapted, 3 star
 *   shell, 4 hole nucleus (BH, excised), 5 outer homothetic (ADAPTEDBH,
 *   excised), 6 inner homothetic (horizon at its INNER_BC), 7 hole shell,
 *   8-12 bispheric (OUTER), 13 outer shell, 14 compactified.
 *
 * usage: mpirun -np <n> test_bhns_layout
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

#include "FUKA_Solvers/utilities/refinement/bhns_layout.hpp"
#include "bco_utilities.hpp"
#include "kadath_bhns.hpp"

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
// star: nucleus 1.0, stellar surface 1.5, adapted pair up to 2.0, one shell
std::vector<double> const ns{1.0, 1.5, 2.0, 3.0};
// hole: excision 0.25..0.5, horizon 0.5, homothetic shell to 1.0, one shell
std::vector<double> const bh{0.25, 0.5, 1.0, 2.0};
std::vector<double> const outer{12., 20.};
double const r_surface = ns[1];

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

/// 1 + 0.3 / r + 0.2 (x - x_h) / r^3, r = |x - c_h|: harmonic outside the hole
/// (regular in the star), 1 at infinity.
double exact(double const x, double const y, double const z, Point const& ch) {
    if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
        return 1.;
    double const r = std::sqrt((x - ch(1)) * (x - ch(1)) + y * y + z * z);
    return 1. + 0.3 / r + 0.2 * (x - ch(1)) / (r * r * r);
}

bool excised(Space_bhns const& space, int const d) {
    return d == space.BH || d == space.BH + 1;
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

/// Stellar surface 1.5 (1 + 0.04 (x^2 - y^2) / r^2 + 0.03 z^2 / r^2) about the
/// star's centre (symmetric in z), set as the mapping of the adapted pair.
template <class adapted_t>
void deform(Space_bhns const& space, int const d) {
    auto const* dom = dynamic_cast<adapted_t const*>(space.get_domain(d));
    double const xc = dom->get_center()(1);
    Val_domain m(dom->get_radius());
    Index pos(dom->get_nbr_points());
    do {
        double const x = dom->get_cart(1)(pos) - xc, y = dom->get_cart(2)(pos),
                     z = dom->get_cart(3)(pos);
        double const r2 = x * x + y * y + z * z;
        m.set(pos) = r_surface *
                     (1. + 0.04 * (x * x - y * y) / r2 + 0.03 * z * z / r2);
    } while (pos.inc());
    m.std_base();
    dom->set_mapping(m);
}

void deform_surface(Space_bhns const& space) {
    deform<Domain_shell_outer_adapted>(space, space.ADAPTEDNS);
    deform<Domain_shell_inner_adapted>(space, space.ADAPTEDNS + 1);
}

/// exact() plus a non-symmetric part decaying at infinity; zero in the
/// excised domains.
void set_smooth_field(Space_bhns const& space, Scalar& f) {
    Point const ch = space.get_domain(space.BH)->get_center();
    for (int d = 0; d < space.get_nbr_domains(); ++d) {
        if (excised(space, d)) {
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
                exact(x, y, z, ch) +
                (std::isfinite(r2) ? 2. * x * z / std::pow(1. + r2, 1.5) : 0.);
        } while (pos.inc());
    }
    f.std_base();
}

/// Largest relative difference of two fields at points outside the hole,
/// many of them in the star and next to its surface.
double max_difference(Scalar const& a, Scalar const& b, Point const& cs) {
    double worst = 0.;
    std::vector<std::array<double, 3>> pts{{0., 0., 0.},
                                           {0., 3., 1.},
                                           {-5., 2.5, 0.},
                                           {5., 0., 2.7},
                                           {8., 4., 2.},
                                           {0., 15., 0.},
                                           {14., 8., -3.},
                                           {40., 0., 25.},
                                           {-100., 50., 0.},
                                           {1e4, 0., 1e3}};
    for (double const r : {0.3, 0.9, 1.2, 1.45, 1.52, 1.6, 1.8, 2.2, 2.9})
        for (auto const& n :
             std::vector<std::array<double, 3>>{{1., 0., 0.},
                                                {0., 1., 0.},
                                                {0.6, 0.48, 0.64},
                                                {-0.8, 0., 0.6},
                                                {0., -0.6, -0.8}})
            pts.push_back({cs(1) + r * n[0], r * n[1], r * n[2]});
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

/// Solve Lap(f) = 0 with f exact on the horizon and 1 at infinity; largest
/// error against the exact solution at points outside the hole (star
/// included). Unknowns besides f: the excision radius (one per inner
/// homothetic shell, fixed by the area integral of 1 over the horizon) and
/// the stellar surface (fixed at r_surface by g = r - r_surface = 0 on the
/// outer adapted shell's outer boundary). The excised domains hold f = 0.
double solve_laplace(Space_bhns& space) {
    int const ndom = space.get_nbr_domains();
    Point const cs = space.get_domain(space.NS)->get_center();
    Point const ch = space.get_domain(space.BH)->get_center();
    Scalar fe(space), f(space), g(space);
    for (int d = 0; d < ndom; ++d) {
        Domain const* dom = space.get_domain(d);
        g.set_domain(d).allocate_conf();
        Index pg(dom->get_nbr_points());
        do {
            double const x = dom->get_cart(1)(pg) - cs(1),
                         y = dom->get_cart(2)(pg), z = dom->get_cart(3)(pg);
            double const r = std::sqrt(x * x + y * y + z * z);
            g.set_domain(d).set(pg) = std::isfinite(r) ? r - r_surface : 0.;
        } while (pg.inc());
        if (excised(space, d)) {
            f.set_domain(d).annule_hard();
            fe.set_domain(d).annule_hard();
            continue;
        }
        f.set_domain(d) = 1.;
        fe.set_domain(d).allocate_conf();
        Index pos(dom->get_nbr_points());
        do
            fe.set_domain(d).set(pos) = exact(dom->get_cart(1)(pos),
                                              dom->get_cart(2)(pos),
                                              dom->get_cart(3)(pos),
                                              ch);
        while (pos.inc());
    }
    fe.std_base();
    f.std_base();
    g.std_base();
    Scalar one(space);
    one = 1.;
    one.std_base();
    Index p0(space.get_domain(space.ADAPTEDBH + 1)->get_nbr_points());
    double const rh = space.get_domain(space.ADAPTEDBH + 1)->get_radius()(p0);
    double a_h = 4. * M_PI * rh * rh;

    System_of_eqs syst(space, 0, ndom - 1);
    syst.add_var("f", f);
    syst.add_cst("fe", fe);
    syst.add_cst("g", g);
    syst.add_cst("one", one);
    syst.add_cst("ah", a_h);
    space.add_eq(syst, "Lap(f) = 0", "f", "dn(f)");
    for (int d : {space.BH, space.BH + 1})
        syst.add_eq_full(d, "f = 0");
    space.add_bc_sphere_two(syst, "f = fe");
    space.add_eq_int_BH(syst, "integ(one) - ah = 0");
    syst.add_eq_bc(space.ADAPTEDNS, OUTER_BC, "g = 0");
    syst.add_eq_bc(ndom - 1, OUTER_BC, "f = 1");
    double error = 1.;
    for (int it = 0; it < 4 && !syst.do_newton(1e-10, error); ++it) {}

    double worst = 0.;
    double const xs = cs(1), xh = ch(1);
    std::vector<std::array<double, 3>> pts{{xs, 0., 0.},
                                           {xs + 0.3, 0.2, 0.4},
                                           {xs - 1.2, 0., 0.5},
                                           {xs, 1.7, 0.},
                                           {xs + 2.5, 0., 1.},
                                           {xh + 1.5, 0., 0.},
                                           {xh, 0.8, 0.5},
                                           {0., 0., 0.},
                                           {0., 3., 1.},
                                           {-5., 2.5, 0.},
                                           {5., 0., 2.7},
                                           {8., 4., 2.},
                                           {0., 15., 0.},
                                           {14., 8., -3.},
                                           {40., 0., 25.},
                                           {-100., 50., 0.}};
    for (auto const& q : pts) {
        Point p(3);
        p.set(1) = q[0];
        p.set(2) = q[1];
        p.set(3) = q[2];
        worst =
            std::max(worst,
                     std::fabs(f.val_point(p) - exact(q[0], q[1], q[2], ch)));
    }
    return worst;
}
}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    int const nr = 11;
    Space_bhns const space_nr(CHEB_TYPE, dist, ns, bh, outer, nr);
    int const ndom = space_nr.get_nbr_domains();
    int const outer_dom =
        8;  // 6 + n_inner_shells + n_shells(star) + n_shells(hole)
    check(ndom == 15 && space_nr.NS == 0 && space_nr.ADAPTEDNS == 1 &&
              space_nr.BH == 4 && space_nr.ADAPTEDBH == 5 &&
              space_nr.OUTER == outer_dom,
          "domain indices of the test layout");
    Space_bhns space_u(CHEB_TYPE,
                       dist,
                       ns,
                       bh,
                       outer,
                       uniform(ndom, outer_dom, nr));
    check(same_points(space_nr, space_u, 0.),
          "per-domain constructor with uniform orders == nr constructor");

    // one inner star shell: nucleus 0.5, shell 0.5..1.0, adapted pair 1.0..1.5..2.0, shell 2..3
    {
        std::vector<double> const ns_in{0.5, 1.0, 1.5, 2.0, 3.0};
        Space_bhns const a(CHEB_TYPE, dist, ns_in, bh, outer, nr, 1);
        Space_bhns const
            b(CHEB_TYPE, dist, ns_in, bh, outer, uniform(16, 9, nr), 1);
        check(a.get_nbr_domains() == 16 && a.ADAPTEDNS == 2 && a.BH == 5 &&
                  a.OUTER == 9 && same_points(a, b, 0.),
              "inner star shell: indices, per-domain constructor == nr "
              "constructor");
    }

    // star nucleus and shell, hole shell, outer shell and compactified domain
    // with other angular orders; radial orders vary
    std::vector<Dim_array> res = uniform(ndom, outer_dom, nr);
    res[0] = orders(13, 13, 12);
    res[1] = orders(15, 11, 10);
    res[2] = orders(11, 11, 10);
    res[3] = orders(13, 9, 8);
    res[7] = orders(15, 13, 12);
    res[outer_dom + 5] = orders(11, 13, 12);
    res[outer_dom + 6] = orders(9, 9, 8);
    Space_bhns space_p(CHEB_TYPE, dist, ns, bh, outer, res);
    bool kept = true;
    for (int d = 0; d < ndom; ++d)
        kept = kept && space_p.get_domain(d)->get_nbr_points() == res[d];
    check(kept, "per-domain orders in the domains");

    std::string const file = "test_bhns_layout_" + std::to_string(my_rank) +
                             ".dat";
    FILE* out = fopen(file.c_str(), "w");
    space_p.save(out);
    fclose(out);
    FILE* in = fopen(file.c_str(), "r");
    Space_bhns const loaded(in);
    fclose(in);
    std::remove(file.c_str());
    Space_bhns const copied(space_p);
    check(same_points(loaded, space_p, 1e-12) &&
              same_points(copied, space_p, 1e-12) &&
              loaded.OUTER == outer_dom && copied.BH == 4,
          "save / load and copy keep the per-domain orders");

    auto rejects = [&](int const d, Dim_array const& o) {
        std::vector<Dim_array> bad = res;
        bad[d] = o;
        try {
            Space_bhns const s(CHEB_TYPE, dist, ns, bh, outer, bad);
        } catch (std::invalid_argument const&) {
            return true;
        }
        return false;
    };
    check(rejects(outer_dom + 2, orders(13, 13, 13)),
          "bispheric domains with different orders rejected");
    check(rejects(6, orders(11, 13, 12)),
          "homothetic shells with different angular orders rejected");
    check(rejects(2, orders(11, 13, 12)),
          "adapted shells with different angular orders rejected");
    bool short_rejected = false;
    try {
        Space_bhns const s(CHEB_TYPE,
                           dist,
                           ns,
                           bh,
                           outer,
                           uniform(ndom - 1, outer_dom, nr));
    } catch (std::invalid_argument const&) {
        short_rejected = true;
    }
    check(short_rejected, "wrong number of Dim_arrays rejected");

    // layout of a space: rebuilds the space
    using Region = rf::Binary_layout::Region;
    rf::Binary_layout const L = rf::layout_of_space(space_p);
    bool orders_ok = true;
    for (int d = 0; d < ndom; ++d)
        orders_ok = orders_ok && L.dim_arrays()[d] == res[d];
    check(std::fabs(L.dist - dist) < 1e-12 && L.ndom() == ndom &&
              L.object[0] == ns && L.object[1] == bh && L.outer == outer &&
              orders_ok && L.first(Region::object2) == space_p.BH &&
              L.first(Region::bispheric) == outer_dom &&
              rf::has_layout(space_p) &&
              same_points(rf::make_space<Space_bhns>(CHEB_TYPE, L),
                          space_p,
                          1e-12),
          "layout_of_space: orders, radii, distance, star first; "
          "make_space rebuilds the space");

    // refined layout: split star shell, split outer shell, adapted pair 11 -> 13 in theta, star nucleus and
    // bispheric orders raised; the old space has a deformed stellar surface, carried over as the solver does
    // (BHNS_XCTS::write_layout_solution)
    {
        Space_bhns space_d(CHEB_TYPE, dist, ns, bh, outer, res);
        deform_surface(space_d);
        rf::Binary_layout const Ld = rf::layout_of_space(space_d);
        rf::Binary_layout R = Ld;
        R.object[0].insert(R.object[0].begin() + 3, std::sqrt(ns[2] * ns[3]));
        R.orders.insert(R.orders.begin() + 3, rf::Domain_orders{13, 9, 8});
        R.orders[0] = {15, 13, 12};
        R.orders[1] = {15, 13, 10};
        R.orders[2] = {13, 13, 10};
        for (int d = R.first(Region::bispheric); d < R.first(Region::outer);
             ++d)
            R.orders[d] = {13, 13, 13};
        int const o = R.first(Region::outer);
        R.outer.insert(R.outer.begin() + 1, std::sqrt(R.outer[0] * R.outer[1]));
        R.orders.insert(R.orders.begin() + o, rf::Domain_orders{13, 13, 12});
        auto const map = rf::map_domains(Ld, R);
        check(std::fabs(Ld.object[0][1] - r_surface * 1.04) < 1e-3 &&
                  map.same[0] && map.same[1] && map.same[2] &&
                  map.parent[3] == 3 && !map.same[3] && map.parent[4] == 3 &&
                  !map.same[4] && map.parent[5] == 4 && map.same[5] &&
                  map.parent[o] == o - 1 && !map.same[o] &&
                  map.parent[R.ndom() - 1] == ndom - 1,
              "map_domains: stellar surface at its largest radius, adapted "
              "pair kept, split star and outer shells");
        Space_bhns space_r(rf::make_space<Space_bhns>(CHEB_TYPE, R));
        // radius of every point, the stellar surface in the outer adapted shell (radius_field)
        Scalar radius(space_d);
        for (int d = 0; d < ndom; ++d)
            radius.set_domain(d) = space_d.get_domain(d)->get_radius();
        radius.set_domain(space_d.ADAPTEDNS) =
            dynamic_cast<const Domain_shell_outer_adapted*>(
                space_d.get_domain(space_d.ADAPTEDNS))
                ->get_outer_radius();
        radius.std_base();
        bco_utils::interp_adapted_mapping(
            dynamic_cast<const Domain_shell_outer_adapted*>(
                space_r.get_domain(space_r.ADAPTEDNS)),
            space_d.ADAPTEDNS,
            radius);
        bco_utils::interp_adapted_mapping(
            dynamic_cast<const Domain_shell_inner_adapted*>(
                space_r.get_domain(space_r.ADAPTEDNS + 1)),
            space_d.ADAPTEDNS,
            radius);
        auto const rs_old =
            bco_utils::get_rmin_rmax(space_d, space_d.ADAPTEDNS);
        auto const rs_new =
            bco_utils::get_rmin_rmax(space_r, space_r.ADAPTEDNS);
        Scalar f_old(space_d);
        set_smooth_field(space_d, f_old);
        Scalar f_new(space_r);
        rf::transfer_fields(map, {&f_old}, {&f_new});
        f_new.std_base();
        Point const cs = space_d.get_domain(space_d.NS)->get_center();
        double const e_t = max_difference(f_new, f_old, cs);
        std::ostringstream msg;
        msg << std::scientific << std::setprecision(2)
            << "transfer to the refined layout (deformed surface mapped, "
            << "surface radii " << rs_old[0] << ".." << rs_old[1] << " -> "
            << rs_new[0] << ".." << rs_new[1]
            << ") reproduces the field: " << e_t;
        check(e_t < 1e-11 && std::fabs(rs_new[1] - rs_old[1]) < 1e-12 &&
                  std::fabs(rs_new[0] - rs_old[0]) < 1e-12 &&
                  rf::count_nonfinite(f_new) == 0,
              msg.str());
    }

    // resolution floor and raise
    rf::Binary_layout const Lu = rf::layout_of_space(space_u);
    rf::Binary_layout raised = L;
    raised.raise_to(13);
    check(Lu.uniform() && Lu.floor_order() == 11 && !L.uniform() &&
              L.floor_order() == 9 && raised.floor_order() == 13 &&
              raised.orders[1] == rf::Domain_orders{15, 13, 12} &&
              raised.orders[outer_dom] == rf::Domain_orders{13, 13, 13},
          "floor_order / uniform; raise_to(13) keeps higher orders");

    // refinement on synthetic spectra (tolerance 1e-10): geometric decay e^{-3n} is resolved, e^{-0.8n} asks
    // for N ~ 29
    auto synthetic = [](rf::Domain_orders const& o,
                        std::array<double, 3> const& rate) {
        rf::Domain_spectra sp;
        for (int dir = 0; dir < 3; ++dir)
            for (int n = 0; n < o[dir]; ++n)
                sp[dir].push_back(std::exp(-rate[dir] * n));
        return sp;
    };
    auto resolved_spec = [&](rf::Binary_layout const& B) {
        std::vector<rf::Domain_spectra> sp(B.ndom());
        for (int d = 0; d < B.ndom(); ++d)
            if (B.region(d) != Region::object2 ||
                d - B.first(Region::object2) >=
                    2)  // nothing inside the horizon
                sp[d] = synthetic(B.orders[d], {3., 3., 3.});
        return sp;
    };
    rf::Refine_settings st;
    st.tol = 1e-10;
    // the star shell (2, 3) splits into halves of ratio 1.22, below the default
    st.min_split_ratio = 1.2;
    auto const doms = rf::binary_domains<Space_bhns>(Lu);
    check(
        rf::measured_domains(Lu, doms) ==
                std::vector<int>{0, 1, 2, 3, 6, 7, 8, 9, 10, 11, 12, 13, 14} &&
            doms.chain[0].split_min == 2 && doms.chain[0].split_max == 3 &&
            doms.chain[1].dom_min == 2,
        "binary_domains: every star domain measured, star shells from the "
        "inner "
        "adapted one splittable, hole "
        "from the horizon shell");
    {
        auto sp = resolved_spec(Lu);
        rf::Binary_layout B = Lu;
        auto const rec = rf::refine_binary_layout(B, sp, doms, st);
        check(!rec.changed() && B == Lu,
              "refine_binary_layout: resolved spectra keep the layout");
    }
    auto sp = resolved_spec(Lu);
    sp[0] = synthetic(Lu.orders[0], {3., 0.8, 3.});  // star nucleus: theta
    sp[1] =
        synthetic(Lu.orders[1],
                  {3., 0.8, 3.});  // outer adapted: theta (the pair follows)
    sp[3] =
        synthetic(Lu.orders[3], {0.8, 3., 3.});  // star shell: radial (split)
    rf::Binary_layout B = Lu;
    auto const rec = rf::refine_binary_layout(B, sp, doms, st);
    if (my_rank == 0) {
        rf::print_refinement("synthetic", rec, st.tol);
        rf::print_layout("refined", B);
    }
    std::vector<int> const
        origin{0, 1, 2, 3, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14};
    bool ok = rec.origin == origin && B.ndom() == 16 &&
              B.object[0] ==
                  std::vector<double>{1.0, 1.5, 2.0, std::sqrt(6.), 3.0} &&
              B.object[1] == Lu.object[1] && B.outer == Lu.outer;
    for (int d = 0; ok && d < 16; ++d) {
        rf::Domain_orders want{11, 11, 10};
        if (d <= 2)
            want = {
                11,
                13,
                10};  // star nucleus (own group) and the adapted pair: one theta ladder step
        if (d >= 9 && d <= 13)
            want = {11, 11, 11};  // bispheric block
        ok = B.orders[d] == want;
    }
    bool builds = true;
    try {
        Space_bhns const s(rf::make_space<Space_bhns>(CHEB_TYPE, B));
        rf::map_domains(Lu, B);
    } catch (std::exception const&) {
        builds = false;
    }
    check(ok && builds,
          "refine_binary_layout: star nucleus and adapted pair refined in "
          "theta, star shell split, hole and outer "
          "unchanged; the space builds");

    // nucleus floor: only the adapted pair asks (theta); the star nucleus,
    // resolved itself, follows the pair's raised angular orders, and keeps its
    // own without the floor
    {
        auto spn = resolved_spec(Lu);
        spn[1] = synthetic(Lu.orders[1], {3., 0.8, 3.});
        rf::Binary_layout Bf = Lu;
        rf::refine_binary_layout(Bf, spn, doms, st);
        auto no_floor = doms;
        no_floor.chain[0].nucleus_floor = false;
        rf::Binary_layout Bn = Lu;
        rf::refine_binary_layout(Bn, spn, no_floor, st);
        rf::Domain_orders const pair{11, 13, 10};
        check(Bf.orders[1] == pair && Bf.orders[2] == pair &&
                  Bf.orders[0] == pair && Bn.orders[1] == pair &&
                  Bn.orders[0] == Lu.orders[0],
              "nucleus floor: a resolved star nucleus follows its raised "
              "adapted pair (11 -> 13 in theta), not without the floor");
    }

    double const e_u = solve_laplace(space_u);
    double const e_p = solve_laplace(space_p);
    // truncation error of N = 11 in the bispheric domains is ~4e-4; a broken interface gives O(1) errors
    check(e_u < 1e-3 && e_p < 1e-3 && e_p < 10. * e_u,
          "Laplace (hole source, star regular, fixed stellar surface): uniform "
          "error " +
              std::to_string(e_u) + ", per-domain (import-matched) " +
              std::to_string(e_p));

    if (my_rank == 0)
        std::cout << (failures == 0 ? "ALL PASS" : "FAILURES") << std::endl;
    MPI_Finalize();
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
