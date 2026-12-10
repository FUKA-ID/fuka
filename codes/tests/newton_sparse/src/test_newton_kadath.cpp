/*
 * Sparse (MUMPS) vs dense (ScaLAPACK) Newton on a real Kadath System_of_eqs.
 *
 * Problem (tutorial 6 plus an unknown constant): shells 1-2 and the
 * compactified domain of a Space_spheric, Lap(P) + grad(P).grad(P) = 0,  dn(P)
 * + lam / a = 0 at r = a,  P = 0 at infinity, P(M) = log(1 + a / r_M) at one
 * point M of domain 1  (an eq_int row; lam is a var_double). exp(P) is
 * harmonic, so P = log(1 + c / r) and lam = c / (a + c); the point condition
 * selects c = a, hence lam = 1/2 and P = log(1 + a / r) exactly.
 *
 * Checks:
 *  - do_col_J is deterministic (bitwise identical when recomputed, and on every
 * rank); reports nnz fraction
 *  - the matrix-free do_JX(e_j) equals do_col_J(j), for the number unknown
 * (lam) and field columns, after do_col_J calls that leave other derivative
 * state behind; with lam in the last domain too
 *  - do_col_J skipping definitions/metric of untouched domains is bitwise
 * identical to recomputing all
 *  - the same with variable domains (shape unknowns): Space_spheric_adapted
 * (adapted shells, Galerkin shape coefficients) and Space_adapted_bh
 * (homothetic shells, as in the BH solver)
 *  - do_JX with the do_col_J shortcuts (outside variable domains) agrees with
 * do_JX without them
 *  - the same shortcuts with integral equations that have a non-zero target
 * value (add_eq_val_mode, add_eq_mode: f - value is affine, not linear, in the
 * fields)
 *  - one Newton update: MUMPS vs ScaLAPACK, relative difference < 1e-10
 *  - full solves with KADATH_LINSOLVE=mumps and =scalapack from the same guess:
 * same iteration count, matching error history, same lam and P, and both agree
 * with the analytic solution
 *  - Newton-Krylov (KADATH_LINSOLVE=krylov, the default) converges to the
 * exact-Newton solution within tolerance, with at least one step solved by
 * GMRES with a kept preconditioner
 *  - the divergence criterion that stops the MUMPS fallbacks
 *
 * Run with 1 and 4 MPI ranks; returns 0 if all checks pass (77 = skipped, built
 * without MUMPS).
 */
#include <mpi.h>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "Linear_solvers/newton_linear_solve.hpp"
#ifdef KADATH_USE_MUMPS
#include "Linear_solvers/mumps_solver.hpp"
#endif
#include "Linear_solvers/sparse_triplets.hpp"
#include "adapted.hpp"
#include "adapted_bh.hpp"
#include "kadath.hpp"

using namespace Kadath;
using namespace Kadath::linear_solvers;

#ifdef KADATH_USE_MUMPS
namespace {

int world_rank = 0;
int world_size = 1;
int failures = 0;

std::string sci(double x) {
    std::ostringstream os;
    os.precision(3);
    os << std::scientific << x;
    return os.str();
}

void check(bool ok, std::string const& what) {
    int local = ok ? 0 : 1, any = 0;
    MPI_Allreduce(&local, &any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (any) {
        ++failures;
        if (world_rank == 0)
            std::cout << "FAIL: " << what << std::endl;
    } else if (world_rank == 0)
        std::cout << "ok:   " << what << std::endl;
}

Dim_array resolution() {
    Dim_array res(3);
    res.set(0) = 11;
    res.set(1) = 7;
    res.set(2) = 6;
    return res;
}

Point origin() {
    Point center(3);
    for (int i = 1; i <= 3; ++i)
        center.set(i) = 0.;
    return center;
}

Array<double> domain_bounds() {
    Array<double> bounds(3);
    bounds.set(0) = 1.;
    bounds.set(1) = 2.;
    bounds.set(2) = 4.;
    return bounds;
}

Point cartesian(double x, double y, double z) {
    Point p(3);
    p.set(1) = x;
    p.set(2) = y;
    p.set(3) = z;
    return p;
}

double radius(Point const& p) {
    return std::sqrt(p(1) * p(1) + p(2) * p(2) + p(3) * p(3));
}

/// Owns the space, the unknowns and the system (the system keeps references to
/// the unknowns).
struct Problem {
    Space_spheric space;
    Scalar field;
    double lam = 0.3;
    double a = 0.;
    System_of_eqs syst;

    /// @param lam_outer outer BC P + lam - 1/2 = 0 instead of P = 0 (same
    /// solution, lam = 1/2): puts the number unknown into the last domain of
    /// the system, where do_JX once left its derivative stale.
    explicit Problem(bool lam_outer = false)
        : space(CHEB_TYPE, origin(), resolution(), domain_bounds()),
          field(space),
          syst(space, 1, 3) {
        field = 1.;
        field.std_base();

        Index pos(space.get_domain(1)->get_nbr_points());
        a = space.get_domain(1)->get_radius()(pos);
        Point const point = cartesian(1.0, 0.7, 0.5);

        syst.add_var("P", field);
        syst.add_var("lam", lam);
        syst.add_cst("a", a);
        syst.add_cst("Pref", std::log(1. + a / radius(point)));
        syst.add_def("dP2 = scal(grad(P), grad(P))");

        for (int d = 1; d <= 3; ++d)
            syst.add_eq_inside(d, "Lap(P) + dP2 = 0");
        syst.add_eq_bc(1, INNER_BC, "dn(P) + lam / a = 0");
        syst.add_eq_bc(3, OUTER_BC, lam_outer ? "P + lam - 0.5 = 0" : "P = 0");
        for (int d = 1; d < 3; ++d) {
            syst.add_eq_matching(d, OUTER_BC, "P");
            syst.add_eq_matching(d, OUTER_BC, "dn(P)");
        }
        syst.add_eq_point(1, "P - Pref", point);
    }
};

bool bitwise_equal(Array<double> const& x, Array<double> const& y) {
    if (x.get_size(0) != y.get_size(0))
        return false;
    for (int i = 0; i < x.get_size(0); ++i)
        if (!(x(i) == y(i)))
            return false;
    return true;
}

double rel_diff(Array<double> const& x, Array<double> const& ref) {
    double diff = 0., scale = 0.;
    for (int i = 0; i < ref.get_size(0); ++i) {
        diff = std::max(diff, std::fabs(x(i) - ref(i)));
        scale = std::max(scale, std::fabs(ref(i)));
    }
    return scale > 0. ? diff / scale : diff;
}

void test_jacobian_columns() {
    Problem problem;
    System_of_eqs& syst = problem.syst;
    syst.vars_to_terms();
    Array<double> const second(syst.sec_member());
    int const n = syst.get_nbr_unknowns();
    int const m = second.get_size(0);
    check(n == m,
          "square system: n = " + std::to_string(n) +
              ", m = " + std::to_string(m));

    // Row groups of the analysis by blocks: one entry per row, ids
    // non-decreasing, each group inside one domain.
    std::vector<int> const groups = syst.condition_groups();
    std::vector<int> const domains = syst.condition_domains();
    bool groups_ok = static_cast<int>(groups.size()) == m &&
                     domains.size() == groups.size();
    for (std::size_t i = 1; groups_ok && i < groups.size(); ++i)
        groups_ok =
            groups[i] >= groups[i - 1] &&
            (groups[i] != groups[i - 1] || domains[i] == domains[i - 1]);
    check(groups_ok,
          "condition_groups: one group per row, consecutive, each inside one "
          "domain (" +
              std::to_string(groups.empty() ? 0 : groups.back() + 1) +
              " groups)");

    std::vector<int> const probes = {0, 1, n / 2, n - 1};
    std::vector<Array<double>> first;
    for (int c : probes)
        first.push_back(syst.do_col_J(c));
    bool deterministic = true;
    for (std::size_t k = 0; k < probes.size(); ++k)
        deterministic = deterministic &&
                        bitwise_equal(syst.do_col_J(probes[k]), first[k]);
    check(deterministic,
          "do_col_J bitwise identical when recomputed in a different order");

    bool same_on_ranks = true;
    for (auto const& col : first) {
        Array<double> root(col);
        MPI_Bcast(root.set_data(),
                  root.get_size(0),
                  MPI_DOUBLE,
                  0,
                  MPI_COMM_WORLD);
        same_on_ranks = same_on_ranks && bitwise_equal(root, col);
    }
    check(same_on_ranks, "do_col_J bitwise identical on every rank");

    Sparse_triplets local;
    for (int c : block_cyclic_columns(n,
                                      scalapack_block_size(n, world_size),
                                      world_rank,
                                      world_size))
        append_column(syst.do_col_J(c), c, local);
    std::int64_t nnz = 0, local_nnz = local.size();
    MPI_Allreduce(&local_nnz, &nnz, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    check(nnz > 0 && nnz < static_cast<std::int64_t>(n) * n,
          "Jacobian nnz = " + std::to_string(nnz) + " (" +
              sci(100. * nnz / (1. * n * n)) + " % of dense)");
}

/// do_col_J with skip_clean_domains (definitions and metric recomputed only in
/// touched domains) and pruned zero-derivative subtrees must be bitwise
/// identical to recomputing everything, for columns visited in a scrambled
/// order with do_JX and sec_member calls in between (they invalidate the
/// tracked state). With prune_linear (linear nodes apply themselves to the
/// derivatives only) the columns agree to round-off. Both passes use
/// fast_column_setup (only the term holding the coefficient gets a derivative);
/// the reference does not.
void check_skip_clean(System_of_eqs& syst, std::string const& label) {
    int const n = syst.get_nbr_unknowns();
    std::vector<int> columns;
    for (int c = 0; c < std::min(n, 4); ++c)
        columns.push_back(c);
    for (int k = 1; k <= 24; ++k)
        columns.push_back(
            static_cast<int>((static_cast<long long>(n - 1) * k) / 24));
    System_of_eqs::Jacobian_shortcuts none;
    none.skip_clean_domains = false;
    none.prune_zero_derivatives = false;
    none.prune_linear = false;
    none.fast_column_setup = false;
    syst.set_jacobian_shortcuts(none);
    syst.sec_member();
    std::vector<Array<double>> reference;
    for (int c : columns)
        reference.push_back(syst.do_col_J(c));

    for (bool linear : {false, true}) {
        System_of_eqs::Jacobian_shortcuts shortcuts;
        shortcuts.prune_linear = linear;
        syst.set_jacobian_shortcuts(shortcuts);
        syst.sec_member();
        bool same = true;
        double worst = 0.;
        std::size_t const m = columns.size();
        for (std::size_t k = 0; k < 3 * m; ++k) {
            // 7 is coprime with m = 28: every column, scrambled, 3 times
            std::size_t const idx = (k * 7 + 3) % m;
            if (k == m) {
                Array<double> e(n);
                e = 1.;
                syst.do_JX(e);
            }
            if (k == 2 * m)
                syst.sec_member();
            Array<double> const col(syst.do_col_J(columns[idx]));
            same = same && bitwise_equal(col, reference[idx]);
            double diff = 0., scale = 0.;
            for (int i = 0; i < col.get_size(0); ++i) {
                diff = std::max(diff, std::fabs(col(i) - reference[idx](i)));
                scale = std::max(scale, std::fabs(reference[idx](i)));
            }
            worst = std::max(worst, scale > 0. ? diff / scale : diff);
        }
        if (linear)
            check(worst <= 1e-12,
                  label +
                      ": do_col_J with linear nodes on derivatives only "
                      "agrees: max rel. diff = " +
                      sci(worst) + " (" + std::to_string(m) +
                      " columns, 3 scrambled passes)");
        else
            check(same,
                  label +
                      ": do_col_J with skipped clean domains and pruned zero "
                      "derivatives bitwise identical (" +
                      std::to_string(m) + " columns, 3 scrambled passes)");
    }

    // do_JX with the same shortcuts (outside the variable domains) agrees with
    // do_JX without them, also after a do_col_J in between.
    std::vector<Array<double>> vectors;
    for (int v = 0; v < 3; ++v) {
        Array<double> x(n);
        for (int i = 0; i < n; ++i)
            x.set(i) = std::sin(0.37 * (i + 1) * (v + 1)) + (v == 2 ? 0.5 : 0.);
        vectors.push_back(x);
    }
    System_of_eqs::Jacobian_shortcuts no_jx;
    no_jx.jx_shortcuts = false;
    syst.set_jacobian_shortcuts(no_jx);
    syst.sec_member();
    std::vector<Array<double>> plain;
    for (auto const& x : vectors)
        plain.push_back(syst.do_JX(x));
    syst.set_jacobian_shortcuts(System_of_eqs::Jacobian_shortcuts{});
    syst.sec_member();
    double worst = 0.;
    for (int pass = 0; pass < 2; ++pass)
        for (std::size_t v = 0; v < vectors.size(); ++v) {
            if (pass == 1 && v == 1)
                syst.do_col_J(columns[3]);
            Array<double> const jx(syst.do_JX(vectors[v]));
            double diff = 0., scale = 0.;
            for (int i = 0; i < jx.get_size(0); ++i) {
                diff = std::max(diff, std::fabs(jx(i) - plain[v](i)));
                scale = std::max(scale, std::fabs(plain[v](i)));
            }
            worst = std::max(worst, scale > 0. ? diff / scale : diff);
        }
    check(worst <= 1e-12,
          label + ": do_JX with shortcuts agrees: max rel. diff = " +
              sci(worst) + " (3 vectors, 2 passes)");
}

/// J e_j from do_JX must equal the assembled column j (Newton-Krylov relies on
/// it), whatever the previous do_col_J left in the Term_eq derivatives (column
/// 0 is lam: no variable domains, the number comes first).
void test_jx_columns(bool lam_outer) {
    Problem problem(lam_outer);
    System_of_eqs& syst = problem.syst;
    syst.vars_to_terms();
    Array<double> const second(syst.sec_member());
    int const n = syst.get_nbr_unknowns();
    std::string const t = lam_outer ? "lam in last domain: " : "";
    // (column assembled before, column probed): every number/field combination
    // of stale state
    std::vector<std::pair<int, int>> const cases = {{n - 1, 0},
                                                    {0, 1},
                                                    {0, n / 2},
                                                    {1, 0},
                                                    {0, n - 1}};
    double worst = 0.;
    for (auto const& [before, probe] : cases) {
        syst.do_col_J(before);
        Array<double> e(n);
        e = 0.;
        e.set(probe) = 1.;
        Array<double> const jx(syst.do_JX(e));
        Array<double> const col(syst.do_col_J(probe));
        double const d = rel_diff(jx, col);
        worst = std::max(worst, d);
        if (world_rank == 0 && d > 1e-13)
            std::cout << t << "do_JX(e_" << probe << ") after do_col_J("
                      << before << ") differs from do_col_J(" << probe
                      << "): " << sci(d) << std::endl;
    }
    check(worst <= 1e-13,
          t + "do_JX(e_j) equals do_col_J(j): max rel. diff = " + sci(worst));
    check_skip_clean(syst,
                     lam_outer ? "spheric, lam in last domain" : "spheric");
}

/// do_JX(e_j) == do_col_J(j) when domains 1 and 2 have shape unknowns (the
/// first columns). The field is non-constant so that moving the collocation
/// points changes it (update_term_eq is not trivially zero).
template <class space_t>
void test_jx_variable_domains(std::string const& label) {
    // nucleus, 2 variable shells, shell, compact
    std::vector<double> const bounds = {1., 2., 4., 6.};
    space_t space(CHEB_TYPE, origin(), resolution(), bounds);
    int const ndom = space.get_nbr_domains();
    Scalar field(space);
    for (int d = 0; d < ndom - 1; ++d) {
        Val_domain const r(space.get_domain(d)->get_radius());
        field.set_domain(d) = 1. + 0.1 * r * r;
    }
    field.set_domain(ndom - 1) = 1.;
    field.std_base();
    double scale = 1.;
    System_of_eqs syst(space, 1, ndom - 2);
    syst.add_var("P", field);
    syst.add_var("lam", scale);
    for (int d = 1; d <= ndom - 2; ++d)
        syst.add_eq_inside(d, "Lap(P) + lam * P = 0");
    syst.add_eq_bc(1, INNER_BC, "dn(P) = 0");
    for (int d = 1; d < ndom - 2; ++d) {
        syst.add_eq_matching(d, OUTER_BC, "P");
        syst.add_eq_matching(d, OUTER_BC, "dn(P)");
    }
    syst.add_eq_bc(ndom - 2, OUTER_BC, "P = 1");
    syst.vars_to_terms();
    Array<double> const second(syst.sec_member());
    int const n = syst.get_nbr_unknowns();
    int const nvd = space.nbr_unknowns_from_variable_domains();

    std::vector<int> columns;
    for (int c = 0; c < std::min(n, nvd + 3);
         ++c)  // every shape unknown, lam and the first field columns
        columns.push_back(c);
    for (int k = 1; k <= 8; ++k)
        columns.push_back(
            static_cast<int>((static_cast<long long>(n - 1) * k) / 8));
    double worst = 0.;
    int worst_col = -1;
    for (std::size_t k = 0; k < columns.size(); ++k) {
        // leave another column's derivative state behind
        syst.do_col_J(columns[(k + 1) % columns.size()]);
        Array<double> e(n);
        e = 0.;
        e.set(columns[k]) = 1.;
        Array<double> const jx(syst.do_JX(e));
        Array<double> const col(syst.do_col_J(columns[k]));
        double const d = rel_diff(jx, col);
        if (d > worst) {
            worst = d;
            worst_col = columns[k];
        }
    }
    // A combination of shape unknowns at once (the Galerkin j = 0 coefficient
    // sums over j): do_JX(v) vs sum_j v_j do_col_J(j) over the shape columns.
    Array<double> v(n), sum(second.get_size(0));
    v = 0.;
    sum = 0.;
    for (int c = 0; c < nvd; ++c) {
        v.set(c) = 1. + 0.37 * c;
        Array<double> const col(syst.do_col_J(c));
        for (int i = 0; i < sum.get_size(0); ++i)
            sum.set(i) += v(c) * col(i);
    }
    double const combo = nvd > 0 ? rel_diff(syst.do_JX(v), sum) : 0.;
    check(nvd > 0 && worst <= 1e-12 && combo <= 1e-12,
          label + ": " + std::to_string(nvd) +
              " shape unknowns, do_JX(e_j) vs do_col_J(j) max rel. diff = " +
              sci(worst) + " (column " + std::to_string(worst_col) +
              "), shape combination " + sci(combo));
    check_skip_clean(syst, label);
}

/// Integral equations with a target value 1: add_eq_val_mode (a coefficient
/// of P in domain 1) and add_eq_mode (a boundary mode of P in domain 2) are
/// f - 1, affine in the fields. The shortcuts of do_col_J and do_JX must give
/// the same columns and J v as the full evaluation, without the value.
void test_affine_modes() {
    Space_spheric space(CHEB_TYPE, origin(), resolution(), domain_bounds());
    Scalar field(space);
    for (int d = 0; d < space.get_nbr_domains() - 1; ++d) {
        Val_domain const r(space.get_domain(d)->get_radius());
        field.set_domain(d) = 1. + 0.1 * r * r;
    }
    field.set_domain(space.get_nbr_domains() - 1) = 1.;
    field.std_base();
    double lam = 0.3, mu = 0.2;
    System_of_eqs syst(space, 1, 3);
    syst.add_var("P", field);
    syst.add_var("lam", lam);
    syst.add_var("mu", mu);
    for (int d = 1; d <= 3; ++d)
        syst.add_eq_inside(d, "Lap(P) = 0");
    syst.add_eq_bc(1, INNER_BC, "dn(P) + lam = 0");
    syst.add_eq_bc(3, OUTER_BC, "P + mu = 0");
    for (int d = 1; d < 3; ++d) {
        syst.add_eq_matching(d, OUTER_BC, "P");
        syst.add_eq_matching(d, OUTER_BC, "dn(P)");
    }
    Index coef(space.get_domain(1)->get_nbr_coefs());
    syst.add_eq_val_mode(1, "P", coef, 1.);
    Index mode(space.get_domain(2)->get_nbr_coefs());
    syst.add_eq_mode(2, OUTER_BC, "P", mode, 1.);
    syst.vars_to_terms();
    syst.sec_member();
    check_skip_clean(syst, "affine modes (target value 1)");
}

void test_single_update() {
    Problem problem;
    System_of_eqs& syst = problem.syst;
    syst.vars_to_terms();
    Array<double> const second(syst.sec_member());

    Array<double> const dense(
        newton_update_scalapack(syst, second, System_of_eqs::NEWTON_RAPHSON));
    Array<double> const sparse(newton_update_mumps(syst, second));
    double const d = rel_diff(sparse, dense);
    check(d < 1e-10, "Newton update: rel. diff = " + sci(d));
}

struct Solve_result {
    int iterations = 0;
    bool converged = false;
    std::vector<double> errors;
    double lam = 0.;
    double a = 0.;
    std::vector<double> samples;
};

std::vector<Point> sample_points() {
    return {cartesian(1.1, 0.2, 0.3),
            cartesian(-0.5, 2.5, 0.8),
            cartesian(3.0, -6.0, 7.0)};
}

Solve_result solve_with(char const* backend) {
    setenv("KADATH_LINSOLVE", backend, 1);
    Problem problem;
    Solve_result result;
    result.a = problem.a;
    double error = 0.;
    for (int it = 0; it < 20 && !result.converged; ++it) {
        result.converged = problem.syst.do_newton(1e-11, error);
        result.errors.push_back(error);
        result.iterations = it;
    }
    result.lam = problem.lam;
    for (auto const& p : sample_points())
        result.samples.push_back(problem.field.val_point(p));
    unsetenv("KADATH_LINSOLVE");
    return result;
}

/// Returns the ScaLAPACK reference solve for test_krylov.
Solve_result test_full_solve() {
    Solve_result const sparse = solve_with("mumps");
    Solve_result dense = solve_with("scalapack");

    check(sparse.converged,
          "MUMPS solve converged in " + std::to_string(sparse.iterations) +
              " steps");
    check(dense.converged,
          "ScaLAPACK solve converged in " + std::to_string(dense.iterations) +
              " steps");
    check(sparse.iterations == dense.iterations, "same number of Newton steps");

    bool history = sparse.errors.size() == dense.errors.size();
    for (std::size_t i = 0; history && i < dense.errors.size(); ++i)
        history = std::fabs(sparse.errors[i] - dense.errors[i]) <=
                  1e-8 * dense.errors[i] + 1e-12;
    check(history, "error history agrees (rel. 1e-8 or abs. 1e-12)");

    check(std::fabs(sparse.lam - dense.lam) < 1e-12,
          "lam agrees: |dlam| = " + sci(std::fabs(sparse.lam - dense.lam)));
    check(std::fabs(sparse.lam - 0.5) < 1e-6,
          "lam analytic: |lam - 1/2| = " + sci(std::fabs(sparse.lam - 0.5)));

    auto const points = sample_points();
    for (std::size_t k = 0; k < points.size(); ++k) {
        double const exact = std::log(1. + sparse.a / radius(points[k]));
        check(std::fabs(sparse.samples[k] - dense.samples[k]) < 1e-10,
              "P agrees at r = " + sci(radius(points[k])));
        check(std::fabs(sparse.samples[k] - exact) < 1e-6,
              "P analytic at r = " + sci(radius(points[k])) +
                  ": err = " + sci(std::fabs(sparse.samples[k] - exact)));
    }
    return dense;
}

/// Newton-Krylov (KADATH_LINSOLVE=krylov) must converge to the exact-Newton
/// solution within the Newton tolerance (not bitwise: its iterates differ),
/// with at least one step solved by preconditioned GMRES.
void test_krylov(Solve_result const& dense) {
    reset_newton_krylov();
    Solve_result const krylov = solve_with("krylov");
    Newton_krylov_stats const stats = newton_krylov_stats();
    if (world_rank == 0)
        std::cout << "Newton-Krylov: " << krylov.iterations << " Newton steps, "
                  << stats.krylov_steps << " by GMRES ("
                  << stats.krylov_iterations << " iterations), "
                  << stats.refactorizations << " refactorizations, "
                  << stats.gmres_failures << " GMRES failures" << std::endl;

    check(krylov.converged,
          "Newton-Krylov converged in " + std::to_string(krylov.iterations) +
              " steps");
    check(stats.krylov_steps >= 1,
          "at least one step solved by GMRES with a kept preconditioner");
    check(std::fabs(krylov.lam - dense.lam) < 1e-9,
          "lam agrees with exact Newton: |dlam| = " +
              sci(std::fabs(krylov.lam - dense.lam)));
    double worst = 0.;
    for (std::size_t k = 0; k < dense.samples.size(); ++k)
        worst = std::max(worst,
                         std::fabs(krylov.samples[k] - dense.samples[k]) /
                             std::fabs(dense.samples[k]));
    check(worst < 1e-9,
          "P agrees with exact Newton: max rel. diff = " + sci(worst));
    // No reset here: the kept MUMPS instance must be released inside
    // MPI_Finalize (MPI_COMM_SELF attribute); releasing it after MPI_Finalize
    // makes the process exit with an MPI error and the test fail.
}

}  // namespace

/// Divergence criterion of the sparse Newton solvers (stop the retry ladder on
/// a diverged iterate).
void test_divergence() {
    double const inf = std::numeric_limits<double>::infinity();
    check(!newton_diverges(0., 1e23),
          "first residual of a system never diverges");
    check(!newton_diverges(165., 1257.),
          "residual growing 7.6x (a recovering Newton step) is not divergence");
    check(!newton_diverges(1e2, 1e-3),
          "residual after a parameter change below the largest is not "
          "divergence");
    check(newton_diverges(1257., 1.07e23),
          "residual 1257 -> 1.07e23 (a diverged iterate) diverges");
    check(newton_diverges(1., std::nan("")) && newton_diverges(1., inf) &&
              newton_diverges(0., inf),
          "non-finite residual diverges");
}

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);

    test_jacobian_columns();
    test_jx_columns(false);
    test_jx_columns(true);
    test_jx_variable_domains<Space_spheric_adapted>("adapted shells");
    test_jx_variable_domains<Space_adapted_bh>("homothetic shells (BH)");
    test_affine_modes();
    test_divergence();
    test_single_update();
    Solve_result const dense = test_full_solve();
    test_krylov(dense);  // last: exercises the release in MPI_Finalize

    if (world_rank == 0)
        std::cout << (failures == 0 ? "test_newton_kadath: PASS"
                                    : "test_newton_kadath: FAIL")
                  << " (" << failures << " failures, " << world_size
                  << " ranks)" << std::endl;
    MPI_Finalize();
    return failures == 0 ? 0 : 1;
}

#else
int main() {
    std::cout << "test_newton_kadath: SKIP (built without KADATH_USE_MUMPS)"
              << std::endl;
    return 77;
}
#endif
