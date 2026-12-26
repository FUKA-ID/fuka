/*
 * Mumps_solver on a synthetic system shaped like a Kadath Newton Jacobian.
 *
 * A has ndom dense diagonal blocks (spectral coupling inside a domain), sparse
 * couplings between neighbouring blocks (boundary matching), nglob dense
 * bordering rows and columns (integral equations and var_double unknowns), and
 * a row permutation inside every block so the diagonal has zeros (equations are
 * not aligned with unknowns in Kadath). Every rank builds the same A from a
 * fixed seed and keeps the columns it would own in do_newton (1-D block
 * cyclic).
 *
 * Checks, for centralized and distributed input (and ParMETIS ordering when
 * nproc > 1):
 *  - relative residual and error against a known solution
 *  - the solution is identical on every rank and ignores the rhs given on
 * non-root ranks
 *  - a second solve with the same instance and new values
 *  - the same matrix on a fresh instance (separates instance-reuse bugs from
 * pivoting accuracy)
 *  - the third matrix needs the CNTL(1) = 0.1 default: with the MUMPS default
 * 0.01 it only reaches ~1e-11
 *  - centralized input: repeated solves and other column distributions agree to
 * roundoff (<= 1e-12)
 *  - a solution failing the residual check is rejected (INACCURATE_SOLUTION)
 *  - retry ladder: failing first attempt (too small configured budget)
 * recovered by the next configuration
 *  - distributed input with the column permutation computed here
 * (matching_entries), incl. ParMETIS
 *  - a structurally singular matrix (an unknown in no equation: empty column)
 * is reported (-6, -10, or NO_MATCHING with the matching)
 *
 * Run with 1, 2 and 4 MPI ranks; returns 0 if all checks pass (77 = skipped,
 * built without MUMPS).
 */
#include <mpi.h>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <vector>

#include "Linear_solvers/sparse_triplets.hpp"

#ifdef KADATH_USE_MUMPS
#include "Linear_solvers/mumps_solver.hpp"

using namespace Kadath::linear_solvers;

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
    }
}

/// Global matrix stored by columns: column j -> (row, value).
using Matrix = std::vector<std::map<int, double>>;

Matrix make_matrix(int ndom,
                   int block,
                   int nglob,
                   unsigned seed,
                   bool singular) {
    int const n = ndom * block + nglob;
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> value(-1., 1.);
    std::bernoulli_distribution coupling(0.05);
    Matrix a(n);

    for (int d = 0; d < ndom; ++d) {
        int const off = d * block;
        for (int jj = 0; jj < block; ++jj)
            for (int ii = 0; ii < block; ++ii) {
                // a zero-free diagonal needs a permutation
                int const permuted_row = off + (ii + 1) % block;
                double v = value(gen);
                // well conditioned after the permutation is undone
                if (ii == jj)
                    v += 3. * block;
                // structural zero on the diagonal
                if (permuted_row != off + jj)
                    a[off + jj][permuted_row] = v;
            }
        if (d + 1 < ndom)
            for (int jj = 0; jj < block; ++jj)
                for (int ii = 0; ii < block; ++ii) {
                    if (coupling(gen))
                        a[off + block + jj][off + ii] = value(gen);
                    if (coupling(gen))
                        a[off + jj][off + block + ii] = value(gen);
                }
    }
    int const g0 = ndom * block;
    for (int g = 0; g < nglob; ++g) {
        for (int j = 0; j < n; ++j)
            a[j][g0 + g] = 0.1 * value(gen);  // dense bordering row
        for (int i = 0; i < g0; ++i)
            a[g0 + g][i] = 0.1 * value(gen);  // dense bordering column
        a[g0 + g][g0 + g] = 5. + value(gen);
    }
    if (singular)
        a[1].clear();  // unknown 1 appears in no equation
    return a;
}

std::vector<double> multiply(Matrix const& a, std::vector<double> const& x) {
    std::vector<double> b(x.size(), 0.);
    for (std::size_t j = 0; j < a.size(); ++j)
        for (auto const& [i, v] : a[j])
            b[i] += v * x[j];
    return b;
}

/// This rank's columns of @p a in a 1-D block-cyclic distribution (block 0 =
/// the ScaLAPACK-path block size).
Sparse_triplets local_columns(Matrix const& a, int bsize = 0) {
    int const n = static_cast<int>(a.size());
    if (bsize == 0)
        bsize = scalapack_block_size(n, world_size);
    Sparse_triplets t;
    for (int j : block_cyclic_columns(n, bsize, world_rank, world_size))
        for (auto const& [i, v] : a[j]) {
            t.rows.push_back(i + 1);
            t.cols.push_back(j + 1);
            t.values.push_back(v);
        }
    return t;
}

double max_abs(std::vector<double> const& v) {
    double m = 0.;
    for (double x : v)
        m = std::max(m, std::fabs(x));
    return m;
}

void solve_and_check(Mumps_solver& solver,
                     Matrix const& a,
                     std::string const& label) {
    int const n = static_cast<int>(a.size());
    std::vector<double> x_true(n);
    for (int i = 0; i < n; ++i)
        x_true[i] = std::sin(0.37 * i) + 0.5;
    std::vector<double> const b = multiply(a, x_true);

    std::vector<double> x =
        (world_rank == 0)
            ? b
            : std::vector<double>(n, std::numeric_limits<double>::quiet_NaN());
    Sparse_triplets local = local_columns(a);
    int const status = solver.solve(n, local, x);
    check(status == 0, label + ": solve status " + std::to_string(status));
    if (status != 0)
        return;

    std::vector<double> r = multiply(a, x);
    std::vector<double> err(n);
    for (int i = 0; i < n; ++i) {
        r[i] -= b[i];
        err[i] = x[i] - x_true[i];
    }
    double const rel_res = max_abs(r) / max_abs(b);
    double const rel_err = max_abs(err) / max_abs(x_true);
    check(rel_res < 1e-12, label + ": relative residual " + sci(rel_res));
    check(rel_err < 1e-10, label + ": relative error " + sci(rel_err));

    std::vector<double> x_root = x;
    MPI_Bcast(x_root.data(), n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    bool same = true;
    for (int i = 0; i < n; ++i)
        same = same && (x_root[i] == x[i]);
    check(same, label + ": identical solution on every rank");

    if (world_rank == 0)
        std::cout << label << ": n = " << n
                  << ", nnz = " << solver.get_stats().nnz
                  << ", factors = " << solver.get_stats().factor_entries
                  << ", rel. residual = " << sci(rel_res)
                  << ", rel. error = " << sci(rel_err) << std::endl;
}

void run_case(Mumps_options options, std::string const& label) {
    options.verbosity = 1;
    Mumps_solver solver(MPI_COMM_WORLD, options);
    solve_and_check(solver,
                    make_matrix(6, 40, 3, 11, false),
                    label + " [first]");
    solve_and_check(solver,
                    make_matrix(6, 40, 3, 12, false),
                    label + " [reuse instance]");
    solve_and_check(solver,
                    make_matrix(9, 25, 2, 13, false),
                    label + " [reuse, new size]");
    Mumps_solver fresh(MPI_COMM_WORLD, options);
    solve_and_check(fresh,
                    make_matrix(9, 25, 2, 13, false),
                    label + " [fresh, same matrix]");
}

/// pattern_blocks on a 12 x 12 pattern with known blocks: dense diagonal blocks
/// {1-4}, {5-8}, {9-12}, rows 9-12 also in columns 1-4, and one extra entry (6,
/// 1) that splits variable 6 from its block (row 6) and variable 1 from its
/// block (column 1). Entries dealt round-robin to the ranks, so the reduction
/// over ranks is exercised.
void check_pattern_blocks(std::string const& label) {
    std::vector<std::pair<int, int>> entries;
    for (int b = 0; b < 3; ++b)
        for (int i = 1; i <= 4; ++i)
            for (int j = 1; j <= 4; ++j)
                entries.push_back({4 * b + i, 4 * b + j});
    for (int i = 9; i <= 12; ++i)
        for (int j = 1; j <= 4; ++j)
            entries.push_back({i, j});
    entries.push_back({6, 1});
    Sparse_triplets t;
    for (std::size_t k = world_rank; k < entries.size(); k += world_size) {
        t.rows.push_back(entries[k].first);
        t.cols.push_back(entries[k].second);
        t.values.push_back(1.);
    }
    std::vector<int> const expected = {1, 2, 5, 6, 7, 9, 13};
    check(pattern_blocks(12, t, MPI_COMM_WORLD) == expected,
          label + ": blocks {1}, {2-4}, {5}, {6}, {7-8}, {9-12}");
}

/// Matching hint (Mumps_options::matching_hint): the permutation of a
/// factorization seeds the sample of the next one. A slightly changed matrix
/// (the next Newton Jacobian) then has a perfect matching in the first round, a
/// stale hint (another matrix of the same size) or one of the wrong size
/// changes nothing but the sample, and every solve stays exact.
void check_matching_hint(Mumps_options options, std::string const& label) {
    options.verbosity = 1;
    Matrix const a = make_matrix(6, 40, 3, 11, false);
    Matrix next = a;  // same pattern, values changed by up to 1 %
    std::mt19937 gen(7);
    std::uniform_real_distribution<double> change(-0.01, 0.01);
    for (auto& column : next)
        for (auto& [i, v] : column)
            v *= 1. + change(gen);

    Mumps_solver first(MPI_COMM_WORLD, options);
    solve_and_check(first, a, label + " [hint source]");
    std::vector<int> const hint = first.get_column_permutation();
    check(static_cast<int>(hint.size()) == static_cast<int>(a.size()),
          label + ": permutation of the first solve kept");

    Mumps_solver cold(MPI_COMM_WORLD, options);
    solve_and_check(cold, next, label + " [no hint]");
    Mumps_options hinted = options;
    hinted.matching_hint = hint;
    Mumps_solver warm(MPI_COMM_WORLD, hinted);
    solve_and_check(warm, next, label + " [hint]");
    int const cold_rounds = cold.get_stats().matching_rounds,
              warm_rounds = warm.get_stats().matching_rounds;
    if (world_rank == 0)
        std::cout << label << ": matching rounds without / with the hint: "
                  << cold_rounds << " / " << warm_rounds << std::endl;
    check(warm_rounds == 1 && warm_rounds <= cold_rounds,
          label + ": with the hint a perfect matching in round " +
              std::to_string(warm_rounds) +
              " (without: " + std::to_string(cold_rounds) + ")");

    // permutation of an unrelated matrix of the same size
    Mumps_options stale = options;
    Mumps_solver other(MPI_COMM_WORLD, options);
    solve_and_check(other,
                    make_matrix(6, 40, 3, 99, false),
                    label + " [stale hint source]");
    stale.matching_hint = other.get_column_permutation();
    Mumps_solver with_stale(MPI_COMM_WORLD, stale);
    solve_and_check(with_stale, next, label + " [stale hint]");
    Mumps_options wrong = options;
    wrong.matching_hint = std::vector<int>(5, 1);
    Mumps_solver with_wrong(MPI_COMM_WORLD, wrong);
    solve_and_check(with_wrong, next, label + " [hint of the wrong size]");
    check(with_wrong.get_stats().matching_rounds == cold_rounds,
          label + ": a hint of the wrong size is ignored");
}

/// Different column distributions hand MUMPS the same entries in a different
/// order; solutions for different distributions, and repeated solves, must
/// agree to roundoff (bit identity is not required); the measured differences
/// are printed.
void check_distribution_independence(Mumps_options options,
                                     std::string const& label) {
    options.verbosity = 1;
    Matrix const a = make_matrix(6, 40, 3, 31, false);
    int const n = static_cast<int>(a.size());
    std::vector<double> x_true(n);
    for (int i = 0; i < n; ++i)
        x_true[i] = std::cos(0.21 * i);
    std::vector<double> const b = multiply(a, x_true);

    std::vector<std::vector<double>> solutions;
    // the repeated 0 measures run-to-run reproducibility
    for (int bsize : {0, 0, 1, 7}) {
        Mumps_solver solver(MPI_COMM_WORLD, options);
        std::vector<double> x = b;
        Sparse_triplets local = local_columns(a, bsize);
        check(solver.solve(n, local, x) == 0,
              label + ": solve with column block " + std::to_string(bsize));
        solutions.push_back(x);
    }
    auto rel = [](std::vector<double> const& x, std::vector<double> const& y) {
        double d = 0., s = 0.;
        for (std::size_t i = 0; i < x.size(); ++i) {
            d = std::max(d, std::fabs(x[i] - y[i]));
            s = std::max(s, std::fabs(y[i]));
        }
        return d / s;
    };
    double const repeat = rel(solutions[1], solutions[0]);
    double across = 0.;
    for (std::size_t k = 2; k < solutions.size(); ++k)
        across = std::max(across, rel(solutions[k], solutions[0]));
    if (world_rank == 0)
        std::cout << label << ": repeated solve differs by " << sci(repeat)
                  << (repeat == 0. ? " (bitwise)" : "")
                  << ", other column distributions by " << sci(across)
                  << (across == 0. ? " (bitwise)" : "") << std::endl;
    check(repeat <= 1e-12 && across <= 1e-12,
          label + ": solutions agree to roundoff (repeat " + sci(repeat) +
              ", distributions " + sci(across) + ")");
}

/// A solution failing the residual check must be rejected (tolerance 0 cannot
/// be met in floating point).
void check_residual_rejection(Mumps_options options, std::string const& label) {
    options.verbosity = 0;
    options.residual_tolerance = 0.;
    Matrix const a = make_matrix(4, 20, 1, 41, false);
    int const n = static_cast<int>(a.size());
    std::vector<double> x(n, 1.);
    Sparse_triplets local = local_columns(a);
    Mumps_solver solver(MPI_COMM_WORLD, options);
    int const status = solver.solve(n, local, x);
    check(status == INACCURATE_SOLUTION &&
              solver.get_stats().relative_residual > 0.,
          label + ": inaccurate solution rejected, status " +
              std::to_string(status) + ", residual " +
              sci(solver.get_stats().relative_residual));
}

/// Retry ladder: a configured budget too small for the matrix (no workspace
/// retries) must fail the first attempt; the recovery attempts (automatic
/// budget) must then succeed on the same triplets.
void check_retry_ladder(Mumps_options base, std::string const& label) {
    base.verbosity = 0;
    Mumps_options no_retry = base;
    no_retry.retry = false;
    check(mumps_retry_ladder(no_retry).size() == 1,
          label + ": retry = false gives a single attempt");
    Mumps_options matched_base = base;
    matched_base.centralized = false;
    matched_base.matching_entries = 16;
    auto const matched_ladder = mumps_retry_ladder(matched_base);
    check(matched_ladder.size() == 4 &&
              matched_ladder[0].options.matching_entries > 0 &&
              matched_ladder[1].options.centralized &&
              matched_ladder[1].options.permutation != 1 &&
              matched_ladder[2].options.centralized &&
              matched_ladder[2].options.permutation == 1 &&
              !matched_ladder[3].options.centralized &&
              matched_ladder[3].options.matching_entries == 0,
          label +
              ": ladder from distributed input = matched distributed, "
              "centralized, structural, "
              "distributed without permutation");
    auto const ladder = mumps_retry_ladder(base);
    check(ladder.size() == 3 && ladder[1].options.permutation == 1 &&
              ladder[1].options.centralized && !ladder[2].options.centralized &&
              ladder[1].options.max_mem_mb == 0,
          label +
              ": ladder = configured, structural permutation, distributed "
              "input (automatic budget)");

    base.max_mem_mb = 1;
    base.max_mem_retries = 0;
    auto const tight = mumps_retry_ladder(base);
    Matrix const a = make_matrix(12, 80, 3, 51, false);
    int const n = static_cast<int>(a.size());
    std::vector<double> x_true(n, 1.);
    std::vector<double> const b = multiply(a, x_true);
    Sparse_triplets local = local_columns(a);

    std::vector<int> status;
    for (auto const& attempt : tight) {
        Mumps_solver solver(MPI_COMM_WORLD, attempt.options);
        std::vector<double> x = b;
        status.push_back(solver.solve(n, local, x));
        if (status.back() == 0)
            break;
    }
    check(status.size() >= 2 && status[0] != 0 && status.back() == 0,
          label + ": 1 MB budget fails attempt 1 (status " +
              std::to_string(status[0]) + "), attempt " +
              std::to_string(status.size()) + " succeeds");
}

/// Automatic out-of-core: with 1 MB of "available" memory per rank the factors
/// cannot fit in core; with the workspace set explicitly auto must switch to
/// disk and still solve exactly, without it auto (out of core does not fit
/// either) and never must return INSUFFICIENT_MEMORY, with the deciding need
/// (Mumps_stats::deciding_need_mb, out of core for auto, in core for never)
/// above the usable memory, and with the real memory auto must stay in core,
/// the need within the usable memory.
void check_out_of_core_decision(Mumps_options options,
                                std::string const& label) {
    options.verbosity = 1;
    Matrix const a = make_matrix(6, 40, 3, 51, false);
    int const n = static_cast<int>(a.size());
    std::vector<double> x_true(n, 1.);
    std::vector<double> const b = multiply(a, x_true);
    {
        Mumps_options o = options;
        o.out_of_core = Out_of_core::AUTO;
        std::vector<double> x = b;
        Sparse_triplets local = local_columns(a);
        Mumps_solver solver(MPI_COMM_WORLD, o);
        int const status = solver.solve(n, local, x);
        Mumps_stats const& st = solver.get_stats();
        check(status == 0 && !st.out_of_core && st.deciding_need_mb > 0 &&
                  st.deciding_need_mb <= st.usable_mb,
              label + " auto, enough memory: in core (status " +
                  std::to_string(status) + ", need " +
                  std::to_string(st.deciding_need_mb) + " of " +
                  std::to_string(st.usable_mb) + " MB)");
    }
    {
        Mumps_options o = options;
        o.out_of_core = Out_of_core::AUTO;
        o.available_mem_mb = 1;
        o.max_mem_mb = 256;  // workspace given explicitly: a 1 MB budget is too
                             // small even out of core
        std::vector<double> x = b;
        Sparse_triplets local = local_columns(a);
        Mumps_solver solver(MPI_COMM_WORLD, o);
        int const status = solver.solve(n, local, x);
        double err = 0.;
        for (int i = 0; i < n; ++i)
            err = std::max(err, std::fabs(x[i] - 1.));
        check(status == 0 && solver.get_stats().out_of_core && err < 1e-10,
              label + " auto, 1 MB per rank: out of core, status " +
                  std::to_string(status) + ", max error " + sci(err));
    }
    {
        Mumps_options o = options;
        o.out_of_core = Out_of_core::AUTO;
        // no workspace given: out of core does not fit either
        o.available_mem_mb = 1;
        std::vector<double> x = b;
        Sparse_triplets local = local_columns(a);
        Mumps_solver solver(MPI_COMM_WORLD, o);
        int const status = solver.solve(n, local, x);
        Mumps_stats const& st = solver.get_stats();
        check(status == INSUFFICIENT_MEMORY &&
                  st.deciding_need_mb > st.usable_mb &&
                  st.mem_budget_mb == st.deciding_need_mb,
              label +
                  " auto, 1 MB per rank, no workspace: INSUFFICIENT_MEMORY "
                  "(status " +
                  std::to_string(status) + ", out-of-core need " +
                  std::to_string(st.deciding_need_mb) + " of " +
                  std::to_string(st.usable_mb) + " MB)");
    }
    {
        Mumps_options o = options;
        o.out_of_core = Out_of_core::NEVER;
        o.available_mem_mb = 1;
        std::vector<double> x = b;
        Sparse_triplets local = local_columns(a);
        Mumps_solver solver(MPI_COMM_WORLD, o);
        int const status = solver.solve(n, local, x);
        Mumps_stats const& st = solver.get_stats();
        check(status == INSUFFICIENT_MEMORY &&
                  st.deciding_need_mb > st.usable_mb &&
                  st.mem_budget_mb == st.deciding_need_mb,
              label + " off, 1 MB per rank: INSUFFICIENT_MEMORY (status " +
                  std::to_string(status) + ", in-core need " +
                  std::to_string(st.deciding_need_mb) + " of " +
                  std::to_string(st.usable_mb) + " MB)");
    }
}

void run_singular(Mumps_options options, std::string const& label) {
    options.verbosity = 0;
    Mumps_solver solver(MPI_COMM_WORLD, options);
    Matrix const a = make_matrix(4, 20, 1, 21, true);
    int const n = static_cast<int>(a.size());
    std::vector<double> x(n, 1.);
    Sparse_triplets local = local_columns(a);
    int const status = solver.solve(n, local, x);
    check(status == -10 || status == -6 || status == NO_MATCHING,
          label + ": singular matrix reported, status " +
              std::to_string(status));
}

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);

    Mumps_options centralized;
    centralized.centralized = true;
    Mumps_options distributed;
    distributed.centralized = false;
    distributed.matching_entries = 0;  // MUMPS without any column permutation

    run_case(centralized, "centralized/METIS");
    run_case(distributed, "distributed/METIS");
    if (world_size > 1) {
        Mumps_options parallel = distributed;
        parallel.parallel_analysis = true;
        parallel.parallel_analysis_min_n = 0;
        run_case(parallel, "distributed/ParMETIS");
        Mumps_options scotch = parallel;
        scotch.parallel_ordering = 1;
        run_case(scotch, "distributed/PT-Scotch");
    }
    // Column permutation computed in the wrapper (pruned gather +
    // maximum-product matching), as the Newton solvers use it with distributed
    // input; with 2 entries per column the retry with more entries may be
    // needed.
    Mumps_options matched = distributed;
    matched.matching_entries = 16;
    run_case(matched, "distributed+matching/METIS");
    Mumps_options matched_small = distributed;
    matched_small.matching_entries = 2;
    run_case(matched_small,
             "distributed+matching (2 entries per column)/METIS");
    // Gradual growth of the stuck columns.
    Mumps_options grown = matched_small;
    grown.matching_growth = 2;
    run_case(grown, "distributed+matching (2 per column, growth 2)/METIS");
    Mumps_options minimal = matched_small;
    minimal.matching_entries = 1;
    minimal.matching_growth = 1;
    run_case(minimal,
             "distributed+matching (1 per column, growth 1)/METIS");
    Mumps_options hinted = distributed;
    hinted.matching_entries = 1;
    hinted.matching_growth = 1;
    check_matching_hint(
        hinted,
        "distributed+matching (1 per column, growth 1) with hint");
    check_pattern_blocks("pattern blocks");
    Mumps_options blocked = matched;
    blocked.auto_blocks = true;
    run_case(blocked, "distributed+matching/METIS, analysis by blocks");
    std::vector<Mumps_attempt> const blocked_ladder =
        mumps_retry_ladder(blocked);
    check(blocked_ladder.size() == 5 &&
              !blocked_ladder[1].options.auto_blocks &&
              !blocked_ladder[1].options.centralized &&
              !blocked_ladder.back().options.auto_blocks,
          "retry ladder: analysis by blocks is retried first with the full "
          "analysis, then without blocks");
    // The fallback after INFOG(1) = -51 (graph too large for the 32-bit METIS):
    // internal AMF ordering.
    run_case(with_internal_ordering(matched), "distributed+matching/AMF");
    run_case(with_internal_ordering(centralized), "centralized/AMF");
    // ParMETIS on this small matrix: only on 2 ranks; on 4 METIS gets an empty
    // local subgraph and divides by zero (see
    // Mumps_options::parallel_analysis_min_n).
    if (world_size == 2) {
        Mumps_options matched_parallel = matched;
        matched_parallel.parallel_analysis = true;
        matched_parallel.parallel_analysis_min_n = 0;
        run_case(matched_parallel, "distributed+matching/ParMETIS");
    }
    // Out-of-core factors (exact): files in $TMPDIR (or /tmp), removed by MUMPS
    // at JOB = -2.
    Mumps_options out_of_core = centralized;
    char const* tmpdir = std::getenv("TMPDIR");
    out_of_core.ooc_dir = tmpdir != nullptr && tmpdir[0] != 0 ? tmpdir : "/tmp";
    out_of_core.out_of_core = Out_of_core::ALWAYS;
    run_case(out_of_core, "centralized/METIS out-of-core");
    Mumps_options out_of_core_distributed = distributed;
    out_of_core_distributed.ooc_dir = out_of_core.ooc_dir;
    out_of_core_distributed.out_of_core = Out_of_core::ALWAYS;
    run_case(out_of_core_distributed, "distributed/METIS out-of-core");
    check_out_of_core_decision(centralized, "centralized");
    check_out_of_core_decision(distributed, "distributed");
    check_distribution_independence(centralized,
                                    "centralized distribution independence");
    check_residual_rejection(centralized, "centralized residual check");
    check_retry_ladder(centralized, "retry ladder");
    check_residual_rejection(distributed, "distributed residual check");
    run_singular(centralized, "centralized singular");
    run_singular(distributed, "distributed singular");
    run_singular(matched, "distributed+matching singular");

    if (world_rank == 0)
        std::cout << (failures == 0 ? "test_mumps_wrapper: PASS"
                                    : "test_mumps_wrapper: FAIL")
                  << " (" << failures << " failures, " << world_size
                  << " ranks)" << std::endl;
    MPI_Finalize();
    return failures == 0 ? 0 : 1;
}

#else
int main() {
    std::cout << "test_mumps_wrapper: SKIP (built without KADATH_USE_MUMPS)"
              << std::endl;
    return 77;
}
#endif
