/*
 * Memory of rank 0 in Mumps_solver::solve on a Jacobian shaped like the Newton
 * Jacobians of the FUKA binaries (heavy; one node, run separately).
 *
 * The matrix has the block structure of a spectral multi-domain system: D
 * domains in a chain, each with F fields of P coefficients (m = F P unknowns
 * per domain). Inside a domain every equation depends on every coefficient of
 * every field (dense m x m block). The first and the last nb = boundary * m
 * equations of a domain are its matching conditions and also depend on every
 * coefficient of the neighbouring domain. The dominant entry of column i of a
 * domain sits in row (i s) mod m (s coprime with m), not on the diagonal, as
 * with Kadath's ordering of the equations, so the column permutation (the
 * wrapper's matching) is needed. Values are a deterministic hash of (row,
 * column), so the matrix does not depend on the number of ranks.
 *
 * The columns are distributed block-cyclically as in the Newton solvers and
 * solved with their MUMPS options (distributed input, matching 16 entries with
 * growth 4, sequential METIS analysis), or with the parallel analysis
 * (analysis=ptscotch|parmetis), optionally with the analysis by blocks
 * (block=k: ICNTL(15) with blocks of k consecutive equations; k must divide m
 * and nb, so every block has one row pattern; block=auto: blocks found from the
 * pattern, Mumps_options::auto_blocks as in the Newton solvers). The peak
 * resident memory (VmHWM, reset just before the solve) of every rank is the
 * measurement.
 *
 * Pass criteria:
 *   - the solve succeeds (residual check of Mumps_solver) and the solution
 *     matches the one used to build b;
 *   - rank 0's peak during the solve is at most `ratio` times the largest
 *     peak of the other ranks;
 *   - rank 0's memory per matrix entry, extrapolated to `target_nnz` entries
 *     (default 4.02e9, a large binary Jacobian), fits in `node_gb` (default
 *     187 GB) on one node.
 *
 * usage: mpirun -np <p> test_rank0_memory [domains=40] [fields=5]
 *            [points=600] [boundary=0.15] [analysis=seq|ptscotch|parmetis]
 *            [block=0|k|auto] [ratio=2] [target_nnz=4.02e9] [node_gb=187]
 *
 * Returns 0 on PASS, 1 on FAIL, 2 on bad arguments, 77 when built without
 * MUMPS.
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>

#ifdef KADATH_USE_MUMPS
#include "Linear_solvers/mumps_solver.hpp"
#include "Linear_solvers/sparse_triplets.hpp"
#endif

namespace {

/// Uniform value in [-1, 1) from (row, column) (splitmix64).
double hashed_value(std::uint64_t row, std::uint64_t col) {
    std::uint64_t z = row * 0x9E3779B97F4A7C15ull + col + 0x632BE59BD9B4E019ull;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    z ^= z >> 31;
    return static_cast<double>(z >> 11) * (2. / 9007199254740992.) - 1.;
}

/// Reads a field (in kB) of /proc/self/status.
long status_kb(std::string const& field) {
    std::ifstream status("/proc/self/status");
    std::string key;
    long value = 0;
    while (status >> key)
        if (key == field) {
            status >> value;
            break;
        }
    return value;
}

/// Resets VmHWM to the current resident set (Linux: "5" in
/// /proc/self/clear_refs).
bool reset_peak() {
    std::ofstream clear("/proc/self/clear_refs");
    clear << "5";
    clear.close();
    return !clear.fail();
}

struct Layout {
    int domains, m, nb, stride;

    int n() const { return domains * m; }

    /// Row (0-based) holding the dominant entry of column c.
    int dominant_row(int c) const {
        int const d = c / m, i = c % m;
        return d * m +
               static_cast<int>((static_cast<std::int64_t>(i) * stride) % m);
    }

    /// Value of entry (r, c), both 0-based and inside the pattern.
    double value(int r, int c) const {
        return hashed_value(r, c) + (r == dominant_row(c) ? m : 0.);
    }

    /// Rows (0-based) of the non-zeros of column c: its whole domain, the last
    /// nb rows of the previous domain and the first nb rows of the next one
    /// (their matching conditions with c's domain).
    template <class F>
    void for_rows(int c, F&& f) const {
        int const d = c / m;
        if (d > 0)
            for (int r = d * m - nb; r < d * m; ++r)
                f(r);
        for (int r = d * m; r < (d + 1) * m; ++r)
            f(r);
        if (d + 1 < domains)
            for (int r = (d + 1) * m; r < (d + 1) * m + nb; ++r)
                f(r);
    }

    std::int64_t nnz() const {
        return static_cast<std::int64_t>(domains) * m * m +
               2ll * (domains - 1) * nb * m;
    }
};

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank, nproc;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);
#ifndef KADATH_USE_MUMPS
    if (rank == 0)
        std::cout << "test_rank0_memory: SKIP (built without MUMPS)"
                  << std::endl;
    MPI_Finalize();
    return 77;
#else
    using namespace Kadath::linear_solvers;
    std::map<std::string, std::string> args = {{"domains", "40"},
                                               {"fields", "5"},
                                               {"points", "600"},
                                               {"boundary", "0.15"},
                                               {"analysis", "seq"},
                                               {"block", "0"},
                                               {"ratio", "2"},
                                               {"target_nnz", "4.02e9"},
                                               {"node_gb", "187"}};
    for (int a = 1; a < argc; ++a) {
        std::string const arg = argv[a];
        std::size_t const eq = arg.find('=');
        if (eq == std::string::npos || args.count(arg.substr(0, eq)) == 0) {
            if (rank == 0)
                std::cerr << "test_rank0_memory: unknown argument " << arg
                          << std::endl;
            MPI_Finalize();
            return 2;
        }
        args[arg.substr(0, eq)] = arg.substr(eq + 1);
    }
    std::string const analysis = args["analysis"];
    if (analysis != "seq" && analysis != "ptscotch" && analysis != "parmetis") {
        if (rank == 0)
            std::cerr << "test_rank0_memory: analysis must be seq, ptscotch or "
                         "parmetis"
                      << std::endl;
        MPI_Finalize();
        return 2;
    }
    Layout layout;
    layout.domains = std::atoi(args["domains"].c_str());
    layout.m = std::atoi(args["fields"].c_str()) *
               std::atoi(args["points"].c_str());
    layout.nb =
        static_cast<int>(std::atof(args["boundary"].c_str()) * layout.m);
    layout.stride = layout.m / 3 + 1;
    while (std::gcd(layout.stride, layout.m) != 1)
        ++layout.stride;
    bool const auto_blocks = args["block"] == "auto";
    int const block = auto_blocks ? 0 : std::atoi(args["block"].c_str());
    if (block < 0 ||
        (block > 0 && (layout.m % block != 0 || layout.nb % block != 0))) {
        if (rank == 0)
            std::cerr << "test_rank0_memory: block must divide " << layout.m
                      << " and " << layout.nb << std::endl;
        MPI_Finalize();
        return 2;
    }
    double const ratio = std::atof(args["ratio"].c_str());
    double const target_nnz = std::atof(args["target_nnz"].c_str());
    double const node_gb = std::atof(args["node_gb"].c_str());
    int const n = layout.n();
    std::int64_t const nnz = layout.nnz();
    if (rank == 0)
        std::cout << "test_rank0_memory: " << nproc << " ranks, "
                  << layout.domains << " domains x " << layout.m
                  << " unknowns, " << layout.nb
                  << " matching rows per side, n = " << n << ", nnz = " << nnz
                  << ", analysis " << analysis
                  << (block > 0 ? ", blocks of " + std::to_string(block) : "")
                  << (auto_blocks ? ", blocks from the pattern" : "")
                  << std::endl;

    // Columns as in the Newton solvers; b = A x_true, reduced on rank 0.
    std::vector<int> const cols =
        block_cyclic_columns(n, scalapack_block_size(n, nproc), rank, nproc);
    Sparse_triplets local;
    std::int64_t local_nnz = 0;
    for (int c : cols)
        layout.for_rows(c, [&](int) { ++local_nnz; });
    local.rows.reserve(local_nnz);
    local.cols.reserve(local_nnz);
    local.values.reserve(local_nnz);
    std::vector<double> partial(n, 0.);
    for (int c : cols) {
        double const xc = hashed_value(n, c);
        layout.for_rows(c, [&](int r) {
            double const a = layout.value(r, c);
            local.rows.push_back(r + 1);
            local.cols.push_back(c + 1);
            local.values.push_back(a);
            partial[r] += a * xc;
        });
    }
    std::vector<double> x(n, 0.);
    MPI_Reduce(partial.data(),
               x.data(),
               n,
               MPI_DOUBLE,
               MPI_SUM,
               0,
               MPI_COMM_WORLD);
    std::vector<double>().swap(partial);

    Mumps_options options;  // the Newton solvers' distributed-input defaults
                            // (do_newton.cpp)
    options.centralized = false;
    options.matching_entries = 16;
    options.matching_growth = 4;
    if (analysis != "seq") {
        options.parallel_analysis = true;
        options.parallel_ordering = analysis == "ptscotch" ? 1 : 2;
    }
    options.auto_blocks = auto_blocks;
    for (int start = 1; block > 0 && start <= n + 1; start += block)
        options.block_ptr.push_back(start);

    MPI_Barrier(MPI_COMM_WORLD);
    long const rss_before_kb = status_kb("VmRSS:");
    bool const reset = reset_peak();
    int status = 0;
    Mumps_stats stats;
    double const start = MPI_Wtime();
    {
        Mumps_solver solver(MPI_COMM_WORLD, options);
        status = solver.solve(n, local, x);
        stats = solver.get_stats();
    }
    double const elapsed = MPI_Wtime() - start;
    long const peak_kb = status_kb("VmHWM:");
    long const growth_kb = peak_kb - rss_before_kb;

    std::vector<long> peaks(rank == 0 ? nproc : 0),
        growths(rank == 0 ? nproc : 0);
    MPI_Gather(&peak_kb,
               1,
               MPI_LONG,
               peaks.data(),
               1,
               MPI_LONG,
               0,
               MPI_COMM_WORLD);
    MPI_Gather(&growth_kb,
               1,
               MPI_LONG,
               growths.data(),
               1,
               MPI_LONG,
               0,
               MPI_COMM_WORLD);
    int all_reset = 0, my_reset = reset ? 1 : 0;
    MPI_Reduce(&my_reset, &all_reset, 1, MPI_INT, MPI_MIN, 0, MPI_COMM_WORLD);

    int failures = 0;
    if (rank == 0) {
        auto gb = [](double kb) {
            return kb / 1048576.;
        };
        double error = 0.;
        for (int c = 0; c < n && status == 0; ++c)
            error = std::max(error, std::fabs(x[c] - hashed_value(n, c)));
        long other_peak = 0, other_growth = 0;
        double other_mean = 0.;
        for (int p = 1; p < nproc; ++p) {
            other_peak = std::max(other_peak, peaks[p]);
            other_growth = std::max(other_growth, growths[p]);
            other_mean += peaks[p] / std::max(1., nproc - 1.);
        }
        double const per_entry = growths[0] * 1024. / static_cast<double>(nnz);
        double const projected_gb = per_entry * target_nnz / 1073741824.;
        std::cout << "solve: status " << status << " ("
                  << (status == 0 ? "ok" : mumps_error_message(status))
                  << "), residual " << stats.relative_residual << ", max error "
                  << error << ", " << elapsed << " s (matching "
                  << stats.time_matching << " s in " << stats.matching_rounds
                  << " rounds, analysis " << stats.time_analysis
                  << " s, factor+solve " << stats.time_factor_solve
                  << " s), factor entries " << stats.factor_entries
                  << ", MUMPS peak max/total " << stats.peak_mem_mb_max << " / "
                  << stats.peak_mem_mb_total << " MB"
                  << (stats.out_of_core ? ", out of core" : "") << ", "
                  << stats.blocks << " blocks (" << stats.time_blocks << " s)"
                  << std::endl;
        std::cout << "memory: rank 0 peak " << gb(peaks[0]) << " GB (+"
                  << gb(growths[0]) << " GB in the solve), other ranks max "
                  << gb(other_peak) << " GB (+" << gb(other_growth)
                  << " GB), mean " << gb(other_mean) << " GB; rank 0 "
                  << per_entry << " bytes per entry in the solve"
                  << (all_reset ? ""
                                : " (VmHWM not reset: peaks include setup)")
                  << std::endl;
        bool const solved = status == 0 && error < 1e-8;
        failures += !solved;
        std::cout << (solved ? "ok:   " : "FAIL: ")
                  << "solve succeeds and reproduces x" << std::endl;
        if (nproc > 1) {
            bool const balanced = peaks[0] <= ratio * other_peak;
            failures += !balanced;
            std::cout << (balanced ? "ok:   " : "FAIL: ") << "rank 0 peak "
                      << gb(peaks[0]) << " GB <= " << ratio
                      << " x other ranks' max " << gb(other_peak) << " GB ("
                      << peaks[0] / std::max(1., 1. * other_peak) << " x)"
                      << std::endl;
        }
        bool const fits = projected_gb <= node_gb;
        failures += !fits;
        std::cout << (fits ? "ok:   " : "FAIL: ") << "rank 0 at " << target_nnz
                  << " entries ~ " << projected_gb << " GB <= " << node_gb
                  << " GB per node" << std::endl;
        std::cout << "test_rank0_memory: " << (failures == 0 ? "PASS" : "FAIL")
                  << " (" << failures << " failures)" << std::endl;
    }
    MPI_Bcast(&failures, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Finalize();
    return failures == 0 ? 0 : 1;
#endif
}
