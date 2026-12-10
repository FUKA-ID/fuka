/*
 * This file is part of the KADATH library.
 * Author: Samuel Tootle
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

/**
 * @file mumps_solver.hpp
 * @brief Sparse direct solve of A x = b with MUMPS (Mumps_solver), its
 * settings and statistics, and the retry ladder of the Newton solvers. ICNTL,
 * CNTL, INFO and INFOG numbers refer to the MUMPS 5.9 user guide.
 */
#pragma once

#ifdef KADATH_USE_MUMPS

#include <mpi.h>

#include <cstdint>
#include <string>
#include <vector>

#include "Linear_solvers/sparse_triplets.hpp"
#include "dmumps_c.h"

namespace Kadath {
namespace linear_solvers {

/// When the factors are written to disk (Mumps_options::out_of_core).
enum class Out_of_core {
    /// Never: if the in-core estimate does not fit, solve() returns
    /// INSUFFICIENT_MEMORY.
    NEVER,
    /// Only when the in-core estimate (sum over the ranks of the fullest
    /// node) exceeds 80 % of its free memory, or when the factorization still
    /// runs out of memory at that limit; logged on rank 0. If the out-of-core
    /// estimate does not fit either (and max_mem_mb is not set), solve()
    /// returns INSUFFICIENT_MEMORY.
    AUTO,
    /// Always.
    ALWAYS
};

/**
 * @brief Settings of Mumps_solver. The defaults are centralized input without
 * the wrapper's column permutation; the Newton solvers use distributed input
 * with matching_entries = 16 and matching_growth = 4 (newton_update_mumps),
 * the retry ladder changes the others.
 */
struct Mumps_options {
    /// Gather the matrix on rank 0 (ICNTL(18) = 0) so MUMPS can compute the
    /// zero-free-diagonal permutation ICNTL(6) itself; otherwise use
    /// distributed assembled input (ICNTL(18) = 3), which avoids the copy on
    /// rank 0 but has no permutation unless matching_entries > 0.
    bool centralized = true;
    /// ICNTL(28) = 2: parallel analysis with parallel_ordering instead of the
    /// sequential ordering ICNTL(7). Off by default: ParMETIS 4.0.3 with METIS
    /// 5.1.0 can abort with SIGFPE (a division by zero in METIS
    /// FM_2WayCutRefine) on FUKA Jacobians, and the signal cannot be caught.
    /// It is skipped when the graph of A + A^T may exceed 2^31 entries
    /// (2 nnz > 2^31 - 1): MUMPS's parallel analysis fails there even with
    /// 64-bit orderings, the sequential METIS ordering does not.
    bool parallel_analysis = false;
    /// ICNTL(7) of the sequential analysis: 5 = METIS, 2 = AMF (internal).
    /// METIS and ParMETIS built with 32-bit indices refuse graphs with more
    /// than 2^31 - 1 entries (INFOG(1) = GRAPH_TOO_LARGE);
    /// with_internal_ordering() switches to AMF, which has no such limit but
    /// gives more fill-in.
    int ordering = 5;
    /// parallel_analysis applies only from this n on; smaller matrices use the
    /// sequential ordering. On small graphs ParMETIS can hand METIS an empty
    /// local subgraph, on which METIS 5.1 divides by zero (SIGFPE); the
    /// sequential analysis is cheap there anyway.
    int parallel_analysis_min_n = 20000;
    /// ICNTL(29) of the parallel analysis: 1 = PT-Scotch (if MUMPS was built
    /// with it), 2 = ParMETIS. PT-Scotch by default: ParMETIS 4.0.3 can abort
    /// with SIGFPE on FUKA Jacobians also with 64-bit indices.
    int parallel_ordering = 1;
    /// ICNTL(14): workspace relaxation (%) of the analysis and the first
    /// factorization, doubled on workspace errors.
    int mem_relax_percent = 30;
    /// Factorization retries after a workspace error (INFOG(1) = -8, -9, -17,
    /// -19, -20).
    int max_mem_retries = 3;
    /// ICNTL(4): 0 silent, 1 errors, 2 + statistics, 3-4 diagnostics.
    int verbosity = 1;
    /// Newton steps retry failed or rejected solves with the other
    /// configurations of mumps_retry_ladder.
    bool retry = true;
    /// CNTL(1): relative pivoting threshold. With the MUMPS default 0.01 the
    /// pivot growth on Kadath-like matrices leaves residuals near 1e-11
    /// (test_mumps_wrapper); 0.1 gives round-off residuals for a few percent
    /// more fill-in.
    double pivot_threshold = 0.1;
    /// ICNTL(23): working memory per rank (MB). 0 = automatic: 1.25 x the
    /// largest per-rank analysis estimate INFOG(16) + 64 MB on every rank (a
    /// rank with a tiny own estimate that receives delayed pivots then still
    /// has room), at most 80 % of the free node memory per rank; doubled on
    /// workspace errors.
    int max_mem_mb = 0;
    /// ICNTL(6): column permutation towards a zero-free diagonal (centralized
    /// input only); 7 = automatic, 1 = structural (the retry). 3 makes the
    /// analysis faster but pivots badly on large binary Jacobians (many delayed
    /// pivots, inaccurate solutions).
    int permutation = 7;
    /// ICNTL(8): scaling strategy; -1 = 0 (none) for centralized input, 77
    /// (automatic) for distributed input. Centralized input with 77 uses the
    /// scaling of the ICNTL(6) matching, which can return inaccurate solutions
    /// reported as success on FUKA Jacobians; without scaling they solve to
    /// round-off at the same fill-in. Distributed input has no MUMPS matching
    /// and is more accurate with 77 than without.
    int scaling = -1;
    /// Largest accepted max|A x - b| / max|b|; a worse solution is rejected
    /// with INACCURATE_SOLUTION, so a factorization that reports success but
    /// is wrong is never used.
    double residual_tolerance = 1e-10;
    /// Distributed input only: compute the column permutation of ICNTL(6) here
    /// (MUMPS applies it only to a matrix centralized on rank 0). Each rank
    /// keeps, of each of its columns, the matching_entries largest entries and
    /// the matching_entries largest relative to their row maxima; rank 0
    /// gathers only those and computes a maximum-product matching. If they
    /// hold no perfect matching, the columns its failed searches reached send
    /// more entries (matching_growth), for up to 8 rounds and 25 % of the
    /// matrix without growth (16 rounds, no cap with growth); then NO_MATCHING
    /// is returned and the retry ladder gathers the matrix. 0 = no
    /// permutation: Kadath Jacobians then need much larger factors and many
    /// delayed pivots. The Newton solvers use 16 with growth 4: rank 0 then
    /// gathers a sample of the large entries instead of the whole matrix.
    int matching_entries = 0;
    /// Distributed input with matching_entries > 0: when the sample holds no
    /// perfect matching, the columns reached by the failed searches send their
    /// matching_growth next-largest entries (doubled every round, up to 16
    /// rounds) instead of all their entries (0).
    int matching_growth = 0;
    /// Distributed input with matching_entries > 0: column permutation of an
    /// earlier factorization of a matrix with the same unknowns
    /// (Mumps_solver::get_column_permutation()). Its matched entries that are
    /// still non-zero join the first sample, so a slowly changing Jacobian
    /// (the next refactorization of a Newton iteration) usually has a perfect
    /// matching in the first round instead of growing the sample. The matching
    /// stays optimal on the sample. Ignored unless it has n entries.
    std::vector<int> matching_hint;
    /// Diagnostics only: domain of every row / column (e.g.
    /// System_of_eqs::condition_domains / unknown_domains); a failed sampling
    /// round then reports its unmatched rows and columns per domain. Empty =
    /// totals only.
    std::vector<int> row_domains, col_domains;
    /// Out-of-core factorization (ICNTL(22) = 1): the factors are written to
    /// files in ooc_dir and every later solve (also JOB = 3, each GMRES
    /// preconditioner application) reads them back, so it is slower. It lowers
    /// the factorization memory of every rank to the active fronts, not the
    /// analysis memory of rank 0.
    Out_of_core out_of_core = Out_of_core::AUTO;
    /// Directory of the out-of-core files; empty = $TMPDIR, else /tmp.
    /// Node-local disks are fastest.
    std::string ooc_dir;
    /// Free memory per rank (MB) for the out-of-core decision and the
    /// ICNTL(23) cap; 0 = measured (MemAvailable / ranks on the node, minimum
    /// over the nodes). Set by tests.
    long available_mem_mb = 0;
    /// Analysis by blocks (ICNTL(15) = 1, user guide section 5.7): BLKPTR
    /// (1-based, size number of blocks + 1, last entry n + 1) of groups of
    /// consecutive variables whose rows and columns have the same pattern,
    /// e.g. the equations of one field in one domain. With the wrapper's
    /// column permutation, variable i is equation i and the unknown matched to
    /// it. MUMPS orders the compressed graph (one node per block) instead of
    /// the graph of A + A^T, and applies no scaling (ICNTL(8)). Read on rank
    /// 0; empty = off.
    std::vector<int> block_ptr;
    /// Distributed input without block_ptr: find the blocks from the pattern
    /// (pattern_blocks) after the column permutation. On a Jacobian whose
    /// equations of one field and domain share their pattern, rank 0's
    /// analysis then needs memory per block instead of per entry.
    bool auto_blocks = false;
    /// Analysis by blocks from the structure of the system (without
    /// block_ptr): group of every row, e.g. System_of_eqs::condition_groups
    /// (one residual component in one domain); maximal runs of consecutive
    /// rows of one group form one block, whether or not their patterns are
    /// identical. MUMPS then orders the union pattern of each block, which can
    /// add fill-in but never changes the solution. Takes precedence over
    /// auto_blocks; ignored unless it has n entries. Distributed input only.
    std::vector<int> row_groups;
    /// Largest block of row_groups (longer runs are cut into pieces of at
    /// most this many rows); 0 = whole runs. The union pattern of whole runs
    /// (hundreds of rows) makes the factors of binary Jacobians several times
    /// larger.
    int max_block = 0;
};

/// Statistics of the last Mumps_solver::solve call.
struct Mumps_stats {
    /// Global number of entries passed to MUMPS.
    std::int64_t nnz = 0;
    /// INFOG(29): entries in the LU factors.
    std::int64_t factor_entries = 0;
    /// RINFOG(3): flops of the elimination.
    double factor_flops = 0.;
    /// INFOG(21): largest per-rank memory actually used (MB).
    int peak_mem_mb_max = 0;
    /// INFOG(22): total memory actually used (MB).
    int peak_mem_mb_total = 0;
    /// INFOG(20): analysis estimate of the factor entries.
    std::int64_t estimated_factor_entries = 0;
    /// INFOG(12): pivots chosen off the diagonal (also set on failure).
    int off_diagonal_pivots = 0;
    /// INFOG(13): pivots delayed by numerical pivoting (also set on failure).
    int delayed_pivots = 0;
    /// max|A x - b| / max|b| of the returned solution.
    double relative_residual = -1.;
    /// The factors of the last solve were written to disk (ICNTL(22) = 1).
    bool out_of_core = false;
    /// ICNTL(23) of the last factorization attempt (MB per rank).
    long mem_budget_mb = 0;
    /// Memory need on the node shortest of memory (sum over its ranks, MB)
    /// that decides INSUFFICIENT_MEMORY: out of core when out-of-core factors
    /// are allowed, else in core; 0 before the analysis.
    long deciding_need_mb = 0;
    /// Memory that need is compared with (MB); -1 = unknown (no MemAvailable
    /// in /proc/meminfo): the factors are then assumed to fit.
    long usable_mb = 0;
    /// Seconds spent gathering triplets on rank 0 (centralized input).
    double time_gather = 0.;
    /// Seconds for the column permutation of distributed input (pruning,
    /// gather, matching).
    double time_matching = 0.;
    /// Sampling rounds of that matching (1 = perfect in the first sample).
    int matching_rounds = 0;
    /// Seconds in JOB = 1.
    double time_analysis = 0.;
    /// Seconds in the successful JOB = 5 (and failed attempts).
    double time_factor_solve = 0.;
    /// Blocks of the analysis by blocks (ICNTL(15)); 0 = analysis of the full
    /// graph.
    int blocks = 0;
    /// Seconds to find the blocks from the pattern (auto_blocks).
    double time_blocks = 0.;
};

/// Status of Mumps_solver::solve when MUMPS succeeded but the solution fails
/// the residual check.
constexpr int INACCURATE_SOLUTION = -1000;
/// Status of Mumps_solver::solve when no perfect matching was found for the
/// column permutation.
constexpr int NO_MATCHING = -1001;
/// Status of Mumps_solver::solve when the factors do not fit in memory: in
/// core with Out_of_core::NEVER, neither in core nor out of core with
/// Out_of_core::AUTO.
constexpr int INSUFFICIENT_MEMORY = -1002;
/// INFOG(1) of an analysis whose graph is too large for the 32-bit external
/// ordering.
constexpr int GRAPH_TOO_LARGE = -51;

/// Unsymmetric sparse direct solve of A x = b with MUMPS on a communicator.
class Mumps_solver {
   public:
    /**
     * @brief Initializes a MUMPS instance (JOB = -1); collective.
     * @param communicator ranks that share the matrix.
     * @param settings options of every solve of this instance.
     * @throws std::runtime_error if MUMPS fails to initialize.
     */
    explicit Mumps_solver(MPI_Comm communicator,
                          Mumps_options const& settings = Mumps_options());
    /// Releases the MUMPS instance (JOB = -2); collective.
    ~Mumps_solver();
    Mumps_solver(Mumps_solver const&) = delete;
    Mumps_solver& operator=(Mumps_solver const&) = delete;

    /**
     * @brief Solves A x = b; collective.
     * @param n global order of A.
     * @param local this rank's entries of A (1-based); any distribution,
     * duplicates are summed. Its columns are permuted during the call and
     * restored on return.
     * @param rhs_solution b on input (read on rank 0, length n on every
     * rank); x on output on every rank.
     * @return 0 on success, otherwise INFOG(1) (e.g. -10 for a numerically
     * singular matrix), INACCURATE_SOLUTION if max|A x - b| / max|b| >
     * residual_tolerance, NO_MATCHING or INSUFFICIENT_MEMORY.
     * @throws std::invalid_argument if rhs_solution does not have n entries.
     */
    int solve(int n, Sparse_triplets& local, std::vector<double>& rhs_solution);

    /**
     * @brief Solves A x = b again with the factors of the last successful
     * solve() (JOB = 3), e.g. as a preconditioner for an updated A;
     * collective. No residual check (the factors may belong to an older
     * matrix).
     * @param rhs_solution b on input (read on rank 0, length n on every
     * rank); x on output on every rank.
     * @return 0 on success, -1 without factors, otherwise INFOG(1).
     */
    int solve_factored(std::vector<double>& rhs_solution);

    /// @return true when the last solve() succeeded, so solve_factored() can
    /// be used.
    bool has_factors() const { return factored; }

    /// @return the column permutation of the last solve with the wrapper's
    /// matching (original column, 1-based, of permuted column i: row i holds
    /// its matched entry); empty otherwise. Usable as
    /// Mumps_options::matching_hint.
    std::vector<int> const& get_column_permutation() const { return col_perm; }

    /// @return the statistics of the last solve().
    Mumps_stats const& get_stats() const { return stats; }

   private:
    void run(int job);

    void set_icntl(int i, int value) { id.icntl[i - 1] = value; }

    int infog(int i) const { return id.infog[i - 1]; }

    MPI_Comm comm;
    int rank = 0;
    Mumps_options options;
    Mumps_stats stats;
    DMUMPS_STRUC_C id;
    bool factored = false;
    /// Original column (1-based) of permuted column i; empty = no permutation.
    std::vector<int> col_perm;
    /// BLKPTR of the last analysis by blocks; empty = none.
    std::vector<int> block_ptr;
    /// Order of the factored matrix.
    int order = 0;
};

/**
 * @brief Blocks of consecutive variables with the same pattern, for the
 * analysis by blocks (Mumps_options::block_ptr). Variables i and i + 1 share
 * a block when row i and row i + 1 have the same set of columns and column i
 * and column i + 1 the same set of rows, compared through 64-bit hashes of the
 * sets (one reduction of 2 n values over comm). Entries may be on any rank;
 * duplicates must not occur. A hash collision only merges blocks, which costs
 * fill-in in the factors, not accuracy. Collective.
 * @param n order of the matrix.
 * @param local this rank's entries (1-based).
 * @param comm ranks holding the entries.
 * @return BLKPTR (1-based, number of blocks + 1 entries, last n + 1) on every
 * rank.
 */
std::vector<int> pattern_blocks(int n,
                                Sparse_triplets const& local,
                                MPI_Comm comm);

/**
 * @brief Human-readable message for a MUMPS INFOG(1) error code.
 * @param infog1 INFOG(1) or a status of Mumps_solver::solve.
 * @return the message.
 */
std::string mumps_error_message(int infog1);

/// A named configuration of the MUMPS retry ladder.
struct Mumps_attempt {
    std::string name;       ///< Printed when the attempt fails or succeeds.
    Mumps_options options;  ///< Settings of the attempt.
};

/**
 * @brief Configurations a Newton step tries in order on the same assembled
 * matrix: base; then, if base.retry, distributed input without the analysis
 * by blocks (when base uses blocks), centralized input (when base is
 * distributed), the structural permutation ICNTL(6) = 1 and distributed input
 * without permutation. The retries use full-rank factors and the automatic
 * scaling and memory budget, because they are a recovery path.
 * @param base the configured options.
 * @return the attempts, base first.
 */
std::vector<Mumps_attempt> mumps_retry_ladder(Mumps_options const& base);

/**
 * @brief Options with the internal AMF ordering and sequential analysis (the
 * fallback after GRAPH_TOO_LARGE).
 * @param options the options to change.
 * @return the changed options.
 */
Mumps_options with_internal_ordering(Mumps_options options);

}  // namespace linear_solvers
}  // namespace Kadath

#endif  // KADATH_USE_MUMPS
