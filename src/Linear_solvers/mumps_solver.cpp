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
 * @file mumps_solver.cpp
 * @brief Mumps_solver: MUMPS on distributed or centralized triplets, the
 * column permutation of distributed input, the memory decisions (in core, out
 * of core, refused) and the retry ladder.
 */
#ifdef KADATH_USE_MUMPS

#include "Linear_solvers/mumps_solver.hpp"
#include "Linear_solvers/weighted_matching.hpp"

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>

namespace Kadath {
namespace linear_solvers {

namespace {

constexpr int JOB_INIT = -1;
constexpr int JOB_END = -2;
constexpr int JOB_ANALYSIS = 1;
constexpr int JOB_SOLVE = 3;
constexpr int JOB_FACTOR_SOLVE = 5;

// MUMPS reports large counts as negative numbers of millions.
std::int64_t millions_if_negative(int value) {
    return value >= 0 ? static_cast<std::int64_t>(value)
                      : -static_cast<std::int64_t>(value) * 1000000;
}

bool is_workspace_error(int infog1) {
    return infog1 == -8 || infog1 == -9 || infog1 == -17 || infog1 == -19 ||
           infog1 == -20;
}

// MemAvailable of /proc/meminfo (MB); 0 if it cannot be read (non-Linux
// systems, kernels before 3.14).
long mem_available_mb() {
    std::ifstream meminfo("/proc/meminfo");
    std::string key, unit;
    long value = 0;
    while (meminfo >> key >> value >> unit)
        if (key == "MemAvailable:")
            return value / 1024;
    return 0;
}

// Sum of value over the ranks of comm on this rank's node; ranks_on_node
// receives their number. Collective.
long node_sum(long value, MPI_Comm comm, int& ranks_on_node) {
    MPI_Comm node;
    MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node);
    MPI_Comm_size(node, &ranks_on_node);
    long sum = 0;
    MPI_Allreduce(&value, &sum, 1, MPI_LONG, MPI_SUM, node);
    MPI_Comm_free(&node);
    return sum;
}

// Smallest per-rank share (MB) of MemAvailable over all nodes of comm; 0 if
// MemAvailable is unknown on any node (then nothing is capped). Measured
// while the caller's data is resident, so it is the memory still free for
// MUMPS. Collective.
long node_memory_share_mb(MPI_Comm comm) {
    int ranks_on_node = 1;
    node_sum(0, comm, ranks_on_node);
    long share = mem_available_mb() / ranks_on_node;
    long min_share = 0;
    MPI_Allreduce(&share, &min_share, 1, MPI_LONG, MPI_MIN, comm);
    return min_share;
}

// Memory need of the node that is shortest of memory: every rank passes its
// own need (MB); per node the needs of its ranks are summed and compared with
// 80 % of the node's free memory (MemAvailable, or available_per_rank_mb x
// ranks on the node if > 0). Returns {need, usable} (MB) of the node with the
// largest need / usable ratio, the same on every rank. usable = -1 means
// unknown (MemAvailable unreadable on every node): the factors are then
// assumed to fit, as node_memory_share_mb leaves the budget uncapped.
// Collective.
std::pair<long, long> tightest_node(long local_mb,
                                    long available_per_rank_mb,
                                    MPI_Comm comm) {
    int ranks_on_node = 1;
    long const need = node_sum(local_mb, comm, ranks_on_node);
    long const available_mb = available_per_rank_mb > 0
                                  ? available_per_rank_mb * ranks_on_node
                                  : mem_available_mb();
    long const usable = available_mb > 0 ? static_cast<long>(0.8 * available_mb)
                                         : -1;

    // nodes of unknown memory decide only if no node knows its memory
    struct {
        double ratio;
        int rank;
    } mine{usable >= 0 ? static_cast<double>(need) / std::max(1L, usable) : -1.,
           0},
        worst{};

    MPI_Comm_rank(comm, &mine.rank);
    MPI_Allreduce(&mine, &worst, 1, MPI_DOUBLE_INT, MPI_MAXLOC, comm);
    long values[2] = {need, usable};
    MPI_Bcast(values, 2, MPI_LONG, worst.rank, comm);
    return {values[0], values[1]};
}

// True if a need {need, usable} of tightest_node exceeds the known memory.
bool exceeds(std::pair<long, long> const& need) {
    return need.second >= 0 && need.first > need.second;
}

template <typename T>
MPI_Datatype mpi_type();

template <>
MPI_Datatype mpi_type<int>() {
    return MPI_INT;
}

template <>
MPI_Datatype mpi_type<double>() {
    return MPI_DOUBLE;
}

// Concatenates every rank's local on rank 0 in rank order; counts are
// the per-rank sizes (valid on rank 0). Messages are chunked so the int count
// of MPI is never exceeded.
template <typename T>
void gather_on_root(std::vector<T> const& local,
                    std::vector<std::int64_t> const& counts,
                    std::vector<T>& global,
                    MPI_Comm comm) {
    constexpr std::int64_t chunk = 1 << 28;
    int rank, nproc;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &nproc);

    if (rank != 0) {
        for (std::int64_t offset = 0;
             offset < static_cast<std::int64_t>(local.size());
             offset += chunk) {
            int const len = static_cast<int>(
                std::min<std::int64_t>(chunk, local.size() - offset));
            MPI_Send(local.data() + offset, len, mpi_type<T>(), 0, 0, comm);
        }
        return;
    }

    std::int64_t total = 0;
    for (auto c : counts)
        total += c;
    global.resize(total);
    std::copy(local.begin(), local.end(), global.begin());

    std::int64_t position = counts[0];
    for (int source = 1; source < nproc; ++source) {
        for (std::int64_t offset = 0; offset < counts[source];
             offset += chunk) {
            int const len = static_cast<int>(
                std::min<std::int64_t>(chunk, counts[source] - offset));
            MPI_Recv(global.data() + position + offset,
                     len,
                     mpi_type<T>(),
                     source,
                     0,
                     comm,
                     MPI_STATUS_IGNORE);
        }
        position += counts[source];
    }
}

// Sampling of matching_permutation (see there).
struct Matching_settings {
    int per_column = 16;
    int growth = 0;
    int max_rounds = 8;
    double max_fraction = 0.25;
    // diagnostics: domain of every row and column (may be null)
    std::vector<int> const* row_domains = nullptr;
    std::vector<int> const* col_domains = nullptr;
    // permutation of an earlier factorization (Mumps_options::matching_hint;
    // may be null)
    std::vector<int> const* hint = nullptr;
    // receives the number of sampling rounds (may be null)
    int* rounds = nullptr;
};

// Diagnostics of a failed sampling round (rank 0): the unmatched columns and
// rows of the partial matching (the true deficiency, unlike the columns
// reached by the failed searches), per domain if the domains are known.
void report_unmatched(Matching_state const& state,
                      std::vector<int> const* row_domains,
                      std::vector<int> const* col_domains) {
    int const n = static_cast<int>(state.row_of_col.size());
    // domain -> unmatched columns, columns, unmatched rows, rows
    std::map<int, std::array<int, 4>> per_domain;
    int free_cols = 0, free_rows = 0;
    bool const cols_known = col_domains != nullptr &&
                            static_cast<int>(col_domains->size()) == n;
    bool const rows_known = row_domains != nullptr &&
                            static_cast<int>(row_domains->size()) == n;
    for (int j = 0; j < n; ++j) {
        bool const free = state.row_of_col[j] < 0;
        free_cols += free;
        if (cols_known) {
            auto& d = per_domain[(*col_domains)[j]];
            d[0] += free;
            ++d[1];
        }
    }
    for (int i = 0; i < n; ++i) {
        bool const free = state.col_of_row[i] < 0;
        free_rows += free;
        if (rows_known) {
            auto& d = per_domain[(*row_domains)[i]];
            d[2] += free;
            ++d[3];
        }
    }
    // the three domains with the most unmatched columns and rows
    std::vector<std::pair<int, std::array<int, 4>>> worst(per_domain.begin(),
                                                          per_domain.end());
    std::sort(worst.begin(), worst.end(), [](auto const& a, auto const& b) {
        return a.second[0] + a.second[2] > b.second[0] + b.second[2];
    });
    std::cout << "              unmatched " << free_cols << " columns / "
              << free_rows << " rows";
    int shown = 0;
    for (auto const& [dom, c] : worst) {
        if (shown == 3 || c[0] + c[2] == 0)
            break;
        std::cout << (shown++ == 0 ? ", most in " : ", ") << "d" << dom << " ("
                  << c[0] << " / " << c[2] << ")";
    }
    std::cout << std::endl;
}

// Column permutation for distributed input (the ICNTL(6) maximum-product
// matching, which MUMPS only computes for a matrix centralized on rank 0).
// Only a sample of the entries is gathered on rank 0: of each column, the
// m.per_column largest entries and the m.per_column largest relative to their
// row maxima. If the sample holds no perfect matching, rank 0 reports the
// columns its failed searches reached and those columns send more entries:
// their m.growth next-largest (doubled every round), or all of them if
// growth = 0.
// The matching of the previous round is reused. At most
// m.max_rounds rounds while the gathered entries stay below m.max_fraction of
// the matrix. With m.hint (a permutation of an earlier factorization) the
// entries it matched join the first sample where they are still non-zero.
// Returns, on every rank, the original column (1-based) of permuted column i,
// so that row i holds a large entry on the diagonal; empty if no perfect
// matching was found. Collective.
std::vector<int> matching_permutation(int n,
                                      Sparse_triplets const& local,
                                      Matching_settings const& m,
                                      MPI_Comm comm) {
    int rank, nproc;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &nproc);
    double const start = MPI_Wtime();

    std::vector<double> rowmax(n, 0.), colmax(n, 0.);
    for (std::int64_t k = 0; k < local.size(); ++k) {
        double const a = std::fabs(local.values[k]);
        rowmax[local.rows[k] - 1] = std::max(rowmax[local.rows[k] - 1], a);
        colmax[local.cols[k] - 1] = std::max(colmax[local.cols[k] - 1], a);
    }
    MPI_Allreduce(MPI_IN_PLACE, rowmax.data(), n, MPI_DOUBLE, MPI_MAX, comm);
    MPI_Allreduce(MPI_IN_PLACE, colmax.data(), n, MPI_DOUBLE, MPI_MAX, comm);

    // Local non-zero entries grouped by column; [col_begin[j], col_end[j]) in
    // order.
    std::vector<std::int64_t> order;
    order.reserve(local.size());
    for (std::int64_t k = 0; k < local.size(); ++k)
        if (local.values[k] != 0.)
            order.push_back(k);
    std::sort(order.begin(), order.end(), [&](std::int64_t a, std::int64_t b) {
        return local.cols[a] < local.cols[b];
    });
    std::vector<std::int64_t> col_begin(n, 0), col_end(n, 0);
    for (std::int64_t q = 0; q < static_cast<std::int64_t>(order.size());) {
        int const j = local.cols[order[q]] - 1;
        col_begin[j] = q;
        while (q < static_cast<std::int64_t>(order.size()) &&
               local.cols[order[q]] - 1 == j)
            ++q;
        col_end[j] = q;
    }
    // 1 = selected now, 2 = already sent
    std::vector<char> keep(local.size(), 0);
    auto abs_key = [&](std::int64_t k) {
        return std::fabs(local.values[k]);
    };
    auto row_key = [&](std::int64_t k) {
        return std::fabs(local.values[k]) / rowmax[local.rows[k] - 1];
    };
    // Selects the `count` largest entries (by both keys) among the unsent ones
    // of column j.
    auto select = [&](int j, int count) {
        auto first = order.begin() + col_begin[j],
             last = order.begin() + col_end[j];
        auto unsent = std::partition(first, last, [&](std::int64_t k) {
            return keep[k] == 0;
        });
        for (auto key : {0, 1}) {
            if (unsent - first > count)
                std::nth_element(first,
                                 first + count,
                                 unsent,
                                 [&](std::int64_t a, std::int64_t b) {
                                     return key == 0 ? abs_key(a) > abs_key(b)
                                                     : row_key(a) > row_key(b);
                                 });
            for (auto it = first; it != unsent && it - first < count; ++it)
                keep[*it] = 1;
        }
    };
    for (int j = 0; j < n; ++j)
        if (col_end[j] > col_begin[j])
            select(j, m.per_column);

    // Entries matched by an earlier factorization
    // (Mumps_options::matching_hint): in a Newton iteration the large entries
    // move little between refactorizations, so these usually complete a perfect
    // matching at once.
    if (m.hint != nullptr && static_cast<int>(m.hint->size()) == n) {
        std::vector<int> hinted_row(n, -1);
        for (int i = 0; i < n; ++i) {
            int const j = (*m.hint)[i] - 1;
            if (j >= 0 && j < n)
                hinted_row[j] = i;
        }
        long long present = 0;
        for (int j = 0; j < n; ++j)
            for (std::int64_t q = col_begin[j]; q < col_end[j]; ++q)
                if (local.rows[order[q]] - 1 == hinted_row[j]) {
                    if (keep[order[q]] == 0)
                        keep[order[q]] = 1;
                    ++present;
                    break;
                }
        MPI_Allreduce(MPI_IN_PLACE, &present, 1, MPI_LONG_LONG, MPI_SUM, comm);
        if (rank == 0)
            std::cout << "  matching    hint: " << present << " of " << n
                      << " entries of the last factorization present"
                      << std::endl;
    }

    std::int64_t total_nnz = 0, sent = 0;
    std::int64_t const local_nnz = local.size();
    MPI_Allreduce(&local_nnz, &total_nnz, 1, MPI_INT64_T, MPI_SUM, comm);

    Sparse_triplets global;  // rank 0: everything gathered so far
    Matching_state state;    // rank 0: matching of the previous round
    std::vector<int> perm(n, 0);
    int growth = m.growth;
    for (int round = 0;; ++round) {
        // Send the newly selected entries.
        Sparse_triplets fresh;
        for (std::int64_t k = 0; k < local.size(); ++k)
            if (keep[k] == 1) {
                keep[k] = 2;
                fresh.rows.push_back(local.rows[k]);
                fresh.cols.push_back(local.cols[k]);
                fresh.values.push_back(local.values[k]);
            }
        std::int64_t const fresh_nnz = fresh.size();
        std::vector<std::int64_t> counts(nproc, 0);
        MPI_Gather(&fresh_nnz,
                   1,
                   MPI_INT64_T,
                   counts.data(),
                   1,
                   MPI_INT64_T,
                   0,
                   comm);
        Sparse_triplets received;
        gather_on_root(fresh.rows, counts, received.rows, comm);
        gather_on_root(fresh.cols, counts, received.cols, comm);
        gather_on_root(fresh.values, counts, received.values, comm);
        global.rows.insert(global.rows.end(),
                           received.rows.begin(),
                           received.rows.end());
        global.cols.insert(global.cols.end(),
                           received.cols.begin(),
                           received.cols.end());
        global.values.insert(global.values.end(),
                             received.values.begin(),
                             received.values.end());

        std::vector<int> stuck;
        int found = 0;
        if (rank == 0) {
            sent = global.size();
            std::vector<std::int64_t> ptr(n + 1, 0);
            for (int c : global.cols)
                ++ptr[c];
            for (int j = 0; j < n; ++j)
                ptr[j + 1] += ptr[j];
            std::vector<std::int64_t> next(ptr.begin(), ptr.end() - 1);
            std::vector<int> row(global.size());
            std::vector<double> val(global.size());
            for (std::int64_t k = 0; k < global.size(); ++k) {
                std::int64_t const at = next[global.cols[k] - 1]++;
                row[at] = global.rows[k] - 1;
                val[at] = global.values[k];
            }
            std::vector<int> const row_of_col =
                max_product_matching(n, ptr, row, val, &stuck, &state, &colmax);
            found = row_of_col.empty() ? 0 : 1;
            auto const f = std::cout.flags();
            std::streamsize const prec = std::cout.precision();
            std::cout << "  matching    round " << round << ": " << std::fixed
                      << std::setprecision(2) << std::setw(6)
                      << 100. * sent / std::max<std::int64_t>(1, total_nnz)
                      << " % of the entries, "
                      << (found ? std::string("perfect")
                                : std::to_string(stuck.size()) +
                                      " columns in failed searches")
                      << " (" << std::setprecision(1) << MPI_Wtime() - start
                      << " s)" << std::endl;
            std::cout.flags(f);
            std::cout.precision(prec);
            if (found)
                for (int j = 0; j < n; ++j)
                    perm[row_of_col[j]] = j + 1;
            else
                report_unmatched(state, m.row_domains, m.col_domains);
        }
        MPI_Bcast(&found, 1, MPI_INT, 0, comm);
        if (m.rounds != nullptr)
            *m.rounds = round + 1;
        if (found) {
            MPI_Bcast(perm.data(), n, MPI_INT, 0, comm);
            return perm;
        }
        MPI_Bcast(&sent, 1, MPI_INT64_T, 0, comm);
        int stuck_n = static_cast<int>(stuck.size());
        MPI_Bcast(&stuck_n, 1, MPI_INT, 0, comm);
        // The fraction cap protects rank 0's memory; below SMALL_MATRIX entries
        // the gather costs nothing.
        constexpr std::int64_t SMALL_MATRIX = 10000000;
        if (round + 1 >= m.max_rounds || stuck_n == 0 ||
            (total_nnz > SMALL_MATRIX && sent >= m.max_fraction * total_nnz))
            return {};
        stuck.resize(stuck_n);
        MPI_Bcast(stuck.data(), stuck_n, MPI_INT, 0, comm);
        for (int j : stuck) {
            if (col_end[j] == col_begin[j])
                continue;
            if (growth > 0)
                select(j, growth);
            else
                for (std::int64_t q = col_begin[j]; q < col_end[j]; ++q)
                    if (keep[order[q]] == 0)
                        keep[order[q]] = 1;
        }
        if (growth > 0)
            growth *= 2;
    }
}

}  // namespace

Mumps_solver::Mumps_solver(MPI_Comm communicator, Mumps_options const& settings)
    : comm(communicator), options(settings) {
    MPI_Comm_rank(comm, &rank);
    id = DMUMPS_STRUC_C{};
    id.comm_fortran = static_cast<MUMPS_INT>(MPI_Comm_c2f(comm));
    id.par = 1;  // the host also works
    id.sym = 0;  // unsymmetric
    run(JOB_INIT);
    if (infog(1) < 0)
        throw std::runtime_error("MUMPS initialization failed: " +
                                 mumps_error_message(infog(1)));

    bool const talk = options.verbosity > 0;
    set_icntl(1, talk ? 6 : -1);
    set_icntl(2, options.verbosity > 2 ? 6 : -1);
    set_icntl(3, options.verbosity > 1 ? 6 : -1);
    set_icntl(4, options.verbosity);
}

Mumps_solver::~Mumps_solver() {
    int finalized = 0;
    MPI_Finalized(&finalized);
    // JOB = -2 communicates; after MPI_Finalize the process exit releases the
    // memory
    if (!finalized)
        run(JOB_END);
}

void Mumps_solver::run(int job) {
    id.job = job;
    dmumps_c(&id);
}

int Mumps_solver::solve(int n,
                        Sparse_triplets& local,
                        std::vector<double>& rhs_solution) {
    int nproc;
    MPI_Comm_size(comm, &nproc);
    stats = Mumps_stats{};
    factored = false;

    if (static_cast<int>(rhs_solution.size()) != n)
        throw std::invalid_argument(
            "Mumps_solver::solve: rhs size differs from the matrix order");

    // b as given on rank 0, kept on every rank for the residual check of the
    // solution.
    std::vector<double> b = rhs_solution;
    MPI_Bcast(b.data(), n, MPI_DOUBLE, 0, comm);

    std::int64_t const local_nnz = local.size();
    std::vector<std::int64_t> counts(nproc, 0);
    MPI_Gather(&local_nnz,
               1,
               MPI_INT64_T,
               counts.data(),
               1,
               MPI_INT64_T,
               0,
               comm);
    MPI_Allreduce(&local_nnz, &stats.nnz, 1, MPI_INT64_T, MPI_SUM, comm);

    // Distributed input: MUMPS cannot compute the ICNTL(6) column permutation,
    // so it is computed here and applied to the local columns; the solution is
    // permuted back below.
    col_perm.clear();
    if (!options.centralized && options.matching_entries > 0) {
        double const start = MPI_Wtime();
        Matching_settings settings;
        settings.per_column = options.matching_entries;
        settings.growth = options.matching_growth;
        settings.max_rounds = options.matching_growth > 0 ? 16 : 8;
        // With growth there is no fraction cap: continuing never needs more
        // memory on rank 0 than the fallback (gather everything for MUMPS),
        // and the doubling bounds the rounds.
        settings.max_fraction = options.matching_growth > 0 ? 1.0 : 0.25;
        settings.row_domains = &options.row_domains;
        settings.col_domains = &options.col_domains;
        settings.hint = &options.matching_hint;
        settings.rounds = &stats.matching_rounds;
        col_perm = matching_permutation(n, local, settings, comm);
        stats.time_matching = MPI_Wtime() - start;
        if (col_perm.empty())
            return NO_MATCHING;
        std::vector<int> inv(n);
        for (int i = 0; i < n; ++i)
            inv[col_perm[i] - 1] = i + 1;
        for (auto& c : local.cols)
            c = inv[c - 1];
    }

    // the caller's triplets keep their original columns on every exit path
    struct Restore_columns {
        std::vector<int> const& perm;
        Sparse_triplets& t;
        bool done = false;

        ~Restore_columns() {
            if (!done && !perm.empty())
                for (auto& c : t.cols)
                    c = perm[c - 1];
        }
    } restore_columns{col_perm, local};

    id.n = n;
    Sparse_triplets global;
    if (options.centralized) {
        double const start = MPI_Wtime();
        gather_on_root(local.rows, counts, global.rows, comm);
        gather_on_root(local.cols, counts, global.cols, comm);
        gather_on_root(local.values, counts, global.values, comm);
        stats.time_gather = MPI_Wtime() - start;

        set_icntl(5, 0);
        set_icntl(18, 0);
        set_icntl(6, options.permutation);
        if (rank == 0) {
            id.nnz = global.size();
            id.irn = global.rows.data();
            id.jcn = global.cols.data();
            id.a = global.values.data();
        }
    } else {
        set_icntl(5, 0);
        set_icntl(18, 3);
        id.nnz_loc = local_nnz;
        id.irn_loc = local.rows.data();
        id.jcn_loc = local.cols.data();
        id.a_loc = local.values.data();
    }

    set_icntl(8,
              options.scaling >= 0 ? options.scaling
                                   : (options.centralized ? 0 : 77));
    // MUMPS's parallel analysis fails on graphs above 2^31 entries even with
    // 64-bit ParMETIS/PT-Scotch (ParMETIS: abort in Intel MPI; PT-Scotch: heap
    // corruption after the ordering; test_ordering_large), while the sequential
    // METIS ordering handles them. The graph of A + A^T has at most 2 nnz
    // entries.
    bool const graph_fits_parallel = 2 * stats.nnz <
                                     std::numeric_limits<std::int32_t>::max();
    if (options.parallel_analysis && options.ordering == 5 &&
        n >= options.parallel_analysis_min_n && graph_fits_parallel) {
        set_icntl(28, 2);
        set_icntl(29, options.parallel_ordering);
    } else {
        set_icntl(28, 1);
        set_icntl(7, options.ordering);
    }

    // Analysis by blocks: given, or found from the pattern after the column
    // permutation (distributed input only, where MUMPS applies no permutation
    // of its own). Without any compression (n blocks) it is left off.
    block_ptr = options.block_ptr;
    if (block_ptr.empty() && static_cast<int>(options.row_groups.size()) == n &&
        !options.centralized) {
        block_ptr = {1};
        for (int i = 1; i < n; ++i)
            if (options.row_groups[i] != options.row_groups[i - 1] ||
                (options.max_block > 0 &&
                 i + 1 - block_ptr.back() >= options.max_block))
                block_ptr.push_back(i + 1);
        block_ptr.push_back(n + 1);
        if (static_cast<int>(block_ptr.size()) == n + 1)
            block_ptr.clear();
    }
    if (block_ptr.empty() && options.auto_blocks && !options.centralized) {
        double const start = MPI_Wtime();
        block_ptr = pattern_blocks(n, local, comm);
        stats.time_blocks = MPI_Wtime() - start;
        if (static_cast<int>(block_ptr.size()) == n + 1)
            block_ptr.clear();
    }
    bool const blocks = !block_ptr.empty() && block_ptr.front() == 1 &&
                        block_ptr.back() == n + 1;
    stats.blocks = blocks ? static_cast<int>(block_ptr.size()) - 1 : 0;
    set_icntl(15, blocks ? 1 : 0);
    if (blocks && rank == 0) {
        id.nblk = stats.blocks;
        id.blkptr = block_ptr.data();
        id.blkvar = nullptr;  // blocks of consecutive variables
    }

    set_icntl(20, 0);  // dense centralized right-hand side
    set_icntl(21, 0);  // centralized solution, overwrites rhs on the host
    id.nrhs = 1;
    id.lrhs = n;
    if (rank == 0)
        id.rhs = rhs_solution.data();
    set_icntl(16, 1);  // one OpenMP thread per MPI rank
    id.cntl[1 - 1] = options.pivot_threshold;
    // Up to 3 steps of iterative refinement with the factors (stops when
    // converged): a safeguard for Jacobians with many delayed pivots, at the
    // cost of a few solves.
    set_icntl(10, 3);
    // ICNTL(14) before the analysis: its memory estimates (INFO(15), INFO(17),
    // INFOG(16), INFOG(26)), which size ICNTL(23) below, assume the
    // relaxation of the analysis (MUMPS 5.9 user guide Sec. 6.1, ICNTL(23)).
    set_icntl(14, options.mem_relax_percent);
    bool ooc = options.out_of_core == Out_of_core::ALWAYS;
    std::string ooc_dir = options.ooc_dir;
    if (ooc_dir.empty()) {
        char const* tmpdir = std::getenv("TMPDIR");
        ooc_dir = tmpdir != nullptr && tmpdir[0] != 0 ? tmpdir : "/tmp";
    }
    std::snprintf(id.ooc_tmpdir, sizeof id.ooc_tmpdir, "%s", ooc_dir.c_str());
    std::snprintf(id.ooc_prefix, sizeof id.ooc_prefix, "kadath_mumps");

    double start = MPI_Wtime();
    run(JOB_ANALYSIS);
    stats.time_analysis = MPI_Wtime() - start;
    if (infog(1) < 0)
        return infog(1);
    stats.estimated_factor_entries = millions_if_negative(infog(20));

    // ICNTL(23): the same explicit working-memory budget on every rank. A rank
    // whose analysis estimate is tiny can receive delayed pivots during
    // factorization; a percentage relaxation (ICNTL(14)) of a tiny estimate
    // stays too small (INFOG(1) = -9), a budget from the largest estimate does
    // not.
    long const share_mb = options.available_mem_mb > 0
                              ? options.available_mem_mb
                              : node_memory_share_mb(comm);
    long const cap_mb = share_mb > 0 ? static_cast<long>(0.8 * share_mb)
                                     : LONG_MAX;
    // Largest per-rank estimate of a mode: INFOG(16) in core, INFOG(26) out of
    // core; a low estimate only costs a retry. INFOG values are global,
    // share_mb is the minimum over the nodes: every rank takes the same
    // decisions.
    auto estimate_for = [&](bool out_of_core) -> long {
        return std::max(1, infog(out_of_core ? 26 : 16));
    };
    // In core or out of core: per node, the sum of every rank's own estimate
    // (INFO(15) in core, INFO(17) out of core) against 80 % of the node's
    // free memory. The node shortest of memory decides.
    auto const in_core = tightest_node(std::max(1, id.info[15 - 1]),
                                       options.available_mem_mb,
                                       comm);
    // Out of core: the factorization still holds the active fronts in memory
    // (INFO(17) per rank).
    auto const out_of_core = tightest_node(std::max(1, id.info[17 - 1]),
                                           options.available_mem_mb,
                                           comm);
    // the need that decides INSUFFICIENT_MEMORY (in core when out of core is
    // never used, otherwise out of core) and the memory it is compared with
    bool const ooc_allowed = options.out_of_core != Out_of_core::NEVER;
    stats.deciding_need_mb = ooc_allowed ? out_of_core.first : in_core.first;
    stats.usable_mb = ooc_allowed ? out_of_core.second : in_core.second;
    // Refuses the factorization: out of core disabled (KADATH_MUMPS_OOC=off;
    // the in-core need decides) or, with out_of_core_tried, too large out of
    // core as well (the out-of-core need decides).
    auto insufficient_memory = [&](bool out_of_core_tried) {
        auto const& deciding = out_of_core_tried ? out_of_core : in_core;
        if (rank == 0) {
            std::cout << "MUMPS: INSUFFICIENT MEMORY: the factorization needs "
                         "about "
                      << in_core.first << " MB in core";
            if (out_of_core_tried)
                std::cout << " and " << out_of_core.first << " MB out of core";
            std::cout << " on the fullest node (sum over its ranks), "
                      << deciding.second
                      << " MB are available there (80 % of its free memory). ";
            if (out_of_core_tried)
                std::cout << "Use more memory per rank (fewer ranks per node) "
                             "or a smaller system.";
            else
                std::cout << "Out-of-core is disabled (KADATH_MUMPS_OOC=off). "
                             "Use more nodes or fewer ranks per node, or "
                             "KADATH_MUMPS_OOC=auto to write the factors to "
                             "disk.";
            std::cout << std::endl;
        }
        stats.mem_budget_mb = deciding.first;
        return INSUFFICIENT_MEMORY;
    };
    auto announce_out_of_core = [&](std::string const& reason) {
        if (rank == 0)
            std::cout << "MUMPS: OUT-OF-CORE: insufficient memory for in-core "
                         "factors ("
                      << reason << "): the factors are written to disk in "
                      << ooc_dir
                      << " and read back by every solve, which is slower. "
                         "Out-of-core need "
                      << out_of_core.first << " MB on the fullest node, "
                      << out_of_core.second << " MB available"
                      << (exceeds(out_of_core)
                              ? " (still above the available memory)"
                              : "")
                      << ". KADATH_MUMPS_OOC=off stops instead." << std::endl;
    };
    static bool unknown_reported = false;
    if (in_core.second < 0 && rank == 0 && !unknown_reported) {
        unknown_reported = true;
        std::cout << "MUMPS: the free node memory is unknown (no MemAvailable "
                     "in /proc/meminfo): the factors are assumed to fit"
                  << std::endl;
    }
    if (!ooc && exceeds(in_core)) {
        if (options.out_of_core == Out_of_core::NEVER)
            return insufficient_memory(false);
        // auto: out of core only if it fits, otherwise the factorization would
        // be killed for lack of memory. An explicit workspace (max_mem_mb) is
        // the caller's decision.
        if (exceeds(out_of_core) && options.max_mem_mb <= 0)
            return insufficient_memory(true);
        ooc = true;
        announce_out_of_core("in-core need " + std::to_string(in_core.first) +
                             " MB on the fullest node, " +
                             std::to_string(in_core.second) + " MB available");
    }
    set_icntl(22, ooc ? 1 : 0);
    stats.out_of_core = ooc;
    long estimate_mb = estimate_for(ooc);
    // about 1.25 x the estimate, so that delayed pivots fit (see max_mem_mb)
    long budget_mb = options.max_mem_mb > 0
                         ? options.max_mem_mb
                         : estimate_mb + estimate_mb / 4 + 64;
    // the cap limits only the margin, never below the estimate itself
    if (options.max_mem_mb <= 0)
        budget_mb = std::max(estimate_mb, std::min(budget_mb, cap_mb));

    int mem_relax = options.mem_relax_percent;
    start = MPI_Wtime();
    for (int attempt = 0;; ++attempt) {
        set_icntl(14, mem_relax);
        set_icntl(23, static_cast<int>(std::min<long>(budget_mb, INT_MAX)));
        run(JOB_FACTOR_SOLVE);
        if (!is_workspace_error(infog(1)))
            break;
        long const next_mb =
            std::max(budget_mb, std::min(2 * budget_mb, cap_mb));
        bool const at_cap = options.max_mem_mb <= 0 && next_mb <= budget_mb;
        if (at_cap && !ooc && options.out_of_core == Out_of_core::AUTO) {
            // In core does not fit even at the memory limit (e.g. delayed
            // pivots): continue out of core.
            ooc = true;
            announce_out_of_core(
                "workspace error INFOG(1) = " + std::to_string(infog(1)) +
                " at " + std::to_string(budget_mb) + " MB per rank");
            set_icntl(22, 1);
            stats.out_of_core = true;
            estimate_mb = estimate_for(true);
            budget_mb =
                std::max(estimate_mb,
                         std::min(estimate_mb + estimate_mb / 4 + 64, cap_mb));
            // a fresh set of retries out of core (switched only once)
            attempt = -1;
            continue;
        }
        if (attempt >= options.max_mem_retries) {
            if (at_cap && !ooc && options.out_of_core == Out_of_core::NEVER) {
                stats.time_factor_solve = MPI_Wtime() - start;
                return insufficient_memory(false);
            }
            break;
        }
        if (rank == 0)
            std::cout << "MUMPS: workspace too small (INFOG(1)=" << infog(1)
                      << ") with ICNTL(23)=" << budget_mb
                      << " MB, retrying with ICNTL(23)=" << next_mb
                      << " MB, ICNTL(14)=" << 2 * mem_relax << std::endl;
        if (next_mb <= budget_mb && rank == 0)
            std::cout << "MUMPS: memory budget already at 80 % of the free "
                         "node memory per rank"
                      << std::endl;
        budget_mb = next_mb;
        mem_relax *= 2;
    }
    stats.time_factor_solve = MPI_Wtime() - start;
    stats.mem_budget_mb = budget_mb;
    stats.off_diagonal_pivots = infog(12);
    stats.delayed_pivots = infog(13);
    if (infog(1) < 0)
        return infog(1);

    stats.factor_entries = millions_if_negative(infog(29));
    stats.factor_flops = id.rinfog[3 - 1];
    stats.peak_mem_mb_max = infog(21);
    stats.peak_mem_mb_total = infog(22);

    MPI_Bcast(rhs_solution.data(), n, MPI_DOUBLE, 0, comm);
    // y of the column-permuted system -> x; the caller's columns are restored
    if (!col_perm.empty()) {
        std::vector<double> x(n);
        for (int i = 0; i < n; ++i)
            x[col_perm[i] - 1] = rhs_solution[i];
        rhs_solution.swap(x);
        for (auto& c : local.cols)
            c = col_perm[c - 1];
        restore_columns.done = true;
    }

    // Residual check with the entries as given (MUMPS does not modify them):
    // every rank multiplies its own.
    std::vector<double> local_ax(n, 0.), ax(n, 0.);
    for (std::int64_t k = 0; k < local_nnz; ++k)
        local_ax[local.rows[k] - 1] += local.values[k] *
                                       rhs_solution[local.cols[k] - 1];
    MPI_Allreduce(local_ax.data(), ax.data(), n, MPI_DOUBLE, MPI_SUM, comm);
    double diff = 0., scale = 0.;
    for (int i = 0; i < n; ++i) {
        diff = std::max(diff, std::fabs(ax[i] - b[i]));
        scale = std::max(scale, std::fabs(b[i]));
    }
    stats.relative_residual = scale > 0. ? diff / scale : diff;

    // The matrix arrays are the caller's or local to this call; JOB=3 only
    // needs the factors.
    id.irn = id.jcn = id.irn_loc = id.jcn_loc = nullptr;
    id.a = id.a_loc = id.rhs = nullptr;
    if (!(stats.relative_residual <= options.residual_tolerance))
        return INACCURATE_SOLUTION;
    factored = true;
    order = n;
    return 0;
}

int Mumps_solver::solve_factored(std::vector<double>& rhs_solution) {
    if (!factored || static_cast<int>(rhs_solution.size()) != order)
        return -1;
    set_icntl(20, 0);
    set_icntl(21, 0);
    set_icntl(10, 0);  // no refinement: the matrix is not kept for JOB=3
    id.nrhs = 1;
    id.lrhs = order;
    id.rhs = rank == 0 ? rhs_solution.data() : nullptr;
    run(JOB_SOLVE);
    id.rhs = nullptr;
    if (infog(1) < 0)
        return infog(1);
    MPI_Bcast(rhs_solution.data(), order, MPI_DOUBLE, 0, comm);
    if (!col_perm.empty()) {
        std::vector<double> x(order);
        for (int i = 0; i < order; ++i)
            x[col_perm[i] - 1] = rhs_solution[i];
        rhs_solution.swap(x);
    }
    return 0;
}

std::vector<int> pattern_blocks(int n,
                                Sparse_triplets const& local,
                                MPI_Comm comm) {
    // Sums of a mixed hash over the set are independent of the order and of the
    // rank holding each entry.
    auto mix = [](std::uint64_t z) {
        z = (z + 0x9E3779B97F4A7C15ull) * 0xBF58476D1CE4E5B9ull;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        return z ^ (z >> 31);
    };
    std::size_t const size = static_cast<std::size_t>(n);
    std::vector<std::uint64_t> local_hash(2 * size, 0), hash(2 * size, 0);
    for (std::int64_t k = 0; k < local.size(); ++k) {
        local_hash[local.rows[k] - 1] +=
            mix(static_cast<std::uint64_t>(local.cols[k]));
        local_hash[size + local.cols[k] - 1] +=
            mix(static_cast<std::uint64_t>(local.rows[k]));
    }
    MPI_Allreduce(local_hash.data(),
                  hash.data(),
                  static_cast<int>(2 * size),
                  MPI_UINT64_T,
                  MPI_SUM,
                  comm);
    std::vector<int> ptr = {1};
    for (std::size_t i = 1; i < size; ++i)
        if (hash[i] != hash[i - 1] || hash[size + i] != hash[size + i - 1])
            ptr.push_back(static_cast<int>(i) + 1);
    ptr.push_back(n + 1);
    return ptr;
}

std::vector<Mumps_attempt> mumps_retry_ladder(Mumps_options const& base) {
    std::vector<Mumps_attempt> ladder = {{"configured options", base}};
    if (!base.retry)
        return ladder;
    if (!base.centralized && (base.auto_blocks || !base.block_ptr.empty() ||
                              !base.row_groups.empty())) {
        // The analysis by blocks runs without MUMPS's scaling; the same input
        // with the full analysis comes first.
        Mumps_options full = base;
        full.auto_blocks = false;
        full.block_ptr.clear();
        full.row_groups.clear();
        ladder.push_back(
            {"distributed input without analysis by blocks", full});
    }
    Mumps_options recovery = base;
    recovery.auto_blocks = false;
    recovery.block_ptr.clear();
    recovery.row_groups.clear();
    recovery.scaling = -1;
    recovery.max_mem_mb = 0;
    recovery.max_mem_retries = Mumps_options{}.max_mem_retries;

    // MUMPS's own permutation on the gathered matrix
    if (!base.centralized) {
        Mumps_options centralized = recovery;
        centralized.centralized = true;
        ladder.push_back({"centralized input", centralized});
    }

    Mumps_options structural = recovery;
    structural.centralized = true;
    structural.permutation = 1;
    ladder.push_back({"structural permutation ICNTL(6)=1", structural});

    Mumps_options distributed = recovery;
    distributed.centralized = false;
    // no gather at all; large fill-in, but it can still succeed
    distributed.matching_entries = 0;
    ladder.push_back({"distributed input without permutation", distributed});
    return ladder;
}

Mumps_options with_internal_ordering(Mumps_options options) {
    options.ordering = 2;  // AMF
    options.parallel_analysis = false;
    return options;
}

std::string mumps_error_message(int infog1) {
    switch (infog1) {
        case -5:
        case -13:
            return "memory allocation failed (" + std::to_string(infog1) + ")";
        case -6:
            return "matrix is structurally singular (-6)";
        case INSUFFICIENT_MEMORY:
            return "insufficient memory: the factors fit neither in core nor "
                   "(unless KADATH_MUMPS_OOC=off) out of core";
        case GRAPH_TOO_LARGE:
            return "graph too large for the 32-bit METIS/ParMETIS ordering "
                   "(-51)";
        case -8:
        case -9:
        case -17:
        case -20:
            return "workspace too small even after retries (" +
                   std::to_string(infog1) + "): run on more nodes";
        case -10:
            return "matrix is numerically singular (-10)";
        case NO_MATCHING:
            return "no perfect matching for the column permutation "
                   "(structurally singular pattern)";
        case INACCURATE_SOLUTION:
            return "MUMPS reported success but the solution fails the residual "
                   "check (max|Ax-b|/max|b| too large)";
        case -19:
            return "memory budget too small even after retries (-19): run on "
                   "more nodes";
        default:
            return "MUMPS error INFOG(1)=" + std::to_string(infog1) +
                   " (see MUMPS user guide, section 8)";
    }
}

}  // namespace linear_solvers
}  // namespace Kadath

#endif  // KADATH_USE_MUMPS
