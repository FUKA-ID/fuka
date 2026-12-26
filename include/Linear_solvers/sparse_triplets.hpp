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
 * @file sparse_triplets.hpp
 * @brief Sparse Jacobian entries in coordinate form and their 1-D
 * block-cyclic column distribution.
 */
#pragma once
#include <algorithm>
#include <cstdint>
#include <vector>

#include "array.hpp"

namespace Kadath {
namespace linear_solvers {

/// Locally owned entries of a sparse matrix in 1-based coordinate (COO)
/// format, as MUMPS expects.
struct Sparse_triplets {
    std::vector<int> rows;       ///< Row of every entry (1-based).
    std::vector<int> cols;       ///< Column of every entry (1-based).
    std::vector<double> values;  ///< Value of every entry.

    /// @return the number of entries.
    std::int64_t size() const {
        return static_cast<std::int64_t>(values.size());
    }
};

/**
 * @brief Appends the entries of a Jacobian column, dropping exact zeros (the
 * structural zeros left by System_of_eqs::do_col_J for equations outside the
 * perturbed domain).
 * @param column the column.
 * @param global_col its index (0-based).
 * @param triplets receives the entries.
 */
inline void append_column(Array<double> const& column,
                          int global_col,
                          Sparse_triplets& triplets) {
    int const nrows = column.get_size(0);
    for (int i = 0; i < nrows; ++i) {
        double const value = column(i);
        if (value != 0.) {
            triplets.rows.push_back(i + 1);
            triplets.cols.push_back(global_col + 1);
            triplets.values.push_back(value);
        }
    }
}

/**
 * @brief Largest |value| per row and per column of the local entries; the
 * caller reduces the row maxima across ranks (columns are never split across
 * ranks).
 * @param triplets the local entries.
 * @param n order of the matrix.
 * @param row_max receives the row maxima (0-based, length n).
 * @param col_max receives the column maxima (0-based, length n).
 */
inline void local_row_column_max(Sparse_triplets const& triplets,
                                 int n,
                                 std::vector<double>& row_max,
                                 std::vector<double>& col_max) {
    row_max.assign(n, 0.);
    col_max.assign(n, 0.);
    for (std::int64_t k = 0; k < triplets.size(); ++k) {
        double const a = triplets.values[k] < 0. ? -triplets.values[k]
                                                 : triplets.values[k];
        double& r = row_max[triplets.rows[k] - 1];
        double& c = col_max[triplets.cols[k] - 1];
        r = std::max(r, a);
        c = std::max(c, a);
    }
}

/**
 * @brief Removes entries negligible in both directions: |a_ij| <= tolerance *
 * max_k |a_ik| and |a_ij| <= tolerance * max_k |a_kj|. The matrix changes:
 * the Newton solvers drop only round-off this way, and preconditioners more.
 * @param triplets the entries; the negligible ones are removed.
 * @param row_max largest |entry| of every row (global).
 * @param col_max largest |entry| of every column.
 * @param tolerance relative threshold.
 * @return number of entries removed.
 */
inline std::int64_t drop_negligible(Sparse_triplets& triplets,
                                    std::vector<double> const& row_max,
                                    std::vector<double> const& col_max,
                                    double tolerance) {
    std::int64_t kept = 0;
    std::int64_t const total = triplets.size();
    for (std::int64_t k = 0; k < total; ++k) {
        double const a = triplets.values[k] < 0. ? -triplets.values[k]
                                                 : triplets.values[k];
        if (a <= tolerance * row_max[triplets.rows[k] - 1] &&
            a <= tolerance * col_max[triplets.cols[k] - 1])
            continue;
        triplets.rows[kept] = triplets.rows[k];
        triplets.cols[kept] = triplets.cols[k];
        triplets.values[kept] = triplets.values[k];
        ++kept;
    }
    triplets.rows.resize(kept);
    triplets.cols.resize(kept);
    triplets.values.resize(kept);
    triplets.rows.shrink_to_fit();
    triplets.cols.shrink_to_fit();
    triplets.values.shrink_to_fit();
    return total - kept;
}

/**
 * @brief Block size of the column distribution of the dense ScaLAPACK
 * Newton solve: 256, halved while the ranks would get more rows than there
 * are.
 * @param m number of rows.
 * @param nproc number of ranks.
 * @return the block size, at least 1.
 */
inline int scalapack_block_size(int m, int nproc) {
    int bsize = 256;
    while (bsize > 1 && nproc * bsize > m)
        bsize /= 2;
    return bsize;
}

/**
 * @brief Columns owned by a rank in a 1-D block-cyclic distribution; matches
 * ScaLAPACK numroc / indxl2g on a 1 x nproc process grid.
 * @param n number of columns.
 * @param bsize block size.
 * @param rank the rank.
 * @param nproc number of ranks.
 * @return the 0-based global columns of rank, in increasing order.
 */
inline std::vector<int> block_cyclic_columns(int n,
                                             int bsize,
                                             int rank,
                                             int nproc) {
    std::vector<int> cols;
    for (int start = rank * bsize; start < n; start += nproc * bsize)
        for (int j = start; j < std::min(start + bsize, n); ++j)
            cols.push_back(j);
    return cols;
}

}  // namespace linear_solvers
}  // namespace Kadath
