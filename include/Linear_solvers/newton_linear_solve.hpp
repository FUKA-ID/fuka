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
 * @file newton_linear_solve.hpp
 * @brief Linear solvers of the Newton-Raphson update of
 * System_of_eqs::do_newton: dense ScaLAPACK, sparse MUMPS
 * and Newton-Krylov. Design, options, measurements and references:
 * include/Linear_solvers/newton_solvers_theory.md.
 *
 * @section newton_env Environment variables
 * Every setting of the Newton linear solvers is read from the environment on
 * rank 0 and broadcast, so all ranks agree. KADATH_LINSOLVE is read at every
 * Newton step, the others once per process.
 * - KADATH_LINSOLVE = krylov | mumps | scalapack: the solver (Newton_backend).
 *   Default krylov when Kadath is built with MUMPS, scalapack otherwise.
 * - KADATH_MUMPS_INPUT = distributed (default) | centralized: distributed
 *   input with the column permutation computed by Mumps_solver
 *   (Mumps_options::matching_entries), or the matrix gathered on rank 0 so
 *   that MUMPS computes the permutation itself (more memory on rank 0).
 * - KADATH_MUMPS_OOC = auto (default) | off | on: out-of-core factors
 *   (Out_of_core). auto writes the factors to disk only when they do not fit
 *   in memory and says so in the log; off stops with Insufficient_memory
 *   instead; on always uses the disk.
 * - KADATH_MUMPS_OOC_DIR = directory of the out-of-core files (default
 *   $TMPDIR, else /tmp).
 * - KADATH_MUMPS_BLOCKS = equations[:max] (default equations:8) | pattern |
 *   off: MUMPS analysis by blocks with distributed input. equations: blocks of
 *   at most max consecutive rows of one residual component in one domain
 *   (Mumps_options::row_groups, max_block; 0 = whole runs); pattern: blocks of
 *   consecutive equations with identical patterns (auto_blocks); off: analysis
 *   of the full graph.
 *
 * An unknown value throws std::invalid_argument on every rank.
 *
 * @section newton_errors Errors
 * Failures a caller can recover from throw on every rank: Insufficient_memory
 * (the system is too large for the nodes), std::runtime_error (a non-finite
 * residual, see System_of_eqs::check_rank_consistency, or a sparse solve that
 * failed with every configuration of mumps_retry_ladder) and
 * std::invalid_argument (a bad environment setting). The run stops (abort)
 * only where it cannot continue: a residual that differs between ranks
 * (MPI_Abort) and the legacy checks (a singular Jacobian on the dense path,
 * a number of equations different from the number of unknowns).
 */
#pragma once

#include <stdexcept>
#include <string>

#include "system_of_eqs.hpp"

namespace Kadath {
namespace linear_solvers {

/// Linear solver of the Newton-Raphson update (KADATH_LINSOLVE).
enum class Newton_backend {
    /// Dense LU with ScaLAPACK (default without MUMPS); memory grows as n^2.
    SCALAPACK,
    /// Exact sparse Newton step with MUMPS every iteration.
    MUMPS,
    /// GMRES on the matrix-free J v, preconditioned by MUMPS factors of an
    /// earlier Jacobian (default with MUMPS).
    KRYLOV
};

/// Thrown on every rank by the sparse Newton solvers when the factors fit in
/// memory neither in core nor out of core: the system is too large for the
/// nodes. A caller that can do with a smaller system (e.g. adaptive
/// refinement) catches it.
struct Insufficient_memory : std::runtime_error {
    using std::runtime_error::runtime_error;
};

/**
 * @brief Backend from KADATH_LINSOLVE; read on rank 0 and broadcast.
 * Collective.
 * @return the backend; GAUSS_NEWTON steps always use SCALAPACK.
 * @throws std::invalid_argument (every rank) if the value is not a backend of
 * this build.
 */
Newton_backend newton_backend_from_env();

/**
 * @brief Newton update dx = J^{-1} second with the dense ScaLAPACK solver.
 * Collective. A singular Jacobian stops the run.
 * @param syst the system; its Jacobian columns are computed here.
 * @param second residual from System_of_eqs::sec_member(), after
 * vars_to_terms().
 * @param solver NEWTON_RAPHSON or GAUSS_NEWTON (normal equations).
 * @return the full dx on every rank.
 */
Array<double> newton_update_scalapack(System_of_eqs& syst,
                                      Array<double> const& second,
                                      System_of_eqs::SOLVER solver);

/// Memory of the last MUMPS analysis of the Newton solvers (factorized or
/// refused), MB on the fullest node. Only analyses with a known free memory
/// are recorded.
struct Mumps_memory {
    /// Mumps_stats::deciding_need_mb: the need that decides
    /// Insufficient_memory.
    long need_mb = 0;
    /// Mumps_stats::usable_mb: the memory that need is compared with.
    long usable_mb = 0;
    /// Analyses recorded so far (0: none, e.g. ScaLAPACK runs, a build
    /// without MUMPS or a system without MemAvailable).
    int count = 0;
};

/**
 * @brief Memory of the last MUMPS analysis. Defined in every parallel build:
 * without MUMPS the record stays zero.
 * @return the record, the same on every rank.
 */
Mumps_memory const& last_mumps_memory();

#ifdef KADATH_USE_MUMPS
/**
 * @brief Newton update dx = J^{-1} second with a sparse Jacobian and MUMPS.
 * Requires as many equations as unknowns. Collective.
 * @param syst the system; its Jacobian columns are computed here.
 * @param second residual from System_of_eqs::sec_member(), after
 * vars_to_terms().
 * @param status_out if null, a failure of every configuration of the retry
 * ladder throws; otherwise it receives 0 or the last status (INFOG(1) or a
 * Mumps_solver status) and a zero update is returned on failure.
 * @return the full dx on every rank.
 * @throws Insufficient_memory (every rank) if status_out is null and the
 * factors fit in memory neither in core nor out of core.
 * @throws std::runtime_error (every rank) if status_out is null and every
 * other configuration failed; rank 0 prints "Jacobian is singular!" when
 * MUMPS found the Jacobian singular (INFOG(1) = -6 or -10).
 * @throws std::invalid_argument (every rank) for an unknown value of
 * KADATH_MUMPS_INPUT, KADATH_MUMPS_OOC or KADATH_MUMPS_BLOCKS.
 */
Array<double> newton_update_mumps(System_of_eqs& syst,
                                  Array<double> const& second,
                                  int* status_out = nullptr);

/// Counters of the Newton-Krylov solver since the last reset_newton_krylov().
struct Newton_krylov_stats {
    /// Newton steps solved by GMRES with an existing preconditioner.
    int krylov_steps = 0;
    /// GMRES iterations summed over all steps.
    int krylov_iterations = 0;
    /// Exact sparse Newton steps (new preconditioner).
    int refactorizations = 0;
    /// GMRES runs that missed the forcing term and caused a refactorization.
    int gmres_failures = 0;
};

/**
 * @brief Newton step with GMRES (J v from System_of_eqs::do_JX)
 * preconditioned by kept MUMPS factors, refactoring when needed. Collective.
 * @param syst the system.
 * @param second residual from System_of_eqs::sec_member(), after
 * vars_to_terms().
 * @return the full dx on every rank.
 * @throws Insufficient_memory, std::runtime_error, std::invalid_argument as
 * newton_update_mumps with a null status_out.
 */
Array<double> newton_update_krylov(System_of_eqs& syst,
                                   Array<double> const& second);

/// @return the counters of the Newton-Krylov solver.
Newton_krylov_stats const& newton_krylov_stats();

/// Drops the kept preconditioner and the counters. Collective (it releases a
/// MUMPS instance).
void reset_newton_krylov();
#endif

/// A Newton iterate diverges when max|F| exceeds this factor times the
/// largest residual seen for the same system (its initial residual or the one
/// after a parameter change). Newton steps that recover grow the residual by a
/// few times at most; a diverged iterate cannot be repaired by the linear
/// solver.
constexpr double DIVERGENCE_GROWTH = 1e6;

/**
 * @brief Divergence test of a Newton iterate.
 * @param largest the largest finite residual of the system so far (0 = none
 * yet).
 * @param residual max|F| of the iterate.
 * @return true if residual is not finite or exceeds DIVERGENCE_GROWTH times
 * largest.
 */
bool newton_diverges(double largest, double residual);

/**
 * @brief Newton update with the configured backend (GAUSS_NEWTON always uses
 * ScaLAPACK); prints the backend and the peak memory (VmHWM) of the step.
 * Collective. Failed MUMPS solves are retried along mumps_retry_ladder. On a
 * diverging iterate (newton_diverges) the sparse solvers try only the
 * configured options and stop if they fail, instead of the fallbacks, which
 * need more memory (up to out-of-core) and cannot repair the iteration.
 * System_of_eqs::do_newton checks that the residual is finite before.
 * @param syst the system.
 * @param second residual from System_of_eqs::sec_member(), after
 * vars_to_terms().
 * @param solver NEWTON_RAPHSON or GAUSS_NEWTON.
 * @return the full dx on every rank.
 * @throws Insufficient_memory (every rank) if the MUMPS factors fit in memory
 * neither in core nor out of core.
 * @throws std::runtime_error (every rank) if every configuration of the MUMPS
 * retry ladder failed.
 * @throws std::invalid_argument (every rank) for an unknown value of
 * KADATH_LINSOLVE, KADATH_MUMPS_INPUT, KADATH_MUMPS_OOC or KADATH_MUMPS_BLOCKS.
 */
Array<double> newton_update(System_of_eqs& syst,
                            Array<double> const& second,
                            System_of_eqs::SOLVER solver);

}  // namespace linear_solvers
}  // namespace Kadath
