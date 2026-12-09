/**
 * @file collective_error.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Exception type of an error raised on every MPI rank at once
 * (without MPI headers, for the PythonTools chain too).
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <stdexcept>

namespace Kadath::FUKA_Solvers {

/**
 * @brief An error raised on every MPI rank at the same point (e.g. a config
 * check all ranks make, or a rank-0 failure broadcast by run_on_root), so
 * the ranks can end together without MPI_Abort (run_fuka_main).
 *
 * Thrown on some ranks only it would leave the others waiting in a
 * collective call (run_fuka_main lets the throwing ranks finalize): inside a
 * rank-0-only section use run_on_root, which turns any exception there into
 * a Collective_error on every rank.
 */
class Collective_error : public std::runtime_error {
   public:
    using std::runtime_error::runtime_error;
};

}  // namespace Kadath::FUKA_Solvers
