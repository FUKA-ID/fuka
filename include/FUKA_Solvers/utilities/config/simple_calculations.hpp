/**
 * @file simple_calculations.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Simple estimates from config values.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2022, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once

/**
 * \addtogroup Solver_utils
 * \ingroup FUKA
 * @{*/

namespace Kadath {
namespace FUKA_Solvers {
/**
 * check_dist
 *
 * Check to ensure separation distance is reasonable
 *
 * @param[input] dist: separation distance
 * @param[input] M1: Gravitational Mass of object 1
 * @param[input] M2: Gravitational Mass of object 2
 * @param[input] garbage_factor: factor used to set garbage distance
 * @throws Collective_error if dist <= garbage_factor (M1 + M2) (every rank
 * checks the same config)
 */
inline void check_dist(double dist,
                       double M1,
                       double M2,
                       double garbage_factor = 2.5);
/** @}*/
}  // namespace FUKA_Solvers
}  // namespace Kadath

#include "simple_calculations.cpp"