/**
 * @file simple_calculations.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Simple estimates from config values: implementation.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <string>
#include "FUKA_Solvers/utilities/solver/collective_error.hpp"
#include "kadath.hpp"

namespace Kadath::FUKA_Solvers {
inline void check_dist(double dist,
                       double M1,
                       double M2,
                       double garbage_factor) {
    auto M = M1 + M2;
    auto const garbage_dist = garbage_factor * M;
    auto const recommended_dist = 8. * M;
    if (dist <= garbage_dist) {
        throw Collective_error(
            "distance " + std::to_string(dist) +
            " is too small for the masses; set it to about " +
            std::to_string(recommended_dist));
    }
}
}  // namespace Kadath::FUKA_Solvers