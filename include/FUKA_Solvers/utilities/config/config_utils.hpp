/**
 * @file config_utils.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Binary configuration helpers: mass ratio and the binary parameters
 * of a new setup.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include "Configurator/config_bco.hpp"
#include "Configurator/config_binary.hpp"
#include "bco_utilities.hpp"
#include "simple_calculations.hpp"

namespace Kadath::FUKA_Solvers {

/**
 * @brief Mass ratio of a binary, the smaller mass over the larger.
 * @param M1 mass of the first companion
 * @param M2 mass of the second companion
 * @return the ratio, at most 1
 */
inline double mass_ratio(double const M1, double const M2) {
    return M1 < M2 ? M1 / M2 : M2 / M1;
}

/**
 * @brief Binary parameters every new setup needs: REXT = 2 DIST, Q and the
 * Newtonian center of mass (COM).
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration; DIST is read, REXT, Q and COM are set
 * @param M1 mass of the first companion
 * @param M2 mass of the second companion
 * @throws Collective_error if DIST is too small for the masses (check_dist)
 */
template <class config_t>
inline void initialize_binary_config_basics(config_t& bconfig,
                                            double const M1,
                                            double const M2) {
    using namespace ::Kadath::FUKA_Config;
    check_dist(bconfig(BIN_PARAMS::DIST), M1, M2);
    bconfig.set(BIN_PARAMS::REXT) = 2 * bconfig(BIN_PARAMS::DIST);
    bconfig.set(BIN_PARAMS::Q) = mass_ratio(M1, M2);
    // Newtonian estimate
    bconfig.set(BIN_PARAMS::COM) =
        bco_utils::com_estimate(bconfig(BIN_PARAMS::DIST), M1, M2);
}

/**
 * @brief Binary parameters of a new setup: initialize_binary_config_basics
 * and (except head-on) the 3PN orbital frequency; ADOT is reset (the
 * eccentricity reduction recomputes it).
 *
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration; the parameters above are set
 * @param M1 mass of the first companion
 * @param M2 mass of the second companion
 */
template <class config_t>
inline void setup_binary_config(config_t& bconfig,
                                double const M1,
                                double const M2) {
    using namespace ::Kadath::FUKA_Config;
    initialize_binary_config_basics(bconfig, M1, M2);
    if (!bconfig.set_stage(STAGES::HEADON))
        ::Kadath::bco_utils::KadathPNOrbitalParams(bconfig, M1, M2);
    bconfig.reset(BIN_PARAMS::ADOT);
}

}  // namespace Kadath::FUKA_Solvers
