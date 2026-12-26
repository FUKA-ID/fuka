/**
 * @file config_utils.hpp
 * @author Samuel Tootle
 * @brief Binary configuration helpers: mass ratio and the binary parameters
 * of a new setup.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <cmath>

#include "Configurator/config_bco.hpp"
#include "Configurator/config_binary.hpp"
#include "bco_utilities.hpp"
#include "pn_orbit.hpp"
#include "simple_calculations.hpp"

namespace Kadath::FUKA_Solvers {

/// File name, without extension, of the superposed initial guess of a new
/// binary setup.
inline constexpr char const* binary_guess_name = "initbin";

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
 * @brief Point particles with the configured dimensionless spins (0 if CHI is
 * unset, e.g. for a fixed spin frequency) for the PN estimates.
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration
 * @param M1 mass of the first companion
 * @param M2 mass of the second companion
 * @return masses and spins
 */
template <class config_t>
inline bco_utils::PN_binary configured_pn_binary(config_t& bconfig,
                                                 double const M1,
                                                 double const M2) {
    using namespace ::Kadath::FUKA_Config;
    auto const chi = [&](NODES const bco) {
        double const value = bconfig.set(BCO_PARAMS::CHI, bco);
        return std::isnan(value) ? 0. : value;
    };
    return {M1, M2, chi(NODES::BCO1), chi(NODES::BCO2)};
}

/**
 * @brief Binary parameters of a new setup: initialize_binary_config_basics
 * and (except head-on) the 3.5PN orbital frequency at DIST
 * (bco_utils::pn_orbit); ADOT is reset (the eccentricity reduction
 * recomputes it).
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
        bconfig.set(BIN_PARAMS::GOMEGA) =
            bco_utils::pn_orbit(configured_pn_binary(bconfig, M1, M2),
                                bconfig(BIN_PARAMS::DIST))
                .omega;
    bconfig.reset(BIN_PARAMS::ADOT);
}

}  // namespace Kadath::FUKA_Solvers
