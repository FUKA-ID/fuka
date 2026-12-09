/**
 * @file BNS_XCTS_setup.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief New BNS setup: binary parameters and the initial guess superposed
 * from two isolated (boosted) NS_XCTS stars.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <array>
#include <string>

#include "Configurator/config_binary.hpp"
#include "FUKA_Solvers/BNS_XCTS/BNS_XCTS.hpp"

/**
 * \addtogroup BNS_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

/**
 * @brief Binary parameters of a new BNS setup (setup_binary_config with the
 * stars' ADM masses).
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration; REXT, Q, COM and (except head-on)
 * the orbital frequency are set
 */
template <class config_t>
void BNS_XCTS_setup_bin_config(config_t& bconfig);

/**
 * @brief Solve the isolated stars (solve_NS_for_binary) and write the
 * superposed initial guess (rank 0); every rank reads the new config
 * afterwards. Collective.
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration; replaced by the initial guess's config
 * @throws Collective_error on every rank if writing the initial guess
 * failed on rank 0 (run_on_root)
 */
template <class config_t>
void BNS_XCTS_setup_space(config_t& bconfig);

/**
 * @brief Superpose the isolated stars of the given solution files
 * (binary_setup::write_superposed_guess); the PRE stage is enabled unless
 * the binary is a head-on collision. Rank 0 only.
 * @param bconfig binary configuration; written with the initial guess
 * @param co_filenames configs of the isolated stars (star 1, star 2)
 * @throws std::runtime_error if a solution file cannot be opened
 * @throws std::invalid_argument for an unknown EOS type
 */
inline void BNS_XCTS_superimposed_import(
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig,
    std::array<std::string, 2> const& co_filenames);

/** @}*/
}  // namespace Kadath::FUKA_Solvers

#include "BNS_XCTS_setup.cpp"
