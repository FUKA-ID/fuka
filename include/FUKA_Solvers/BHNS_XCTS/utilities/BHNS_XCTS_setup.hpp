/**
 * @file BHNS_XCTS_setup.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief New BHNS setup: binary parameters and the initial guess superposed
 * from an isolated (boosted) neutron star (NS_XCTS) and black hole
 * (BH_XCTS).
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
#include "FUKA_Solvers/BHNS_XCTS/BHNS_XCTS.hpp"

/**
 * \addtogroup BHNS_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

/**
 * @brief Binary parameters of a new BHNS setup (setup_binary_config with the
 * star's ADM mass and the hole's Christodoulou mass).
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration; REXT, Q, COM and the orbital
 * frequency are set
 */
template <class config_t>
void BHNS_XCTS_setup_bin_config(config_t& bconfig);

/**
 * @brief Solve the isolated star and hole (solve_NS_for_binary,
 * solve_BH_for_binary) and write the superposed initial guess (rank 0);
 * every rank reads the new config afterwards. Collective.
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration; replaced by the initial guess's config
 * @throws Collective_error on every rank if writing the initial guess
 * failed on rank 0 (run_on_root)
 */
template <class config_t>
void BHNS_XCTS_setup_space(config_t& bconfig);

/**
 * @brief Superpose the isolated star and hole of the given solution files
 * (binary_setup::write_superposed_guess). Rank 0 only.
 * @param bconfig binary configuration; written with the initial guess
 * @param co_filenames configs of the isolated star and hole
 * @throws std::runtime_error if a solution file cannot be opened
 * @throws std::invalid_argument for an unknown EOS type
 */
inline void BHNS_XCTS_superimposed_import(
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig,
    std::array<std::string, 2> const& co_filenames);

/** @}*/
}  // namespace Kadath::FUKA_Solvers

#include "BHNS_XCTS_setup.cpp"
