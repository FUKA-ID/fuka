/**
 * @file BH_XCTS_driver.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Drivers of the isolated BH solver: a single solution with resolution
 * steps, sequences, and the boosted holes of binary initial guesses.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include "BH_XCTS.hpp"
#include "FUKA_Solvers/utilities/refinement/refinement_driver.hpp"
#include "FUKA_Solvers/utilities/sequences/parameter_sequence.hpp"
#include "FUKA_Solvers/utilities/sequences/sequence_config.hpp"
#include "utilities/BH_XCTS_setup.hpp"
#include "utilities/boost/Boosted_BH_XCTS.hpp"

/**
 * \addtogroup BH_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

using BH_XCTS_config_t = BH_XCTS_base::base_config_t;

/**
 * @brief Solve the BH of a config: stationary stages at the initial
 * resolution (with a spin-up for |chi| > 0.5 when the setup is new), the
 * linear boost (stage LINBOOST, shift BVELX, BVELY at infinity) if enabled,
 * then the resolution steps up to the final one, solving only the last
 * stage.
 * With CONTROLS::REFINE the final solution is refined from its spectra
 * (refinement::refine_solution).
 *
 * @param bconfig config of the initial setup or of a previous solution;
 * updated to the final solution
 * @param resolution resolution sequence (BCO_RES)
 * @param outputdir output directory (created if missing)
 * @return int EXIT_SUCCESS
 * @throws Collective_error if the solution file of bconfig is missing
 */
inline int BH_XCTS_driver(
    BH_XCTS_config_t& bconfig,
    Parameter_sequence<FUKA_Config::BCO_PARAMS>& resolution,
    std::string outputdir);

/**
 * @brief Solve a sequence of BHs (one parameter varied); each element
 * starts from a new setup when SEQUENCES is on.
 *
 * @param seqconfig sequence config
 * @param seq parameter sequence (may be unset: a single solution)
 * @param resolution resolution sequence
 * @param outputdir output directory
 * @return config of the last solution
 */
template <class seq_t>
BH_XCTS_config_t BH_XCTS_sequence(
    BH_XCTS_config_t& seqconfig,
    seq_t const& seq,
    Parameter_sequence<FUKA_Config::BCO_PARAMS> const& resolution,
    std::string outputdir);

/**
 * @brief Boosted BH for a binary initial guess: stationary solution up to
 * the final resolution (BH_XCTS_driver: regrids only where the space lies
 * below it, then refines with CONTROLS::REFINE), then the boost on that
 * space, as NS_XCTS_binary_boost_driver.
 *
 * @param bconfig BH config; updated to the boosted solution
 * @param resolution resolution sequence (its initial order is used first)
 * @param outputdir output directory
 * @param binconfig binary config (DIST, GOMEGA)
 * @return int EXIT_SUCCESS
 */
inline int BH_XCTS_binary_boost_driver(
    BH_XCTS_config_t& bconfig,
    Parameter_sequence<FUKA_Config::BCO_PARAMS> const& resolution,
    std::string outputdir,
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& binconfig);

/** @}*/
}  // namespace Kadath::FUKA_Solvers

#include "BH_XCTS_driver.cpp"
