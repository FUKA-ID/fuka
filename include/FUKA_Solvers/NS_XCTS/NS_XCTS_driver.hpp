/**
 * @file NS_XCTS_driver.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Drivers of the isolated NS solver: a single solution with
 * resolution steps, sequences, and the boosted stars of binary initial
 * guesses.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <string>

#include "FUKA_Solvers/NS_XCTS/utilities/NS_XCTS_setup_from_iso.hpp"
#include "FUKA_Solvers/NS_XCTS/utilities/boost/Boosted_NS_XCTS.hpp"
#include "NS_XCTS.hpp"
#include "name_tools.hpp"

/**
 * \addtogroup NS_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

/**
 * @brief Solve the NS of a config: with SEQUENCES a new setup first
 * (NS_XCTS_sequence; with USE_ISO_SOLVER from a quasi-isotropic star,
 * NS_XCTS_setup_from_isotropic), then every enabled stage (NOROT_BC,
 * UNIFORM_ROT, DIFF_ROT), each element of the sequence stepped up to the
 * final resolution; with CONTROLS::REFINE the last stage's solutions are
 * refined (refinement::refine_solution).
 *
 * @param bconfig config of the initial setup or of a previous solution;
 * updated to the last solution
 * @param seq mass and spin sequence (or fixing values)
 * @param resolution resolution sequence (BCO_RES)
 * @param outputdir output directory (created if missing)
 * @return EXIT_SUCCESS
 * @throws Collective_error if a solution file is missing
 */
inline int NS_XCTS_driver(
    NS_XCTS_base::base_config_t& bconfig,
    ns_sequence const& seq,
    Parameter_sequence<FUKA_Config::BCO_PARAMS>& resolution,
    std::string const& outputdir);

/**
 * @brief Solve a new star from a sequence config: full config
 * (generate_sequence_config), TOV initial guess (NS_XCTS_setup_space), then
 * the stages. A star whose ADM or baryon mass (MADM or MB fixing) lies above
 * supramassive_setup_fraction x the maximum TOV mass is first solved below
 * it (setup_ns_config_from_TOV) at the initial resolution, then for the
 * requested mass in the last stage only, up to a final resolution of at
 * least supramassive_min_resolution.
 *
 * @param seqconfig sequence config; replaced by the config of the last
 * solution
 * @param seq mass and spin sequence
 * @param resolution resolution sequence (BCO_RES); for a star near or above
 * the maximum mass its final order is raised to supramassive_min_resolution
 * if it is lower, and without a step (initial = final above
 * supramassive_setup_resolution) its initial order is lowered to
 * supramassive_setup_resolution
 * @param outputdir output directory (created if missing)
 * @return EXIT_SUCCESS
 * @throws Collective_error for a mass above the TOV maximum without a
 * rotating stage, if the initial guess cannot be written, or if a solution
 * file is missing
 */
inline int NS_XCTS_sequence(
    NS_XCTS_base::base_config_t& seqconfig,
    ns_sequence const& seq,
    Parameter_sequence<FUKA_Config::BCO_PARAMS>& resolution,
    std::string const& outputdir);

/**
 * @brief Boosted NS for a binary initial guess: stationary solution up to the
 * final resolution (NS_XCTS_driver, refined with CONTROLS::REFINE), then the
 * boost on that space, as BH_XCTS_binary_boost_driver.
 *
 * @param bconfig NS config; updated to the boosted solution
 * @param resolution resolution sequence (its initial order is used first)
 * @param outputdir output directory
 * @param binconfig binary config (DIST, GOMEGA)
 * @return EXIT_SUCCESS
 * @throws Collective_error if a solution file is missing
 */
inline int NS_XCTS_binary_boost_driver(
    NS_XCTS_base::base_config_t& bconfig,
    Parameter_sequence<FUKA_Config::BCO_PARAMS> const& resolution,
    std::string const& outputdir,
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& binconfig);

/** @}*/
}  // namespace Kadath::FUKA_Solvers

#include "NS_XCTS_driver.cpp"
