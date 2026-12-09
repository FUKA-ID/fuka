/**
 * @file solve_BH_for_binary.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Companion BH of a binary initial guess: isolated, boosted solution.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include "FUKA_Solvers/BH_XCTS/BH_XCTS_driver.hpp"
#include "FUKA_Solvers/utilities/binary/binary_setup.hpp"
#include "FUKA_Solvers/utilities/solver/fuka_path_tools.hpp"

namespace Kadath::FUKA_Solvers {
template <typename config_t>
std::string solve_BH_for_binary(config_t& bconfig,
                                const FUKA_Config::NODES bco) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::string output_path = (bconfig.control(FUKA_Config::CONTROLS::SAVE_COS))
                                  ? get_cos_path()
                                  : bconfig.config_outputdir() + "/COs";
    fs::create_directory(output_path);

    FUKA_Config::kadath_config_boost<FUKA_Config::BCO_BH_INFO> bhconfig;
    bhconfig.set_defaults();

    // Tells the NS driver to initialize the numerical space and fields
    bhconfig.control(FUKA_Config::CONTROLS::SEQUENCES) = true;

    // copy parameters from binary configuration
    for (auto i : FUKA_Config::BCO_PARAMS_ARY)
        bhconfig.set(i) = bconfig.set(i, bco);

    for (auto i : FUKA_Config::CONTROLS_ARY)
        bhconfig.control(i) = bconfig.control(i);

    for (int i = 0; i < FUKA_Config::SEQ_SETTINGS::NUM_SEQ_SETTINGS; ++i)
        bhconfig.seq_setting(i) = bconfig.seq_setting(i);

    Parameter_sequence resolution("res", FUKA_Config::BCO_PARAMS::BCO_RES);
    resolution.set(9, 9, bhconfig(FUKA_Config::BCO_PARAMS::BCO_RES));

    bhconfig.set_filename("initbh");
    bhconfig.set_outputdir(output_path);

    if (bconfig.control(FUKA_Config::CONTROLS::USE_BOOSTED_CO))
        bhconfig.set_stage(FUKA_Config::STAGES::BIN_BOOST) = true;

    const int nshells = bconfig(FUKA_Config::NSHELLS, bco);
    bhconfig(FUKA_Config::BCO_PARAMS::NSHELLS) =
        (bconfig.control(FUKA_Config::CONTROLS::CO_USE_SHELLS)) ? nshells : 0;

    BH_XCTS_binary_boost_driver(bhconfig, resolution, output_path, bconfig);
    MPI_Barrier(MPI_COMM_WORLD);

    binary_setup::copy_companion_parameters(bconfig, bhconfig, bco);

    MPI_Barrier(MPI_COMM_WORLD);
    return bhconfig.config_filename_abs();
}
}  // namespace Kadath::FUKA_Solvers