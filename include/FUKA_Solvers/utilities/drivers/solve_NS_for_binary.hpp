/**
 * @file solve_NS_for_binary.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Companion NS of a binary initial guess: isolated, boosted solution.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include "FUKA_Solvers/NS_XCTS/NS_XCTS_driver.hpp"
#include "FUKA_Solvers/utilities/binary/binary_setup.hpp"
#include "FUKA_Solvers/utilities/solver/fuka_path_tools.hpp"

/**
 * @brief Takes Binary config and computes the desired isolated NS
 * solution and boosts it to prepare for import into the binary
 * numerical space.
 *
 * @tparam config_t: binary config type
 * @param bconfig: binary Configurator file
 * @param bco: Configurator index of NS parameters
 *
 */
namespace Kadath::FUKA_Solvers {
template <typename config_t>
std::string solve_NS_for_binary(config_t& bconfig,
                                const FUKA_Config::NODES bco) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::string output_path = (bconfig.control(FUKA_Config::CONTROLS::SAVE_COS))
                                  ? get_cos_path()
                                  : bconfig.config_outputdir() + "/COs";
    fs::create_directory(output_path);

    FUKA_Config::kadath_config_boost<FUKA_Config::BCO_NS_INFO> nsconfig;
    nsconfig.set_defaults();

    // Tells the NS driver to initialize the numerical space and fields
    nsconfig.control(FUKA_Config::CONTROLS::SEQUENCES) = true;

    // copy parameters from binary configuration
    for (auto i : FUKA_Config::BCO_PARAMS_ARY)
        nsconfig.set(i) = bconfig.set(i, bco);

    for (auto i : FUKA_Config::EOS_PARAMS_ARY)
        nsconfig.set_eos(i) = bconfig.set_eos(i, bco);

    for (auto i : FUKA_Config::CONTROLS_ARY)
        nsconfig.control(i) = bconfig.control(i);
    // The companion stars are always built with the 3D XCTS solver: the
    // quasi-isotropic (NS_isotropic) initial guess is only meant for isolated,
    // strongly deformed stars (NS_DIFFROT).
    nsconfig.control(FUKA_Config::CONTROLS::USE_ISO_SOLVER) = false;

    for (int i = 0; i < FUKA_Config::SEQ_SETTINGS::NUM_SEQ_SETTINGS; ++i)
        nsconfig.seq_setting(i) = bconfig.seq_setting(i);

    Parameter_sequence resolution("res", FUKA_Config::BCO_PARAMS::BCO_RES);
    resolution.set(9, 9, nsconfig(FUKA_Config::BCO_PARAMS::BCO_RES));

    nsconfig.set_filename("initns");
    nsconfig.set_outputdir(output_path);

    if (bconfig.control(FUKA_Config::CONTROLS::USE_BOOSTED_CO))
        nsconfig.set_stage(FUKA_Config::STAGES::BIN_BOOST) = true;

    const int nshells = bconfig(FUKA_Config::BCO_PARAMS::NSHELLS, bco);

    nsconfig(FUKA_Config::BCO_PARAMS::NINSHELLS) = 0;
    nsconfig(FUKA_Config::BCO_PARAMS::NSHELLS) =
        (bconfig.control(FUKA_Config::CONTROLS::CO_USE_SHELLS)) ? nshells : 0;

    NS_XCTS_binary_boost_driver(nsconfig, resolution, output_path, bconfig);
    MPI_Barrier(MPI_COMM_WORLD);

    binary_setup::copy_companion_parameters(bconfig, nsconfig, bco);

    return nsconfig.config_filename_abs();
}
}  // namespace Kadath::FUKA_Solvers