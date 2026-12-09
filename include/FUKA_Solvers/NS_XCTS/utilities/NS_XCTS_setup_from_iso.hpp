/**
 * @file NS_XCTS_setup_from_iso.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Initial guess of an isolated NS from a quasi-isotropic solution
 * (NS_isotropic), converted to the XCTS fields.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include "FUKA_Solvers/NS_XCTS/utilities/NS_ISO_to_XCTS_convert.hpp"
#include "FUKA_Solvers/NS_isotropic/ns_isotropic_driver.hpp"
#include "FUKA_Solvers/utilities/sequences/parameter_sequence.hpp"
#include "FUKA_Solvers/utilities/solver/fuka_path_tools.hpp"

/**
 * \addtogroup NS_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

/**
 * @brief Solve the quasi-isotropic star of an NS config (2D, same EOS,
 * parameters, stages and controls, resolution 9 up to BCO_RES) and convert it
 * to an XCTS initial guess `initns_xcts` in the COs directory (central with
 * SAVE_COS, else `<config dir>/COs`). Collective.
 *
 * @tparam config_t Configurator type
 * @param bconfig NS config
 * @param seq mass and spin sequence
 * @return absolute config file name of the converted initial guess
 */
template <typename config_t>
std::string NS_XCTS_setup_from_isotropic(config_t& bconfig,
                                         ns_sequence const& seq) {
    using namespace Kadath::FUKA_EOS;
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::string output_path = (bconfig.control(FUKA_Config::CONTROLS::SAVE_COS))
                                  ? get_cos_path()
                                  : bconfig.config_outputdir() + "/COs";
    if (rank == 0) {
        fs::create_directories(output_path);
    }
    MPI_Barrier(MPI_COMM_WORLD);

    FUKA_Config::kadath_config_boost<FUKA_Config::BCO_ISO_NS_INFO> nsconfig;
    nsconfig.set_defaults();

    // Activate all controls that are active in the seq config
    for (int i = 0; i < FUKA_Config::SEQ_SETTINGS::NUM_SEQ_SETTINGS; ++i)
        nsconfig.seq_setting(i) = bconfig.seq_setting(i);

    // copy parameters from binary configuration
    for (auto i : FUKA_Config::BCO_PARAMS_ARY)
        nsconfig.set(i) = bconfig.set(i);
    nsconfig.set(FUKA_Config::BCO_PARAMS::DIM) = 2;

    for (auto i : FUKA_Config::CONTROLS_ARY)
        nsconfig.control(i) = bconfig.control(i);

    for (int i = 0; i < FUKA_Config::STAGES::NUM_STAGES; ++i) {
        nsconfig.set_stage(i) = bconfig.set_stage(i);
    }

    // Tells the NS driver to initialize the numerical space and fields
    nsconfig.control(FUKA_Config::CONTROLS::SEQUENCES) = true;
    update_eos_parameters(bconfig, nsconfig);
    update_diffrot_parameters(bconfig, nsconfig);

    Parameter_sequence resolution("res", FUKA_Config::BCO_PARAMS::BCO_RES);
    resolution.set(9, 9, nsconfig(FUKA_Config::BCO_PARAMS::BCO_RES));

    nsconfig.set_filename("initns");
    nsconfig.set_outputdir(output_path);

    auto ns_iso_sol_config =
        ns_isotropic_sequence(nsconfig, seq, resolution, output_path);

    const std::string eos_type =
        bconfig.template eos<std::string>(FUKA_Config::EOSTYPE);
    nsconfig.control(FUKA_Config::CONTROLS::SEQUENCES) = false;
    EOS_Function_Dispatcher::dispatch<NS_ISO_to_XCTS_convert>(ns_iso_sol_config,
                                                              eos_type,
                                                              ns_iso_sol_config,
                                                              output_path);
    ns_iso_sol_config.set_filename("initns_xcts.info");
    ns_iso_sol_config.set_outputdir(output_path);
    MPI_Barrier(MPI_COMM_WORLD);

    return ns_iso_sol_config.config_filename_abs();
}

/** @}*/
}  // namespace Kadath::FUKA_Solvers
