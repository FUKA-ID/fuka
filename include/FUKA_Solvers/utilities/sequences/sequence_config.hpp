/**
 * @file sequence_config.hpp
 * @author Samuel Tootle
 * @brief Full solver configs generated from a minimal sequence config, with
 * the output directory prepared (solver side; the readers only need
 * sequence_utilities.hpp, which does not use MPI).
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <mpi.h>
#include <array>
#include <cmath>
#include <string>

#include "FUKA_Solvers/utilities/config/config_utils.hpp"
#include "FUKA_Solvers/utilities/sequences/sequence_utilities.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"

/**
 * \addtogroup Sequences
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

namespace sequence_detail {
/**
 * @brief Copy the settings, controls and stages a sequence config sets into
 * a config with defaults.
 * @tparam config_t Configurator type
 * @param seqconfig sequence config
 * @param bconfig config with defaults; updated
 */
template <class config_t>
void copy_sequence_settings(config_t& seqconfig, config_t& bconfig) {
    using namespace ::Kadath::FUKA_Config;
    // only modified settings: the remaining defaults are needed to build the
    // sequence
    for (auto idx = 0; idx < SEQ_SETTINGS::NUM_SEQ_SETTINGS; ++idx)
        if (!std::isnan(seqconfig.seq_setting(idx)))
            bconfig.seq_setting(idx) = seqconfig.seq_setting(idx);
    for (auto idx : CONTROLS_ARY)
        if (seqconfig.control(idx))
            bconfig.control(idx) = seqconfig.control(idx);
    // controls whose disabled value matters
    for (auto [key, idx] : MMIN_CONTROLS)
        bconfig.control(idx) = seqconfig.control(idx);
    for (auto idx = 0; idx < STAGES::NUM_STAGES; ++idx)
        bconfig.set_stage(idx) = seqconfig.set_stage(idx);
}
}  // namespace sequence_detail

/**
 * @brief Full config of an isolated object from a minimal sequence config:
 * defaults, then the settings, controls, stages and object parameters the
 * sequence config sets. Creates the output directory (prepare_outputdir).
 *
 * @tparam config_t Configurator type
 * @param seqconfig sequence config
 * @param outputdir output directory
 * @return the full config, file name `<outputdir>/init_co.info`
 */
template <class config_t>
config_t generate_sequence_config(config_t& seqconfig, std::string outputdir) {
    using namespace ::Kadath::FUKA_Config;
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    config_t bconfig;
    bconfig.set_defaults();
    bconfig.set_filename(outputdir + "/init_co.info");
    sequence_detail::copy_sequence_settings(seqconfig, bconfig);
    for (auto idx : BCO_PARAMS_ARY)
        if (!std::isnan(seqconfig.set(idx)))
            bconfig.set(idx) = seqconfig.set(idx);

    prepare_outputdir(outputdir, rank);
    return bconfig;
}

/**
 * @brief Full binary config from a minimal sequence config: defaults for the
 * two object types, then the settings, controls, stages, binary and
 * companion parameters the sequence config sets; FIXED_GOMEGA on (the
 * initial imported solution of every binary solver needs it). Creates the
 * output directory (prepare_outputdir).
 *
 * @tparam config_t Configurator type
 * @param seqconfig sequence config
 * @param bco_types object types ("ns" or "bh")
 * @param outputdir output directory
 * @return the full config, file name `<outputdir>/initbin.info`
 * (binary_guess_name)
 */
template <class config_t>
config_t binary_generate_sequence_config(config_t& seqconfig,
                                         std::array<std::string, 2> bco_types,
                                         std::string outputdir) {
    using namespace ::Kadath::FUKA_Config;
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    config_t bconfig;
    bconfig.initialize_binary(bco_types);
    bconfig.set_defaults();
    bconfig.set_filename(outputdir + "/" + binary_guess_name + ".info");
    sequence_detail::copy_sequence_settings(seqconfig, bconfig);
    for (auto idx : BIN_PARAMS_ARY)
        if (!std::isnan(seqconfig.set(idx)))
            bconfig.set(idx) = seqconfig.set(idx);
    for (auto bco : {BCO1, BCO2})
        for (auto idx : BCO_PARAMS_ARY)
            if (!std::isnan(seqconfig.set(idx, bco)))
                bconfig.set(idx, bco) = seqconfig.set(idx, bco);
    bconfig.control(FIXED_GOMEGA) = true;

    prepare_outputdir(outputdir, rank);
    return bconfig;
}

/** @}*/
}  // namespace Kadath::FUKA_Solvers
