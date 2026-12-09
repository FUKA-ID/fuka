/**
 * @file binary_driver.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Stage selection and sequence loop shared by the binary drivers.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <mpi.h>
#include <algorithm>
#include <array>
#include <initializer_list>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "Configurator/config_binary.hpp"
#include "FUKA_Solvers/utilities/binary/binary_setup.hpp"
#include "FUKA_Solvers/utilities/sequences/parameter_sequence.hpp"
#include "FUKA_Solvers/utilities/sequences/sequence_config.hpp"
#include "FUKA_Solvers/utilities/sequences/sequence_utilities.hpp"
#include "FUKA_Solvers/utilities/solver/fuka_main.hpp"

/** \addtogroup Solver_utils
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

/**
 * @brief Keep only the stages a binary solver has: an enabled stage it does
 * not have is disabled with a warning naming the supported stages (rank 0).
 * Every rank changes its config the same way.
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration; unsupported stages are disabled
 * @param solver name of the solver in the messages
 * @param supported the solver's stages
 * @throws Collective_error (on every rank) if none of the solver's stages
 * is enabled (nothing would be solved)
 */
template <class config_t>
void require_solver_stages(config_t& bconfig,
                           std::string const& solver,
                           std::vector<FUKA_Config::STAGES> const& supported) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    auto const key = [](int const stage) {
        for (auto const& [name, s] : FUKA_Config::MSTAGE)
            if (s == stage)
                return name;
        return std::to_string(stage);
    };
    std::stringstream names;
    for (FUKA_Config::STAGES const s : supported)
        names << " " << key(s);

    auto& stages = bconfig.return_stages();
    bool any = false;
    for (int s = 0; s < FUKA_Config::STAGES::NUM_STAGES; ++s) {
        if (!stages[s])
            continue;
        bool const has = std::find(supported.begin(), supported.end(), s) !=
                         supported.end();
        any = any || has;
        if (has)
            continue;
        stages[s] = false;
        if (rank == 0)
            std::cerr << "Warning: " << solver << " has no stage '" << key(s)
                      << "'; it is ignored (supported stages:" << names.str()
                      << ")." << std::endl;
    }
    if (!any)
        throw Collective_error(solver +
                               ": no supported stage is enabled, nothing "
                               "would be solved (supported stages:" +
                               names.str() + ")");
}

/**
 * @brief Reject refinement of a binary with shells inside a star before
 * anything is solved: the refinement layouts have no shells inside a star
 * (binary_setup::has_star_inner_shells). Every rank checks its own copy of
 * the config, so all ranks throw together.
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration
 * @param solver name of the solver in the message
 * @param holes whether each companion is a black hole
 * @throws Collective_error (on every rank) if CONTROLS::REFINE is on and a
 * star has NINSHELLS > 0
 */
template <class config_t>
void require_refinable_companions(config_t& bconfig,
                                  std::string const& solver,
                                  std::array<bool, 2> const& holes) {
    if (bconfig.control(FUKA_Config::CONTROLS::REFINE) &&
        binary_setup::has_star_inner_shells(bconfig, holes))
        throw Collective_error(
            solver +
            ": refinement (sequence_controls.refine) does not support "
            "shells inside a star (n_inner_shells > 0); set n_inner_shells "
            "to 0 or switch refine off");
}

/**
 * @brief Solve a sequence of binaries (one parameter varied, or a single
 * binary if the sequence is unset). Each element starts from a new setup
 * when SEQUENCES is on (ADOT is kept if given).
 *
 * @param seqconfig sequence config
 * @param seq parameter sequence
 * @param resolution resolution sequence
 * @param outputdir output directory
 * @param types companion types, e.g. {"ns", "bh"}
 * @param ns_nodes companions whose EOS settings are copied
 * @param setup_bin_config new-setup binary parameters, f(config&)
 * @param setup_space new-setup initial guess, f(config&)
 * @param solve solution driver of one binary, int f(config&)
 * @return exit status of the last solution
 */
template <class config_t,
          class seq_t,
          class setup_config_f,
          class setup_space_f,
          class solve_f>
int binary_sequence(
    config_t& seqconfig,
    seq_t const& seq,
    Parameter_sequence<FUKA_Config::BIN_PARAMS> const& resolution,
    std::string const& outputdir,
    std::array<std::string, 2> const& types,
    std::initializer_list<FUKA_Config::NODES> const ns_nodes,
    setup_config_f&& setup_bin_config,
    setup_space_f&& setup_space,
    solve_f&& solve) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    config_t base_config =
        binary_generate_sequence_config(seqconfig, types, outputdir);
    for (FUKA_Config::NODES const bco : ns_nodes)
        update_eos_parameters(seqconfig, base_config, bco);
    if (rank == 0)
        base_config.write_config();
    base_config.set(resolution.get_indices()) = resolution.init();

    int exit_status = EXIT_SUCCESS;
    auto single = [&](auto const val) {
        config_t bconfig = base_config;
        if (seq.is_set())
            bconfig.set(seq.get_indices()) = val;

        if (bconfig.control(FUKA_Config::CONTROLS::SEQUENCES)) {
            // a manually set ADOT survives the new setup
            auto const adot = bconfig.set(FUKA_Config::BIN_PARAMS::ADOT);
            setup_bin_config(bconfig);
            bconfig.set(FUKA_Config::BIN_PARAMS::ADOT) = adot;
            setup_space(bconfig);
        }
        exit_status = solve(bconfig);
    };

    if (seq.is_set()) {
        auto const& dx = seq.step_size();
        for (auto val = seq.init(); seq.loop_condition(val); val += dx)
            single(val);
    } else {
        single(0);
    }
    return exit_status;
}

/**
 * @brief Solve the binary (or binary sequence) of an open config, the entry
 * point of the binary codes: reads the resolution sequence (binary.res) and
 * at most one parameter sequence (a companion's or the binary's, N points);
 * without a sequence and without a new setup (SEQUENCES off) the config's
 * solution is solved, otherwise the sequence (a single element if unset).
 * Collective.
 * @param bconfig binary config, opened
 * @param outputdir output directory
 * @param solve solution driver, int f(config&, resolution, outputdir)
 * @param sequence sequence driver, int f(config&, seq, resolution,
 * outputdir), called with the companion or the binary sequence type
 * @return exit status of the driver
 * @throws Collective_error (on every rank) if more than one parameter is varied
 */
template <class solve_f, class sequence_f>
int solve_binary_config(
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig,
    std::string const& outputdir,
    solve_f&& solve,
    sequence_f&& sequence) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    auto tree = bconfig.get_config_tree();
    if (number_of_sequences_binary(tree) > 1)
        throw Collective_error(
            "solve_binary_config: only one parameter can be varied in a "
            "sequence");

    auto resolution =
        parse_seq_tree(tree, "binary", "res", FUKA_Config::BIN_PARAMS::BIN_RES);
    verify_resolution_sequence(bconfig, resolution);

    auto seq = find_sequence_binary(tree);
    auto seq_bin = find_sequence(tree, FUKA_Config::MBIN_PARAMS, "binary");
    if (!(seq.is_set() || seq_bin.is_set()) &&
        !bconfig.control(FUKA_Config::CONTROLS::SEQUENCES))
        return solve(bconfig, resolution, outputdir);

    auto [branch_name, key, val] = FUKA_Config_Utils::find_leaf(tree, "N");
    if (!key.empty()) {
        seq.set_N(std::stoi(val));
        seq_bin.set_N(std::stoi(val));
    }
    if (seq.is_set()) {
        if (rank == 0)
            std::cout << stdio_header("Companion Sequence", '-') << std::endl
                      << seq << std::endl;
        return sequence(bconfig, seq, resolution, outputdir);
    }
    if (rank == 0)
        std::cout << stdio_header("Binary Sequence", '-') << std::endl
                  << seq_bin << std::endl;
    return sequence(bconfig, seq_bin, resolution, outputdir);
}

/** @}*/
}  // namespace Kadath::FUKA_Solvers
