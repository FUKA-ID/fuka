/**
 * @file BNS_XCTS_driver.hpp
 * @author Samuel Tootle
 * @brief Drivers of the BNS solver: a single binary through its stages and
 * resolution steps, and sequences.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <mpi.h>
#include <map>
#include <string>
#include <vector>

#include "BNS_XCTS.hpp"
#include "EOS/FUKA_EOS_Utilities.hh"
#include "FUKA_Solvers/utilities/binary/binary_driver.hpp"
#include "FUKA_Solvers/utilities/refinement/refinement_driver.hpp"
#include "utilities/BNS_XCTS_setup.hpp"

/**
 * \addtogroup BNS_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

namespace BNS_XCTS_detail {
/// Stages of the BNS solver, in solve order.
inline std::vector<FUKA_Config::STAGES> const solver_stages{
    FUKA_Config::STAGES::PRE,
    FUKA_Config::STAGES::TOTAL,
    FUKA_Config::STAGES::TOTAL_BC,
    FUKA_Config::STAGES::HEADON,
    FUKA_Config::STAGES::ECC_RED};

/// Only the stages with free matter in hydrostatic equilibrium, TOTAL and
/// HEADON, carry the resolution steps and the refinement and, without a
/// step, fit the decomposition to the solution at the same resolution (a
/// reused solution is not refit); TOTAL_BC and ECC_RED only rescale the
/// matter.
inline Binary_resolution_stepping const stepping{{FUKA_Config::STAGES::TOTAL,
                                                  FUKA_Config::STAGES::HEADON},
                                                 true,
                                                 true};

/**
 * @brief Solve one stage: PRE, TOTAL, TOTAL_BC, HEADON (`HEAD_ON`) or
 * ECC_RED.
 * @tparam eos_t EOS type
 * @param solver the solver
 * @param stage the stage
 * @return false if the solution was reused
 */
template <class eos_t>
bool solve_stage(BNS_XCTS<eos_t>& solver, FUKA_Config::STAGES const stage) {
    static std::map<FUKA_Config::STAGES, std::string> const names{
        {FUKA_Config::STAGES::PRE, "PRE"},
        {FUKA_Config::STAGES::TOTAL, "TOTAL"},
        {FUKA_Config::STAGES::TOTAL_BC, "TOTAL_BC"},
        {FUKA_Config::STAGES::HEADON, "HEAD_ON"},
        {FUKA_Config::STAGES::ECC_RED, "ECC_RED"}};
    solver.set_solver_stage() = stage;
    solver.set_stagename() = names.at(stage);
    return solver.solve();
}

/// Solve with EOS eos_t (EOS dispatch of BNS_XCTS_solution_driver).
template <class eos_t>
struct solve_with_eos {
    int operator()(
        FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig,
        Parameter_sequence<FUKA_Config::BIN_PARAMS> const& resolution,
        std::string const& outputdir,
        int const rank) {
        BNS_XCTS<eos_t> solver(&bconfig, resolution, outputdir, rank);
        solver.solve_stages(
            solver_stages,
            stepping,
            [&](FUKA_Config::STAGES const stage) {
                return solve_stage(solver, stage);
            },
            [&] {
                refinement::refine_solution(solver,
                                            refinement::read_refinement_config(
                                                bconfig),
                                            outputdir);
            });
        return EXIT_SUCCESS;
    }
};
}  // namespace BNS_XCTS_detail

/**
 * @brief Solve one BNS from its config (initial guess or previous solution)
 * through its enabled stages in the order PRE, TOTAL, TOTAL_BC, HEADON,
 * ECC_RED (FUKA_XCTS_Binary_base::solve_stages): TOTAL and HEADON step the
 * resolution up to the final one or, without a step, regrid once at the
 * same resolution after a solve and, with CONTROLS::REFINE, are refined
 * (refinement::refine_solution); TOTAL_BC and ECC_RED, which only rescale the
 * matter, are then solved on that grid. If neither TOTAL nor HEADON is
 * enabled, the resolution is not stepped and the solution not refined.
 * Collective.
 *
 * @param bconfig binary config; updated to the last solution (stages the
 * solver does not have are disabled with a warning)
 * @param resolution resolution sequence (BIN_RES)
 * @param outputdir output directory (created if missing)
 * @return EXIT_SUCCESS
 * @throws Collective_error if no stage of the solver is enabled, refinement
 * is requested for a star with inner shells (require_refinable_companions),
 * the resolution has steps left without TOTAL or HEADON, the EOS type is
 * unknown or the solution file of bconfig is missing
 */
inline int BNS_XCTS_solution_driver(
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig,
    Parameter_sequence<FUKA_Config::BIN_PARAMS> const& resolution,
    std::string outputdir) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    require_solver_stages(bconfig, "BNS_XCTS", BNS_XCTS_detail::solver_stages);
    require_refinable_companions(bconfig, "BNS_XCTS", {false, false});
    require_solution_file(bconfig, rank);
    outputdir = prepare_outputdir(outputdir, rank);

    std::string const eos_type =
        bconfig.eos<std::string>(FUKA_Config::EOS_PARAMS::EOSTYPE,
                                 FUKA_Config::NODES::BCO1);
    int const status = FUKA_EOS::EOS_Function_Dispatcher::dispatch<
        BNS_XCTS_detail::solve_with_eos>(bconfig,
                                         eos_type,
                                         bconfig,
                                         resolution,
                                         outputdir,
                                         rank);
    MPI_Barrier(MPI_COMM_WORLD);
    return status;
}

/**
 * @brief Solve a sequence of BNSs (binary_sequence); stages the solver does
 * not have are disabled with a warning before the first setup. Collective.
 *
 * @tparam seq_t parameter sequence type
 * @param seqconfig sequence config
 * @param seq parameter sequence
 * @param resolution resolution sequence (BIN_RES)
 * @param outputdir output directory
 * @return exit status of the last solution
 * @throws Collective_error if no stage of the solver is enabled or
 * refinement is requested for a star with inner shells
 * (require_refinable_companions), before anything is solved
 */
template <class seq_t>
int BNS_XCTS_sequence(
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& seqconfig,
    seq_t const& seq,
    Parameter_sequence<FUKA_Config::BIN_PARAMS> const& resolution,
    std::string outputdir) {
    using config_t = FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>;
    require_solver_stages(seqconfig,
                          "BNS_XCTS",
                          BNS_XCTS_detail::solver_stages);
    require_refinable_companions(seqconfig, "BNS_XCTS", {false, false});
    return binary_sequence(
        seqconfig,
        seq,
        resolution,
        outputdir,
        {"ns", "ns"},
        {FUKA_Config::NODES::BCO1, FUKA_Config::NODES::BCO2},
        [](config_t& c) { BNS_XCTS_setup_bin_config(c); },
        [](config_t& c) { BNS_XCTS_setup_space(c); },
        [&](config_t& c) {
            return BNS_XCTS_solution_driver(c, resolution, outputdir);
        });
}

/** @}*/
}  // namespace Kadath::FUKA_Solvers
