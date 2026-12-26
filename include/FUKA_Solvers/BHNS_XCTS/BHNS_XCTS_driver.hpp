/**
 * @file BHNS_XCTS_driver.hpp
 * @author Samuel Tootle
 * @brief Drivers of the BHNS solver: a single binary through its stages and
 * resolution steps, and sequences.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <mpi.h>
#include <string>
#include <vector>

#include "BHNS_XCTS.hpp"
#include "EOS/FUKA_EOS_Utilities.hh"
#include "FUKA_Solvers/utilities/binary/binary_driver.hpp"
#include "FUKA_Solvers/utilities/refinement/refinement_driver.hpp"
#include "utilities/BHNS_XCTS_setup.hpp"

/**
 * \addtogroup BHNS_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

namespace BHNS_XCTS_detail {
/// Stages of the BHNS solver, in solve order.
inline std::vector<FUKA_Config::STAGES> const solver_stages{
    FUKA_Config::STAGES::TOTAL_BC,
    FUKA_Config::STAGES::ECC_RED};

/// Only TOTAL_BC (hydrostatic equilibrium; ECC_RED only rescales the matter)
/// carries the resolution steps and the refinement.
inline Binary_resolution_stepping const
    stepping{{FUKA_Config::STAGES::TOTAL_BC}, false, true};

/**
 * @brief Solve one stage, TOTAL_BC or ECC_RED (names with `_COROT` for a
 * corotating binary). With FIXED_GOMEGA, TOTAL_BC is solved by hydro
 * rescaling at the fixed orbital frequency (`TOTAL_BC_FIXED_OMEGA`); a new
 * setup (SEQUENCES on) then continues in hydrostatic equilibrium with
 * SEQUENCES and FIXED_GOMEGA switched off.
 * @tparam eos_t EOS type
 * @param solver the solver
 * @param bconfig its config
 * @param stage the stage
 * @return false if the (last) solution was reused
 */
template <class eos_t>
bool solve_stage(
    BHNS_XCTS<eos_t>& solver,
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig,
    FUKA_Config::STAGES const stage) {
    std::string const corot{
        bconfig.control(FUKA_Config::CONTROLS::COROT_BIN) ? "_COROT" : ""};
    auto solve_as = [&](std::string const& name) {
        solver.set_solver_stage() = stage;
        solver.set_stagename() = name + corot;
        return solver.solve();
    };
    if (stage == FUKA_Config::STAGES::ECC_RED)
        return solve_as("ECC_RED");
    if (!bconfig.control(FUKA_Config::CONTROLS::FIXED_GOMEGA))
        return solve_as("TOTAL_BC");
    bool const solved = solve_as("TOTAL_BC_FIXED_OMEGA");
    if (!bconfig.control(FUKA_Config::CONTROLS::SEQUENCES))
        return solved;
    bconfig.control(FUKA_Config::CONTROLS::SEQUENCES) = false;
    bconfig.control(FUKA_Config::CONTROLS::FIXED_GOMEGA) = false;
    return solve_as("TOTAL_BC");
}

/// Solve with EOS eos_t (EOS dispatch of BHNS_XCTS_solution_driver).
template <class eos_t>
struct solve_with_eos {
    int operator()(
        FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig,
        Parameter_sequence<FUKA_Config::BIN_PARAMS> const& resolution,
        std::string const& outputdir,
        int const rank) {
        BHNS_XCTS<eos_t> solver(&bconfig, resolution, outputdir, rank);
        solver.solve_stages(
            solver_stages,
            stepping,
            [&](FUKA_Config::STAGES const stage) {
                return solve_stage(solver, bconfig, stage);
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
}  // namespace BHNS_XCTS_detail

/**
 * @brief Solve one BHNS from its config (initial guess or previous
 * solution) through its enabled stages TOTAL_BC, ECC_RED
 * (FUKA_XCTS_Binary_base::solve_stages): TOTAL_BC steps the resolution up to
 * the final one and, with CONTROLS::REFINE, is refined
 * (refinement::refine_solution: the refined solution replaces it, the
 * intermediate ones are kept in a subdirectory); ECC_RED, which only rescales
 * the matter, is then solved on that grid. Without TOTAL_BC the resolution is
 * not stepped and the solution not refined. Collective.
 *
 * @param bconfig binary config; updated to the last solution (stages the
 * solver does not have, e.g. TOTAL, are disabled with a warning)
 * @param resolution resolution sequence (BIN_RES)
 * @param outputdir output directory (created if missing)
 * @return EXIT_SUCCESS
 * @throws Collective_error if no stage of the solver is enabled, refinement
 * is requested for a star with inner shells (require_refinable_companions),
 * the resolution has steps left without TOTAL_BC, the EOS type is unknown or
 * the solution file of bconfig is missing
 */
inline int BHNS_XCTS_solution_driver(
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig,
    Parameter_sequence<FUKA_Config::BIN_PARAMS> const& resolution,
    std::string outputdir) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    require_solver_stages(bconfig,
                          "BHNS_XCTS",
                          BHNS_XCTS_detail::solver_stages);
    require_refinable_companions(bconfig, "BHNS_XCTS", {false, true});
    require_solution_file(bconfig, rank);
    outputdir = prepare_outputdir(outputdir, rank);

    std::string const eos_type =
        bconfig.eos<std::string>(FUKA_Config::EOS_PARAMS::EOSTYPE,
                                 FUKA_Config::NODES::BCO1);
    int const status = FUKA_EOS::EOS_Function_Dispatcher::dispatch<
        BHNS_XCTS_detail::solve_with_eos>(bconfig,
                                          eos_type,
                                          bconfig,
                                          resolution,
                                          outputdir,
                                          rank);
    MPI_Barrier(MPI_COMM_WORLD);
    return status;
}

/**
 * @brief Solve a sequence of BHNSs (binary_sequence); stages the solver does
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
int BHNS_XCTS_sequence(
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& seqconfig,
    seq_t const& seq,
    Parameter_sequence<FUKA_Config::BIN_PARAMS> const& resolution,
    std::string outputdir) {
    using config_t = FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>;
    require_solver_stages(seqconfig,
                          "BHNS_XCTS",
                          BHNS_XCTS_detail::solver_stages);
    require_refinable_companions(seqconfig, "BHNS_XCTS", {false, true});
    return binary_sequence(
        seqconfig,
        seq,
        resolution,
        outputdir,
        {"ns", "bh"},
        {FUKA_Config::NODES::BCO1},
        [](config_t& c) { BHNS_XCTS_setup_bin_config(c); },
        [](config_t& c) { BHNS_XCTS_setup_space(c); },
        [&](config_t& c) {
            return BHNS_XCTS_solution_driver(c, resolution, outputdir);
        });
}

/** @}*/
}  // namespace Kadath::FUKA_Solvers
