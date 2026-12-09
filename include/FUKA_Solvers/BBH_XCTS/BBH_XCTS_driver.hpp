/**
 * @file BBH_XCTS_driver.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Drivers of the BBH solver: a single binary through its stages and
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

#include "BBH_XCTS.hpp"
#include "FUKA_Solvers/utilities/binary/binary_driver.hpp"
#include "FUKA_Solvers/utilities/refinement/refinement_driver.hpp"
#include "utilities/BBH_XCTS_setup.hpp"

/**
 * \addtogroup BBH_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

namespace BBH_XCTS_detail {
/// Stages of the BBH solver, in solve order.
inline std::vector<FUKA_Config::STAGES> const solver_stages{
    FUKA_Config::STAGES::TOTAL_BC,
    FUKA_Config::STAGES::ECC_RED};

/// The last enabled stage carries the resolution steps.
inline Binary_resolution_stepping const stepping{};

/**
 * @brief Solve one stage: TOTAL_BC (first at the fixed orbital frequency if
 * FIXED_GOMEGA, `TOTAL_BC_FIXED_OMEGA`, then in quasi-equilibrium;
 * FIXED_GOMEGA is switched off) or ECC_RED.
 * @param solver the solver
 * @param bconfig its config
 * @param stage the stage
 * @return false if the (last) solution was reused
 */
inline bool solve_stage(
    BBH_XCTS& solver,
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig,
    FUKA_Config::STAGES const stage) {
    auto solve_as = [&](std::string const& name) {
        solver.set_solver_stage() = stage;
        solver.set_stagename() = name;
        return solver.solve();
    };
    if (stage == FUKA_Config::STAGES::ECC_RED)
        return solve_as("ECC_RED");
    if (bconfig.control(FUKA_Config::CONTROLS::FIXED_GOMEGA)) {
        solve_as("TOTAL_BC_FIXED_OMEGA");
        bconfig.control(FUKA_Config::CONTROLS::FIXED_GOMEGA) = false;
    }
    return solve_as("TOTAL_BC");
}
}  // namespace BBH_XCTS_detail

/**
 * @brief Solve one BBH from its config (initial guess or previous
 * solution): every enabled stage at the initial resolution, then the last
 * enabled stage again after each resolution step
 * (FUKA_XCTS_Binary_base::solve_stages); with CONTROLS::REFINE the final
 * solution is refined (refinement::refine_solution: the refined solution
 * replaces it, the intermediate ones are kept in a subdirectory).
 * Collective.
 *
 * @param bconfig binary config; updated to the last solution (stages the
 * solver does not have are disabled with a warning)
 * @param resolution resolution sequence (BIN_RES)
 * @param outputdir output directory (created if missing)
 * @return EXIT_SUCCESS
 * @throws Collective_error if no stage of the solver is enabled or the
 * solution file of bconfig is missing
 */
inline int BBH_XCTS_solution_driver(
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig,
    Parameter_sequence<FUKA_Config::BIN_PARAMS> const& resolution,
    std::string outputdir) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    require_solver_stages(bconfig, "BBH_XCTS", BBH_XCTS_detail::solver_stages);
    require_solution_file(bconfig, rank);
    outputdir = prepare_outputdir(outputdir, rank);

    BBH_XCTS solver(&bconfig, resolution, outputdir, rank);
    solver.solve_stages(BBH_XCTS_detail::solver_stages,
                        BBH_XCTS_detail::stepping,
                        [&](FUKA_Config::STAGES const stage) {
                            return BBH_XCTS_detail::solve_stage(solver,
                                                                bconfig,
                                                                stage);
                        });
    if (bconfig.control(FUKA_Config::CONTROLS::REFINE))
        refinement::refine_solution(solver,
                                    refinement::read_refinement_config(bconfig),
                                    outputdir);
    MPI_Barrier(MPI_COMM_WORLD);
    return EXIT_SUCCESS;
}

/**
 * @brief Solve a sequence of BBHs (binary_sequence); stages the solver does
 * not have are disabled with a warning before the first setup. Collective.
 *
 * @tparam seq_t parameter sequence type
 * @param seqconfig sequence config
 * @param seq parameter sequence
 * @param resolution resolution sequence (BIN_RES)
 * @param outputdir output directory
 * @return exit status of the last solution
 * @throws Collective_error if no stage of the solver is enabled
 */
template <class seq_t>
int BBH_XCTS_sequence(
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& seqconfig,
    seq_t const& seq,
    Parameter_sequence<FUKA_Config::BIN_PARAMS> const& resolution,
    std::string outputdir) {
    using config_t = FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>;
    require_solver_stages(seqconfig,
                          "BBH_XCTS",
                          BBH_XCTS_detail::solver_stages);
    return binary_sequence(
        seqconfig,
        seq,
        resolution,
        outputdir,
        {"bh", "bh"},
        {},
        [](config_t& c) { BBH_XCTS_setup_bin_config(c); },
        [](config_t& c) { BBH_XCTS_setup_space(c); },
        [&](config_t& c) {
            return BBH_XCTS_solution_driver(c, resolution, outputdir);
        });
}

/** @}*/
}  // namespace Kadath::FUKA_Solvers
