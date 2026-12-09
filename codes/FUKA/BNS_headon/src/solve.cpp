/**
 * @file solve.cpp
 * @author Samuel Tootle (sdtootle@gmail.com), L. Jens Papenfort
 * @brief BNS_XCTS solver code for head-on collisions of two neutron stars from
 * rest: writes an example config (-e / -m) or solves the binary or sequence of
 * a config.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <mpi.h>
#include <iostream>

#include "FUKA_Solvers/BNS_XCTS/BNS_XCTS_driver.hpp"
#include "FUKA_Solvers/utilities/solver/fuka_main.hpp"
#include "FUKA_Solvers/utilities/solver/solver_startup.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"

using namespace Kadath::FUKA_Config;
namespace solvers = ::Kadath::FUKA_Solvers;

static int code_main(int argc, char** argv) {
    int rc = MPI_Init(&argc, &argv);
    if (rc != MPI_SUCCESS) {
        std::cerr << "Error starting MPI" << std::endl;
        MPI_Abort(MPI_COMM_WORLD, rc);
    }
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    int err = EXIT_SUCCESS;

    using config_t = kadath_config_boost<BIN_INFO>;
    using InitSolver = solvers::Initialize_Solver<config_t>;
    InitSolver::input_configname = "initial_bns.info";
    InitSolver::rank = rank;
    InitSolver::init_solver(argc, argv);
    config_t bconfig = InitSolver::bconfig;

    if (InitSolver::example_setup) {
        if (rank == 0) {
            bconfig.initialize_binary({"ns", "ns"});
            if (InitSolver::minimal_config)
                bconfig.set_minimal_defaults();
            else
                bconfig.set_defaults();

            // head-on collision from rest: only the HEADON stage
            bconfig.set_stage_map(MBINHEADONSTAGE);
            bconfig.return_stages().fill(false);
            bconfig.set(BIN_PARAMS::DIST) = 50;
            bconfig.set_stage(STAGES::HEADON) = true;
            bconfig.control(CONTROLS::SEQUENCES) = InitSolver::setup_first;

            if (InitSolver::minimal_config) {
                bconfig.write_minimal_config();
            } else {
                solvers::BNS_XCTS_setup_bin_config(bconfig);
                bconfig.write_config();
            }
        }
    } else {
        bconfig.set_stage_map(MBINHEADONSTAGE);
        bconfig.open_config();
        bconfig.control(CONTROLS::SEQUENCES) = InitSolver::setup_first;
        solvers::init_eos(bconfig, NODES::BCO1);
        err = solvers::solve_binary_config(
            bconfig,
            InitSolver::outputdir,
            [](config_t& c, auto const& resolution, auto const& outputdir) {
                return solvers::BNS_XCTS_solution_driver(c,
                                                         resolution,
                                                         outputdir);
            },
            [](config_t& c,
               auto const& seq,
               auto const& resolution,
               auto const& outputdir) {
                return solvers::BNS_XCTS_sequence(c,
                                                  seq,
                                                  resolution,
                                                  outputdir);
            });
    }

    MPI_Finalize();
    return err;
}

int main(int argc, char** argv) {
    return Kadath::FUKA_Solvers::run_fuka_main(argc, argv, code_main);
}
