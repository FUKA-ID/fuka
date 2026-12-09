/**
 * @file solve.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief BH_XCTS solver code for isolated black holes: writes an example config
 * or solves the black hole or sequence of a config.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include "FUKA_Solvers/BH_XCTS/BH_XCTS_driver.hpp"
#include "FUKA_Solvers/utilities/sequences/parameter_sequence.hpp"
#include "FUKA_Solvers/utilities/solver/fuka_main.hpp"
#include "FUKA_Solvers/utilities/solver/solver_startup.hpp"
#include "mpi.h"

using namespace Kadath::FUKA_Config;
using namespace Kadath::FUKA_Solvers;

static int code_main(int argc, char** argv) {
    int rc = MPI_Init(&argc, &argv);
    if (rc != MPI_SUCCESS) {
        cerr << "Error starting MPI" << endl;
        MPI_Abort(MPI_COMM_WORLD, rc);
    }
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    using config_t = kadath_config_boost<BCO_BH_INFO>;
    using InitSolver = Initialize_Solver<config_t>;

    // Initialize static member variables
    InitSolver::input_configname = "initial_bh.info";
    InitSolver::rank = rank;

    // Run initialize routine based on CLI arguments
    InitSolver::init_solver(argc, argv);
    config_t bconfig = InitSolver::bconfig;

    if (InitSolver::example_setup) {
        if (rank == 0) {
            // Generate <example name>.info and terminate
            if (InitSolver::minimal_config) {
                bconfig.set_minimal_defaults();
                bconfig.write_minimal_config();
            } else {
                bconfig.set_defaults();
                bconfig.control(CONTROLS::SEQUENCES) = InitSolver::setup_first;
                bconfig.write_config();
            }
        }
    } else {
        // We now have to assume bconfig is a minimal config
        // that contains sequences _init/_final
        run_on_every_rank("reading the config", [&] { bconfig.open_config(); });
        bconfig.control(CONTROLS::SEQUENCES) = InitSolver::setup_first;

        auto tree = bconfig.get_config_tree();
        if (number_of_sequences(tree, MBCO_PARAMS, "bh") > 1)
            throw Collective_error(
                "only one parameter can be varied in a sequence");

        auto resolution =
            parse_seq_tree(tree, "bh", "res", BCO_PARAMS::BCO_RES);
        verify_resolution_sequence(bconfig, resolution);
        auto seq = find_sequence(tree, MBCO_PARAMS, "bh");

        if (!seq.is_set() && !bconfig.control(CONTROLS::SEQUENCES))
            BH_XCTS_driver(bconfig, resolution, InitSolver::outputdir);
        else {

            auto [branch_name, key, val] =
                Kadath::FUKA_Config_Utils::find_leaf(tree, "N");
            if (!key.empty())
                seq.set_N(std::stoi(val));
            BH_XCTS_sequence(bconfig, seq, resolution, InitSolver::outputdir);
        }
    }

    MPI_Finalize();
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    return Kadath::FUKA_Solvers::run_fuka_main(argc, argv, code_main);
}
