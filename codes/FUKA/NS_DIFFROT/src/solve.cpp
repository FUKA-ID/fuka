/**
 * @file solve.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief NS_XCTS solver code for differentially rotating neutron stars: writes
 * an example config or solves the star or sequence of a config.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include "FUKA_Solvers/NS_XCTS/NS_XCTS_driver.hpp"
#include "FUKA_Solvers/utilities/sequences/ns_sequence.hpp"
#include "FUKA_Solvers/utilities/sequences/parameter_sequence.hpp"
#include "FUKA_Solvers/utilities/sequences/sequence_utilities.hpp"
#include "FUKA_Solvers/utilities/solver/fuka_main.hpp"
#include "FUKA_Solvers/utilities/solver/solver_startup.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"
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

    using config_t = kadath_config_boost<BCO_NS_INFO>;
    using InitSolver = Initialize_Solver<config_t>;

    // Initialize static member variables
    InitSolver::input_configname = "initial_ns.info";
    InitSolver::rank = rank;

    // Run initialize routine based on CLI arguments
    InitSolver::init_solver(argc, argv);
    config_t bconfig = InitSolver::bconfig;

    if (InitSolver::example_setup) {
        if (rank == 0) {
            // Generate <example name>.info and terminate
            if (InitSolver::minimal_config) {
                bconfig.set_minimal_defaults();
                bconfig.set_stage(STAGES::UNIFORM_ROT) = true;
                bconfig.set_stage(STAGES::DIFF_ROT) = true;
                bconfig.control(CONTROLS::SEQUENCES) = InitSolver::setup_first;
                bconfig.control(CONTROLS::USE_ISO_SOLVER) = true;
                initialize_diffrot(bconfig);
                bconfig.write_minimal_config();
            } else {
                bconfig.set_defaults();
                bconfig.set_stage(STAGES::UNIFORM_ROT) = true;
                bconfig.set_stage(STAGES::DIFF_ROT) = true;
                bconfig.control(CONTROLS::SEQUENCES) = InitSolver::setup_first;
                bconfig.control(CONTROLS::USE_ISO_SOLVER) = true;
                initialize_diffrot(bconfig);
                bconfig.write_config();
            }
        }
    } else {
        // We now have to assume bconfig is a minimal config
        // that contains sequences _init/_final
        run_on_every_rank("reading the config", [&] { bconfig.open_config(); });
        Kadath::FUKA_Solvers::init_eos(bconfig);
        bconfig.control(CONTROLS::SEQUENCES) = InitSolver::setup_first;

        Tree tree;
        pt::read_info(bconfig.config_filename_abs(), tree);
        if (number_of_sequences(tree, MBCO_PARAMS, "ns") > 1)
            throw Collective_error(
                "only one parameter can be varied in a sequence");

        Parameter_sequence<BCO_PARAMS> resolution =
            parse_seq_tree(tree, "ns", "res", BCO_PARAMS::BCO_RES);
        verify_resolution_sequence(bconfig, resolution);

        ns_sequence seq = find_ns_sequence(tree);
        if (seq.is_set()) {
            auto [branch_name, key, val] =
                Kadath::FUKA_Config_Utils::find_leaf(tree, "N");
            if (!key.empty())
                seq.set_N(std::stoi(val));
        }

        verify_ns_fixing_values(bconfig, seq);
        initialize_config_from_fixing_values(bconfig, seq);
        NS_XCTS_driver(bconfig, seq, resolution, InitSolver::outputdir);
    }
    MPI_Finalize();
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    return Kadath::FUKA_Solvers::run_fuka_main(argc, argv, code_main);
}
