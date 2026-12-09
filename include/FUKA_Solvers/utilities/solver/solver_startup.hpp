/**
 * @file solver_startup.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Start-up of the solver codes: command line, config and output
 * directory.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2022, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <iostream>
#include <string>
#include "FUKA_Solvers/utilities/solver/fuka_main.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"
#if defined __cpp_lib_filesystem && __cpp_lib_filesystem < 201703L
#include <experimental/filesystem>
namespace fs = std::experimental::filesystem;
#else
#include <filesystem>
namespace fs = std::filesystem;
#endif

namespace Kadath {
namespace FUKA_Solvers {
/**
 * \addtogroup Solver_startup
 * \ingroup FUKA
 * @{*/
/**
 * Initialize_Solver
 *
 * Static class to handle the boiler plate code at the start of all
 * the FUKA solver codes.
 *
 */
template <class config_t>
class Initialize_Solver {
    // static member variables
   public:
    static std::string outputdir;
    static std::string input_configname;
    static bool example_setup;
    static bool setup_first;
    static bool minimal_config;
    static config_t bconfig;
    static int rank;

   public:
    static void init_solver(int argc, char** argv);
};

// static member initialization
template <class config_t>
std::string Initialize_Solver<config_t>::outputdir = "./";

template <class config_t>
std::string Initialize_Solver<config_t>::input_configname;

template <class config_t>
bool Initialize_Solver<config_t>::example_setup = false;

template <class config_t>
bool Initialize_Solver<config_t>::setup_first = false;

template <class config_t>
bool Initialize_Solver<config_t>::minimal_config = true;

template <class config_t>
config_t Initialize_Solver<config_t>::bconfig;

template <class config_t>
int Initialize_Solver<config_t>::rank = 0;

template <class config_t>
void Initialize_Solver<config_t>::init_solver(int argc, char** argv) {
    // Necessary to get default construction
    Initialize_Solver<config_t>::bconfig = config_t();
    if (argc < 2) {
        if (Initialize_Solver::rank == 0) {
            std::cout << "INFO config file missing - generating a minimal setup"
                      << std::endl
                      << "Modify as needed before rerunning `solve "
                      << Initialize_Solver::input_configname
                      << " <outputdir>`\n"
                      << "For a full setup, rerun with `solve full`\n";
        }
        Initialize_Solver::example_setup = Initialize_Solver::setup_first =
            true;
    }

    // if the input config is called something other than the default filename
    // check if we have a dat file associated with it.  If not, create a dat
    // file based on the info file before solving.
    else if (Initialize_Solver::input_configname != std::string{argv[1]}) {
        std::string arg1 = std::string{argv[1]};
        if (arg1 == "full") {
            Initialize_Solver<config_t>::minimal_config = false;
            if (Initialize_Solver::rank == 0) {
                std::cout
                    << "INFO config file missing - generating a full setup"
                    << std::endl
                    << "Modify as needed before rerunning `solve "
                    << Initialize_Solver::input_configname << " <outputdir>`\n";
            }
            Initialize_Solver::example_setup = Initialize_Solver::setup_first =
                true;
        } else {
            Initialize_Solver::input_configname = arg1;
            Initialize_Solver::bconfig.set_filename(
                Initialize_Solver::input_configname);

            std::string input_setupname =
                Initialize_Solver::bconfig.space_filename();

            // decided on all ranks together, so every rank takes the same
            // branch (a file seen by only some ranks is an error)
            require_file(Initialize_Solver::input_configname,
                         "config file (check for typos)");
            if (file_on_all_ranks(input_setupname)) {
                if (Initialize_Solver::rank == 0)
                    std::cout << "Solving based on previous solution: "
                              << Initialize_Solver::input_configname
                              << std::endl;
            } else {
                if (Initialize_Solver::rank == 0) {
                    std::cout << "No dat file associated with : "
                              << Initialize_Solver::input_configname
                              << std::endl;
                    std::cout << "Creating a setup based on config file..."
                              << std::endl;
                }
                Initialize_Solver::setup_first = true;
            }
        }
    } else {
        // if the default <example name>.info file is used, we always start
        // over.
        Initialize_Solver::setup_first = true;
    }

    if (argc > 2)
        Initialize_Solver::outputdir = std::string{argv[2]};

    Initialize_Solver::bconfig.set_filename(
        Initialize_Solver::input_configname);

    // ranks > 0 stay quiet; a fatal error still reaches the saved stderr
    if (Initialize_Solver::rank > 0)
        silence_output();
}

/** @}*/
}  // namespace FUKA_Solvers
}  // namespace Kadath