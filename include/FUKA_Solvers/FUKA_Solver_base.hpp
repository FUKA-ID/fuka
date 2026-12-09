/**
 * @file FUKA_Solver_base.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Interface every FUKA solver implements: I/O, system set-up, Newton
 * iterations, resolution steps.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2022, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <cstdlib>
#include <string>

#include "Configurator/config_bco.hpp"
#include "Configurator/config_binary.hpp"
#include "EOS/EOS.hh"
#include "bco_utilities.hpp"
#include "coord_fields.hpp"

#include "codes_utilities.hpp"
#include "kadath.hpp"
#include "kadath_adapted.hpp"
#include "name_tools.hpp"

#include "FUKA_Solvers/utilities/config/config_utils.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"

#include "FUKA_Solvers/utilities/sequences/parameter_sequence.hpp"

#if defined __cpp_lib_filesystem && __cpp_lib_filesystem < 201703L
#include <experimental/filesystem>
namespace fs = std::experimental::filesystem;
#else
#include <filesystem>
namespace fs = std::filesystem;
#endif

/** \addtogroup Solver_base
 * \ingroup FUKA
 * Various FUKA initial data solvers
 * @{
 */

namespace Kadath::FUKA_Solvers {

/**
 * @brief Interface of every FUKA solver: solution I/O, resolution steps and
 * regrid, and the system of equations of the current stage.
 */
struct FUKA_Solver_base {
   protected:
    internal_variable(int, rank)
    internal_variable(int, verbosity)
    internal_variable(int, ndom)
    internal_variable(int, last_stage_idx)
    internal_variable(std::string, outputdir)
    internal_variable(std::string, stagename)
    internal_variable(FUKA_Config::STAGES, solver_stage);

    virtual ~FUKA_Solver_base() = default;

   protected:
    FUKA_Solver_base()
        : rank(0),
          verbosity(0),
          ndom(-1),
          last_stage_idx(FUKA_Config::STAGES::NUM_STAGES),
          solver_stage(FUKA_Config::STAGES::NUM_STAGES),
          outputdir("./"),
          stagename("") {}

    FUKA_Solver_base(int const rank_,
                     int const verbosity_,
                     int const ndom_,
                     int const last_stage_idx_,
                     std::string const& outputdir_,
                     std::string const& stagename_)
        : rank(rank_),
          verbosity(verbosity_),
          ndom(ndom_),
          last_stage_idx(last_stage_idx_),
          solver_stage(FUKA_Config::STAGES::NUM_STAGES),
          outputdir(outputdir_),
          stagename(stagename_) {}

    // I/O
    virtual std::string converged_filename(const std::string stage) const = 0;
    virtual void save_solution_to_file() const = 0;
    virtual void load_solution_from_file() = 0;
    virtual void initialize_support_containers() = 0;
    virtual void update_config_quantities() = 0;
    virtual void print_diagnostics(const int ite, const double conv) const = 0;

   public:
    /// Release the system, the support containers, the solution fields and
    /// then the space, in this order: Kadath fields read their domains when
    /// they are destroyed (Solution_snapshot::restore relies on it).
    virtual void reset_all_ptrs() = 0;

    // resolution steps
    virtual bool increment_resolution() = 0;
    virtual void regrid() = 0;

    /**
     * @brief Lower the config's resolution to the largest one every measured
     * domain of the loaded space has, if the config asks for more: the solve
     * and its file name then describe the space, and resolution steps reach
     * the config's value. Default: nothing.
     */
    virtual void match_resolution_to_space() {}

    // system of equations
    virtual void syst_init() = 0;
    virtual void setup_syst() = 0;
    virtual void do_newton() = 0;

   protected:
    void reload() {
        reset_all_ptrs();
        load_solution_from_file();
        initialize_support_containers();
        match_resolution_to_space();
    }
};

/** @}*/
}  // namespace Kadath::FUKA_Solvers