/**
 * @file ns_isotropic_solver_base.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Base of the quasi-isotropic NS solvers: checkpoints, iteration limit,
 * solution reuse.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2022, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <cstdlib>
#include <filesystem>
#include <sstream>
#include <stdexcept>
#include <string>
#include "Configurator/config_bco.hpp"
#include "Configurator/config_binary.hpp"
#include "EOS/EOS.hh"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"
#include "bco_utilities.hpp"
#include "coord_fields.hpp"
#include "kadath.hpp"
#include "kadath_adapted.hpp"
#include "name_tools.hpp"

/** \addtogroup Solver_base
 * \ingroup FUKA
 * Various FUKA initial data solvers
 * @{
 */

namespace Kadath {
namespace FUKA_Solvers {

/**
 * @brief Base of the quasi-isotropic NS solvers (NS_isotropic_NOROT,
 * NS_isotropic_UNIFORM_ROT, NS_isotropic_DIFF_ROT)
 *
 * @tparam config_t Configurator type
 * @tparam space_t Numerical space type
 */
template <typename config_t, typename space_t>
class NS_isotropic_base {
   public:
    using base_config_t = std::decay_t<config_t>;
    using base_space_t = std::decay_t<space_t>;

   protected:
    space_t& space;
    config_t& bconfig;
    const int ndom;
    FUKA_Config::STAGES solver_stage;

   public:
    NS_isotropic_base(config_t& config_in, space_t& space_in)
        : space(space_in),
          bconfig(config_in),
          ndom(space_in.get_nbr_domains()) {}

    virtual ~NS_isotropic_base() = default;

   protected:
    virtual void print_diagnostics(const System_of_eqs& syst,
                                   const int ite,
                                   const double conv) const = 0;
    virtual std::string converged_filename(const std::string stage) const = 0;
    virtual void save_to_file() const = 0;

    /// Write the current solution with only the current stage enabled
    /// (rank 0 only).
    void checkpoint() const {
        auto const final_stages{bconfig.return_stages()};
        auto& stages = bconfig.return_stages();
        stages.fill(false);
        stages[this->solver_stage] = true;
        save_to_file();
        stages = final_stages;
    }

    /**
     * @brief Stop when the iterations exceed MAX_ITER (shared
     * check_max_iter_exceeded: termination checkpoint, Collective_error).
     * Collective.
     * @param ite iteration
     * @param conv current convergence
     * @throws Collective_error if the iterations are exceeded
     */
    void check_max_iter_exceeded(int const ite, double const conv) const {
        FUKA_Solvers::check_max_iter_exceeded(
            bconfig,
            ite,
            conv,
            [&] { return converged_filename("termination_chkpt"); },
            [&] { checkpoint(); });
    }

   public:
    void set_solver_stage(FUKA_Config::STAGES const _stage) {
        this->solver_stage = _stage;
    }
};

/** @}*/
}  // namespace FUKA_Solvers
}  // namespace Kadath
