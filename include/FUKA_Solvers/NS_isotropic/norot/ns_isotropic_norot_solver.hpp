/**
 * @file NS_isotropic_NOROT.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Quasi-isotropic, non-rotating NS solver.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2023, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include "FUKA_Solvers/NS_isotropic/ns_isotropic_solver_base.hpp"
#include "FUKA_Solvers/utilities/sequences/ns_sequence.hpp"

/**
 * \addtogroup NS_isotropic
 * \ingroup FUKA
 * @{*/

namespace Kadath {
namespace FUKA_Solvers {

template <class eos_t,
          typename config_t,
          typename space_t = Space_polar_adapted>
class NS_isotropic_NOROT : public NS_isotropic_base<config_t, space_t> {
   public:
    using typename NS_isotropic_base<config_t, space_t>::base_config_t;
    using typename NS_isotropic_base<config_t, space_t>::base_space_t;

   private:
    Scalar& nu;
    Scalar& lap_Aterm;
    Scalar& logh;
    Scalar& lap_Bterm;
    std::unique_ptr<ns_sequence const> seq;

    /// Specify base class members used to avoid this->
    using NS_isotropic_base<config_t, space_t>::space;
    using NS_isotropic_base<config_t, space_t>::bconfig;
    using NS_isotropic_base<config_t, space_t>::ndom;
    using NS_isotropic_base<config_t, space_t>::check_max_iter_exceeded;
    using NS_isotropic_base<config_t, space_t>::checkpoint;
    using NS_isotropic_base<config_t, space_t>::solver_stage;

   public:
    /// solver is not trivially constructable since Kadath containers are not
    /// trivially constructable
    NS_isotropic_NOROT() = delete;

    NS_isotropic_NOROT(config_t& config_in,
                       space_t& space_in,
                       Scalar& nu_in,
                       Scalar& lap_Aterm_in,
                       Scalar& logh_in,
                       Scalar& lap_Bterm_in);

    /// syst always requires the same initialization for the stages
    void syst_init(System_of_eqs& syst);

    /// diagnostics at runtime
    void print_diagnostics(const System_of_eqs& syst,
                           const int ite = 0,
                           const double conv = 0) const override;

    std::string converged_filename(const std::string stage = "") const override;

    void save_to_file() const override {
        Kadath::bco_utils::save_to_file(space,
                                        bconfig,
                                        lap_Aterm,
                                        nu,
                                        logh,
                                        lap_Bterm);
    }

    /// solver driver
    void solve();
    void solve(ns_sequence const* sequence_in);

    /// solver stages
    void norot_stage(bool fixed = false);

    void update_config_quantities(System_of_eqs& syst);
};

/** @}*/
}  // namespace FUKA_Solvers
}  // namespace Kadath

#include "ns_isotropic_norot_solver_imp.cpp"
#include "ns_isotropic_norot_stages.cpp"