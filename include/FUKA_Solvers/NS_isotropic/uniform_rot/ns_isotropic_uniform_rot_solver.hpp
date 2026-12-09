/**
 * @file NS_isotropic_UNIFORM_ROT.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Quasi-isotropic, uniformly rotating NS solver.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2023, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <memory>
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
class NS_isotropic_UNIFORM_ROT : public NS_isotropic_base<config_t, space_t> {
   public:
    using typename NS_isotropic_base<config_t, space_t>::base_config_t;
    using typename NS_isotropic_base<config_t, space_t>::base_space_t;

   private:
    Scalar& nu;
    Scalar& lap_Aterm;
    Scalar& logh;
    Scalar& lap_Bterm;
    Scalar& lap_wterm;
    std::unique_ptr<ns_sequence const> seq;
    bool keplerian{false};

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
    NS_isotropic_UNIFORM_ROT() = delete;

    NS_isotropic_UNIFORM_ROT(config_t& config_in,
                             space_t& space_in,
                             Scalar& nu_in,
                             Scalar& lap_Aterm_in,
                             Scalar& logh_in,
                             Scalar& lap_Bterm_in,
                             Scalar& lap_wterm_in);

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
                                        lap_Bterm,
                                        lap_wterm);
    }

    /// solver driver
    void solve();
    void solve(ns_sequence const* sequence_in);

    /// solver stages
    void uniform_rot_stage(bool slowrot = false);
    void keplerian_rot_stage();

    // Update bconfig(HC) and bconfig(NC)
    void update_config_quantities(System_of_eqs& syst) {
        auto rs = bco_utils::get_rmin_rmax(space, 1);
        bconfig.set(FUKA_Config::BCO_PARAMS::RMID) = rs[0];

        // compute the ADM mass as surface integral at infinity
        Val_domain integMadm(syst.give_val_def("intMadm")()(ndom - 1));
        double Madm = space.get_domain(ndom - 1)->integ(integMadm, OUTER_BC);
        bconfig.set(FUKA_Config::BCO_PARAMS::MADM) = Madm;

        // compute the baryonic mass at volume integral from the given integrant
        double baryonic_mass = syst.give_val_def("intMb")()(0).integ_volume() +
                               syst.give_val_def("intMb")()(1).integ_volume();
        bconfig.set(FUKA_Config::BCO_PARAMS::MB) = baryonic_mass;

        auto loghc = bco_utils::get_boundary_val(0, logh, INNER_BC);

        // compute the ADM Angular Momentum as surface integral at infinity
        Val_domain integJ(syst.give_val_def("intJ")()(ndom - 1));
        double Jadm = space.get_domain(ndom - 1)->integ(integJ, OUTER_BC);
        double chi = Jadm / Madm / Madm;

        if (seq) {
            auto idx{seq->mass_idx()};
            switch (idx) {
                case FUKA_Config::BCO_PARAMS::HC:
                    bconfig.set(FUKA_Config::BCO_PARAMS::NC) =
                        EOS<eos_t, DENSITY>::get(
                            bconfig(FUKA_Config::BCO_PARAMS::HC));
                    break;
                case FUKA_Config::BCO_PARAMS::NC:
                    bconfig.set(FUKA_Config::BCO_PARAMS::HC) = std::exp(loghc);
                    break;
                default:
                    bconfig.set(FUKA_Config::BCO_PARAMS::HC) = std::exp(loghc);
                    bconfig.set(FUKA_Config::BCO_PARAMS::NC) =
                        EOS<eos_t, DENSITY>::get(
                            bconfig(FUKA_Config::BCO_PARAMS::HC));
                    break;
            }

            idx = seq->spin_idx();
            switch (idx) {
                case FUKA_Config::BCO_PARAMS::CHI:
                    break;
                default:
                    bconfig.set(FUKA_Config::BCO_PARAMS::CHI) = chi;
                    break;
            }
        } else {
            bconfig.set(FUKA_Config::BCO_PARAMS::NC) =
                EOS<eos_t, DENSITY>::get(bconfig(FUKA_Config::BCO_PARAMS::HC));
            bconfig.set(FUKA_Config::BCO_PARAMS::CHI) = chi;
        }
    }
};

/** @}*/
}  // namespace FUKA_Solvers
}  // namespace Kadath

#include "ns_isotropic_uniform_rot_solver_imp.cpp"
#include "ns_isotropic_uniform_rot_stages.cpp"