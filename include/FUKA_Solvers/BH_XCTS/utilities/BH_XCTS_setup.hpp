/**
 * @file BH_XCTS_setup.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Space and initial guess of an isolated black hole.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <vector>

#include "FUKA_Solvers/utilities/fields/scalar_calculations.hpp"
#include "FUKA_Solvers/utilities/solver/isolated_solution.hpp"
#include "bco_utilities.hpp"
#include "kadath_adapted_bh.hpp"

/**
 * \addtogroup BH_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

namespace BH_XCTS_detail {
/// The hole's nucleus; it and the outer homothetic shell around it lie
/// inside the excision surface.
constexpr int nucleus = 0;

/**
 * @brief Space of an isolated BH from its config: BCO_RES (N_phi =
 * BCO_RES - 1), NSHELLS shells between RMID and ROUT. Unless
 * USE_CONFIG_VARS, the radii are first estimated from the Christodoulou mass
 * and a typical conformal factor on the horizon (bco_utils::psi): RIN = MCH
 * / psi^2, RMID = 2 RIN, ROUT = 4 RMID.
 *
 * @tparam config_t Configurator type
 * @param bconfig BH config; RIN, RMID, ROUT updated unless USE_CONFIG_VARS
 * @return the space
 */
template <typename config_t>
Space_adapted_bh make_space(config_t& bconfig) {
    using namespace FUKA_Config;
    int const dim = bconfig(BCO_PARAMS::DIM);
    int const res = bconfig(BCO_PARAMS::BCO_RES);
    Dim_array orders(dim);
    orders.set(0) = res;
    orders.set(1) = res;
    orders.set(2) = res - 1;

    Point center(dim);
    for (int i = 1; i <= dim; i++)
        center.set(i) = 0;

    if (!bconfig.control(CONTROLS::USE_CONFIG_VARS)) {
        bconfig.set(BCO_PARAMS::RIN) = bconfig(BCO_PARAMS::MCH) *
                                       bco_utils::invpsisq;
        bconfig.set(BCO_PARAMS::RMID) = 2 * bconfig(BCO_PARAMS::MCH) *
                                        bco_utils::invpsisq;
        bconfig.set(BCO_PARAMS::ROUT) = 4 * bconfig(BCO_PARAMS::RMID);
    }
    int const ndom = 4 + int(bconfig(BCO_PARAMS::NSHELLS));
    std::vector<double> bounds(ndom - 1);
    bco_utils::set_isolated_BH_bounds(bounds, bconfig);
    return Space_adapted_bh(CHEB_TYPE, center, orders, bounds);
}
}  // namespace BH_XCTS_detail

/**
 * @brief Write the initial guess of an isolated BH (BH_XCTS_detail::
 * make_space):
 * lapse and conformal factor 1 outside the excision surface, conformal
 * factor bco_utils::psi on the horizon shell, zero shift.
 *
 * @tparam config_t Configurator type
 * @param bconfig BH config, filename and outputdir set; RIN, RMID, ROUT
 * updated unless USE_CONFIG_VARS; written with the solution
 */
template <typename config_t>
void BH_XCTS_setup_space(config_t& bconfig) {
    Space_adapted_bh space = BH_XCTS_detail::make_space(bconfig);
    Isolated_solution_fields<Space_adapted_bh> f(space, 0);
    f.set_flat();
    f.conf.set_domain(BH_XCTS_detail::nucleus + 2) = bco_utils::psi;
    annule_domains({&f.conf, &f.lapse},
                   std::vector<int>{BH_XCTS_detail::nucleus,
                                    BH_XCTS_detail::nucleus + 1});
    f.std_base();
    f.save(space, bconfig);
}

/** @}*/
}  // namespace Kadath::FUKA_Solvers
