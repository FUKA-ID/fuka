/**
 * @file NS_XCTS_setup.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Space and initial guess of an isolated neutron star from a TOV
 * solution.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include "EOS/EOS.hh"
#include "EOS/FUKA_EOS_Utilities.hh"
#include "FUKA_Solvers/utilities/initializers/setup_interpolator_from_TOV.hpp"
#include "FUKA_Solvers/utilities/initializers/setup_ns_config_from_TOV.hpp"
#include "bco_utilities.hpp"
#include "coord_fields.hpp"

/**
 * \addtogroup NS_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

namespace NS_XCTS_detail {
/**
 * @brief Write the TOV solution interpolated onto `space` (conformal factor,
 * lapse and log-enthalpy in the star and its adapted pair; zero shift) as the
 * config's solution.
 * @tparam tov_t TOV solution type
 * @tparam config_t Configurator type
 * @param space the space
 * @param bconfig NS config, filename and outputdir set; written
 * @param tov TOV solution of the star
 */
template <typename tov_t, typename config_t>
void write_initial_guess(Space_spheric_adapted& space,
                         config_t& bconfig,
                         tov_t& tov) {
    using eos_t = typename tov_t::eos_t;

    enum ltpQ { LAPSE = 0, RHO, CONF };

    const int ndom = space.get_nbr_domains();
    Base_tensor basis(space, CARTESIAN_BASIS);
    // setup fields
    Scalar lapse(space);
    lapse = 1.;

    Scalar conf(lapse);

    // H = log(h), the logarithm of the specific enthalpy
    Scalar logh(space);
    logh.annule_hard();

    // interpolate TOV solution
    auto lintp = setup_interpolator_from_TOV(tov);

    // generate a radius field for use with the 1D interpolators
    CoordFields<Space_spheric_adapted> cfg(space);
    Scalar r_field(cfg.radius());

    // update the fields based on TOV solution for a given domain
    auto update_fields = [&](const size_t dom) {
        Index pos(space.get_domain(dom)->get_nbr_points());
        do {
            double rval = r_field(dom)(pos);
            auto all_ltp = lintp.interpolate_all(rval);
            auto rho = (all_ltp[ltpQ::RHO] <= 0) ? 1e-15 : all_ltp[ltpQ::RHO];

            auto h = EOS<eos_t, eos_var_t::DENSITY>::h_cold__rho(rho);
            logh.set_domain(dom).set(pos) = (h <= 1) ? 0. : std::log(h);
            lapse.set_domain(dom).set(pos) = all_ltp[ltpQ::LAPSE];
            conf.set_domain(dom).set(pos) = all_ltp[ltpQ::CONF];
        } while (pos.inc());
    };
    for (int i = 0; i < 3; ++i)
        update_fields(i);

    for (int d = 2; d < ndom; ++d)
        logh.set_domain(d).annule_hard();

    Vector shift(space, CON, basis);
    for (int i = 1; i <= 3; i++)
        shift.set(i).annule_hard();
    shift.std_base();
    logh.std_base();
    conf.std_base();
    lapse.std_base();

    Kadath::bco_utils::save_to_file(space, bconfig, conf, lapse, shift, logh);
}

/**
 * @brief EOS-dispatched part of NS_XCTS_setup_space.
 * @tparam eos_t EOS type
 */
template <class eos_t>
struct setup_space_functor {
    /**
     * @param bconfig NS config
     * @param mass_fixing_idx mass parameter the TOV solution is fixed by
     * @return which star was set up
     */
    template <typename config_t>
    tov_setup_star_t operator()(config_t& bconfig,
                                FUKA_Config::BCO_PARAMS mass_fixing_idx) {
        auto const dim = bconfig(FUKA_Config::BCO_PARAMS::DIM);
        Dim_array res(dim);
        res.set(0) = bconfig(FUKA_Config::BCO_PARAMS::BCO_RES);
        res.set(1) = bconfig(FUKA_Config::BCO_PARAMS::BCO_RES);
        res.set(2) = bconfig(FUKA_Config::BCO_PARAMS::BCO_RES) - 1;

        Point center(dim);
        for (int i = 1; i <= dim; i++)
            center.set(i) = 0;

        int const ndom = 4 + int(bconfig(FUKA_Config::BCO_PARAMS::NSHELLS));
        auto const setup =
            setup_ns_config_from_TOV<eos_t>(bconfig, mass_fixing_idx, 2.0);
        std::vector<double> bounds(ndom - 1);
        Kadath::bco_utils::set_NS_bounds(bounds, bconfig);

        // a single star with the compactified domain to infinity
        Space_spheric_adapted space(CHEB_TYPE, center, res, bounds);
        write_initial_guess(space, bconfig, *setup.tov);
        return setup.star;
    }
};
}  // namespace NS_XCTS_detail

/**
 * @brief Write the initial guess of an isolated NS: the TOV star of the
 * config's EOS and mass parameter (setup_ns_config_from_TOV: its radius
 * becomes RMID; RIN = RMID / 2, ROUT = 2 RMID, with the radius of the bounds
 * star in place of RMID for a mass near or above the maximum), NSHELLS
 * shells, orders BCO_RES (N_phi = BCO_RES - 1).
 *
 * @tparam config_t Configurator type
 * @param bconfig NS config, filename and outputdir set; updated from the TOV
 * solution and written with the solution
 * @param mass_fixing_idx mass parameter the TOV solution is fixed by
 * @return which star was set up (below the requested mass near or above the
 * maximum)
 */
template <typename config_t>
tov_setup_star_t NS_XCTS_setup_space(config_t& bconfig,
                                     FUKA_Config::BCO_PARAMS mass_fixing_idx) {
    std::string const eos_type =
        bconfig.template eos<std::string>(FUKA_Config::EOS_PARAMS::EOSTYPE);
    return FUKA_EOS::EOS_Function_Dispatcher::dispatch<
        NS_XCTS_detail::setup_space_functor>(bconfig,
                                             eos_type,
                                             bconfig,
                                             mass_fixing_idx);
}

/** @}*/
}  // namespace Kadath::FUKA_Solvers
