/**
 * @file setup_ns_config_from_TOV.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief NS config values from a TOV solution.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <cmath>
#include <iostream>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include "Configurator/config_bco.hpp"
#include "EOS/EOS.hh"
#include "EOS/standalone/tov.hh"
#include "bco_utilities.hpp"

namespace Kadath::FUKA_Solvers {

/// setup mass of a star near or above the maximum TOV mass, as a fraction of
/// the maximum: at the maximum dM/drho_c = 0, and the maximum mass of the
/// spectral solution can lie below the TOV one (up to ~0.2 % for a coarse
/// table)
constexpr double supramassive_setup_fraction = 0.99;

/// central density of the star whose radius sets the domain bounds of a star
/// near or above the maximum mass, as a fraction of the central density of
/// the maximum-mass star
constexpr double supramassive_bounds_density_fraction = 0.99;

/// Star the TOV setup of an NS chose (setup_ns_config_from_TOV).
enum class tov_setup_star_t {
    /// the TOV star of the requested mass, central density or enthalpy
    TARGET,
    /// the requested mass lies above supramassive_setup_fraction x the
    /// maximum mass but a TOV star of it exists: set up below it
    NEAR_MAXIMUM,
    /// no TOV star has the requested mass: set up below the maximum
    ABOVE_MAXIMUM
};

/**
 * @brief TOV solution of an NS setup and the star it describes.
 * @tparam eos_t EOS wrapper type
 */
template <typename eos_t>
struct TOV_setup {
    /// TOV solution of the setup star
    std::unique_ptr<Margherita::MargheritaTOV<eos_t>> tov;
    /// which star was set up
    tov_setup_star_t star{tov_setup_star_t::TARGET};
};

/**
 * @brief Set up the configuration for a neutron star based on a 1D TOV
 * solution: the star of the requested ADM mass (MADM), baryon mass (MB),
 * central density (NC) or central enthalpy (HC).
 *
 * A requested ADM or baryon mass above supramassive_setup_fraction x the
 * maximum of that mass is set up at supramassive_setup_fraction x the mass
 * of the bounds star (the star at supramassive_bounds_density_fraction x the
 * central density of the maximum-mass star); the config's mass is then that
 * of the setup star, and the solver steps to the requested one. The domain
 * bounds RIN and ROUT follow the radius R of the bounds star there (RIN =
 * R / 2, ROUT = rout_factor x R), and the radius of the setup star
 * elsewhere; RMID is the setup star's radius.
 * @tparam eos_t EOS wrapper type
 * @tparam config_t configuration file type
 * @param bconfig Configuration object; NC, HC, MB, MADM, RIN, RMID and ROUT
 * are set from the setup star
 * @param mass_fixing_idx Config index used to fix stellar mass
 * @param rout_factor ROUT in units of the radius the bounds follow
 * @return the TOV solution and which star it is
 * @throws std::runtime_error for another mass index, or if the TOV solve
 * fails (MargheritaTOV::solve_for_mass)
 */
template <typename eos_t, typename config_t>
TOV_setup<eos_t> setup_ns_config_from_TOV(
    config_t& bconfig,
    FUKA_Config::BCO_PARAMS mass_fixing_idx,
    double const rout_factor = bco_utils::gold_ratio) {
    using namespace Kadath::Margherita;
    using tov_t = MargheritaTOV<eos_t>;
    using FUKA_Config::BCO_PARAMS;
    TOV_setup<eos_t> setup{std::make_unique<tov_t>()};
    auto& tov = *setup.tov;
    // radius of the bounds star (a star near or above the maximum mass)
    std::optional<double> bounds_star_radius;
    double const requested = bconfig(mass_fixing_idx);

    switch (mass_fixing_idx) {
        case BCO_PARAMS::MADM:
        case BCO_PARAMS::MB: {
            auto const kind = mass_fixing_idx == BCO_PARAMS::MADM
                                  ? tov_t::mass_kind_t::ADM
                                  : tov_t::mass_kind_t::BARYON;
            auto const scan = tov.solve_for_mass(requested, kind);
            if (!scan.above_maximum &&
                requested <= supramassive_setup_fraction * scan.max_mass)
                break;

            setup.star = scan.above_maximum ? tov_setup_star_t::ABOVE_MAXIMUM
                                            : tov_setup_star_t::NEAR_MAXIMUM;
            // the domains of the target star do not move at the initial
            // resolution: they follow the bounds star
            tov.solve(supramassive_bounds_density_fraction * scan.max_mass_rhoc,
                      true);
            bounds_star_radius = tov.radius;
            tov.solve_for_mass(supramassive_setup_fraction * tov.mass_of(kind),
                               kind);
            std::cout << "Note: "
                      << (kind == tov_t::mass_kind_t::ADM ? "Madm" : "Mb")
                      << " = " << requested << " lies above "
                      << supramassive_setup_fraction << " x the maximum TOV "
                      << (kind == tov_t::mass_kind_t::ADM ? "mass "
                                                          : "baryon mass ")
                      << scan.max_mass << ": set up at " << tov.mass_of(kind)
                      << ", then solved for the target in the last stage"
                      << std::endl;
            break;
        }
        case BCO_PARAMS::NC:
            tov.solve(bconfig(BCO_PARAMS::NC));
            break;
        case BCO_PARAMS::HC:
            bconfig.set(BCO_PARAMS::NC) =
                EOS<eos_t, DENSITY>::get(bconfig(BCO_PARAMS::HC));
            tov.solve(bconfig(BCO_PARAMS::NC));
            break;
        default:
            throw std::runtime_error(
                "1D TOV solver not implemented for sequences using idx " +
                std::to_string(mass_fixing_idx));
    }

    bconfig.set(BCO_PARAMS::NC) = tov.rhoc;
    if (mass_fixing_idx != BCO_PARAMS::HC)
        bconfig.set(BCO_PARAMS::HC) =
            EOS<eos_t, eos_var_t::PRESSURE>::h_cold__rho(tov.rhoc);
    bconfig.set(BCO_PARAMS::MB) = tov.baryon_mass;
    bconfig.set(BCO_PARAMS::MADM) = tov.mass;
    // the requested mass, not the TOV root find's (precision 1e-3)
    if (setup.star == tov_setup_star_t::TARGET &&
        (mass_fixing_idx == BCO_PARAMS::MADM ||
         mass_fixing_idx == BCO_PARAMS::MB))
        bconfig.set(mass_fixing_idx) = requested;

    // update surface radius estimate
    bconfig.set(BCO_PARAMS::RMID) = tov.radius;
    double const bounds_radius = bounds_star_radius.value_or(tov.radius);
    bconfig.set(BCO_PARAMS::RIN) = 0.5 * bounds_radius;
    bconfig.set(BCO_PARAMS::ROUT) = rout_factor * bounds_radius;

    return setup;
}
}  // namespace Kadath::FUKA_Solvers
