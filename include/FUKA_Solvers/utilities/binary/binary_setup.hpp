/**
 * @file binary_setup.hpp
 * @author Samuel Tootle
 * @brief Pieces of the binary initial guess and regrid shared by the binary
 * solvers: companion parameters and domain radii, the uniform and initial
 * binary spaces, isolated companions read from file, and their
 * superposition.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "Configurator/config_bco.hpp"
#include "Configurator/config_binary.hpp"
#include "EOS/EOS.hh"
#include "FUKA_Solvers/utilities/config/config_utils.hpp"
#include "FUKA_Solvers/utilities/fields/scalar_calculations.hpp"
#include "FUKA_Solvers/utilities/refinement/bbh_layout.hpp"
#include "FUKA_Solvers/utilities/refinement/bhns_layout.hpp"
#include "FUKA_Solvers/utilities/refinement/binary_layout.hpp"
#include "FUKA_Solvers/utilities/refinement/bns_layout.hpp"
#include "FUKA_Solvers/utilities/refinement/refinement_driver.hpp"
#include "bco_utilities.hpp"
#include "kadath_adapted.hpp"
#include "kadath_adapted_bh.hpp"

/** \addtogroup Solver_utils
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers::binary_setup {

/**
 * @brief Config name of a stage (its key in FUKA_Config::MSTAGE).
 * @param stage the stage
 * @return its name, or its number if it has none
 */
inline std::string stage_name(int const stage) {
    for (auto const& [name, s] : FUKA_Config::MSTAGE)
        if (s == stage)
            return name;
    return std::to_string(stage);
}

/**
 * @brief Config names of stages, each preceded by a space.
 * @param stages the stages
 * @return the names
 */
inline std::string stage_names(std::vector<FUKA_Config::STAGES> const& stages) {
    std::string names;
    for (FUKA_Config::STAGES const s : stages)
        names += " " + stage_name(s);
    return names;
}

/**
 * @brief Outer radius of both companions' shells: a third of the gap between
 * the larger companion and the midpoint of the binary.
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration; DIST and RMID are read, ROUT of both
 * companions is set
 */
template <class config_t>
void set_companion_outer_radii(config_t& bconfig) {
    double const rmax = std::max(bconfig(FUKA_Config::BCO_PARAMS::RMID,
                                         FUKA_Config::NODES::BCO1),
                                 bconfig(FUKA_Config::BCO_PARAMS::RMID,
                                         FUKA_Config::NODES::BCO2));
    double const rout_sep_est =
        (bconfig(FUKA_Config::BIN_PARAMS::DIST) / 2. - rmax) / 3. + rmax;
    bconfig.set(FUKA_Config::BCO_PARAMS::ROUT, FUKA_Config::NODES::BCO1) =
        rout_sep_est;
    bconfig.set(FUKA_Config::BCO_PARAMS::ROUT, FUKA_Config::NODES::BCO2) =
        rout_sep_est;
}

/**
 * @brief Minimal shell thickness of both companions for a mass ratio q <= 1
 * (1.7 * 2^(shell_factor / q)).
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration; MIN_SHELL_DR of both companions is set
 * @param q mass ratio
 */
template <class config_t>
void set_min_shell_dr(config_t& bconfig, double const q) {
    double const dr = 1.7 *
                      std::pow(2.0, ::Kadath::bco_utils::shell_factor / q);
    bconfig.set(FUKA_Config::BCO_PARAMS::MIN_SHELL_DR,
                FUKA_Config::NODES::BCO1) = dr;
    bconfig.set(FUKA_Config::BCO_PARAMS::MIN_SHELL_DR,
                FUKA_Config::NODES::BCO2) = dr;
}

/**
 * @brief Copy an isolated companion's parameters into the binary config,
 * except the binary's own domain settings NSHELLS and NINSHELLS.
 * @tparam config_t binary Configurator type
 * @tparam co_config_t Configurator type of the isolated companion
 * @param bconfig binary configuration; the companion's BCO_PARAMS are set
 * @param coconfig configuration of the isolated companion
 * @param bco companion node
 */
template <class config_t, class co_config_t>
void copy_companion_parameters(config_t& bconfig,
                               co_config_t& coconfig,
                               FUKA_Config::NODES const bco) {
    for (auto const idx : FUKA_Config::BCO_PARAMS_ARY)
        if (idx != FUKA_Config::BCO_PARAMS::NSHELLS &&
            idx != FUKA_Config::BCO_PARAMS::NINSHELLS)
            bconfig.set(idx, bco) = coconfig.set(idx);
}

/**
 * @brief Shell count of a companion; an unset count is 0 (a hole has no
 * NINSHELLS).
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration
 * @param idx BCO_PARAMS::NSHELLS or BCO_PARAMS::NINSHELLS
 * @param bco companion node
 * @return the count
 */
template <class config_t>
int shell_count(config_t& bconfig,
                FUKA_Config::BCO_PARAMS const idx,
                FUKA_Config::NODES const bco) {
    double const n = bconfig.set(idx, bco);
    return std::isnan(n) ? 0 : int(n);
}

/**
 * @brief Whether two binary configurations have the same shell counts
 * (NSHELLS, NINSHELLS) around and inside both companions, an unset count
 * taken as 0 (shell_count).
 * @tparam config_t binary Configurator type
 * @param a, b binary configurations
 * @return whether the counts agree
 */
template <class config_t>
bool same_shell_counts(config_t& a, config_t& b) {
    for (auto const bco : {FUKA_Config::NODES::BCO1, FUKA_Config::NODES::BCO2})
        for (auto const idx : {FUKA_Config::BCO_PARAMS::NSHELLS,
                               FUKA_Config::BCO_PARAMS::NINSHELLS})
            if (shell_count(a, idx, bco) != shell_count(b, idx, bco))
                return false;
    return true;
}

/**
 * @brief Mass ratio Q <= 1 of the companions' masses (Christodoulou mass of
 * a hole, ADM mass of a star).
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration; Q is set
 * @param holes whether each companion is a black hole
 */
template <class config_t>
void set_mass_ratio(config_t& bconfig, std::array<bool, 2> const& holes) {
    std::array<FUKA_Config::NODES, 2> const node{FUKA_Config::NODES::BCO1,
                                                 FUKA_Config::NODES::BCO2};
    auto const mass = [&](int const c) {
        return bconfig(holes[c] ? FUKA_Config::BCO_PARAMS::MCH
                                : FUKA_Config::BCO_PARAMS::MADM,
                       node[c]);
    };
    bconfig.set(FUKA_Config::BIN_PARAMS::Q) = mass_ratio(mass(0), mass(1));
}

/**
 * @brief Radii of a binary's domains around the companions' surfaces:
 * REXT = 2 DIST, the companions' outer shell radii
 * (set_companion_outer_radii) and minimal shell thickness (set_min_shell_dr
 * with Q).
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration; DIST, Q and both RMID are read, REXT,
 * ROUT and MIN_SHELL_DR are set
 */
template <class config_t>
void set_domain_radii(config_t& bconfig) {
    bconfig.set(FUKA_Config::BIN_PARAMS::REXT) =
        2. * bconfig(FUKA_Config::BIN_PARAMS::DIST);
    set_companion_outer_radii(bconfig);
    set_min_shell_dr(bconfig, bconfig(FUKA_Config::BIN_PARAMS::Q));
}

/**
 * @brief Write the domain settings of a refined layout into a binary config:
 * BIN_RES (the measured floor, as BCO_RES of an isolated object),
 * OUTER_SHELLS, REXT and, per companion, NSHELLS, RIN (nucleus), RMID (adapted
 * or horizon shell) and ROUT (outermost shell).
 * @tparam config_t binary configuration type
 * @param bconfig binary configuration; the settings above are overwritten
 * @param layout the refined layout
 * @param floor_order measured floor of the layout
 *        (refinement::measured_floor_order of the solver's domains)
 * @pre The companions have no inner shells (NINSHELLS = 0).
 */
template <class config_t>
void set_layout_config(config_t& bconfig,
                       refinement::Binary_layout const& layout,
                       int const floor_order) {
    bconfig.set(FUKA_Config::BIN_PARAMS::BIN_RES) = floor_order;
    bconfig.set(FUKA_Config::BIN_PARAMS::OUTER_SHELLS) =
        int(layout.outer.size()) - 1;
    bconfig.set(FUKA_Config::BIN_PARAMS::REXT) = layout.outer[0];
    for (int const o : {0, 1}) {
        auto const node = o == 0 ? FUKA_Config::NODES::BCO1
                                 : FUKA_Config::NODES::BCO2;
        auto const& b = layout.object[o];
        bconfig.set(FUKA_Config::BCO_PARAMS::NSHELLS, node) = int(b.size()) - 3;
        bconfig.set(FUKA_Config::BCO_PARAMS::RIN, node) = b[0];
        bconfig.set(FUKA_Config::BCO_PARAMS::RMID, node) = b[1];
        bconfig.set(FUKA_Config::BCO_PARAMS::ROUT, node) = b.back();
    }
}

/**
 * @brief Bounds of the outer shells: REXT in steps of a quarter.
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration; REXT and OUTER_SHELLS are read
 * @return inner radius of each outer domain
 */
template <class config_t>
std::vector<double> outer_shell_bounds(config_t& bconfig) {
    std::vector<double> out_bounds(
        1 + bconfig(FUKA_Config::BIN_PARAMS::OUTER_SHELLS));
    for (std::size_t e = 0; e < out_bounds.size(); ++e)
        out_bounds[e] = bconfig(FUKA_Config::BIN_PARAMS::REXT) *
                        (1. + e * 0.25);
    return out_bounds;
}

/**
 * @brief Uniform binary space at the config's BIN_RES
 * (refinement::make_uniform_space): the companions' bounds, the outer shells
 * (outer_shell_bounds) and, inside each star, NINSHELLS shells. Construct
 * the result in place: a Kadath space must not be copied.
 * @tparam space_t binary space type
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration (DIST, BIN_RES, REXT, OUTER_SHELLS and
 * the stars' NINSHELLS are read)
 * @param type_base type of the spectral basis
 * @param bounds radii of each companion's concentric domains
 * @param holes whether each companion is a black hole
 * @return the space
 */
template <class space_t, class config_t>
space_t uniform_binary_space(config_t& bconfig,
                             int const type_base,
                             std::array<std::vector<double>, 2> const& bounds,
                             std::array<bool, 2> const& holes) {
    std::array<FUKA_Config::NODES, 2> const node{FUKA_Config::NODES::BCO1,
                                                 FUKA_Config::NODES::BCO2};
    std::array<int, 2> inner_shells{0, 0};
    for (int c = 0; c < 2; ++c)
        if (!holes[c])
            inner_shells[c] =
                int(bconfig(FUKA_Config::BCO_PARAMS::NINSHELLS, node[c]));
    return refinement::make_uniform_space<space_t>(
        type_base,
        bconfig(FUKA_Config::BIN_PARAMS::DIST),
        bounds,
        outer_shell_bounds(bconfig),
        int(bconfig(FUKA_Config::BIN_PARAMS::BIN_RES)),
        inner_shells);
}

/// Fields of an isolated companion read from its solution file; the black
/// hole has no matter fields.
struct Isolated_solution {
    /// Owner of the space (its concrete type's destructor is public, the
    /// base class's is not); the fields below refer to it.
    std::shared_ptr<void> space_owner;
    std::optional<Scalar> conf, lapse, logh, phi;
    std::optional<Vector> shift;
};

/**
 * @brief Isolated (boosted) neutron star: reads the NS_XCTS solution, sets
 * HC, NC and radii in its config, extends phi outside the star when present,
 * and builds its radius field for the adapted-mapping transfer.
 * @tparam eos_t EOS type
 */
template <class eos_t>
struct Isolated_NS {
    /// A star, not a hole.
    static constexpr bool hole = false;
    /// Config of the star (HC, NC and the radii updated from its solution).
    FUKA_Config::kadath_config_boost<FUKA_Config::BCO_NS_INFO>& config;
    Isolated_solution sol;         ///< the star's fields
    std::optional<Scalar> radius;  ///< radius of the stellar surface

    /**
     * @param nsconfig config of the star's solution; HC, NC, RIN, RMID,
     * ROUT (and MIN_SHELL_DR if unset) are set from the solution
     * @throws std::runtime_error if the solution file cannot be opened
     */
    explicit Isolated_NS(
        FUKA_Config::kadath_config_boost<FUKA_Config::BCO_NS_INFO>& nsconfig)
        : config(nsconfig) {
        using namespace ::Kadath::bco_utils;
        std::string const fname = nsconfig.space_filename();
        FILE* ff = fopen(fname.c_str(), "r");
        if (ff == nullptr)
            throw std::runtime_error("cannot open " + fname);
        auto space = std::make_shared<Space_spheric_adapted>(ff);
        sol.space_owner = space;
        sol.conf.emplace(*space, ff);
        sol.lapse.emplace(*space, ff);
        sol.shift.emplace(*space, ff);
        sol.logh.emplace(*space, ff);
        bool const has_phi = nsconfig.set_field(FUKA_Config::BCO_FIELDS::PHI);
        if (has_phi)
            sol.phi.emplace(*space, ff);
        fclose(ff);

        nsconfig.set(FUKA_Config::BCO_PARAMS::HC) =
            std::exp(get_boundary_val(0, *sol.logh, INNER_BC));
        nsconfig.set(FUKA_Config::BCO_PARAMS::NC) =
            EOS<eos_t, eos_var_t::DENSITY>::get(
                nsconfig(FUKA_Config::BCO_PARAMS::HC));
        update_config_NS_radii(*space, nsconfig, 1);

        if (has_phi) {
            update_adapted_field(*sol.phi,
                                 1,
                                 2,
                                 &domain_as<Domain_shell_inner_adapted>(*space,
                                                                        2),
                                 INNER_BC);
        }
        radius.emplace(radius_field(*space, {1}));
    }

    /// The star's space.
    Space_spheric_adapted& space() const {
        return *std::static_pointer_cast<Space_spheric_adapted>(
            sol.space_owner);
    }

    /**
     * @brief Carry the star's surface mapping to its adapted pair in the
     * binary space.
     * @param binary the binary space (its adapted domains' mappings change)
     * @param c the star's domains in the binary space
     */
    void prepare(Kadath::Space const& binary,
                 refinement::Companion_domains const& c) const {
        map_adapted_pair(binary, c.surface, 1, *radius);
    }
};

/**
 * @brief Isolated (boosted) black hole: reads the BH_XCTS solution and sets
 * its radii in its config.
 */
struct Isolated_BH {
    /// A hole.
    static constexpr bool hole = true;
    /// Config of the hole (radii updated from its solution).
    FUKA_Config::kadath_config_boost<FUKA_Config::BCO_BH_INFO>& config;
    Isolated_solution sol;  ///< the hole's metric fields

    /**
     * @param bhconfig config of the hole's solution; RIN and RMID are set
     * from the solution
     * @throws std::runtime_error if the solution file cannot be opened
     */
    explicit Isolated_BH(
        FUKA_Config::kadath_config_boost<FUKA_Config::BCO_BH_INFO>& bhconfig)
        : config(bhconfig) {
        using namespace ::Kadath::bco_utils;
        std::string const fname = bhconfig.space_filename();
        FILE* ff = fopen(fname.c_str(), "r");
        if (ff == nullptr)
            throw std::runtime_error("cannot open " + fname);
        auto space = std::make_shared<Space_adapted_bh>(ff);
        sol.space_owner = space;
        sol.conf.emplace(*space, ff);
        sol.lapse.emplace(*space, ff);
        sol.shift.emplace(*space, ff);
        fclose(ff);
        update_config_BH_radii(*space, bhconfig, 1, *sol.conf);
    }

    /// The hole's space.
    Space_adapted_bh& space() const {
        return *std::static_pointer_cast<Space_adapted_bh>(sol.space_owner);
    }

    /**
     * @brief Extend the metric fields from the horizon shell into the excised
     * domain (extend_into_excision), so that the superposition near the
     * horizon is smooth; the binary's excised domains are zeroed afterwards.
     */
    void prepare(Kadath::Space const& /*binary*/,
                 refinement::Companion_domains const& /*c*/) {
        FUKA_Solvers::extend_into_excision(space(),
                                           0,
                                           {&*sol.conf,
                                            &*sol.lapse,
                                            &sol.shift->set(1),
                                            &sol.shift->set(2),
                                            &sol.shift->set(3)});
    }
};

/**
 * @brief Domain bounds around a companion from the radial derivative of its
 * isolated conformal factor (bco_utils::set_arb_boundsv3), outside its
 * nucleus and its horizon or surface shell.
 * @tparam config_t binary Configurator type
 * @tparam co_t isolated companion (Isolated_NS, Isolated_BH)
 * @param bconfig binary configuration; the companion's RIN, RMID, ROUT and
 * MIN_SHELL_DR are read, its NSHELLS is set
 * @param co the isolated companion
 * @param bco companion node
 * @return bounds of the companion's concentric domains
 */
template <class config_t, class co_t>
std::vector<double> companion_bounds(config_t& bconfig,
                                     co_t& co,
                                     FUKA_Config::NODES const bco) {
    Scalar drPsi(
        compute_drPsi(co.space(),
                      *co.sol.conf,
                      Metric_flat(co.space(), co.sol.shift->get_basis()),
                      {0, 1}));
    return Kadath::bco_utils::set_arb_boundsv3(bconfig, drPsi, 2, bco);
}

/**
 * @brief Whether a star of the binary has shells inside it (NINSHELLS > 0,
 * shell_count). The refinement layouts have no shells inside a star
 * (refinement::has_layout), so such a binary is not refined
 * (require_refinable_companions).
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration
 * @param holes whether each companion is a black hole
 * @return whether a star has inner shells
 */
template <class config_t>
bool has_star_inner_shells(config_t& bconfig,
                           std::array<bool, 2> const& holes) {
    std::array<FUKA_Config::NODES, 2> const node{FUKA_Config::NODES::BCO1,
                                                 FUKA_Config::NODES::BCO2};
    for (int c = 0; c < 2; ++c)
        if (!holes[c] &&
            shell_count(bconfig, FUKA_Config::BCO_PARAMS::NINSHELLS, node[c]) >
                0)
            return true;
    return false;
}

/**
 * @brief Whether a new binary space starts from the isolated companions'
 * (refined) layouts: with CONTROLS::REFINE and no shells inside the stars
 * (has_star_inner_shells).
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration
 * @param holes whether each companion is a black hole
 * @return whether initial_binary_space uses the isolated layouts
 */
template <class config_t>
bool uses_isolated_layouts(config_t& bconfig,
                           std::array<bool, 2> const& holes) {
    return bconfig.control(FUKA_Config::CONTROLS::REFINE) &&
           !has_star_inner_shells(bconfig, holes);
}

/**
 * @brief Space of a new binary initial guess: the uniform space
 * (uniform_binary_space), or, when uses_isolated_layouts, the uniform space's
 * radii with the companions' chains starting from the isolated (refined)
 * orders (refinement::initial_layout). Construct the result in place: a
 * Kadath space must not be copied.
 * @tparam space_t binary space type
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration
 * @param bounds radii of each companion's concentric domains
 * @param holes whether each companion is a black hole
 * @param isolated the isolated companions' spaces
 * @return the space
 * @throws std::invalid_argument if a companion chain is too short for the
 * isolated orders (refinement::initial_layout)
 */
template <class space_t, class config_t>
space_t initial_binary_space(config_t& bconfig,
                             std::array<std::vector<double>, 2> const& bounds,
                             std::array<bool, 2> const& holes,
                             std::array<Space const*, 2> const& isolated) {
    if (!uses_isolated_layouts(bconfig, holes))
        return uniform_binary_space<space_t>(bconfig, CHEB_TYPE, bounds, holes);
    return refinement::make_space<space_t>(
        CHEB_TYPE,
        refinement::initial_layout(
            uniform_binary_space<space_t>(bconfig, CHEB_TYPE, bounds, holes),
            {refinement::layout_of_space(*isolated[0]),
             refinement::layout_of_space(*isolated[1])},
            int(bconfig(FUKA_Config::BIN_PARAMS::BIN_RES))));
}

/**
 * @brief Superposition of two isolated companions centered at xc1, xc2 on
 * the binary space, each weighted by exp(-r^4 / w^4) (w: DECAY), the
 * compactified domain set to its asymptotic values.
 */
struct Superposed_fields {
    Scalar conf, lapse, logh, phi;
    Vector shift;

    /**
     * @param space the binary space
     * @param basis Cartesian basis of the shift
     * @param co1, co2 the isolated companions' fields
     * @param xc1, xc2 x-coordinates of the companions' centres
     * @param invw4_1, invw4_2 inverse fourth powers of the companions'
     * decay widths (bco_utils::set_decay)
     */
    Superposed_fields(Kadath::Space const& space,
                      Base_tensor const& basis,
                      Isolated_solution const& co1,
                      Isolated_solution const& co2,
                      double const xc1,
                      double const xc2,
                      double const invw4_1,
                      double const invw4_2)
        : conf(space),
          lapse(space),
          logh(space),
          phi(space),
          shift(space, CON, basis) {
        logh.annule_hard();
        logh.std_base();
        conf.annule_hard();
        lapse.annule_hard();
        for (int i = 1; i <= 3; i++)
            shift.set(i).annule_hard();
        phi.annule_hard();

        int const ndom = space.get_nbr_domains();
        for (int dom = 0; dom < ndom; dom++) {
            Index pos(space.get_domain(dom)->get_nbr_points());
            do {
                double const x = space.get_domain(dom)->get_cart(1)(pos);
                double const y = space.get_domain(dom)->get_cart(2)(pos);
                double const z = space.get_domain(dom)->get_cart(3)(pos);
                if (dom == ndom - 1) {
                    // the outer collocation point is at infinity
                    conf.set_domain(dom).set(pos) = 1.;
                    lapse.set_domain(dom).set(pos) = 1.;
                    continue;
                }
                double const r2 = y * y + z * z;
                auto at = [&](double const xc, double const invw4) {
                    Point p(3);
                    p.set(1) = x - xc;
                    p.set(2) = y;
                    p.set(3) = z;
                    double const rsq = (x - xc) * (x - xc) + r2;
                    return std::make_pair(p, std::exp(-rsq * rsq * invw4));
                };
                auto const [p1, w1] = at(xc1, invw4_1);
                auto const [p2, w2] = at(xc2, invw4_2);

                conf.set_domain(dom).set(pos) =
                    1. + w1 * (co1.conf->val_point(p1) - 1.) +
                    w2 * (co2.conf->val_point(p2) - 1.);
                lapse.set_domain(dom).set(pos) =
                    1. + w1 * (co1.lapse->val_point(p1) - 1.) +
                    w2 * (co2.lapse->val_point(p2) - 1.);

                double h = 0.;
                if (co1.logh)
                    h += w1 * co1.logh->val_point(p1);
                if (co2.logh)
                    h += w2 * co2.logh->val_point(p2);
                logh.set_domain(dom).set(pos) = h;

                double ph = 0.;
                if (co1.phi)
                    ph += w1 * co1.phi->val_point(p1);
                if (co2.phi)
                    ph += w2 * co2.phi->val_point(p2);
                phi.set_domain(dom).set(pos) = ph;

                for (int i = 1; i <= 3; i++)
                    shift.set(i).set_domain(dom).set(pos) =
                        w1 * (*co1.shift)(i).val_point(p1) +
                        w2 * (*co2.shift)(i).val_point(p2);
            } while (pos.inc());
        }
    }

    /// The metric scalars: conformal factor, lapse, shift components.
    [[nodiscard]] std::vector<Scalar*> metric() {
        return {&conf, &lapse, &shift.set(1), &shift.set(2), &shift.set(3)};
    }

    /// Standard spectral bases of all fields.
    void std_base() {
        conf.std_base();
        lapse.std_base();
        logh.std_base();
        shift.std_base();
        phi.std_base();
    }
};

/**
 * @brief Write the initial guess of a new binary (rank 0 only): the binary
 * takes the companions' parameters (copy_companion_parameters), its mass
 * ratio and domain radii (set_mass_ratio, set_domain_radii) and the
 * companions' bounds (companion_bounds); the isolated fields are superposed
 * on the initial binary space (initial_binary_space, printed with
 * print_layout_table), the matter is zero outside the stars and the metric
 * inside the horizons.
 * @tparam space_t binary space type
 * @tparam config_t binary Configurator type
 * @tparam co1_t, co2_t isolated companions (Isolated_NS, Isolated_BH)
 * @param bconfig binary configuration, filename and outputdir set; written
 * with the solution
 * @param co1, co2 the isolated companions (a hole's fields are extended into
 * its excision)
 */
template <class space_t, class config_t, class co1_t, class co2_t>
void write_superposed_guess(config_t& bconfig, co1_t& co1, co2_t& co2) {
    using namespace ::Kadath::bco_utils;
    copy_companion_parameters(bconfig, co1.config, FUKA_Config::NODES::BCO1);
    copy_companion_parameters(bconfig, co2.config, FUKA_Config::NODES::BCO2);
    std::array<bool, 2> const holes{co1_t::hole, co2_t::hole};
    set_mass_ratio(bconfig, holes);
    set_domain_radii(bconfig);

    std::array<std::vector<double>, 2> const bounds{
        companion_bounds(bconfig, co1, FUKA_Config::NODES::BCO1),
        companion_bounds(bconfig, co2, FUKA_Config::NODES::BCO2)};
    space_t space = initial_binary_space<space_t>(bconfig,
                                                  bounds,
                                                  holes,
                                                  {&co1.space(), &co2.space()});
    if (uses_isolated_layouts(bconfig, holes)) {
        auto const layout = refinement::layout_of_space(space);
        refinement::print_layout_table(
            "Binary grid: initial binary layout from the refined companions",
            space,
            layout,
            layout);
        refinement::print_binary_memory_estimate(layout.cost(), std::cout);
    } else {
        refinement::print_layout_table("Binary grid: initial binary layout",
                                       space,
                                       space);
    }

    auto const comps = refinement::companions(space);
    co1.prepare(space, comps[0]);
    co2.prepare(space, comps[1]);
    Base_tensor basis(space, CARTESIAN_BASIS);
    Superposed_fields f(space,
                        basis,
                        co1.sol,
                        co2.sol,
                        get_center(space, comps[0].nucleus),
                        get_center(space, comps[1].nucleus),
                        set_decay(bconfig, FUKA_Config::NODES::BCO1),
                        set_decay(bconfig, FUKA_Config::NODES::BCO2));
    annule_domains({&f.logh, &f.phi}, refinement::domains_outside_stars(space));
    annule_domains(f.metric(), refinement::excised_domains(space));
    f.std_base();

    if constexpr (co1_t::hole && co2_t::hole)
        save_to_file(space, bconfig, f.conf, f.lapse, f.shift);
    else
        save_to_file(space, bconfig, f.conf, f.lapse, f.shift, f.logh, f.phi);
}

}  // namespace Kadath::FUKA_Solvers::binary_setup

/** @}*/
