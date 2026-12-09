/**
 * @file bns_layout.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Binary neutron star layouts: the layout of a Space_bin_ns, its
 * uniform space, the initial layout from the isolated stars and the domains a
 * BNS refinement measures and may split.
 * @date 2026-12-08
 *
 * A star's chain is nucleus, outer adapted shell (to the stellar surface),
 * inner adapted shell (from the surface), shells: the adapted pair is at chain
 * indices 1 and 2 as for the isolated star (angular_group_of joins it).
 * Shells between the nucleus and the adapted pair are not supported.
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <array>
#include <stdexcept>
#include <vector>

#include "FUKA_Solvers/utilities/fields/scalar_calculations.hpp"
#include "FUKA_Solvers/utilities/refinement/binary_layout.hpp"
#include "bin_ns.hpp"

/** \addtogroup Solver_utils
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers::refinement {

/**
 * @brief Companions of a binary neutron star space: both stars; the stellar
 * surface is the outer boundary of the outer adapted shell.
 * @param space the space
 * @return star 1, star 2
 */
template <>
inline std::array<Companion_domains, 2> companions<Space_bin_ns>(
    Space_bin_ns const& space) {
    return {{{false, space.NS1, space.ADAPTED1},
             {false, space.NS2, space.ADAPTED2}}};
}

/**
 * @brief Whether a binary neutron star space has a layout (no shells between a
 * star's nucleus and its adapted pair).
 * @param space the space
 * @return whether it has a layout
 */
[[nodiscard]] inline bool has_layout(Space_bin_ns const& space) {
    return space.ADAPTED1 == space.NS1 + 1 && space.ADAPTED2 == space.NS2 + 1;
}

/**
 * @brief Layout of a binary neutron star space (binary_layout_of_space): the
 * orders of every domain, the outer radius of each star domain (the stellar
 * surface at its largest radius, a reference value), the inner radius of each
 * outer domain and the distance of the stars' centres.
 * @param space the space
 * @return the layout of the space
 * @throws std::invalid_argument for shells inside a star (between its nucleus
 * and its adapted pair; see has_layout)
 */
inline Binary_layout layout_of_space(Space_bin_ns const& space) {
    if (!has_layout(space))
        throw std::invalid_argument(
            "refinement::layout_of_space: shells inside a star are not "
            "supported");
    return binary_layout_of_space(space,
                                  {space.NS1, space.NS2},
                                  {space.ADAPTED1, space.ADAPTED2});
}

/**
 * @brief Domains of each chain of a binary neutron star layout: star_chain
 * for both stars, outer_chain for the outer domains.
 * @param L the layout (no inner star shells)
 * @return the domains of each chain
 */
template <>
inline Binary_domains binary_domains<Space_bin_ns>(Binary_layout const& L) {
    return {{star_chain(int(L.object[0].size())),
             star_chain(int(L.object[1].size())),
             outer_chain()}};
}

/**
 * @brief Uniform binary neutron star space (see the primary template).
 * @param type_base type of the spectral basis
 * @param dist distance of the stars' centres
 * @param bounds radii of each star's concentric domains
 * @param outer radii of the outer domains
 * @param res resolution
 * @param inner_shells shells inside each star
 * @return the space
 */
template <>
inline Space_bin_ns make_uniform_space<Space_bin_ns>(
    int const type_base,
    double const dist,
    std::array<std::vector<double>, 2> const& bounds,
    std::vector<double> const& outer,
    int const res,
    std::array<int, 2> const& inner_shells) {
    return Space_bin_ns(type_base,
                        dist,
                        bounds[0],
                        bounds[1],
                        outer,
                        res,
                        inner_shells[0],
                        inner_shells[1]);
}

/**
 * @brief Initial layout of a binary neutron star:
 * initial_layout_from_isolated with both companions stars.
 * @param uniform the binary's uniform space (its radii are kept)
 * @param iso layouts of the isolated stars (star 1, star 2)
 * @param res resolution every domain has at least
 * @return the initial layout
 * @throws std::invalid_argument if a star chain is too short
 * (orders_from_isolated) or a star has inner shells (layout_of_space)
 */
inline Binary_layout initial_layout(Space_bin_ns const& uniform,
                                    std::array<Spherical_layout, 2> const& iso,
                                    int const res) {
    return initial_layout_from_isolated(layout_of_space(uniform),
                                        iso,
                                        {true, true},
                                        res);
}

/**
 * @brief Map the adapted pairs of new_space onto the stellar surfaces of
 * old_space (same stars, any orders): the surface of each star is evaluated
 * at the new angular points, exactly when the new angular orders are at least
 * the old ones.
 * @param old_space space whose stellar surfaces are taken
 * @param new_space space whose adapted pairs are mapped (its domains'
 * mappings change; the Space object is const in Kadath's interface)
 */
template <>
inline void map_star_surfaces<Space_bin_ns>(Space_bin_ns const& old_space,
                                            Space_bin_ns const& new_space) {
    Scalar const radius =
        radius_field(old_space, {old_space.ADAPTED1, old_space.ADAPTED2});
    map_adapted_pair(new_space, new_space.ADAPTED1, old_space.ADAPTED1, radius);
    map_adapted_pair(new_space, new_space.ADAPTED2, old_space.ADAPTED2, radius);
}

}  // namespace Kadath::FUKA_Solvers::refinement

/** @}*/
