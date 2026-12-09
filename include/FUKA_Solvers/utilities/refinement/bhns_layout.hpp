/**
 * @file bhns_layout.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Black hole - neutron star layouts: the layout of a Space_bhns, its
 * uniform space, the initial layout from the isolated companions and the
 * domains a BHNS refinement measures and may split. The star is object 1, the
 * hole object 2 (the space's own order).
 * @date 2026-12-08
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
#include "bhns.hpp"

/** \addtogroup Solver_utils
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers::refinement {

/**
 * @brief Companions of a BHNS space: the star (outer adapted shell up to its
 * surface), then the hole (outer homothetic shell up to the horizon).
 * @param space the space
 * @return star, hole
 */
template <>
inline std::array<Companion_domains, 2> companions<Space_bhns>(
    Space_bhns const& space) {
    return {{{false, space.NS, space.ADAPTEDNS},
             {true, space.BH, space.ADAPTEDBH}}};
}

/**
 * @brief Whether a BHNS space has a layout (no shells between the star's
 * nucleus and its adapted pair).
 * @param space the space
 * @return whether it has a layout
 */
[[nodiscard]] inline bool has_layout(Space_bhns const& space) {
    return space.ADAPTEDNS == space.NS + 1;
}

/**
 * @brief Layout of a BHNS space (binary_layout_of_space): the orders of every
 * domain, the outer radius of each star and hole domain (the stellar surface
 * at its largest radius, a reference value), the inner radius of each outer
 * domain and the distance of the centres.
 * @param space the space
 * @return the layout of the space
 * @throws std::invalid_argument for shells inside the star (between its
 * nucleus and its adapted pair; see has_layout)
 */
inline Binary_layout layout_of_space(Space_bhns const& space) {
    if (!has_layout(space))
        throw std::invalid_argument(
            "refinement::layout_of_space: shells inside a star are not "
            "supported");
    return binary_layout_of_space(space,
                                  {space.NS, space.BH},
                                  {space.ADAPTEDNS, -1});
}

/**
 * @brief Domains of each chain of a BHNS layout: star_chain for the star
 * (object 1), hole_chain for the hole (object 2), outer_chain for the outer
 * domains.
 * @param L the layout (no inner star shells)
 * @return the domains of each chain
 */
template <>
inline Binary_domains binary_domains<Space_bhns>(Binary_layout const& L) {
    return {{star_chain(int(L.object[0].size())),
             hole_chain(int(L.object[1].size())),
             outer_chain()}};
}

/**
 * @brief Uniform BHNS space (see the primary template).
 * @param type_base type of the spectral basis
 * @param dist distance of the centres
 * @param bounds radii of the star's and the hole's concentric domains
 * @param outer radii of the outer domains
 * @param res resolution
 * @param inner_shells shells inside the star (first entry)
 * @return the space
 */
template <>
inline Space_bhns make_uniform_space<Space_bhns>(
    int const type_base,
    double const dist,
    std::array<std::vector<double>, 2> const& bounds,
    std::vector<double> const& outer,
    int const res,
    std::array<int, 2> const& inner_shells) {
    return Space_bhns(type_base,
                      dist,
                      bounds[0],
                      bounds[1],
                      outer,
                      res,
                      inner_shells[0]);
}

/**
 * @brief Initial layout of a BHNS: initial_layout_from_isolated with the star
 * first and the hole second.
 * @param uniform the binary's uniform space (its radii are kept)
 * @param iso layouts of the isolated star and hole
 * @param res resolution every domain has at least
 * @return the initial layout
 * @throws std::invalid_argument if a chain is too short
 * (orders_from_isolated) or the star has inner shells (layout_of_space)
 */
inline Binary_layout initial_layout(Space_bhns const& uniform,
                                    std::array<Spherical_layout, 2> const& iso,
                                    int const res) {
    return initial_layout_from_isolated(layout_of_space(uniform),
                                        iso,
                                        {true, false},
                                        res);
}

/**
 * @brief Map the star's adapted pair in new_space onto the stellar surface of
 * old_space (exact when the new angular orders are at least the old ones).
 * @param old_space space whose stellar surface is taken
 * @param new_space space whose adapted pair is mapped (its domains' mappings
 * change; the Space object is const in Kadath's interface)
 */
template <>
inline void map_star_surfaces<Space_bhns>(Space_bhns const& old_space,
                                          Space_bhns const& new_space) {
    map_adapted_pair(new_space,
                     new_space.ADAPTEDNS,
                     old_space.ADAPTEDNS,
                     radius_field(old_space, {old_space.ADAPTEDNS}));
}

}  // namespace Kadath::FUKA_Solvers::refinement

/** @}*/
