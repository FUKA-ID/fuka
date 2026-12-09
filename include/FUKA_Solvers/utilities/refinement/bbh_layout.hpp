/**
 * @file bbh_layout.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Binary black hole layouts: the layout of a Space_bin_bh, its uniform
 * space, the initial layout from the isolated holes and the domains a BBH
 * refinement measures and may split.
 * @date 2026-12-08
 *
 * A hole's chain is the excised nucleus, the homothetic pair (outer, inner
 * homothetic shell; the horizon between them) and shells.
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <array>
#include <vector>

#include "FUKA_Solvers/utilities/refinement/binary_layout.hpp"
#include "bin_bh.hpp"

/** \addtogroup Solver_utils
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers::refinement {

/**
 * @brief Companions of a binary black hole space: both holes; the horizon is
 * the outer boundary of the outer homothetic shell (nucleus + 1).
 * @param space the space
 * @return hole 1, hole 2
 */
template <>
inline std::array<Companion_domains, 2> companions<Space_bin_bh>(
    Space_bin_bh const& space) {
    return {
        {{true, space.BH1, space.BH1 + 1}, {true, space.BH2, space.BH2 + 1}}};
}

/**
 * @brief Whether a binary black hole space has a layout: always.
 * @return true
 */
[[nodiscard]] inline bool has_layout(Space_bin_bh const&) {
    return true;
}

/**
 * @brief Layout of a binary black hole space (binary_layout_of_space): the
 * orders of every domain, the outer radius of each hole domain, the inner
 * radius of each outer domain and the distance of the holes' centres.
 * @param space the space
 * @return the layout of the space
 */
inline Binary_layout layout_of_space(Space_bin_bh const& space) {
    return binary_layout_of_space(space, {space.BH1, space.BH2}, {-1, -1});
}

/**
 * @brief Domains of each chain of a binary black hole layout: hole_chain for
 * both holes, outer_chain for the outer domains.
 * @param L the layout
 * @return the domains of each chain
 */
template <>
inline Binary_domains binary_domains<Space_bin_bh>(Binary_layout const& L) {
    return {{hole_chain(int(L.object[0].size())),
             hole_chain(int(L.object[1].size())),
             outer_chain()}};
}

/**
 * @brief Uniform binary black hole space (see the primary template).
 * @param type_base type of the spectral basis
 * @param dist distance of the holes' centres
 * @param bounds radii of each hole's concentric domains
 * @param outer radii of the outer domains
 * @param res resolution
 * @return the space
 */
template <>
inline Space_bin_bh make_uniform_space<Space_bin_bh>(
    int const type_base,
    double const dist,
    std::array<std::vector<double>, 2> const& bounds,
    std::vector<double> const& outer,
    int const res,
    std::array<int, 2> const&) {
    return Space_bin_bh(type_base, dist, bounds[0], bounds[1], outer, res);
}

/**
 * @brief Initial layout of a binary black hole: initial_layout_from_isolated
 * with both companions holes.
 * @param uniform the binary's uniform space (its radii are kept)
 * @param iso layouts of the isolated holes (hole 1, hole 2)
 * @param res resolution every domain has at least
 * @return the initial layout
 * @throws std::invalid_argument if a hole chain is too short
 * (orders_from_isolated)
 */
inline Binary_layout initial_layout(Space_bin_bh const& uniform,
                                    std::array<Spherical_layout, 2> const& iso,
                                    int const res) {
    return initial_layout_from_isolated(layout_of_space(uniform),
                                        iso,
                                        {false, false},
                                        res);
}

/**
 * @brief Map the stellar surfaces of old_space onto new_space: a binary black
 * hole has none.
 */
template <>
inline void map_star_surfaces<Space_bin_bh>(Space_bin_bh const&,
                                            Space_bin_bh const&) {}

}  // namespace Kadath::FUKA_Solvers::refinement

/** @}*/
