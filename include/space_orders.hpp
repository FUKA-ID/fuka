/*
 * This file is part of the KADATH library.
 * Author: Samuel Tootle
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

/**
 * @file space_orders.hpp
 * @brief Per-domain orders of the spherical-adapted and binary spaces: the
 * checks of their constructors, the uniform orders of a binary space and the
 * radial neighbour of an interface of concentric domains (import matching).
 */
#pragma once
#include <stdexcept>
#include <string>
#include <vector>

#include "array.hpp"
#include "dim_array.hpp"
#include "space.hpp"

namespace Kadath::space_orders {

/// Domains of the bispheric block of a binary space.
inline constexpr int bispheric_domains = 5;

/**
 * @brief Check that there is one Dim_array per domain.
 * @param space name of the space, for the message
 * @param res orders of each domain
 * @param nbr_domains number of domains of the space
 * @throws std::invalid_argument if res.size() differs from nbr_domains
 */
inline void check_orders_per_domain(std::string const& space,
                                    std::vector<Dim_array> const& res,
                                    int const nbr_domains) {
    if (int(res.size()) != nbr_domains)
        throw std::invalid_argument(space +
                                    ": one Dim_array per domain needed (" +
                                    std::to_string(res.size()) + " for " +
                                    std::to_string(nbr_domains) + " domains)");
}

/**
 * @brief Check that the two shells of a variable surface (adapted or
 * homothetic pair: domains first and first + 1) share their angular orders.
 * The surface is one set of unknowns of both shells
 * (Space::affecte_coef_to_variable_domains).
 * @param space name of the space, for the message
 * @param res orders of each domain
 * @param first inner domain of the pair
 * @throws std::invalid_argument if the angular orders of the pair differ
 */
inline void check_surface_pair_orders(std::string const& space,
                                      std::vector<Dim_array> const& res,
                                      int const first) {
    Dim_array const& in = res[first];
    Dim_array const& out = res[first + 1];
    if (in(1) != out(1) || in(2) != out(2))
        throw std::invalid_argument(
            space + ": domains " + std::to_string(first) + " and " +
            std::to_string(first + 1) +
            " (variable surface) need the same angular orders");
}

/**
 * @brief Check that the five bispheric domains share their orders, with
 * N_chi = N_eta.
 * @param space name of the space, for the message
 * @param res orders of each domain
 * @param first first bispheric domain
 * @throws std::invalid_argument if the orders differ or N_chi != N_eta
 */
inline void check_bispheric_orders(std::string const& space,
                                   std::vector<Dim_array> const& res,
                                   int const first) {
    for (int d = first + 1; d < first + bispheric_domains; ++d)
        if (!(res[d] == res[first]))
            throw std::invalid_argument(
                space + ": the bispheric domains need the same orders");
    if (res[first](0) != res[first](1))
        throw std::invalid_argument(
            space + ": the bispheric domains need N_chi = N_eta");
}

/**
 * @brief Orders of a binary space with one resolution nr: (nr, nr, nr - 1),
 * the bispheric domains (nr, nr, nr).
 * @param n_object1 domains of the first object (the size of its bounds)
 * @param n_object2 domains of the second object (the size of its bounds)
 * @param n_outer outer shells and the compactified domain (the size of the
 * outer bounds)
 * @param nr resolution
 * @return one Dim_array per domain, in the order of the space's domains
 */
inline std::vector<Dim_array> binary_uniform_orders(int const n_object1,
                                                    int const n_object2,
                                                    int const n_outer,
                                                    int const nr) {
    int const first_bispheric = n_object1 + n_object2;
    int const ndom = first_bispheric + bispheric_domains + n_outer;
    std::vector<Dim_array> res;
    for (int d = 0; d < ndom; ++d) {
        bool const bispheric = d >= first_bispheric &&
                               d < first_bispheric + bispheric_domains;
        Dim_array r(3);
        r.set(0) = nr;
        r.set(1) = nr;
        r.set(2) = bispheric ? nr : nr - 1;
        res.push_back(r);
    }
    return res;
}

/**
 * @brief Whether boundary bound of domain dom is an interface inside the
 * concentric chain of domains first .. last (the outer boundary of first ..
 * last - 1, the inner boundary of first + 1 .. last).
 * @param dom domain
 * @param bound INNER_BC or OUTER_BC
 * @param first innermost domain of the chain
 * @param last outermost domain of the chain
 * @return true if the boundary lies between two domains of the chain
 */
[[nodiscard]] inline bool is_concentric_interface(int const dom,
                                                  int const bound,
                                                  int const first,
                                                  int const last) {
    return (bound == OUTER_BC && dom >= first && dom < last) ||
           (bound == INNER_BC && dom > first && dom <= last);
}

/**
 * @brief Radial neighbour of an interface of concentric domains, in the form
 * of Space::get_indices_matching_non_std: its domain and boundary.
 * @param dom domain
 * @param bound INNER_BC or OUTER_BC of dom
 * @return a 2 x 1 array: the neighbouring domain (dom + 1 or dom - 1) and its
 * boundary facing dom
 */
inline Array<int> radial_neighbour(int const dom, int const bound) {
    Array<int> res(2, 1);
    res.set(0, 0) = bound == OUTER_BC ? dom + 1 : dom - 1;
    res.set(1, 0) = bound == OUTER_BC ? INNER_BC : OUTER_BC;
    return res;
}

}  // namespace Kadath::space_orders
