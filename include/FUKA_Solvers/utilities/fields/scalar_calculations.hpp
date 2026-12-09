/**
 * @file scalar_calculations.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Field helpers of the FUKA solvers: radial derivatives of the
 * conformal factor for domain bounds, extension of fields across excision and
 * stellar surfaces, adapted mappings of a new space and zeroing of domains.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <vector>

#include "bco_utilities.hpp"
#include "kadath.hpp"
#include "kadath_adapted.hpp"
#include "kadath_adapted_bh.hpp"

namespace Kadath::FUKA_Solvers {

/**
 * @brief Domain d of a space as the expected domain type.
 * @tparam domain_t expected Kadath domain type
 * @param space the space
 * @param d domain
 * @return the domain
 * @throws std::invalid_argument if domain d is of another type
 */
template <class domain_t>
domain_t const& domain_as(Space const& space, int const d) {
    auto const* dom = dynamic_cast<domain_t const*>(space.get_domain(d));
    if (dom == nullptr)
        throw std::invalid_argument(
            "domain_as: domain " + std::to_string(d) + " is a " +
            bco_utils::domain_kind(space.get_domain(d)) +
            " domain, not the expected type");
    return *dom;
}

/**
 * @brief Radial derivative of the conformal factor, dr(P), outside the
 * excluded domains (zero there); used for the bounds of the companions'
 * shells (bco_utils::set_arb_boundsv3).
 * @tparam space_t space type
 * @tparam metric_t flat metric type
 * @param space space of the field
 * @param conf conformal factor
 * @param metric flat metric (sets the derivative)
 * @param excluded_doms domains where dr(P) is not defined
 * @param bound_dom first domain where it is not defined either (-1: none)
 * @return dr(P) with standard bases
 */
template <class space_t, class metric_t>
Scalar compute_drPsi(space_t& space,
                     Scalar& conf,
                     metric_t metric,
                     std::vector<int> excluded_doms,
                     int bound_dom = -1);

/**
 * @brief Second radial derivative of the conformal factor, dr(dr(P)), as
 * compute_drPsi.
 * @tparam space_t space type
 * @tparam metric_t flat metric type
 * @param space space of the field
 * @param conf conformal factor
 * @param metric flat metric (sets the derivative)
 * @param excluded_doms domains where it is not defined
 * @param bound_dom first domain where it is not defined either (-1: none)
 * @return dr(dr(P)) with standard bases
 */
template <class space_t, class metric_t>
Scalar compute_ddrPsi(space_t& space,
                      Scalar& conf,
                      metric_t metric,
                      std::vector<int> excluded_doms,
                      int bound_dom = -1);

/**
 * @brief Extend fields from a hole's horizon shell (domain nucleus + 2) into
 * its outer homothetic shell (nucleus + 1), so that an interpolation near
 * the excision surface does not pick up the zero excised values.
 *
 * @param space space of the fields
 * @param nucleus the hole's nucleus
 * @param fields fields to extend; changed in domain nucleus + 1
 * @throws std::invalid_argument if domain nucleus + 1 is not an outer
 * homothetic shell
 */
inline void extend_into_excision(Space const& space,
                                 int const nucleus,
                                 std::vector<Scalar*> const& fields) {
    auto const& outer =
        domain_as<Domain_shell_outer_homothetic>(space, nucleus + 1);
    for (Scalar* f : fields)
        Kadath::bco_utils::update_adapted_field(*f,
                                                nucleus + 2,
                                                nucleus + 1,
                                                &outer,
                                                OUTER_BC);
}

/**
 * @brief Coordinate radius of every collocation point, with the variable
 * outer boundary of the given outer-adapted domains; used to carry adapted
 * mappings to a new space (bco_utils::interp_adapted_mapping).
 *
 * @tparam space_t space type
 * @param space space of the field
 * @param outer_adapted_doms outer-adapted domains, set to their outer radius
 * @return the radius field
 * @throws std::invalid_argument if a domain of outer_adapted_doms is not an
 * outer adapted shell
 */
template <class space_t>
Scalar radius_field(space_t const& space,
                    std::initializer_list<int> const outer_adapted_doms) {
    Scalar radius(space);
    radius.annule_hard();
    for (int d = 0; d < space.get_nbr_domains(); ++d)
        radius.set_domain(d) = space.get_domain(d)->get_radius();
    for (int d : outer_adapted_doms)
        radius.set_domain(d) =
            domain_as<Domain_shell_outer_adapted>(space, d).get_outer_radius();
    radius.std_base();
    return radius;
}

/**
 * @brief Map the adapted pair of a star in a new space (outer adapted shell
 * new_adapted, inner adapted shell new_adapted + 1) onto the stellar surface
 * of the old space (exact when the new angular orders are at least the old).
 *
 * @param new_space space whose adapted pair is mapped
 * @param new_adapted the star's outer adapted shell in new_space
 * @param old_adapted the star's outer adapted shell in the old space
 * @param old_radius radius_field of the old space
 * @throws std::invalid_argument if new_adapted and new_adapted + 1 are not
 * an outer and an inner adapted shell
 */
inline void map_adapted_pair(Kadath::Space const& new_space,
                             int const new_adapted,
                             int const old_adapted,
                             Scalar const& old_radius) {
    Kadath::bco_utils::interp_adapted_mapping(
        &domain_as<Domain_shell_outer_adapted>(new_space, new_adapted),
        old_adapted,
        old_radius);
    Kadath::bco_utils::interp_adapted_mapping(
        &domain_as<Domain_shell_inner_adapted>(new_space, new_adapted + 1),
        old_adapted,
        old_radius);
}

/**
 * @brief Set fields to zero in the given domains (e.g. inside the horizons).
 * @tparam domains_t range of domain indices
 * @param fields the fields
 * @param domains the domains
 */
template <class domains_t>
void annule_domains(std::vector<Scalar*> const& fields,
                    domains_t const& domains) {
    for (int const d : domains)
        for (Scalar* f : fields)
            f->set_domain(d).annule_hard();
}
}  // namespace Kadath::FUKA_Solvers

#include "scalar_calculations.cpp"