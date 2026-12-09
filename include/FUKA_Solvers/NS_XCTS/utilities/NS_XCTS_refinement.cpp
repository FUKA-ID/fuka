/**
 * @file NS_XCTS_refinement.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief NS_XCTS hooks of the solution-driven refinement.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <string>
#include <utility>
#include <vector>

#include "FUKA_Solvers/utilities/fields/scalar_calculations.hpp"
#include "FUKA_Solvers/utilities/refinement/spherical_layout.hpp"
#include "FUKA_Solvers/utilities/solver/isolated_solution.hpp"
#include "bco_utilities.hpp"

namespace Kadath::FUKA_Solvers {

inline refinement::Spherical_layout NS_XCTS_base::layout_of_space() const {
    auto L = refinement::layout_of_space(*space);
    L.bounds[surface_dom] =
        Kadath::bco_utils::get_rmin_rmax(*space, surface_dom)[1];
    return L;
}

inline std::vector<Scalar const*> NS_XCTS_base::refinement_fields() const {
    return {conformal_factor.get(),
            lapse.get(),
            &(*shift)(1),
            &(*shift)(2),
            &(*shift)(3),
            logh.get()};
}

inline std::vector<Scalar const*> NS_XCTS_base::solution_fields() const {
    auto v = refinement_fields();
    if (diff_omega)
        v.push_back(diff_omega.get());
    return v;
}

inline void NS_XCTS_base::write_layout_solution(
    base_config_t& target,
    refinement::Spherical_layout const& layout) const {
    base_space_t new_space(space->get_type_base(),
                           space->get_domain(0)->get_center(),
                           layout.dim_arrays(),
                           layout.bounds);
    map_adapted_pair(new_space,
                     surface_dom,
                     surface_dom,
                     radius_field(*space, {surface_dom}));
    target.set_field(FUKA_Config::BCO_FIELDS::DIFF_OMEGA) = bool(diff_omega);
    write_isolated_layout_solution(*this,
                                   new_space,
                                   solution_fields(),
                                   target,
                                   layout);
}

inline std::vector<std::pair<std::string, double>>
NS_XCTS_base::refinement_globals() const {
    auto const d = diagnostics();
    return {{"Mb", d.Mb},
            {"Madm", d.Madm},
            {"Mk", d.Mk},
            {"Rmin", d.rmin},
            {"Rmax", d.rmax},
            {"Hc", (*bconfig)(FUKA_Config::BCO_PARAMS::HC)},
            {"Omega", (*bconfig)(FUKA_Config::BCO_PARAMS::OMEGA)}};
}

}  // namespace Kadath::FUKA_Solvers
