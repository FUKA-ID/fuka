/**
 * @file BH_XCTS_refinement.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief BH_XCTS hooks of the solution-driven refinement.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <string>
#include <utility>
#include <vector>

#include "FUKA_Solvers/utilities/refinement/spherical_layout.hpp"
#include "FUKA_Solvers/utilities/solver/isolated_solution.hpp"

namespace Kadath::FUKA_Solvers {

inline refinement::Spherical_layout BH_XCTS_base::layout_of_space() const {
    return refinement::layout_of_space(*space);
}

inline std::vector<Scalar const*> BH_XCTS_base::refinement_fields() const {
    return {conformal_factor.get(),
            lapse.get(),
            &(*shift)(1),
            &(*shift)(2),
            &(*shift)(3)};
}

inline void BH_XCTS_base::write_layout_solution(
    base_config_t& target,
    refinement::Spherical_layout const& layout) const {
    base_space_t new_space(space->get_type_base(),
                           space->get_domain(0)->get_center(),
                           layout.dim_arrays(),
                           layout.bounds);
    write_isolated_layout_solution(*this,
                                   new_space,
                                   refinement_fields(),
                                   target,
                                   layout);
}

inline std::vector<std::pair<std::string, double>>
BH_XCTS_base::refinement_globals() const {
    auto const d = diagnostics();
    return {{"Madm", d.Madm},
            {"Mk", d.Mk},
            {"Mirr", d.Mirr},
            {"S", d.S},
            {"chi", d.S / d.Mch / d.Mch},
            {"R", d.r},
            {"Omega", (*bconfig)(FUKA_Config::OMEGA)}};
}

}  // namespace Kadath::FUKA_Solvers
