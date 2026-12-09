/**
 * @file NS_XCTS_regrid.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief NS_XCTS regrid to the next resolution.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <vector>

#include "FUKA_Solvers/utilities/fields/scalar_calculations.hpp"
#include "FUKA_Solvers/utilities/solver/isolated_solution.hpp"
#include "bco_utilities.hpp"

namespace Kadath::FUKA_Solvers {

// A uniform space is rebuilt at the target's BCO_RES, a refined one keeps its
// domains (FUKA_XCTS_Solver_base::write_regridded_solution).
inline void NS_XCTS_base::regrid() {
    require_admissible_resolution("NS_XCTS::regrid");
    regrid_to("ns_regrid");
}

// Domain bounds fitted to the stellar surface: RIN = r_min / 2, RMID = r_max,
// ROUT = golden ratio * r_max; the adapted pair follows the surface.
inline void NS_XCTS_base::write_uniform_regrid(base_config_t& target) const {
    auto const [r_min, r_max] =
        Kadath::bco_utils::get_rmin_rmax(*space, surface_dom);

    Dim_array res(3);
    res.set(0) = target(FUKA_Config::BCO_RES);
    res.set(1) = res(0);
    res.set(2) = res(0) - 1;

    target.set(FUKA_Config::BCO_PARAMS::RIN) = 0.5 * r_min;
    target.set(FUKA_Config::BCO_PARAMS::ROUT) = bco_utils::gold_ratio * r_max;
    target.set(FUKA_Config::BCO_PARAMS::RMID) = r_max;

    int const new_ndom = 4 + target(FUKA_Config::BCO_PARAMS::NSHELLS);
    std::vector<double> bounds(new_ndom - 1);
    Kadath::bco_utils::set_NS_bounds(bounds, target);

    base_space_t new_space(space->get_type_base(),
                           space->get_domain(0)->get_center(),
                           res,
                           bounds);
    refinement::print_layout_table("Regrid", *space, new_space);
    std::cout << "  stellar surface r_min / r_max " << r_min << " / " << r_max
              << std::endl;
    map_adapted_pair(new_space,
                     surface_dom,
                     surface_dom,
                     radius_field(*space, {surface_dom}));

    auto const old_fields = solution_fields();
    Isolated_solution_fields<base_space_t> f(new_space, old_fields.size() - 5);
    f.set_flat();
    f.std_base();
    auto const new_fields = f.scalars();
    for (std::size_t i = 0; i < new_fields.size(); ++i)
        new_fields[i]->import(*old_fields[i]);
    f.std_base();

    target.set_field(FUKA_Config::BCO_FIELDS::DIFF_OMEGA) = bool(diff_omega);
    f.save(new_space, target);
}

}  // namespace Kadath::FUKA_Solvers
