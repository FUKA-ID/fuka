/**
 * @file BH_XCTS_regrid.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief BH_XCTS regrid to the next resolution.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include "FUKA_Solvers/BH_XCTS/utilities/BH_XCTS_setup.hpp"
#include "FUKA_Solvers/utilities/fields/scalar_calculations.hpp"
#include "FUKA_Solvers/utilities/solver/isolated_solution.hpp"

namespace Kadath::FUKA_Solvers {

// A uniform space is rebuilt at the target's BCO_RES, a refined one keeps its
// domains (FUKA_XCTS_Solver_base::write_regridded_solution).
inline void BH_XCTS_base::regrid() {
    require_admissible_resolution("BH_XCTS::regrid");
    regrid_to("bh_regrid");
}

// Domain bounds from the current solution: the excision radius from the
// conformal factor on the horizon, r ~ M / psi^2 (arXiv:0805.4192 eq. (64)),
// and the horizon shell from the current horizon.
inline void BH_XCTS_base::write_uniform_regrid(base_config_t& target) const {
    int const h = first_solved_dom;
    target.set(FUKA_Config::RMID) =
        Kadath::bco_utils::get_radius(space->get_domain(h - 1), OUTER_BC);

    double const conf_inner =
        Kadath::bco_utils::get_boundary_val(h, *conformal_factor, INNER_BC);
    double const est_r_div2 = target(FUKA_Config::MCH) /
                              (conf_inner * conf_inner);
    target.set(FUKA_Config::RIN) = est_r_div2;
    target.set(FUKA_Config::ROUT) = 8. * est_r_div2;

    // the space follows the radii above instead of the default estimates
    target.control(FUKA_Config::USE_CONFIG_VARS) = true;
    base_space_t new_space = BH_XCTS_detail::make_space(target);
    target.control(FUKA_Config::USE_CONFIG_VARS) = false;
    refinement::print_layout_table("Regrid", *space, new_space);

    // extend the fields from the horizon shell into the excised domain, since
    // the interpolation near the new excision surface can otherwise pick up
    // the zero excised values
    Scalar old_conf(*conformal_factor);
    Scalar old_lapse(*lapse);
    Vector old_shift(*shift);
    std::vector<Scalar*> const old_fields{&old_conf,
                                          &old_lapse,
                                          &old_shift.set(1),
                                          &old_shift.set(2),
                                          &old_shift.set(3)};
    extend_into_excision(*space, BH_XCTS_detail::nucleus, old_fields);

    Isolated_solution_fields<base_space_t> f(new_space, 0);
    f.set_flat();
    auto const new_fields = f.scalars();
    for (std::size_t i = 0; i < new_fields.size(); ++i)
        new_fields[i]->import(*old_fields[i]);
    annule_domains(new_fields,
                   std::vector<int>{BH_XCTS_detail::nucleus,
                                    BH_XCTS_detail::nucleus + 1});
    f.std_base();
    f.save(new_space, target);
}

}  // namespace Kadath::FUKA_Solvers
