/**
 * @file BHNS_XCTS_hydrostatic_equilibrium.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief BHNS_XCTS hydrostatic-equilibrium system (TOTAL_BC).
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <iostream>
#include <string>

#include "EOS/FUKA_EOS_Utilities.hh"

namespace Kadath::FUKA_Solvers {

/**
 * @brief Hydrostatic equilibrium (TOTAL_BC, arXiv:2103.09911): the star
 * satisfies the first integral of the Euler equation; the orbital frequency
 * and the center of mass follow from the force balance at the stellar center
 * and the vanishing ADM linear momentum.
 */
template <class eos_t>
void BHNS_XCTS<eos_t>::setup_hydrostatic_equilibrium_syst() {
    auto& cfg = *bconfig;
    if (rank == 0)
        std::cout << std::string(42, '#') << '\n'
                  << "TOTAL_BC - Hydrostatic equilibrium stage\n"
                  << "using v.Neumann lapse BC\n"
                  << std::string(42, '#') << std::endl;

    auto const ns = refinement::companions(*space)[0];
    loghc = bco_utils::get_boundary_val(ns.nucleus, *logh, INNER_BC);
    Kadath::update_fields(*cfields, *coord_vectors, {}, xo, xc1, xc2);
    logh_const.reset(nullptr);

    syst = std::make_unique<System_of_eqs>(*space, 0, ndom - 1);
    // the enthalpy is declared before syst_init, which defines h from it
    syst->add_var("H", *logh);
    Kadath::FUKA_EOS::set_eos_ope_struct<eos_t>()(*syst, eos_param);

    syst_init();

    syst->add_var("ome", cfg.set(FUKA_Config::BIN_PARAMS::GOMEGA));
    syst->add_var("xaxis", cfg.set(FUKA_Config::BIN_PARAMS::COM));
    syst->add_var("yaxis", cfg.set(FUKA_Config::BIN_PARAMS::COMY));
    // central log enthalpy, fixed by the baryonic mass
    syst->add_var("Hc1", loghc);

    binary_syst::add_orbital_shift(*syst, true);

    add_field_eqdefs(true);
    binary_syst::add_metric_equations(*syst, *space, ndom);

    add_star_surface_equations();
    add_spin_equations();

    // force balance at the stellar center fixes the orbital frequency,
    // arXiv:2103.09911 eq. (64)
    Index center(space->get_domain(ns.nucleus)->get_nbr_points());
    syst->add_eq_val(ns.nucleus, "ex^i * D_i H", center);

    // arXiv:2103.09911 eq. (52)
    syst->add_eq_first_integral(ns.nucleus, ns.surface, "firstint", "H - Hc1");

    space->add_eq_int_volume(*syst,
                             ns.nucleus,
                             ns.surface,
                             "integvolume(intM) = qlMadm1");
    add_baryonic_mass_equations();

    // vanishing ADM linear momentum fixes the center of mass
    // arXiv:2103.09911 eqs. (59), (65)
    space->add_eq_int_inf(*syst, "integ(intPy) = 0");
    space->add_eq_int_inf(*syst, "integ(intPx) = 0");

    add_horizon_equations();
}

}  // namespace Kadath::FUKA_Solvers
