/**
 * @file BNS_XCTS_hydrostatic_equilibrium.cpp
 * @author Samuel Tootle (sdtootle@gmail.com), L. Jens Papenfort
 * @brief BNS_XCTS hydrostatic-equilibrium system (TOTAL).
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <cmath>
#include <iostream>
#include <string>

#include "EOS/FUKA_EOS_Utilities.hh"

namespace Kadath::FUKA_Solvers {

/**
 * @brief Hydrostatic equilibrium (arXiv:2103.09911): the stars satisfy the
 * first integral of the Euler equation with central enthalpies fixed by
 * their baryonic masses; the orbital frequency and the center of mass follow
 * from the force balance at the stars' centers.
 */
template <class eos_t>
void BNS_XCTS<eos_t>::setup_hydrostatic_equilibrium_syst() {
    auto& cfg = *bconfig;
    if (rank == 0)
        std::cout << std::string(42, '#') << '\n'
                  << "TOTAL - Hydrostatic equilibrium stage with mass "
                     "fixing\n"
                  << "chi = "
                  << cfg(FUKA_Config::BCO_PARAMS::CHI, FUKA_Config::NODES::BCO1)
                  << ","
                  << cfg(FUKA_Config::BCO_PARAMS::CHI, FUKA_Config::NODES::BCO2)
                  << " and q = " << cfg(FUKA_Config::BIN_PARAMS::Q) << '\n'
                  << std::string(42, '#') << std::endl;

    auto const [ns1, ns2] = refinement::companions(*space);
    cfg.set(FUKA_Config::BCO_PARAMS::HC, FUKA_Config::NODES::BCO1) =
        std::exp(bco_utils::get_boundary_val(ns1.nucleus, *logh, INNER_BC));
    cfg.set(FUKA_Config::BCO_PARAMS::HC, FUKA_Config::NODES::BCO2) =
        std::exp(bco_utils::get_boundary_val(ns2.nucleus, *logh, INNER_BC));

    Kadath::update_fields(*cfields, *coord_vectors, {}, xo, xc1, xc2);
    logh_const.reset(nullptr);
    syst = std::make_unique<System_of_eqs>(*space, 0, ndom - 1);

    // the enthalpy is declared before syst_init, which defines h from it
    syst->add_var("H", *logh);
    syst->add_var("hc1",
                  cfg.set(FUKA_Config::BCO_PARAMS::HC,
                          FUKA_Config::NODES::BCO1));
    syst->add_var("hc2",
                  cfg.set(FUKA_Config::BCO_PARAMS::HC,
                          FUKA_Config::NODES::BCO2));
    Kadath::FUKA_EOS::set_eos_ope_struct<eos_t>()(*syst, eos_param);

    syst_init();

    syst->add_var("ome", cfg.set(FUKA_Config::BIN_PARAMS::GOMEGA));
    syst->add_var("xaxis", cfg.set(FUKA_Config::BIN_PARAMS::COM));
    binary_syst::add_orbital_shift(*syst, false);

    add_field_eqdefs(true);
    binary_syst::add_metric_equations(*syst, *space, ndom);

    add_star_surface_equations();
    add_star_spin_equations();

    // force balance at the stars' centers (arXiv:2103.09911 eq. (64)); the
    // center of mass can be inaccurate for large residual linear momenta, the
    // next stage fixes it
    Index center1(space->get_domain(ns1.nucleus)->get_nbr_points());
    syst->add_eq_val(ns1.nucleus, "ex^i * D_i H", center1);
    Index center2(space->get_domain(ns2.nucleus)->get_nbr_points());
    syst->add_eq_val(ns2.nucleus, "ex^i * D_i H", center2);

    // arXiv:2103.09911 eq. (52)
    syst->add_eq_first_integral(ns1.nucleus,
                                ns1.surface,
                                "firstint",
                                "h - hc1");
    syst->add_eq_first_integral(ns2.nucleus,
                                ns2.surface,
                                "firstint",
                                "h - hc2");

    add_baryonic_mass_equations();
}

}  // namespace Kadath::FUKA_Solvers
