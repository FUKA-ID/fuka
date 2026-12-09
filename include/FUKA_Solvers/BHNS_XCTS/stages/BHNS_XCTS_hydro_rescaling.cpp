/**
 * @file BHNS_XCTS_hydro_rescaling.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief BHNS_XCTS hydro-rescaling system (TOTAL_BC with FIXED_GOMEGA,
 * ECC_RED).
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
 * @brief Hydro rescaling (arXiv:2103.09911): the orbital frequency is fixed
 * and the star's enthalpy is only rescaled to keep its baryonic mass
 * (add_rescaled_enthalpy). Used for the first solution of a new setup
 * (TOTAL_BC with FIXED_GOMEGA, center of mass fixed) and for the
 * eccentricity reduction (ECC_RED, with the radial velocity adot; the center
 * of mass follows from the vanishing ADM linear momentum).
 */
template <class eos_t>
void BHNS_XCTS<eos_t>::setup_hydro_rescaling_syst() {
    auto& cfg = *bconfig;
    bool const ecc_red = solver_stage == FUKA_Config::STAGES::ECC_RED;
    if (rank == 0)
        std::cout << std::string(42, '#') << '\n'
                  << (ecc_red ? "Eccentricity reduction step with fixed "
                                "omega\n"
                              : "Hydro rescaling stage with fixed orbital "
                                "velocity\n")
                  << "chi = "
                  << cfg(FUKA_Config::BCO_PARAMS::CHI, FUKA_Config::NODES::BCO1)
                  << ","
                  << cfg(FUKA_Config::BCO_PARAMS::CHI, FUKA_Config::NODES::BCO2)
                  << " and q = " << cfg(FUKA_Config::BIN_PARAMS::Q) << '\n'
                  << std::string(42, '#') << std::endl;
    if (ecc_red)
        binary_syst::set_ecc_red_orbit(cfg,
                                       rank,
                                       cfg(FUKA_Config::BCO_PARAMS::MADM,
                                           FUKA_Config::NODES::BCO1),
                                       cfg(FUKA_Config::BCO_PARAMS::MCH,
                                           FUKA_Config::NODES::BCO2));

    // the center of mass starts on the x axis
    if (std::isnan(cfg.set(FUKA_Config::BIN_PARAMS::COMY)))
        cfg.set(FUKA_Config::BIN_PARAMS::COMY) = 0.;

    Kadath::update_fields(*cfields, *coord_vectors, {}, xo, xc1, xc2);
    syst = std::make_unique<System_of_eqs>(*space, 0, ndom - 1);
    add_rescaled_enthalpy();
    Kadath::FUKA_EOS::set_eos_ope_struct<eos_t>()(*syst, eos_param);

    syst_init();

    // TOTAL_BC at a fixed orbital frequency keeps the center of mass fixed:
    // an integral condition at infinity is unstable for the superposed
    // initial guess
    if (ecc_red) {
        syst->add_var("xaxis", cfg.set(FUKA_Config::BIN_PARAMS::COM));
        syst->add_var("yaxis", cfg.set(FUKA_Config::BIN_PARAMS::COMY));
    } else {
        syst->add_cst("xaxis", cfg(FUKA_Config::BIN_PARAMS::COM));
        syst->add_cst("yaxis", cfg(FUKA_Config::BIN_PARAMS::COMY));
    }
    syst->add_cst("ome", cfg(FUKA_Config::BIN_PARAMS::GOMEGA));

    Vector const position(cfields->cart());
    if (ecc_red)
        binary_syst::add_orbital_shift(*syst,
                                       true,
                                       &cfg.set(FUKA_Config::BIN_PARAMS::ADOT),
                                       &position);
    else
        binary_syst::add_orbital_shift(*syst, true);

    add_field_eqdefs(false);
    binary_syst::add_metric_equations(*syst, *space, ndom);

    add_star_surface_equations();
    add_spin_equations();

    auto const ns = refinement::companions(*space)[0];
    space->add_eq_int_volume(*syst,
                             ns.nucleus,
                             ns.surface,
                             "integvolume(intM) = qlMadm1");
    add_baryonic_mass_equations();
    if (ecc_red) {
        // arXiv:2103.09911 eqs. (59), (65)
        space->add_eq_int_inf(*syst, "integ(intPx) = 0");
        space->add_eq_int_inf(*syst, "integ(intPy) = 0");
    }
    add_horizon_equations();
}

}  // namespace Kadath::FUKA_Solvers
