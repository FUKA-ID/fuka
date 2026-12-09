/**
 * @file BNS_XCTS_hydro_rescaling.cpp
 * @author Samuel Tootle (sdtootle@gmail.com), L. Jens Papenfort
 * @brief BNS_XCTS hydro-rescaling system (PRE, TOTAL_BC, HEADON, ECC_RED).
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
 * and the stars' enthalpies are only rescaled to keep their baryonic masses
 * (add_rescaled_enthalpy). PRE (first solution of a new setup), TOTAL_BC and
 * ECC_RED (with the radial velocity adot) solve for the center-of-mass shifts
 * by the vanishing ADM linear momentum; HEADON keeps them fixed.
 */
template <class eos_t>
void BNS_XCTS<eos_t>::setup_hydro_rescaling_syst() {
    auto& cfg = *bconfig;
    bool const ecc_red = solver_stage == FUKA_Config::STAGES::ECC_RED;
    bool const headon = solver_stage == FUKA_Config::STAGES::HEADON;
    if (rank == 0) {
        std::cout << std::string(42, '#') << '\n';
        if (ecc_red)
            std::cout << "Eccentricity reduction step with fixed omega\n";
        else if (headon)
            std::cout << "Head-on collision of two stars from rest\n";
        else
            std::cout << "Hydro rescaling stage with fixed orbital "
                         "velocity\n";
        std::cout << "chi = "
                  << cfg(FUKA_Config::BCO_PARAMS::CHI, FUKA_Config::NODES::BCO1)
                  << ","
                  << cfg(FUKA_Config::BCO_PARAMS::CHI, FUKA_Config::NODES::BCO2)
                  << " and q = " << cfg(FUKA_Config::BIN_PARAMS::Q) << '\n'
                  << std::string(42, '#') << std::endl;
    }
    if (ecc_red)
        binary_syst::set_ecc_red_orbit(cfg,
                                       rank,
                                       cfg(FUKA_Config::BCO_PARAMS::MADM,
                                           FUKA_Config::NODES::BCO1),
                                       cfg(FUKA_Config::BCO_PARAMS::MADM,
                                           FUKA_Config::NODES::BCO2));

    // the center of mass starts on the x axis
    if (std::isnan(cfg.set(FUKA_Config::BIN_PARAMS::COMY)))
        cfg.set(FUKA_Config::BIN_PARAMS::COMY) = 0.;

    Kadath::update_fields(*cfields, *coord_vectors, {}, xo, xc1, xc2);
    syst = std::make_unique<System_of_eqs>(*space, 0, ndom - 1);
    add_rescaled_enthalpy();
    Kadath::FUKA_EOS::set_eos_ope_struct<eos_t>()(*syst, eos_param);

    syst_init();

    // HEADON keeps the center of mass fixed: an integral condition at
    // infinity is unstable for the imported initial guess
    if (headon) {
        syst->add_cst("xaxis", cfg(FUKA_Config::BIN_PARAMS::COM));
        syst->add_cst("yaxis", cfg(FUKA_Config::BIN_PARAMS::COMY));
    } else {
        syst->add_var("xaxis", cfg.set(FUKA_Config::BIN_PARAMS::COM));
        syst->add_var("yaxis", cfg.set(FUKA_Config::BIN_PARAMS::COMY));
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
    add_star_spin_equations();
    add_baryonic_mass_equations();

    if (!headon) {
        // arXiv:2103.09911 eqs. (59), (65)
        space->add_eq_int_inf(*syst, "integ(intPx) = 0");
        space->add_eq_int_inf(*syst, "integ(intPy) = 0");
    }
}

}  // namespace Kadath::FUKA_Solvers
