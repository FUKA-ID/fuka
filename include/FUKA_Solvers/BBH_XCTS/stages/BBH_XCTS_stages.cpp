/**
 * @file BBH_XCTS_stages.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief BBH_XCTS systems of the stages TOTAL_BC and ECC_RED.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <cmath>
#include <iostream>
#include <string>

namespace Kadath::FUKA_Solvers {

/**
 * @brief System of the current stage (arXiv:2103.09911). TOTAL_BC:
 * quasi-equilibrium, the orbital frequency fixed by the equality of ADM and
 * Komar masses (integral of dn(N) + 2 dn(P) at infinity), unless
 * FIXED_GOMEGA. ECC_RED: fixed orbital frequency and radial velocity adot.
 * Both: vanishing ADM linear momentum fixes the center-of-mass shifts.
 */
inline void BBH_XCTS::setup_syst() {
    auto& cfg = *bconfig;
    bool const ecc_red = solver_stage == FUKA_Config::STAGES::ECC_RED;
    bool const fixed_omega = cfg.control(FUKA_Config::CONTROLS::FIXED_GOMEGA) ||
                             ecc_red;
    bool const fixed_lapse =
        cfg.control(FUKA_Config::CONTROLS::USE_FIXED_LAPSE);
    bool const corot = cfg.control(FUKA_Config::CONTROLS::COROT_BIN);
    if (rank == 0) {
        std::cout << std::string(42, '#') << '\n'
                  << (fixed_lapse ? "Total system with fixed Lapse BC"
                                  : "Total system with v.Neumann BC")
                  << '\n';
        if (ecc_red)
            std::cout << "Ecc. Reduction - fixed Omega & Adot" << '\n';
        if (cfg.control(FUKA_Config::CONTROLS::FIXED_GOMEGA))
            std::cout << "using fixed orbital velocity" << '\n';
        if (corot)
            std::cout << "and co-rotation conditions" << '\n';
    }
    if (ecc_red)
        binary_syst::set_ecc_red_orbit(cfg,
                                       rank,
                                       cfg(FUKA_Config::BCO_PARAMS::MCH,
                                           FUKA_Config::NODES::BCO1),
                                       cfg(FUKA_Config::BCO_PARAMS::MCH,
                                           FUKA_Config::NODES::BCO2));

    Kadath::update_fields(*cfields, *coord_vectors, {}, xo, xc1, xc2);
    syst = std::make_unique<System_of_eqs>(*space, 0, ndom - 1);
    if (fixed_omega)
        syst->add_cst("ome", cfg(FUKA_Config::BIN_PARAMS::GOMEGA));
    else
        syst->add_var("ome", cfg.set(FUKA_Config::BIN_PARAMS::GOMEGA));
    syst->add_var("xaxis", cfg.set(FUKA_Config::BIN_PARAMS::COM));
    syst->add_var("yaxis", cfg.set(FUKA_Config::BIN_PARAMS::COMY));

    syst_init();

    Vector const position(cfields->cart());
    if (ecc_red)
        binary_syst::add_orbital_shift(*syst,
                                       true,
                                       &cfg.set(FUKA_Config::BIN_PARAMS::ADOT),
                                       &position);
    else
        binary_syst::add_orbital_shift(*syst, true);

    for (int d = 0; d < ndom; ++d)
        binary_syst::add_vacuum_constraint_defs(*syst, d);
    binary_syst::add_metric_equations(*syst, *space, ndom);

    // virial condition M_ADM = M_K, arXiv:2103.09911 eq. (58)
    if (!fixed_omega)
        space->add_eq_int_inf(*syst, "integ(dn(N) + 2 * dn(P)) = 0");
    // arXiv:2103.09911 eqs. (59), (65)
    space->add_eq_int_inf(*syst, "integ(intPx) = 0");
    space->add_eq_int_inf(*syst, "integ(intPy) = 0");

    if (fixed_lapse) {
        syst->add_cst("nm",
                      cfg(FUKA_Config::BCO_PARAMS::FIXED_LAPSE,
                          FUKA_Config::NODES::BCO1));
        syst->add_cst("np",
                      cfg(FUKA_Config::BCO_PARAMS::FIXED_LAPSE,
                          FUKA_Config::NODES::BCO2));
    }
    binary_syst::add_apparent_horizon(
        [&](char const* eq) { space->add_bc_sphere_one(*syst, eq); },
        [&](char const* eq) { space->add_eq_int_sphere_one(*syst, eq); },
        "sm",
        fixed_lapse ? "N = nm" : "dn(NP) = 0",
        "integ(intMsq) - Mm * Mm = 0 ");
    binary_syst::add_apparent_horizon(
        [&](char const* eq) { space->add_bc_sphere_two(*syst, eq); },
        [&](char const* eq) { space->add_eq_int_sphere_two(*syst, eq); },
        "sp",
        fixed_lapse ? "N = np" : "dn(NP) = 0",
        "integ(intMsq) - Mp * Mp = 0 ");

    // horizon shift conditions: corotating, or with the holes' spin,
    // arXiv:2103.09911 eqs. (53), (31)
    if (corot) {
        space->add_bc_sphere_one(*syst, "B^i = N / P^2 * sm^i");
        space->add_bc_sphere_two(*syst, "B^i = N / P^2 * sp^i");
    } else {
        space->add_bc_sphere_one(*syst, "B^i = N / P^2 * sm^i + ExOme^i");
        if (std::isnan(cfg.set(FUKA_Config::BCO_PARAMS::FIXED_BCOMEGA,
                               FUKA_Config::NODES::BCO1)))
            space->add_eq_int_sphere_one(
                *syst,
                "integ(intSm) - chim * CMm * CMm = 0 ");
        space->add_bc_sphere_two(*syst, "B^i = N / P^2 * sp^i + ExOme^i");
        if (std::isnan(cfg.set(FUKA_Config::BCO_PARAMS::FIXED_BCOMEGA,
                               FUKA_Config::NODES::BCO2)))
            space->add_eq_int_sphere_two(
                *syst,
                "integ(intSp) - chip * CMp * CMp = 0 ");
    }

    binary_syst::add_excision_equations(*syst,
                                        refinement::excised_domains(*space));
}

}  // namespace Kadath::FUKA_Solvers
