/**
 * @file ns_isotropic_diff_rot_stages.cpp
 * @author Samuel Tootle
 * @brief Quasi-isotropic, differentially rotating NS: stage systems.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include "FUKA_Solvers/utilities/fuka_syst/fuka_syst_setup.hpp"
#include "bco_utilities.hpp"
#include "mpi.h"

/**
 * \addtogroup Stages
 * \ingroup NS_XCTS
 * @{*/
namespace Kadath {
namespace FUKA_Solvers {

template <class eos_t, typename config_t, typename space_t>
void NS_isotropic_DIFF_ROT<eos_t, config_t, space_t>::diff_rot_stage() {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    std::string stagename = "DIFF_ROT";

    // setup a system of equations
    System_of_eqs syst(space, 0, ndom - 1);
    syst_init(syst);

    std::string central_fixing_definition{"h - hc"};
    if (seq) {
        central_fixing_definition =
            ::Kadath::FUKA_Syst_tools::set_ns_mass_fixing(syst, bconfig, seq);
    } else {
        syst.add_cst("hc", bconfig(FUKA_Config::BCO_PARAMS::HC));
    }

    // j = u^t u_phi (arXiv:1709.02643 eq. (2)), u^t = W / N and u_phi = W UphiL
    syst.add_def("j = Wsq / N * UphiL");
    law->add_definitions(syst,
                         bconfig(FUKA_Config::BCO_PARAMS::OMEGA),
                         bconfig(FUKA_Config::BCO_PARAMS::RMID));
    if (rank == 0)
        law->print_setup(std::cout);

    for (int d = 0; d < ndom; d++) {
        switch (d) {
            // in the star the constraint equations are sourced by the matter
            case 0:
            case 1:

                // sources rescaled by P/rho as in Papenfort2021
                syst.add_def(d, "E = Wsq * press * h - press * delta");
                syst.add_def(d, "Srrtt = press * delta");
                syst.add_def(d, "Spp = delta * press * (1 + Usq) + E * Usq");
                syst.add_def(d, "S = 2 * Srrtt + Spp");

                // phi component of pressure
                // pphi = Brsint(E+Srrtt)* U, eq 3.37
                // however, since it only shows up in eqwrsint term below,
                // a factor of Brsint analytically cancels with a 1/Brsint in
                // eq. 3.15
                syst.add_def(d, "pphi = (E + Srrtt) * U");

                // constraint equations 3.14 - 3.17
                syst.add_def(
                    d,
                    "eqnu  = delta * lap(nu) + delta * scal(grad(nu), grad(nu "
                    "+ log(B))) "
                    "- delta * multrsint(multrsint(B^2)) / 2 / N^2 * "
                    "scal(grad(w), grad(w)) "
                    "- 4piG * A^2 * (E + S)");
                syst.add_def(d,
                             "eqwrsint = delta * lap(wrsint) - delta * "
                             "multrsint(scal(grad(w), grad(nu - 3 * log(B))))"
                             "+ 4 * 4piG * N * A^2 / B * pphi");
                syst.add_def(
                    d,
                    "eqBterm = delta * lap2(lapBterm) - 2 * 4piG * N * A^2 * "
                    "multrsint(B) * (2 * Srrtt)");
                syst.add_def(
                    d,
                    "eqAterm = delta * lap2(lapAterm) + delta * "
                    "scal(grad(nu), grad(nu))"
                    "- 3 * delta * multrsint(multrsint(B^2)) / 4 / N^2 * "
                    "scal(grad(w), grad(w))"
                    "- 2 * 4piG * A^2 * Spp");

                // definition for the baryonic mass integral
                syst.add_def(d, "intMb = W * rho * A^2 * B * 4piG / 2");

                syst.add_def(d, law->first_integral().c_str());
                syst.add_eq_full(d, "Omega - omelaw = 0");
                break;
            // outside the matter is absent and the sources are zero
            default:
                syst.add_eq_full(d, "H = 0");

                syst.add_def(
                    d,
                    "eqnu  = lap(nu) + scal(grad(nu), grad(nu + log(B))) "
                    "- multrsint(multrsint(B^2)) / 2 / N^2 * scal(grad(w), "
                    "grad(w))");
                syst.add_def(
                    d,
                    "eqwrsint = lap(wrsint) - multrsint(scal(grad(w), grad(nu "
                    "- 3 * log(B))))");
                syst.add_def(d, "eqBterm = lap2(lapBterm)");
                syst.add_def(
                    d,
                    "eqAterm = lap2(lapAterm) + scal(grad(nu), grad(nu))"
                    "- 3 * multrsint(multrsint(B^2)) / 4 / N^2 * "
                    "scal(grad(w), grad(w))");

                break;
        }
    }
    // Ensure Omega field matches the interior solution, but is zero otherwise.
    // Much more reliable convergence
    syst.add_eq_matching(2, INNER_BC, "Omega");
    syst.add_eq_matching(2, INNER_BC, "dn(Omega)");
    syst.add_eq_inside(2, "Omega = 0");
    for (int d = 3; d < ndom; ++d) {
        syst.add_eq_full(d, "Omega = 0");
    }

    // add the constraint equations and demand continuity their normal
    // derivative
    // across domain boundaries
    space.add_eq(syst, "eqnu=0", "nu", "dn(nu)");
    space.add_eq(syst, "eqAterm=0", "lapAterm", "dn(lapAterm)");
    space.add_eq(syst, "eqBterm=0", "lapBterm", "dn(lapBterm)");
    space.add_eq(syst, "eqwrsint=0", "wrsint", "dn(wrsint)");

    // boundary conditions at infinity
    syst.add_eq_bc(ndom - 1, OUTER_BC, "nu=0");
    syst.add_eq_bc(ndom - 1, OUTER_BC, "lapAterm=0");
    syst.add_eq_bc(ndom - 1, OUTER_BC, "lapBterm=0");
    syst.add_eq_bc(ndom - 1, OUTER_BC, "wrsint=0");

    // Fix surface based on vanishing log specific enthalpy
    syst.add_eq_bc(1, OUTER_BC, "H = 0");

    // first integral in the innermost domains with non-zero matter content
    // and condition on the central value, either fixed directly or by the
    // integral below
    syst.add_eq_first_integral(0,
                               1,
                               "firstint",
                               central_fixing_definition.c_str());

    if (seq) {
        auto idx{seq->mass_idx()};
        switch (idx) {
            case FUKA_Config::BCO_PARAMS::MADM:
                space.add_eq_int_inf(syst, "integ(intMadm) = Madm");
                break;
            case FUKA_Config::BCO_PARAMS::MB:
                space.add_eq_int_volume(syst, 2, "integvolume(intMb) = Mb");
                break;
            default:
                break;
        }
    }

    law->add_closing_equations(syst);

    // parameters for the solver loop
    bool endloop = false;
    int ite = 1;
    double conv;
    syst.sec_member();

    // solve until convergence is achieved
    while (!endloop) {
        // do exactly one newton step, given the system above
        endloop =
            newton_step(syst, bconfig.seq_setting(FUKA_Config::PREC), conv);

        update_config_quantities(syst);
        // output files at this iteration and print diagnostics
        std::stringstream ss;
        ss << "diff_rot_ckpt_";
        ss << "_" << ite - 1;
        bconfig.set_filename(ss.str());
        if (rank == 0) {
            print_diagnostics(syst, ite, conv);
            std::cout << std::endl;
            if (bconfig.control(FUKA_Config::CHECKPOINT))
                checkpoint();
        }

        ite++;
        check_max_iter_exceeded(ite, conv);
    }

    update_config_quantities(syst);
    bconfig.set_filename(converged_filename(stagename));
    if (rank == 0) {
        checkpoint();
    }
}

/** @}*/
}  // namespace FUKA_Solvers
}  // namespace Kadath
