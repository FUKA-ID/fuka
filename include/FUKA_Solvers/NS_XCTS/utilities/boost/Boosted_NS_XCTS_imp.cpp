/**
 * @file Boosted_NS_XCTS_imp.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Boosted_NS_XCTS: BIN_BOOST system and I/O.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include "FUKA_Solvers/utilities/solver/isolated_solution.hpp"

namespace Kadath::FUKA_Solvers {
template <class eos_t>
Boosted_NS_XCTS<eos_t>::Boosted_NS_XCTS(
    base_config_t* config_,
    ns_sequence const& seq_,
    typename NS_XCTS_base::res_t const& res_,
    std::string const& outputdir_,
    binary_config_t* binary_config_,
    int const rank_)
    : NS_XCTS_UNIFORM_ROT<eos_t>(config_, seq_, res_, outputdir_, rank_),
      binary_config(binary_config_) {
    this->solver_stage = FUKA_Config::STAGES::BIN_BOOST;
    // the converged name identifies the binary the star was boosted for
    std::stringstream stage_ss;
    stage_ss << "BIN_BOOST_" << (*binary_config)(FUKA_Config::BIN_PARAMS::DIST)
             << "_" << (*binary_config)(FUKA_Config::BIN_PARAMS::GOMEGA);
    this->stagename = stage_ss.str();
    reload();
}

template <class eos_t>
void Boosted_NS_XCTS<eos_t>::save_solution_to_file() const {
    bconfig->set_outputdir(this->outputdir);
    Scalar rescaled_logh(syst->give_val_def("H")());
    std::vector<Scalar const*> matter{&rescaled_logh, phi.get()};
    if (this->diff_omega)
        matter.push_back(this->diff_omega.get());
    bconfig->set_field(FUKA_Config::BCO_FIELDS::DIFF_OMEGA) =
        bool(this->diff_omega);
    save_isolated_solution(*space,
                           *bconfig,
                           *this->conformal_factor,
                           *this->lapse,
                           *this->shift,
                           matter);
}

template <class eos_t>
void Boosted_NS_XCTS<eos_t>::setup_syst() {
    if (this->rank == 0) {
        std::cout << "############################" << std::endl
                  << "Boosted Rigid NS Solver" << std::endl
                  << "Fixing parameters:\n"
                  << "Madm: " << (*bconfig)(FUKA_Config::BCO_PARAMS::MADM)
                  << std::endl
                  << "Mb: " << (*bconfig)(FUKA_Config::BCO_PARAMS::MB)
                  << std::endl
                  << "Chi: " << (*bconfig)(FUKA_Config::BCO_PARAMS::CHI)
                  << std::endl;
        std::cout << "GOMEGA: "
                  << (*binary_config)(FUKA_Config::BIN_PARAMS::GOMEGA)
                  << std::endl;
        std::cout << "############################" << std::endl;
    }
    // flag needs to be set in order to be used during import into
    // a BNS or BHNS setup
    this->bconfig->set_field(FUKA_Config::PHI) = true;

    update_fields_co(*cfields, *coord_vectors, {}, 0.);
    syst = std::make_unique<System_of_eqs>(*space);

    syst->add_var("phi", *(this->phi));

    syst->add_cst("Hconst", *(this->logh));
    // the rescaling starts from the reloaded enthalpy on every rank
    H_scale = 0.;
    syst->add_var("Hscale", H_scale);
    for (int d = 0; d < ndom; d++)
        // the enthalpy is equal to the constant part everywhere
        // outside of the stars, i.e. zero
        if (d > 1)
            syst->add_def(d, "H  = Hconst");
        else
            syst->add_def(d, "H  = Hconst * (1. + Hscale)");
    this->syst_init();

    // MB and MADM are now fixed as they would be in a binary
    syst->add_cst("Mb", (*bconfig)(FUKA_Config::BCO_PARAMS::MB));
    syst->add_cst("Madm", (*bconfig)(FUKA_Config::BCO_PARAMS::MADM));

    // Fix Spin with CHI for now
    syst->add_cst("chi", (*bconfig)(FUKA_Config::BCO_PARAMS::CHI));
    syst->add_var("ome", (*bconfig)(FUKA_Config::BCO_PARAMS::OMEGA));

    syst->add_cst("omega_boost",
                  (*binary_config)(FUKA_Config::BIN_PARAMS::GOMEGA));
    syst->add_def("B^i = bet^i + omega_boost * (mg^i)");

    // define the irrotational + spinning parts of the fluid velocity
    for (int d = 0; d <= 1; ++d) {
        syst->add_def(d, "s^i  = ome * mg^i");
        syst->add_def(d, "eta_i  = D_i phi + P^4 * s_i");
    }

    for (int d = 0; d < ndom; d++) {
        switch (d) {
            case 0:
            case 1:
                // definitions for the fluid 3-velocity
                // and its Lorentz factor
                syst->add_def(d, "Wsquare= eta^i * eta_i / h^2 / P^4 + 1.");
                syst->add_def(d, "W      = sqrt(Wsquare)");
                syst->add_def(d, "U^i    = eta^i / P^4 / h / W");
                syst->add_def(d, "Usquare= P^4 * U_i * U^i");
                syst->add_def(d, "V^i    = N * U^i - B^i");
                syst->add_def(d, "firstint = log(h * N / W + D_i phi * V^i)");
                syst->add_def(d,
                              "eqphi  = P^6 * W * V^i * D_i H + dHdlnrho * D_i "
                              "(P^6 * W * V^i)");

                // rescaled sources and constraint equations
                syst->add_def(d,
                              "Etilde = press * h * Wsquare - press * delta");
                syst->add_def(d,
                              "Stilde = 4 * press * delta + (Etilde + press * "
                              "delta) * Usquare");
                syst->add_def(d, "ptilde^i = press * h * Wsquare * U^i");

                syst->add_def(
                    d,
                    "eqP    = delta * D^i D_i P + A_ij * A^ij / P^7 / 8 * "
                    "delta + 4piG / 2. * P^5 * Etilde");
                syst->add_def(
                    d,
                    "eqNP   = delta * D^i D_i NP - 7. / 8. * NP / P^8 * delta "
                    "* A_ij *A^ij "
                    "- 4piG / 2. * N * P^5 * (Etilde + 2. * Stilde)");
                syst->add_def(
                    d,
                    "eqbet^i= delta * D_j D^j bet^i + delta * D^i D_j bet^j / "
                    "3. "
                    "- 2. * delta * A^ij * D_j Ntilde - 4. * 4piG * N * P^4 * "
                    "ptilde^i");

                // integrant of the baryonic mass integral
                syst->add_def(d, "intMb = P^6 * rho(h) * W");

                break;
            default:
                // outside the star the matter is absent and the sources are
                // zero
                syst->add_eq_full(d, "phi = 0");

                syst->add_def(d, "eqP = D^i D_i P + A_ij * A^ij / P^7 / 8");
                syst->add_def(
                    d,
                    "eqNP = D^i D_i NP - 7. / 8. * NP / P^8 * A_ij * A^ij");
                syst->add_def(
                    d,
                    "eqbet^i = D_j D^j bet^i + D^i D_j bet^j / 3. - 2. * "
                    "A^ij * D_j Ntilde");
                break;
        }
    }

    space->add_eq(*syst, "eqNP= 0", "N", "dn(N)");
    space->add_eq(*syst, "eqP= 0", "P", "dn(P)");
    space->add_eq(*syst, "eqbet^i= 0", "bet^i", "dn(bet^i)");

    syst->add_eq_bc(ndom - 1, OUTER_BC, "N=1");
    syst->add_eq_bc(ndom - 1, OUTER_BC, "P=1");
    syst->add_eq_bc(ndom - 1, OUTER_BC, "bet^i=0");

    syst->add_eq_bc(1, OUTER_BC, "H = 0");
    syst->add_eq_bc(1, OUTER_BC, "V^i * D_i H = 0");
    // in case of the stellar domains
    syst->add_eq_vel_pot(0, 2, "eqphi = 0", "phi=0");
    // nucleus / adapted shell: their angular orders differ in a refined layout
    syst->add_eq_matching_interface(0, "phi", "dn(phi)");
    syst->add_eq_vel_pot(1, 2, "eqphi = 0", "phi=0");

    space->add_eq_int(*syst,
                      2,
                      OUTER_BC,
                      "integ(intS) - chi * Madm * Madm = 0");
    space->add_eq_int_volume(*syst, 2, "integvolume(intMb) = Mb");
}

template <class eos_t>
void Boosted_NS_XCTS<eos_t>::reset_all_ptrs() {
    phi.reset(nullptr);
    NS_XCTS_UNIFORM_ROT<eos_t>::reset_all_ptrs();
}

template <class eos_t>
void Boosted_NS_XCTS<eos_t>::load_solution_from_file() {
    FILE* ff1 =
        open_solution_file(bconfig->space_filename(), "Boosted_NS_XCTS");

    space = std::make_unique<base_space_t>(ff1);
    this->conformal_factor = std::make_unique<Scalar>(*space, ff1);
    this->lapse = std::make_unique<Scalar>(*space, ff1);
    this->shift = std::make_unique<Vector>(*space, ff1);
    this->logh = std::make_unique<Scalar>(*space, ff1);

    if (bconfig->field(FUKA_Config::BCO_FIELDS::PHI)) {
        phi = std::make_unique<Scalar>(*space, ff1);
    } else {
        phi = std::make_unique<Scalar>(*space);
        phi->annule_hard();
        phi->std_base();
        phi->coef();
    }
    fclose(ff1);

    ndom = space->get_nbr_domains();
}
}  // namespace Kadath::FUKA_Solvers
