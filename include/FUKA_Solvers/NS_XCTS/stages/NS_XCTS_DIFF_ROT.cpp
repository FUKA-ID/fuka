/**
 * @file NS_XCTS_DIFF_ROT.cpp
 * @author Samuel Tootle
 * @brief NS_XCTS DIFF_ROT stage: differentially rotating star (KEH law).
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include "FUKA_Solvers/utilities/fuka_syst/fuka_syst_setup.hpp"
#include "FUKA_Solvers/utilities/solver/format_settings.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"

namespace Kadath::FUKA_Solvers {
template <class eos_t>
NS_XCTS_DIFF_ROT<eos_t>::NS_XCTS_DIFF_ROT(base_config_t* config_,
                                          ns_sequence const& seq_,
                                          res_t const& res_,
                                          std::string const& outputdir_,
                                          int const rank_)
    : NS_XCTS_base(config_, seq_, res_, outputdir_, rank_) {
    stagename = "DIFF_ROT";
    solver_stage = ::Kadath::FUKA_Config::STAGES::DIFF_ROT;
    if (!seq->is_set() && !bconfig->control(FUKA_Config::CONTROLS::SEQUENCES)) {
        initialize_config_from_fixing_values(*bconfig, *seq);
    }
    reload();
    initialize_EOS(*bconfig);
    initialize_diffrot_params();

    if (rank == 0) {
        std::cout << *seq << std::endl;
        std::cout << *resolution << std::endl;
    }
}

template <class eos_t>
std::string NS_XCTS_DIFF_ROT<eos_t>::converged_filename(
    const std::string stage) const {
    const std::string eosname{extract_eos_name(*bconfig)};
    std::stringstream ss;
    ss << "NS";
    if (stage != "")
        ss << "_" << stage << ".";
    else
        ss << ".";
    ss << eosname << "." << law << ".";

    // Add mass fixing parameter to filename
    auto default_idx = FUKA_Config::BCO_PARAMS::MADM;
    if (seq) {
        update_filename_from_mass_fixing(*bconfig, seq, ss);
    } else {
        auto [seq_key, tidx] = FUKA_Config_Utils::get_key_val_pair_from_val(
            FUKA_Config::MBCO_PARAMS,
            default_idx);
        ss << seq_key << "." << (*bconfig)(default_idx) << ".";
    }

    if (law == "keh") {
        ss << "Ar."
           << (*bconfig).template diffrot<double>(
                  FUKA_Config::DIFFROT_PARAMS::DIFF_ARATIO)
           << "."
           << "Rr."
           << (*bconfig).template diffrot<double>(
                  FUKA_Config::DIFFROT_PARAMS::DIFF_RRATIO)
           << ".";
    }
    ss << shells_resolution_tag(
        int((*bconfig)(FUKA_Config::BCO_PARAMS::NSHELLS)),
        int((*bconfig)(FUKA_Config::BCO_PARAMS::BCO_RES)));
    return ss.str();
}

template <class eos_t>
void NS_XCTS_DIFF_ROT<eos_t>::setup_syst() {
    initialize_diffrot_params();
    // Update vector fields
    update_fields_co(*cfields, *coord_vectors, {}, 0.);

    // Initialize KEH parameters
    auto adpt_dom = space->get_domain(1);
    double R0 = adpt_dom->get_radius()(*pos_eq);
    double Rp = adpt_dom->get_radius()(*pos_pole);

    auto& diffAratio = diffrot_params[FUKA_Config::DIFFROT_PARAMS::DIFF_ARATIO];
    auto& diffRratio = diffrot_params[FUKA_Config::DIFFROT_PARAMS::DIFF_RRATIO];
    diffA = diffrot_params[FUKA_Config::DIFFROT_PARAMS::DIFF_ARATIO] * R0;
    bconfig->set(FUKA_Config::BCO_PARAMS::RMID) = R0;
    std::string firstint{
        "firstint = (H + log(N) - log(W)) - 0.5 * j^2 / diffA^2"};

    if (rank == 0) {
        std::cout << "###################################" << std::endl
                  << "Differential Rotating models (KEH)" << std::endl
                  << firstint << std::endl
                  << "Fixed A / R0: " << diffAratio << std::endl
                  << "Fixed Rp / Re: " << diffRratio << std::endl
                  << "Initial Rp/Re: " << Rp / R0 << "\n"
                  << "Initial R0: " << R0 << std::endl
                  << "###################################"
                  << "\n\n";
    }
    // Setup System of equations
    syst = std::make_unique<System_of_eqs>(*space);
    syst->add_var("H", *logh);
    syst_init();

    // Setup mass fixing parameter
    std::string central_fixing_definition{"h - hc"};
    if (seq) {
        using namespace Kadath::FUKA_Syst_tools;
        central_fixing_definition = set_ns_mass_fixing(*syst, *bconfig, seq);
    } else {
        syst->add_cst("hc", (*bconfig)(FUKA_Config::BCO_PARAMS::HC));
    }

    // Utility field
    syst->add_cst("one", *ones);

    // KEH Constants
    syst->add_cst("diffAratio",
                  diffrot_params[FUKA_Config::DIFFROT_PARAMS::DIFF_ARATIO]);
    syst->add_cst("Rratio",
                  diffrot_params[FUKA_Config::DIFFROT_PARAMS::DIFF_RRATIO]);

    // KEH vars
    syst->add_var("diffA", diffA);
    syst->add_var("omec", (*bconfig)(FUKA_Config::BCO_PARAMS::OMEGA));
    syst->add_var("R0", (*bconfig)(FUKA_Config::BCO_PARAMS::RMID));
    syst->add_var("Omega", *diff_omega);

    // KEH Definitions
    syst->add_def("diffAField = one * diffA");
    syst->add_def("r = multr(one)");

    syst->add_def("omega^i = bet^i + Omega * mg^i");
    syst->add_def("U^i = omega^i / N");
    syst->add_def("Usquare = P^4 * U_i * U^i");
    syst->add_def("Wsquare = 1. / (1. - Usquare)");
    syst->add_def("W = sqrt(Wsquare)");
    syst->add_def("j = P^4 * Wsquare * f_ij * U^i * mg^j / N");
    syst->add_def("omelaw = omec - j / diffA^2");

    for (int d = 0; d < ndom; d++) {
        if (d <= 1) {
            syst->add_def(d, "Etilde = press * h * Wsquare - press * delta");
            syst->add_def(d,
                          "Stilde = 3 * press * delta + (Etilde + press * "
                          "delta) * Usquare");
            syst->add_def(d, "ptilde^i = press * h * Wsquare * U^i");

            syst->add_def(d,
                          "eqP = delta * D^i D_i P + A_ij * A^ij / P^7 / 8 * "
                          "delta + 4piG / "
                          "2. * P^5 * Etilde");
            syst->add_def(d,
                          "eqNP = delta * D^i D_i NP - 7. / 8. * NP / P^8 * "
                          "delta * A_ij *A^ij "
                          "- 4piG / 2. * N * P^5 * (Etilde + 2. * Stilde)");
            syst->add_def(
                d,
                "eqbet^i= delta * D_j D^j bet^i + delta * D^i D_j bet^j / 3. "
                "- 2. * delta * A^ij * D_j Ntilde - 4. * 4piG * N * P^4 * "
                "ptilde^i");

            syst->add_def(d, "intMb = P^6 * rho(h) * W");
            syst->add_def(d, firstint.c_str());
            syst->add_eq_full(d, "Omega - omelaw = 0");
        } else {
            // outside the matter is absent and the sources are zero
            syst->add_eq_full(d, "H = 0");

            syst->add_def(d, "eqP = D^i D_i P + A_ij * A^ij / P^7 / 8");
            syst->add_def(
                d,
                "eqNP = D^i D_i NP - 7. / 8. * NP / P^8 * A_ij * A^ij");
            syst->add_def(d,
                          "eqbet^i = D_j D^j bet^i + D^i D_j bet^j / 3. - 2. * "
                          "A^ij * D_j Ntilde");
        }
    }
    // Ensure Omega field matches the interior solution, but is zero otherwise.
    // Much more reliable convergence
    syst->add_eq_matching(2, INNER_BC, "Omega");
    syst->add_eq_matching(2, INNER_BC, "dn(Omega)");
    syst->add_eq_inside(2, "Omega = 0");
    // every further domain (refinement may split the shells)
    for (int d = 3; d < ndom; d++)
        syst->add_eq_full(d, "Omega = 0");

    // Enforce Differential rotation parameters at the origin,
    // equator, and pole.
    syst->add_eq_val(0, "diffAField/R0 - diffAratio", *pos_origin);
    syst->add_eq_val(1, "r/R0 - 1", *pos_eq);
    syst->add_eq_val(1, "r/R0 - Rratio", *pos_pole);

    // add the constraint equations and demand continuity
    // of their normal derivative across domain boundaries
    space->add_eq(*syst, "eqNP= 0", "N", "dn(N)");
    space->add_eq(*syst, "eqP = 0", "P", "dn(P)");
    space->add_eq(*syst, "eqbet^i= 0", "bet^i", "dn(bet^i)");

    // boundary conditions at infinity
    syst->add_eq_bc(ndom - 1, OUTER_BC, "N=1");
    syst->add_eq_bc(ndom - 1, OUTER_BC, "P=1");
    syst->add_eq_bc(ndom - 1, OUTER_BC, "bet^i=0");

    // if the surface is resolved, define it to be where the matter vanishes
    syst->add_eq_bc(1, OUTER_BC, "H = 0");

    // first integral in the innermost domains with non-zero matter content
    // and condition on the central value, either fixed directly or by the
    // integral below
    syst->add_eq_first_integral(0,
                                1,
                                "firstint",
                                central_fixing_definition.c_str());

    // constrain stellar mass by these integrals and the central log enthalpy
    if (seq) {
        auto idx{seq->mass_idx()};
        bool add_Madm_int = true;
        switch (idx) {
            case FUKA_Config::BCO_PARAMS::MADM:
                space->add_eq_int_inf(*syst, "integ(intMadm) = Madm");
                add_Madm_int = false;
                break;
            case FUKA_Config::BCO_PARAMS::MB:
                space->add_eq_int_volume(*syst, 2, "integvolume(intMb) = Mb");
                break;
            default:
                break;
        }
    }
}

template <class eos_t>
void NS_XCTS_DIFF_ROT<eos_t>::syst_init() {
    using namespace ::Kadath::Margherita;

    // call the (flat) conformal metric "f"
    fmet->set_system(*syst, "f");

    // define numerical constants
    syst->add_cst("4piG", (*bconfig)(FUKA_Config::BCO_QPIG));

    // include the coordinate fields
    syst->add_cst("mg", *(*coord_vectors)[GLOBAL_ROT]);
    syst->add_cst("sm", *(*coord_vectors)[S_BCO1]);
    syst->add_cst("einf", *(*coord_vectors)[S_INF]);

    // the basic fields, conformal factor, lapse and (log) enthalpy
    syst->add_var("P", *conformal_factor);
    syst->add_var("N", *lapse);
    syst->add_var("bet", *shift);

    // define common combinations of conformal factor and lapse
    syst->add_def("NP = P*N");
    syst->add_def("Ntilde = N / P^6");
    syst->add_def(
        "A^ij = (D^i bet^j + D^j bet^i - 2. / 3.* D_k bet^k * f^ij) / "
        "2. / Ntilde");

    // define quantity to be integrated at infinity
    // two (in this case) equivalent definitions of ADM mass
    // as well as the Komar mass
    syst->add_def(ndom - 1, "intMadm = - einf^i * D_i P / 4piG * 2");
    syst->add_def(ndom - 1, "intMk = einf^i * D_i N / 4piG");
    syst->add_def(ndom - 1, "intMadmalt = -dr(P) * 2 / 4piG");

    // ADM Angular momentum
    syst->add_def(ndom - 1, "intJ = multr(A_ij * mg^j * einf^i) / 2. / 4piG");
    // Quasi-local spin angular momentum
    syst->add_def(2, "intS = A_ij * mg^i * sm^j / 2. / 4piG");

    // enthalpy from the logarithmic enthalpy, the latter is the actual variable
    // in this system
    syst->add_def("h = exp(H)");

    // define the EOS operators
    Param p;
    Kadath::FUKA_EOS::set_eos_ope_struct<eos_t>()(*syst, p);

    // define rest-mass density, internal energy and pressure through the
    // enthalpy
    syst->add_def("rho = rho(h)");
    syst->add_def("eps = eps(h)");
    syst->add_def("press = press(h)");
    syst->add_def("dHdlnrho = dHdlnrho(h)");

    // definition to rescale the equations
    // delta = p / rho
    syst->add_def("delta = h - eps - 1.");
}

template <class eos_t>
void NS_XCTS_DIFF_ROT<eos_t>::print_diagnostics(const int ite,
                                                const double conv) const {
    auto const d = diagnostics();
    double const J = adm_angular_momentum();
    print_common_diagnostics(ite, conv, d);
    std::ios_base::fmtflags f(std::cout.flags());
    std::cout << FORMAT << "R ratio: " << d.rmin / d.rmax << std::endl
              << FORMAT << "Jadm: " << J << std::endl
              << FORMAT << "Chi: " << J / d.Madm / d.Madm << " ["
              << (*bconfig)(FUKA_Config::BCO_PARAMS::CHI) << "]\n"
              << FORMAT << "Omega: " << (*bconfig)(FUKA_Config::OMEGA)
              << std::endl
              << FORMAT << "diff_A: " << diffA << std::endl;
    std::cout.flags(f);
    std::cout << "=======================================" << "\n\n";
}

template <class eos_t>
void NS_XCTS_DIFF_ROT<eos_t>::update_config_quantities() {
    auto const d = diagnostics();
    double const Madm = d.Madm;
    double const baryonic_mass = d.Mb;
    auto const loghc = bco_utils::get_boundary_val(0, *logh, INNER_BC);
    double const chi = adm_angular_momentum() / Madm / Madm;

    if (seq) {
        auto idx{seq->mass_idx()};
        switch (idx) {
            case FUKA_Config::BCO_PARAMS::HC:
                bconfig->set(FUKA_Config::BCO_PARAMS::NC) =
                    EOS<eos_t, DENSITY>::get(
                        bconfig->set(FUKA_Config::BCO_PARAMS::HC));
                bconfig->set(FUKA_Config::BCO_PARAMS::MADM) = Madm;
                bconfig->set(FUKA_Config::BCO_PARAMS::MB) = baryonic_mass;
                break;
            case FUKA_Config::BCO_PARAMS::NC:
                bconfig->set(FUKA_Config::BCO_PARAMS::HC) = std::exp(loghc);
                bconfig->set(FUKA_Config::BCO_PARAMS::MADM) = Madm;
                bconfig->set(FUKA_Config::BCO_PARAMS::MB) = baryonic_mass;
                break;
            case FUKA_Config::BCO_PARAMS::MB:
                bconfig->set(FUKA_Config::BCO_PARAMS::NC) =
                    EOS<eos_t, DENSITY>::get(
                        bconfig->set(FUKA_Config::BCO_PARAMS::HC));
                bconfig->set(FUKA_Config::BCO_PARAMS::MADM) = Madm;
                break;
            default:
                bconfig->set(FUKA_Config::BCO_PARAMS::NC) =
                    EOS<eos_t, DENSITY>::get(
                        bconfig->set(FUKA_Config::BCO_PARAMS::HC));
                bconfig->set(FUKA_Config::BCO_PARAMS::MB) = baryonic_mass;
                break;
        }
        bconfig->set(FUKA_Config::BCO_PARAMS::CHI) = chi;
    } else {
        bconfig->set(FUKA_Config::BCO_PARAMS::NC) =
            EOS<eos_t, DENSITY>::get(bconfig->set(FUKA_Config::BCO_PARAMS::HC));
        bconfig->set(FUKA_Config::BCO_PARAMS::MB) = baryonic_mass;
        bconfig->set(FUKA_Config::BCO_PARAMS::CHI) = chi;
    }
    bconfig->set(FUKA_Config::BCO_PARAMS::QLMADM) =
        bconfig->set(FUKA_Config::BCO_PARAMS::MADM);
}

template <class eos_t>
void NS_XCTS_DIFF_ROT<eos_t>::initialize_diffrot_params() {
    law = [&]() -> std::string {
        auto v = (*bconfig).template diffrot<std::string>(
            FUKA_Config::DIFFROT_PARAMS::DIFF_LAW);
        return str_tolower(v);
    }();
    if (law == "keh") {
        diffrot_params.fill(false);
        diffrot_params[FUKA_Config::DIFFROT_PARAMS::DIFF_ARATIO] =
            (*bconfig).template diffrot<double>(
                FUKA_Config::DIFFROT_PARAMS::DIFF_ARATIO);
        diffrot_params[FUKA_Config::DIFFROT_PARAMS::DIFF_RRATIO] =
            (*bconfig).template diffrot<double>(
                FUKA_Config::DIFFROT_PARAMS::DIFF_RRATIO);
    }
}

template <class eos_t>
void NS_XCTS_DIFF_ROT<eos_t>::initialize_support_containers() {
    NS_XCTS_base::initialize_support_containers();

    pos_origin =
        std::make_unique<Index>(space->get_domain(0)->get_nbr_points());
    auto npts = space->get_domain(surface_dom)->get_nbr_points();
    pos_eq = std::make_unique<Index>(npts);
    pos_eq->set(0) = npts(0) - 1;  // outer radius
    pos_eq->set(1) = npts(1) - 1;  // equator

    pos_pole = std::make_unique<Index>(npts);
    pos_pole->set(0) = npts(0) - 1;  // outer radius

    ones = std::make_unique<Scalar>(*space);
    *ones = 1.;
    ones->std_base();
}

template <class eos_t>
void NS_XCTS_DIFF_ROT<eos_t>::reset_all_ptrs() {
    ones.reset(nullptr);
    pos_origin.reset(nullptr);
    pos_eq.reset(nullptr);
    pos_pole.reset(nullptr);
    NS_XCTS_base::reset_all_ptrs();
}
}  // namespace Kadath::FUKA_Solvers
