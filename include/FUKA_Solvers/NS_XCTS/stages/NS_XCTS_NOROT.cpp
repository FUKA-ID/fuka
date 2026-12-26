/**
 * @file NS_XCTS_NOROT.cpp
 * @author Samuel Tootle
 * @brief NS_XCTS NOROT_BC stage: static star.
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
NS_XCTS_NOROT<eos_t>::NS_XCTS_NOROT(base_config_t* config_,
                                    ns_sequence const& seq_,
                                    res_t const& res_,
                                    std::string const& outputdir_,
                                    int const rank_)
    : NS_XCTS_base(config_, seq_, res_, outputdir_, rank_) {
    stagename = "NOROT_BC";
    solver_stage = ::Kadath::FUKA_Config::STAGES::NOROT_BC;
    if (!seq->is_set() && !bconfig->control(FUKA_Config::CONTROLS::SEQUENCES)) {
        initialize_config_from_fixing_values(*bconfig, *seq);
    }
    reload();
    initialize_EOS(*bconfig);
    if (rank == 0)
        std::cout << *seq << std::endl;
}

template <class eos_t>
std::string NS_XCTS_NOROT<eos_t>::converged_filename(
    const std::string stage) const {
    const std::string eosname{extract_eos_name(*bconfig)};
    std::stringstream ss;
    ss << "NS";
    if (stage != "")
        ss << "_" << stage << ".";
    else
        ss << ".";
    ss << eosname << ".";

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

    ss << "0.";
    ss << shells_resolution_tag(
        int((*bconfig)(FUKA_Config::BCO_PARAMS::NSHELLS)),
        int((*bconfig)(FUKA_Config::BCO_PARAMS::BCO_RES)));
    return ss.str();
}

template <class eos_t>
void NS_XCTS_NOROT<eos_t>::setup_syst() {
    using namespace ::Kadath::FUKA_Syst_tools;

    update_fields_co(*cfields, *coord_vectors, {}, 0.);
    syst = std::make_unique<System_of_eqs>(*space);
    syst->add_var("H", *logh);
    syst_init();
    for (int d = 0; d < ndom; d++) {
        if (d <= 1) {
            // sources
            syst->add_def(d, "Etilde = press * h - press * delta");
            syst->add_def(d, "Stilde = 3 * press * delta");

            // constraint equations
            syst->add_def(d,
                          "eqP = delta * D^i D_i P + 4piG / 2. * P^5 * Etilde");
            syst->add_def(d,
                          "eqNP = delta * D^i D_i NP - 4piG / 2. * N * P^5 * "
                          "(Etilde + 2. * Stilde)");

            // definition for the baryonic mass integral
            syst->add_def(d, "intMb = P^6 * rho");
            // first integral of the euler equation for a static, non-rotating
            // star,
            // i.e. a TOV
            syst->add_def(d, "firstint = H + log(N)");

        } else {
            // outside the matter is absent and the sources are zero
            syst->add_eq_full(d, "H = 0");

            syst->add_def(d, "eqP = D^i D_i P");
            syst->add_def(d, "eqNP = D^i D_i NP");
        }
    }

    std::string central_fixing_definition{"h - hc"};
    std::string output_str{};
    if (seq) {
        central_fixing_definition = set_ns_mass_fixing(*syst, *bconfig, seq);
        output_str = get_ns_mass_fixing_output(*bconfig, seq);
    } else {
        syst->add_var("hc", (*bconfig)(FUKA_Config::BCO_PARAMS::HC));
        syst->add_cst("Madm", (*bconfig)(FUKA_Config::BCO_PARAMS::MADM));
        std::stringstream output;
        output << "Mass fixed using ADM Mass = "
               << (*bconfig)(FUKA_Config::BCO_PARAMS::MADM);
        output_str = output.str();
    }

    if (rank == 0) {
        std::cout << "############################" << std::endl
                  << "Non-rotating TOV solver" << std::endl
                  << output_str << std::endl
                  << "############################" << std::endl;
    }

    // add the constraint equations and demand continuity their normal
    // derivative
    // across domain boundaries
    space->add_eq(*syst, "eqNP= 0", "N", "dn(N)");
    space->add_eq(*syst, "eqP = 0", "P", "dn(P)");

    // boundary conditions at infinity
    syst->add_eq_bc(ndom - 1, OUTER_BC, "N=1");
    syst->add_eq_bc(ndom - 1, OUTER_BC, "P=1");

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
        switch (idx) {
            case FUKA_Config::BCO_PARAMS::MADM:
                space->add_eq_int_inf(*syst, "integ(intMadm) = Madm");
                break;
            case FUKA_Config::BCO_PARAMS::MB:
                space->add_eq_int_volume(*syst, 2, "integvolume(intMb) = Mb");
                break;
            default:
                break;
        }
    } else {
        space->add_eq_int_inf(*syst, "integ(intMadm) = Madm");
    }
}

template <class eos_t>
void NS_XCTS_NOROT<eos_t>::syst_init() {
    using namespace ::Kadath::Margherita;

    // call the (flat) conformal metric "f"
    fmet->set_system(*syst, "f");

    // define numerical constants
    syst->add_cst("4piG", (*bconfig)(FUKA_Config::BCO_QPIG));

    // include the coordinate fields
    syst->add_cst("einf", *(*coord_vectors)[S_INF]);

    // the basic fields, conformal factor, lapse and (log) enthalpy
    syst->add_var("P", *conformal_factor);
    syst->add_var("N", *lapse);

    // define common combinations of conformal factor and lapse
    syst->add_def("NP = P*N");
    syst->add_def("Ntilde = N / P^6");

    // define quantity to be integrated at infinity
    // two (in this case) equivalent definitions of ADM mass
    // as well as the Komar mass
    syst->add_def(ndom - 1, "intMadm = - einf^i * D_i P / 4piG * 2");
    syst->add_def(ndom - 1, "intMk = einf^i * D_i N / 4piG");
    syst->add_def(ndom - 1, "intMadmalt = -dr(P) * 2 / 4piG");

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
void NS_XCTS_NOROT<eos_t>::print_diagnostics(const int ite,
                                             const double conv) const {
    print_common_diagnostics(ite, conv, diagnostics());
    std::cout << "=======================================" << "\n\n";
}

template <class eos_t>
void NS_XCTS_NOROT<eos_t>::update_config_quantities() {
    auto const d = diagnostics();
    bconfig->set(FUKA_Config::BCO_PARAMS::RMID) = d.rmin;
    bconfig->set(FUKA_Config::BCO_PARAMS::MADM) = d.Madm;
    bconfig->set(FUKA_Config::BCO_PARAMS::MB) = d.Mb;

    auto loghc = bco_utils::get_boundary_val(0, *logh, INNER_BC);

    if (seq) {
        auto idx{seq->mass_idx()};
        switch (idx) {
            case FUKA_Config::BCO_PARAMS::HC:
                bconfig->set(FUKA_Config::BCO_PARAMS::NC) =
                    EOS<eos_t, DENSITY>::get(
                        bconfig->set(FUKA_Config::BCO_PARAMS::HC));
                break;
            case FUKA_Config::BCO_PARAMS::NC:
                bconfig->set(FUKA_Config::BCO_PARAMS::HC) = std::exp(loghc);
                break;
            default:
                bconfig->set(FUKA_Config::BCO_PARAMS::HC) = std::exp(loghc);
                bconfig->set(FUKA_Config::BCO_PARAMS::NC) =
                    EOS<eos_t, DENSITY>::get(
                        bconfig->set(FUKA_Config::BCO_PARAMS::HC));
                break;
        }
    } else {
        bconfig->set(FUKA_Config::BCO_PARAMS::NC) =
            EOS<eos_t, DENSITY>::get(bconfig->set(FUKA_Config::BCO_PARAMS::HC));
        bconfig->set(FUKA_Config::BCO_PARAMS::CHI) = 0.;
    }
    bconfig->set(FUKA_Config::BCO_PARAMS::QLMADM) =
        bconfig->set(FUKA_Config::BCO_PARAMS::MADM);
}
}  // namespace Kadath::FUKA_Solvers
