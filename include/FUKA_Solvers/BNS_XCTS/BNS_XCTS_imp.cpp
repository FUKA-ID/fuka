/**
 * @file BNS_XCTS_imp.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief BNS_XCTS construction, config updates and the
 * definitions every stage shares.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <cmath>
#include <memory>
#include <string>

namespace Kadath::FUKA_Solvers {

inline BNS_XCTS_base::BNS_XCTS_base(base_config_t* config_,
                                    bin_res_seq_t const& res_,
                                    std::string const& outputdir_,
                                    int const rank_)
    : binary_base_t(config_, res_, outputdir_, rank_, "BNS") {}

inline std::unique_ptr<BNS_XCTS_base::base_space_t> BNS_XCTS_base::read_space(
    FILE* ff) const {
    return std::make_unique<base_space_t>(ff,
                                          !bconfig->control(
                                              FUKA_Config::CONTROLS::NEW_ID));
}

template <class eos_t>
void BNS_XCTS<eos_t>::update_config_quantities() {
    if (solver_stage != FUKA_Config::STAGES::HEADON)
        return;
    auto const comps = refinement::companions(*space);
    std::array<FUKA_Config::NODES, 2> const node{FUKA_Config::NODES::BCO1,
                                                 FUKA_Config::NODES::BCO2};
    for (int c = 0; c < 2; ++c) {
        auto& cfg = *bconfig;
        cfg.set(FUKA_Config::BCO_PARAMS::RMID, node[c]) =
            bco_utils::get_rmin_rmax(*space, comps[c].surface)[1];
        update_central_quantities<eos_t>(comps[c], node[c]);
        double ql_mass = 0.;
        for (int const d : refinement::interior_domains(comps[c]))
            ql_mass += syst->give_val_def("intM")()(d).integ_volume();
        cfg.set(FUKA_Config::BCO_PARAMS::QLMADM, node[c]) = ql_mass;
    }
}

// Constants, variables and definitions of every stage (arXiv:2103.09911).
inline void BNS_XCTS_base::syst_init() {
    auto& cfg = *bconfig;

    fmet->set_system(*syst, "f");
    syst->add_cst("4piG", cfg(FUKA_Config::BIN_PARAMS::QPIG));

    // baryonic masses, spins and ADM masses at infinite separation
    syst->add_cst("Madm1",
                  cfg(FUKA_Config::BCO_PARAMS::MADM, FUKA_Config::NODES::BCO1));
    syst->add_cst("Mb1",
                  cfg(FUKA_Config::BCO_PARAMS::MB, FUKA_Config::NODES::BCO1));
    syst->add_cst("chi1",
                  cfg(FUKA_Config::BCO_PARAMS::CHI, FUKA_Config::NODES::BCO1));
    syst->add_cst("Madm2",
                  cfg(FUKA_Config::BCO_PARAMS::MADM, FUKA_Config::NODES::BCO2));
    syst->add_cst("Mb2",
                  cfg(FUKA_Config::BCO_PARAMS::MB, FUKA_Config::NODES::BCO2));
    syst->add_cst("chi2",
                  cfg(FUKA_Config::BCO_PARAMS::CHI, FUKA_Config::NODES::BCO2));

    binary_syst::add_coordinate_fields(*syst, *coord_vectors);

    syst->add_var("P", *conformal_factor);
    syst->add_var("N", *lapse);
    syst->add_var("bet", *shift);

    auto const [ns1, ns2] = refinement::companions(*space);
    if (!binary_syst::add_spin_parameters(*syst, cfg, *phi)) {
        binary_syst::add_star_spin_defs(*syst,
                                        ns1.nucleus,
                                        ns1.surface,
                                        "omes1",
                                        "mm");
        binary_syst::add_star_spin_defs(*syst,
                                        ns2.nucleus,
                                        ns2.surface,
                                        "omes2",
                                        "mp");
    }

    binary_syst::add_metric_defs(*syst);
    binary_syst::add_mass_integrands(*syst, ndom);
    binary_syst::add_momentum_integrands(*syst, ndom);

    // quasi-local spins, just outside the stars
    // arXiv:2103.09911 eq. (32)
    syst->add_def(ns1.surface + 1, "intS1 = A_ij * mm^i * sm^j / 2. / 4piG");
    syst->add_def(ns2.surface + 1, "intS2 = A_ij * mp^i * sp^j / 2. / 4piG");

    binary_syst::add_matter_defs(*syst);
}

inline void BNS_XCTS_base::add_star_spin_equations() {
    if (bconfig->control(FUKA_Config::CONTROLS::COROT_BIN))
        return;
    if (std::isnan(bconfig->set(FUKA_Config::BCO_PARAMS::FIXED_BCOMEGA,
                                FUKA_Config::NODES::BCO1)))
        space->add_eq_int_outer_sphere_one(
            *syst,
            // arXiv:2103.09911 eq. (35)
            "integ(intS1) / Madm1 / Madm1 = chi1");
    if (std::isnan(bconfig->set(FUKA_Config::BCO_PARAMS::FIXED_BCOMEGA,
                                FUKA_Config::NODES::BCO2)))
        space->add_eq_int_outer_sphere_two(
            *syst,
            "integ(intS2) / Madm2 / Madm2 = chi2");
}

}  // namespace Kadath::FUKA_Solvers
