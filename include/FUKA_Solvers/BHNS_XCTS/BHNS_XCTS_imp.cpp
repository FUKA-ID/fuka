/**
 * @file BHNS_XCTS_imp.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief BHNS_XCTS construction, config updates and the definitions and
 * equations every stage shares.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <cmath>
#include <string>

namespace Kadath::FUKA_Solvers {

inline BHNS_XCTS_base::BHNS_XCTS_base(base_config_t* config_,
                                      bin_res_seq_t const& res_,
                                      std::string const& outputdir_,
                                      int const rank_)
    : binary_base_t(config_, res_, outputdir_, rank_, "BHNS"), loghc(0) {}

inline void BHNS_XCTS_base::update_config_quantities() {
    auto& cfg = *bconfig;
    bool const corot = cfg.control(FUKA_Config::CONTROLS::COROT_BIN);
    if (corot)
        cfg.set(FUKA_Config::BCO_PARAMS::MADM, FUKA_Config::NODES::BCO1) =
            cfg(FUKA_Config::BCO_PARAMS::QLMADM, FUKA_Config::NODES::BCO1);
    if (corot || !std::isnan(cfg.set(FUKA_Config::BCO_PARAMS::FIXED_BCOMEGA,
                                     FUKA_Config::NODES::BCO2))) {
        auto const bh = refinement::companions(*space)[1];
        cfg.set(FUKA_Config::BCO_PARAMS::MCH, FUKA_Config::NODES::BCO2) =
            bco_utils::syst_mch(*syst, *space, "intS2", bh.surface + 1);
    }
}

template <class eos_t>
void BHNS_XCTS<eos_t>::update_config_quantities() {
    BHNS_XCTS_base::update_config_quantities();
    update_central_quantities<eos_t>(refinement::companions(*space)[0],
                                     FUKA_Config::NODES::BCO1);
}

// Constants, variables and definitions of every stage (arXiv:2103.09911).
inline void BHNS_XCTS_base::syst_init() {
    auto& cfg = *bconfig;

    fmet->set_system(*syst, "f");
    syst->add_cst("4piG", cfg(FUKA_Config::BIN_PARAMS::QPIG));

    // the star's ADM mass at infinite separation, baryonic mass and spin; the
    // hole's Christodoulou and irreducible masses and spin
    syst->add_cst("Madm1",
                  cfg(FUKA_Config::BCO_PARAMS::MADM, FUKA_Config::NODES::BCO1));
    syst->add_cst("Mb1",
                  cfg(FUKA_Config::BCO_PARAMS::MB, FUKA_Config::NODES::BCO1));
    syst->add_cst("chi1",
                  cfg(FUKA_Config::BCO_PARAMS::CHI, FUKA_Config::NODES::BCO1));
    syst->add_cst("Mch",
                  cfg(FUKA_Config::BCO_PARAMS::MCH, FUKA_Config::NODES::BCO2));
    syst->add_cst("Mirr",
                  cfg(FUKA_Config::BCO_PARAMS::MIRR, FUKA_Config::NODES::BCO2));
    syst->add_cst("chi2",
                  cfg(FUKA_Config::BCO_PARAMS::CHI, FUKA_Config::NODES::BCO2));

    binary_syst::add_coordinate_fields(*syst, *coord_vectors);

    syst->add_var("P", *conformal_factor);
    syst->add_var("N", *lapse);
    syst->add_var("bet", *shift);
    syst->add_var("qlMadm1",
                  cfg.set(FUKA_Config::BCO_PARAMS::QLMADM,
                          FUKA_Config::NODES::BCO1));

    auto const [ns, bh] = refinement::companions(*space);
    if (!binary_syst::add_spin_parameters(*syst, cfg, *phi)) {
        binary_syst::add_star_spin_defs(*syst,
                                        ns.nucleus,
                                        ns.surface,
                                        "omes1",
                                        "mm");
        syst->add_def(bh.surface + 1, "s^i = omes2 * mp^i");
    }

    binary_syst::add_metric_defs(*syst);
    binary_syst::add_mass_integrands(*syst, ndom);
    binary_syst::add_momentum_integrands(*syst, ndom);
    // arXiv:2103.09911 eq. (29)
    syst->add_def("intMsq  = P^4 / 4. / 4piG");

    // quasi-local spins, just outside the star and on the horizon
    // arXiv:2103.09911 eqs. (32), (28)
    syst->add_def(ns.surface + 1, "intS1 = A_ij * mm^i * sm^j / 2. / 4piG");
    syst->add_def(bh.surface + 1, "intS2 = A_ij * mp^i * sp^j / 2. / 4piG");

    binary_syst::add_matter_defs(*syst);
}

inline void BHNS_XCTS_base::add_spin_equations() {
    if (bconfig->control(FUKA_Config::CONTROLS::COROT_BIN)) {
        space->add_bc_sphere_two(*syst, "B^i = N / P^2 * sp^i");
        return;
    }
    // arXiv:2103.09911 eq. (35)
    if (std::isnan(bconfig->set(FUKA_Config::BCO_PARAMS::FIXED_BCOMEGA,
                                FUKA_Config::NODES::BCO1)))
        space->add_eq_int_outer_NS(*syst,
                                   "integ(intS1) / Madm1 / Madm1 = chi1");

    // arXiv:2103.09911 eq. (53)
    space->add_bc_sphere_two(*syst, "B^i = N / P^2 * sp^i + s^i");
    if (std::isnan(bconfig->set(FUKA_Config::BCO_PARAMS::FIXED_BCOMEGA,
                                FUKA_Config::NODES::BCO2)))
        // arXiv:2103.09911 eqs. (30), (31)
        space->add_eq_int_BH(*syst, "integ(intS2) - chi2 * Mch * Mch = 0 ");
}

inline void BHNS_XCTS_base::add_horizon_equations() {
    binary_syst::add_apparent_horizon(
        [&](char const* eq) { space->add_bc_sphere_two(*syst, eq); },
        [&](char const* eq) { space->add_eq_int_BH(*syst, eq); },
        "sp",
        "sp^j * D_j NP = 0",
        "integ(intMsq) - Mirr * Mirr = 0 ");
    binary_syst::add_excision_equations(*syst,
                                        refinement::excised_domains(*space));
}

}  // namespace Kadath::FUKA_Solvers
