/**
 * @file BBH_XCTS_imp.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief BBH_XCTS construction, config updates and the definitions every
 * stage shares.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <cmath>
#include <string>

namespace Kadath::FUKA_Solvers {

inline BBH_XCTS::BBH_XCTS(base_config_t* config_,
                          bin_res_seq_t const& res_,
                          std::string const& outputdir_,
                          int const rank_)
    : binary_base_t(config_, res_, outputdir_, rank_, "BBH") {
    reload();
}

inline void BBH_XCTS::update_config_quantities() {
    auto& cfg = *bconfig;
    bool const corot = cfg.control(FUKA_Config::CONTROLS::COROT_BIN);
    auto const [bh1, bh2] = refinement::companions(*space);
    if (corot || !std::isnan(cfg.set(FUKA_Config::BCO_PARAMS::FIXED_BCOMEGA,
                                     FUKA_Config::NODES::BCO1)))
        cfg(FUKA_Config::BCO_PARAMS::MCH, FUKA_Config::NODES::BCO1) =
            bco_utils::syst_mch(*syst, *space, "intSm", bh1.surface + 1);
    if (corot || !std::isnan(cfg.set(FUKA_Config::BCO_PARAMS::FIXED_BCOMEGA,
                                     FUKA_Config::NODES::BCO2)))
        cfg(FUKA_Config::BCO_PARAMS::MCH, FUKA_Config::NODES::BCO2) =
            bco_utils::syst_mch(*syst, *space, "intSp", bh2.surface + 1);
}

// Constants, variables and definitions of every stage (arXiv:2103.09911).
inline void BBH_XCTS::syst_init() {
    auto& cfg = *bconfig;

    fmet->set_system(*syst, "f");

    syst->add_cst("4piG", cfg(FUKA_Config::BIN_PARAMS::QPIG));
    syst->add_cst("PI", M_PI);

    // fixed irreducible masses, spins and Christodoulou masses of the holes
    syst->add_cst("Mm",
                  cfg(FUKA_Config::BCO_PARAMS::MIRR, FUKA_Config::NODES::BCO1));
    syst->add_cst("chim",
                  cfg(FUKA_Config::BCO_PARAMS::CHI, FUKA_Config::NODES::BCO1));
    syst->add_cst("CMm",
                  cfg(FUKA_Config::BCO_PARAMS::MCH, FUKA_Config::NODES::BCO1));
    syst->add_cst("Mp",
                  cfg(FUKA_Config::BCO_PARAMS::MIRR, FUKA_Config::NODES::BCO2));
    syst->add_cst("chip",
                  cfg(FUKA_Config::BCO_PARAMS::CHI, FUKA_Config::NODES::BCO2));
    syst->add_cst("CMp",
                  cfg(FUKA_Config::BCO_PARAMS::MCH, FUKA_Config::NODES::BCO2));

    binary_syst::add_coordinate_fields(*syst, *coord_vectors);

    syst->add_var("P", *conformal_factor);
    syst->add_var("N", *lapse);
    syst->add_var("bet", *shift);

    // rotation of each horizon: none for corotation, otherwise a spin
    // frequency, fixed (FIXED_BCOMEGA) or solved for chi
    auto const [bh1, bh2] = refinement::companions(*space);
    if (cfg.control(FUKA_Config::CONTROLS::COROT_BIN)) {
        cfg.set(FUKA_Config::BCO_PARAMS::OMEGA, FUKA_Config::NODES::BCO1) = 0.;
        cfg.set(FUKA_Config::BCO_PARAMS::OMEGA, FUKA_Config::NODES::BCO2) = 0.;
    } else {
        binary_syst::add_spin_frequency(*syst,
                                        cfg,
                                        FUKA_Config::NODES::BCO1,
                                        "omesm");
        syst->add_def(bh1.surface + 1, "ExOme^i = omesm * mm^i");
        binary_syst::add_spin_frequency(*syst,
                                        cfg,
                                        FUKA_Config::NODES::BCO2,
                                        "omesp");
        syst->add_def(bh2.surface + 1, "ExOme^i = omesp * mp^i");
    }

    binary_syst::add_metric_defs(*syst);
    binary_syst::add_momentum_integrands(*syst, ndom);
    binary_syst::add_mass_integrands(*syst, ndom);

    // spins and irreducible mass integrands on the horizons
    // arXiv:2103.09911 eqs. (28), (29)
    syst->add_def("intSm   = A_ij * mm^i * sm^j   / 8 / PI");
    syst->add_def("intSp   = A_ij * mp^i * sp^j   / 8 / PI");
    syst->add_def("intMsq  = P^4 / 16. / PI");
}

}  // namespace Kadath::FUKA_Solvers
