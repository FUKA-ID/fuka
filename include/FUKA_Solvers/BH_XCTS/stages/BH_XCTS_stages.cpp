/**
 * @file BH_XCTS_stages.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief BH_XCTS stages: TOTAL, TOTAL_BC and LINBOOST systems.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
namespace Kadath::FUKA_Solvers {

inline BH_XCTS::BH_XCTS(base_config_t* config_,
                        res_seq_t const& res_,
                        std::string const& outputdir_,
                        int const rank_)
    : BH_XCTS_base(config_, res_, outputdir_, rank_) {
    solver_stage = FUKA_Config::STAGES::TOTAL_BC;
    stagename = "TOTAL_BC";
    reload();
}

inline void BH_XCTS::setup_syst() {
    bconfig->set(FUKA_Config::MIRR) =
        Kadath::bco_utils::mirr_from_mch((*bconfig)(FUKA_Config::CHI),
                                         (*bconfig)(FUKA_Config::MCH));

    std::string title{"Total system with von Neumann BC"};
    std::string lapse_bc{"dn(NP) = 0"};
    if (solver_stage == FUKA_Config::STAGES::TOTAL) {
        title = "Total system with Fixed Lapse BC";
        lapse_bc = "N = n0";
    } else if (solver_stage == FUKA_Config::STAGES::LINBOOST) {
        title = "Total system with von Neumann BC and linear boost";
    } else if (solver_stage != FUKA_Config::STAGES::TOTAL_BC) {
        throw std::invalid_argument("BH_XCTS: unsupported stage " + stagename);
    }
    if (rank == 0)
        std::cout << "############################" << std::endl
                  << title << std::endl
                  << "############################" << std::endl;

    update_fields_co(*cfields, *coord_vectors, {}, 0.);
    syst = std::make_unique<System_of_eqs>(*space, 0, ndom - 1);
    syst_init();

    // linear boost of the shift at infinity, LINBOOST only
    bool const boosted = solver_stage == FUKA_Config::STAGES::LINBOOST;
    syst->add_cst("xboost", boosted ? (*bconfig)(FUKA_Config::BVELX) : 0.);
    syst->add_cst("yboost", boosted ? (*bconfig)(FUKA_Config::BVELY) : 0.);
    if (solver_stage == FUKA_Config::STAGES::TOTAL)
        syst->add_cst("n0", (*bconfig)(FUKA_Config::FIXED_LAPSE));

    add_constraint_definitions();
    add_equations(lapse_bc,
                  "bet^i = xboost * ex^i + yboost * ey^i",
                  "bet^i = N / P^2 * sm^i + ome * mg^i");
}

}  // namespace Kadath::FUKA_Solvers
