/**
 * @file BH_XCTS_driver.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief BH_XCTS drivers: single solution, sequence, binary boost.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
namespace Kadath::FUKA_Solvers {

namespace BH_XCTS_detail {
/// Above this |chi| a new setup is first solved at a lower spin.
constexpr double spinup_chi_threshold = 0.5;
/// Intermediate spin of the spin-up for |chi| above it.
constexpr double spinup_chi_high = 0.8;
/// Above this |chi| solutions are not necessarily stable.
constexpr double stable_chi_limit = 0.84;

/**
 * @brief Settings of a stationary solve: store the final chi and, for a new
 * setup with |chi| > 0.5, start the spin-up at |chi| = 0.5.
 * @param bconfig BH config; ITERATIVE_CHI, FINAL_CHI and CHI updated
 * @param rank MPI rank (rank 0 warns above stable_chi_limit)
 */
inline void prepare_stationary_solve(BH_XCTS_config_t& bconfig,
                                     int const rank) {
    double const chi = bconfig(FUKA_Config::BCO_PARAMS::CHI);
    if (rank == 0 && std::abs(chi) > stable_chi_limit)
        std::cerr << "Warning: Solutions above |chi| > " << stable_chi_limit
                  << " are not necessarily stable solutions\n";

    bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_CHI) =
        bconfig.control(FUKA_Config::CONTROLS::SEQUENCES) &&
        std::abs(chi) > spinup_chi_threshold;
    bconfig.seq_setting(FUKA_Config::SEQ_SETTINGS::FINAL_CHI) = chi;
    if (bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_CHI))
        bconfig(FUKA_Config::BCO_PARAMS::CHI) =
            std::copysign(spinup_chi_threshold, chi);
}

/**
 * @brief Solve a stage.
 * @param solver the solver
 * @param stage the stage
 * @param name stage part of the converged file name
 */
inline void solve_stage(BH_XCTS& solver,
                        FUKA_Config::STAGES const stage,
                        std::string const& name) {
    solver.set_solver_stage() = stage;
    solver.set_stagename() = name;
    solver.solve();
}

/**
 * @brief Stationary stages: TOTAL (if enabled), then TOTAL_BC, stepping chi
 * 0.5 -> 0.8 -> final during a spin-up.
 * @param solver the solver
 * @param bconfig its config; CHI ends at the final value
 */
inline void solve_stationary_stages(BH_XCTS& solver,
                                    BH_XCTS_config_t& bconfig) {
    auto& stage_enabled = bconfig.return_stages();
    if (stage_enabled[FUKA_Config::STAGES::TOTAL])
        solve_stage(solver, FUKA_Config::STAGES::TOTAL, "TOTAL");
    if (!stage_enabled[FUKA_Config::STAGES::TOTAL_BC])
        return;

    if (bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_CHI)) {
        double const final_chi =
            bconfig.seq_setting(FUKA_Config::SEQ_SETTINGS::FINAL_CHI);
        while (bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_CHI)) {
            solve_stage(solver, FUKA_Config::STAGES::TOTAL_BC, "TOTAL_BC");
            stage_enabled[FUKA_Config::STAGES::TOTAL_BC] = true;
            if (std::abs(final_chi) <= spinup_chi_high ||
                std::abs(bconfig(FUKA_Config::BCO_PARAMS::CHI)) >=
                    spinup_chi_high)
                bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_CHI) = false;
            else
                bconfig(FUKA_Config::BCO_PARAMS::CHI) =
                    std::copysign(spinup_chi_high, final_chi);
        }
        bconfig(FUKA_Config::BCO_PARAMS::CHI) = final_chi;
    }
    solve_stage(solver, FUKA_Config::STAGES::TOTAL_BC, "TOTAL_BC");
}

/**
 * @brief Converged-file stage name of the linear boost:
 * `LINBOOST_<BVELX>_<BVELY>`, so that different boosts never share a name.
 * @param bconfig BH config
 * @return the stage name
 */
inline std::string linboost_stagename(BH_XCTS_config_t& bconfig) {
    std::stringstream ss;
    ss << "LINBOOST_" << bconfig(FUKA_Config::BCO_PARAMS::BVELX) << "_"
       << bconfig(FUKA_Config::BCO_PARAMS::BVELY);
    return ss.str();
}
}  // namespace BH_XCTS_detail

inline int BH_XCTS_driver(
    BH_XCTS_config_t& bconfig,
    Parameter_sequence<FUKA_Config::BCO_PARAMS>& resolution,
    std::string outputdir) {
    using namespace BH_XCTS_detail;
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    require_solution_file(bconfig, rank, false);

    auto& stage_enabled = bconfig.return_stages();
    auto [last_stage, last_stage_idx] =
        FUKA_Config_Utils::get_last_enabled(FUKA_Config::MSTAGE, stage_enabled);
    bool const linear_boost = stage_enabled[FUKA_Config::STAGES::LINBOOST];

    prepare_stationary_solve(bconfig, rank);
    outputdir = prepare_outputdir(outputdir, rank);
    if (rank == 0)
        std::cout << "Config File: " << bconfig.config_filename_abs()
                  << std::endl
                  << "Fields File: " << bconfig.space_filename() << std::endl
                  << bconfig << std::endl;

    // load from the input location, write to outputdir
    BH_XCTS solver(&bconfig, resolution, outputdir, rank);
    bconfig.set_outputdir(outputdir);

    // the stationary solution comes first, the linear boost (LINBOOST) is
    // solved from it; after a resolution step only the last stage is solved
    solve_stationary_stages(solver, bconfig);
    if (linear_boost)
        solve_stage(solver,
                    FUKA_Config::STAGES::LINBOOST,
                    linboost_stagename(bconfig));

    while (solver.increment_resolution()) {
        if (rank == 0)
            std::cout << "Increasing resolution to: "
                      << bconfig(FUKA_Config::BCO_PARAMS::BCO_RES) << "\n";
        solver.regrid();
        // no new setup: no spin-up
        bconfig.control(FUKA_Config::CONTROLS::SEQUENCES) = false;
        stage_enabled[last_stage_idx] = true;
        if (linear_boost) {
            solve_stage(solver,
                        FUKA_Config::STAGES::LINBOOST,
                        linboost_stagename(bconfig));
        } else {
            prepare_stationary_solve(bconfig, rank);
            solve_stationary_stages(solver, bconfig);
        }
    }
    if (bconfig.control(FUKA_Config::CONTROLS::REFINE))
        refinement::refine_solution(solver,
                                    refinement::read_refinement_config(bconfig),
                                    outputdir);
    MPI_Barrier(MPI_COMM_WORLD);
    return EXIT_SUCCESS;
}

template <class seq_t>
BH_XCTS_config_t BH_XCTS_sequence(
    BH_XCTS_config_t& seqconfig,
    seq_t const& seq,
    Parameter_sequence<FUKA_Config::BCO_PARAMS> const& resolution,
    std::string outputdir) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    BH_XCTS_config_t base_config =
        generate_sequence_config(seqconfig, outputdir);
    if (rank == 0)
        base_config.write_config();
    base_config.set(resolution.get_indices()) = resolution.init();

    BH_XCTS_config_t bconfig{};
    auto single_solution = [&](auto const val) {
        bconfig = base_config;
        if (seq.is_set())
            bconfig.set(seq.get_indices()) = val;

        if (bconfig.control(FUKA_Config::CONTROLS::SEQUENCES)) {
            run_on_root("BH initial guess",
                        [&] { BH_XCTS_setup_space(bconfig); });
            // every rank reads the new setup
            bconfig.open_config();
            MPI_Barrier(MPI_COMM_WORLD);
        }
        auto res{resolution};
        BH_XCTS_driver(bconfig, res, outputdir);
    };

    if (seq.is_set()) {
        auto const& dx = seq.step_size();
        for (auto val = seq.init(); seq.loop_condition(val); val += dx)
            single_solution(val);
    } else {
        single_solution(0);
    }
    return bconfig;
}

inline int BH_XCTS_binary_boost_driver(
    BH_XCTS_config_t& bconfig,
    Parameter_sequence<FUKA_Config::BCO_PARAMS> const& resolution,
    std::string outputdir,
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& binconfig) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    bconfig.set(FUKA_Config::BCO_PARAMS::BCO_RES) = resolution.init();

    // stationary solution up to the final resolution, refined after the last
    // regrid (BH_XCTS_driver), as the companion stars (NS_XCTS_driver); the
    // boost is not its last stage, so the resolution is stepped
    bool const boost = bconfig.set_stage(FUKA_Config::STAGES::BIN_BOOST);
    bconfig.set_stage(FUKA_Config::STAGES::BIN_BOOST) = false;
    bconfig = BH_XCTS_sequence(bconfig,
                               Parameter_sequence<FUKA_Config::BCO_PARAMS>{},
                               resolution,
                               outputdir);
    bconfig.set_stage(FUKA_Config::STAGES::BIN_BOOST) = boost;

    if (rank == 0)
        std::cout << "Config File: " << bconfig.config_filename_abs()
                  << std::endl
                  << "Fields File: " << bconfig.space_filename() << std::endl
                  << bconfig << std::endl;
    Boosted_BH_XCTS solver(&bconfig, resolution, outputdir, &binconfig, rank);
    solver.solve();
    MPI_Barrier(MPI_COMM_WORLD);
    return EXIT_SUCCESS;
}

}  // namespace Kadath::FUKA_Solvers
