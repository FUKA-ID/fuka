/**
 * @file NS_XCTS_driver.cpp
 * @author Samuel Tootle
 * @brief NS_XCTS drivers: single solution, sequence, binary boost.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include "FUKA_Solvers/NS_XCTS/utilities/NS_XCTS_setup.hpp"
#include "FUKA_Solvers/NS_XCTS/utilities/NS_XCTS_setup_from_iso.hpp"
#include "FUKA_Solvers/utilities/refinement/refinement_driver.hpp"
#include "FUKA_Solvers/utilities/sequences/sequence_config.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"
#include "NS_XCTS.hpp"

namespace Kadath::FUKA_Solvers {

/// smallest final resolution of a star set up below its mass (near or above
/// M_TOV): Togashi 2.42 Msun, chi 0.52 is barely resolved at res 9 and
/// converges there only for some RIN / ROUT; its fitted space converges at
/// the next step (res 11)
constexpr int supramassive_min_resolution = 11;

/// resolution of the setup-mass pass of a star near or above M_TOV requested
/// without a resolution step (initial = final): the u242 path, which
/// converges for every supramassive star tested; at res 11 on the setup
/// bounds Togashi 2.42 / 0.52 does not (plan Settled 64)
constexpr int supramassive_setup_resolution = 9;

namespace NS_XCTS_detail {
/**
 * @brief EOS-dispatched part of solve_stages: every enabled stage for every
 * element of the sequence, the first element stepped up to the final
 * resolution and the rest solved at it; each refined (CONTROLS::REFINE) in
 * the last stage.
 * @tparam eos_t EOS type
 */
template <class eos_t>
struct stage_launcher {
    /**
     * @param rank MPI rank
     * @param bconfig NS config; updated to the last solution
     * @param outputdir output directory
     * @param resolution resolution sequence
     * @param seq mass and spin sequence
     * @return EXIT_SUCCESS
     */
    template <class config_t>
    int operator()(int const rank,
                   config_t& bconfig,
                   std::string const& outputdir,
                   Parameter_sequence<FUKA_Config::BCO_PARAMS>& resolution,
                   ns_sequence const& seq) {
        std::array<bool, FUKA_Config::NUM_STAGES> const stage_enabled =
            bconfig.return_stages();
        auto [last_stage, last_stage_idx] =
            FUKA_Config_Utils::get_last_enabled(FUKA_Config::MSTAGE,
                                                stage_enabled);
        bool const refine = bconfig.control(FUKA_Config::CONTROLS::REFINE);

        // Solves every element of the parameter sequence (one element without
        // a sequence). The first element is stepped up to the final
        // resolution, the rest are solved at it; in the last stage with
        // refinement on, each is refined (the next element starts from the
        // refined solution: its regrid only raises orders).
        //
        // The decomposition (R_OUT) is fitted to the star once: by the
        // resolution steps or, without one, by one regrid at the same
        // resolution in the last stage. The setup-mass pass of a star near or
        // above M_TOV (ITERATIVE_M, NS_XCTS_sequence) is not fitted: the target
        // mass is solved on its space, then stepped to
        // supramassive_min_resolution, whose step fits it.
        bool fitted = false;
        auto launch = [&](auto& solver,
                          bool const ignore_resinc = false,
                          bool const ignore_seq = false,
                          bool const refine_each = false) {
            do {
                solver.solve();
                if (!ignore_resinc)
                    fitted = solver.step_resolution_or_fit(
                                 !fitted &&
                                 solver.get_solver_stage() ==
                                     solver.get_last_stage_idx() &&
                                 !bconfig.control(
                                     FUKA_Config::CONTROLS::ITERATIVE_M)) ||
                             fitted;
                if (refine_each)
                    refinement::refine_solution(
                        solver,
                        refinement::read_refinement_config(bconfig),
                        outputdir);
            } while (!ignore_seq && solver.increment_seq());
        };

        if (stage_enabled[FUKA_Config::STAGES::NOROT_BC]) {
            NS_XCTS_NOROT<eos_t> norot_solver(&bconfig,
                                              seq,
                                              resolution,
                                              outputdir,
                                              rank);
            bool check = last_stage_idx != FUKA_Config::STAGES::NOROT_BC;
            launch(norot_solver,
                   check,
                   false,
                   refine && last_stage_idx == FUKA_Config::STAGES::NOROT_BC);
        }

        if (stage_enabled[FUKA_Config::STAGES::UNIFORM_ROT]) {
            NS_XCTS_UNIFORM_ROT<eos_t> uniformrot_solver(&bconfig,
                                                         seq,
                                                         resolution,
                                                         outputdir,
                                                         rank);
            auto const& spinup(uniformrot_solver.get_spinup());
            bool check = (spinup && spinup->is_set() && spinup->is_varying());
            // the spin-up reaches the target spin on the first element only;
            // the sequence (each element refined) follows
            do {
                launch(uniformrot_solver, check, true);
            } while (uniformrot_solver.increment_spin());
            launch(uniformrot_solver,
                   false,
                   false,
                   refine &&
                       last_stage_idx == FUKA_Config::STAGES::UNIFORM_ROT);
        } else if (stage_enabled[FUKA_Config::STAGES::DIFF_ROT] &&
                   bconfig.control(FUKA_Config::CONTROLS::SEQUENCES)) {
            auto tmp_seq(seq);
            tmp_seq.set_spin_idx(FUKA_Config::BCO_PARAMS::CHI);
            tmp_seq.set_spin_val(0.1);
            bconfig.set(FUKA_Config::BCO_PARAMS::CHI) = tmp_seq.spin_val();
            NS_XCTS_UNIFORM_ROT<eos_t> uniformrot_solver(&bconfig,
                                                         tmp_seq,
                                                         resolution,
                                                         outputdir,
                                                         rank);
            auto const& spinup(uniformrot_solver.get_spinup());
            bool check = (spinup && spinup->is_set() && spinup->is_varying());
            do {
                launch(uniformrot_solver, check, check);
            } while (uniformrot_solver.increment_spin());
        }

        if (stage_enabled[FUKA_Config::STAGES::DIFF_ROT]) {
            NS_XCTS_DIFF_ROT<eos_t> diffrot_solver(&bconfig,
                                                   seq,
                                                   resolution,
                                                   outputdir,
                                                   rank);
            launch(diffrot_solver, true, true);
            launch(diffrot_solver,
                   false,
                   true,
                   refine && last_stage_idx == FUKA_Config::STAGES::DIFF_ROT);
        }
        return EXIT_SUCCESS;
    }
};

/**
 * @brief Full NS config of a sequence config (generate_sequence_config with
 * the EOS and differential rotation parameters), written on rank 0.
 * @param seqconfig sequence config
 * @param outputdir output directory (created if missing)
 * @return the full config
 */
inline NS_XCTS_base::base_config_t sequence_config(
    NS_XCTS_base::base_config_t& seqconfig,
    std::string const& outputdir) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    auto bconfig = generate_sequence_config(seqconfig, outputdir);
    update_eos_parameters(seqconfig, bconfig);
    update_diffrot_parameters(seqconfig, bconfig);
    if (rank == 0)
        bconfig.write_config();
    return bconfig;
}

/**
 * @brief Solve the enabled stages of a config with its EOS (stage_launcher).
 * @param bconfig NS config; updated to the last solution
 * @param seq mass and spin sequence
 * @param resolution resolution sequence
 * @param outputdir output directory (created if missing)
 * @return EXIT_SUCCESS
 * @throws Collective_error if the solution file of bconfig is missing
 */
inline int solve_stages(NS_XCTS_base::base_config_t& bconfig,
                        ns_sequence const& seq,
                        Parameter_sequence<FUKA_Config::BCO_PARAMS>& resolution,
                        std::string outputdir) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    outputdir = prepare_outputdir(outputdir, rank);
    require_solution_file(bconfig, rank);

    std::string const eos_type =
        bconfig.template eos<std::string>(FUKA_Config::EOS_PARAMS::EOSTYPE);
    int const exit_status =
        FUKA_EOS::EOS_Function_Dispatcher::dispatch<stage_launcher>(bconfig,
                                                                    eos_type,
                                                                    rank,
                                                                    bconfig,
                                                                    outputdir,
                                                                    resolution,
                                                                    seq);
    MPI_Barrier(MPI_COMM_WORLD);
    return exit_status;
}

/**
 * @brief EOS-dispatched part of NS_XCTS_binary_boost_driver.
 * @tparam eos_t EOS type
 */
template <class eos_t>
struct boost_launcher {
    /**
     * @param rank MPI rank
     * @param bconfig NS config of the stationary solution; updated
     * @param outputdir output directory
     * @param resolution resolution sequence
     * @param binary_config binary config (DIST, GOMEGA)
     * @param seq mass and spin sequence
     * @return EXIT_SUCCESS
     */
    template <class config_t>
    int operator()(
        int const rank,
        config_t& bconfig,
        std::string const& outputdir,
        Parameter_sequence<FUKA_Config::BCO_PARAMS> const& resolution,
        FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& binary_config,
        ns_sequence const& seq) {
        Boosted_NS_XCTS<eos_t> solver(&bconfig,
                                      seq,
                                      resolution,
                                      outputdir,
                                      &binary_config,
                                      rank);
        solver.solve();
        return EXIT_SUCCESS;
    }
};
}  // namespace NS_XCTS_detail

inline int NS_XCTS_sequence(
    NS_XCTS_base::base_config_t& seqconfig,
    ns_sequence const& seq,
    Parameter_sequence<FUKA_Config::BCO_PARAMS>& resolution,
    std::string const& outputdir) {
    using config_t = NS_XCTS_base::base_config_t;
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Ensure fixed values are initialized
    auto const mass_fixing = seq.mass_idx();
    seqconfig.set(mass_fixing) = seq.mass_val();

    config_t bconfig = NS_XCTS_detail::sequence_config(seqconfig, outputdir);
    bconfig.set(resolution.get_indices()) = resolution.init();
    // the requested mass: a star near or above the maximum TOV mass is set
    // up below it (ITERATIVE_M)
    double const final_mass = bconfig(mass_fixing);
    bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_M) = false;

    std::array<bool, FUKA_Config::NUM_STAGES>& stage_enabled =
        bconfig.return_stages();
    auto [last_stage, last_stage_idx] =
        FUKA_Config_Utils::get_last_enabled(FUKA_Config::MSTAGE, stage_enabled);

    if (bconfig.control(FUKA_Config::CONTROLS::SEQUENCES) ||
        bconfig.control(FUKA_Config::CONTROLS::RESOLVE)) {
        auto star = tov_setup_star_t::TARGET;
        auto const setup = [&] {
            run_on_root("NS initial guess", [&] {
                star = NS_XCTS_setup_space(bconfig, mass_fixing);
            });
            broadcast_value_from_root(star);
            // make sure all ranks have the same config
            bconfig.open_config();
            MPI_Barrier(MPI_COMM_WORLD);
        };
        setup();
        if (star != tov_setup_star_t::TARGET &&
            resolution.init() == resolution.final() &&
            resolution.init() > supramassive_setup_resolution) {
            if (rank == 0)
                std::cout << "Note: the mass lies near or above the maximum "
                             "TOV mass and the resolution has no step: set up "
                             "at resolution "
                          << supramassive_setup_resolution << ", then step to "
                          << resolution.final() << std::endl;
            resolution.set(resolution.default_val(),
                           supramassive_setup_resolution,
                           resolution.final());
            bconfig.set(resolution.get_indices()) = resolution.init();
            // the first setup wrote its setup mass to the config
            bconfig.set(mass_fixing) = final_mass;
            setup();
        }
        bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_M) =
            star != tov_setup_star_t::TARGET;

        if (star == tov_setup_star_t::ABOVE_MAXIMUM &&
            last_stage_idx == FUKA_Config::STAGES::NOROT_BC) {
            auto const [mass_key, idx] =
                FUKA_Config_Utils::get_key_val_pair_from_val(
                    FUKA_Config::MBCO_PARAMS,
                    mass_fixing);
            std::stringstream ss;
            ss << "Cannot solve TOV for " << mass_key << " = " << final_mass
               << " without spin: no static star has this mass (enable "
                  "uniform_rotation)";
            throw Collective_error(ss.str());
        }
    }

    // Update config such that the next solving round uses
    // the final mass and spin if applicable
    if (bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_M)) {
        // Only obtain the iterative solution at the initial_resolution
        auto const res_init{resolution.init()};
        Parameter_sequence tmp_res("res", FUKA_Config::BCO_PARAMS::BCO_RES);
        tmp_res.set(res_init, res_init, res_init);

        // Disable the sequence until we get the initial result
        ns_sequence tmp_seq(seq);
        tmp_seq.set(seq.default_val(), std::nan("1"), std::nan("1"));

        // only the final solution is refined
        bool const refine = bconfig.control(FUKA_Config::CONTROLS::REFINE);
        bconfig.control(FUKA_Config::CONTROLS::REFINE) = false;
        NS_XCTS_detail::solve_stages(bconfig, tmp_seq, tmp_res, outputdir);
        bconfig.control(FUKA_Config::CONTROLS::REFINE) = refine;

        // Update config such that the next solving round uses
        // the final mass and spin
        bconfig.set(mass_fixing) = final_mass;
        bconfig.control(FUKA_Config::CONTROLS::SEQUENCES) = false;
        bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_M) = false;

        if (resolution.final() < supramassive_min_resolution) {
            if (rank == 0)
                std::cout << "Note: the mass lies near or above the maximum "
                             "TOV mass, final resolution raised from "
                          << resolution.final() << " to "
                          << supramassive_min_resolution << std::endl;
            resolution.set(resolution.default_val(),
                           resolution.init(),
                           supramassive_min_resolution);
        }

        // Ensure only the final stage is used
        // e.g. avoid NOROT stage
        stage_enabled.fill(false);
        stage_enabled[last_stage_idx] = true;
    }
    // the requested mass (near or above M_TOV: the last stage, on the
    // setup-mass solution)
    NS_XCTS_detail::solve_stages(bconfig, seq, resolution, outputdir);

    seqconfig = bconfig;
    return EXIT_SUCCESS;
}

inline int NS_XCTS_driver(
    NS_XCTS_base::base_config_t& bconfig,
    ns_sequence const& seq,
    Parameter_sequence<FUKA_Config::BCO_PARAMS>& resolution,
    std::string const& outputdir) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (rank == 0)
        std::cout << resolution << std::endl;
    bconfig.set(resolution.get_indices()) = resolution.init();

    if (bconfig.control(FUKA_Config::CONTROLS::SEQUENCES) &&
        bconfig.control(FUKA_Config::CONTROLS::USE_ISO_SOLVER)) {
        bconfig = NS_XCTS_base::base_config_t(
            NS_XCTS_setup_from_isotropic(bconfig, seq));
        bconfig.control(FUKA_Config::CONTROLS::SEQUENCES) = false;
    }
    if (rank == 0)
        std::cout << "Last stage: "
                  << std::get<0>(FUKA_Config_Utils::get_last_enabled(
                         FUKA_Config::MSTAGE,
                         bconfig.return_stages()))
                  << std::endl;
    if (bconfig.control(FUKA_Config::CONTROLS::SEQUENCES))
        return NS_XCTS_sequence(bconfig, seq, resolution, outputdir);
    return NS_XCTS_detail::solve_stages(bconfig, seq, resolution, outputdir);
}

inline int NS_XCTS_binary_boost_driver(
    NS_XCTS_base::base_config_t& bconfig,
    Parameter_sequence<FUKA_Config::BCO_PARAMS> const& resolution,
    std::string const& outputdir,
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& binconfig) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    bconfig.set(FUKA_Config::BCO_PARAMS::BCO_RES) = resolution.init();

    // stationary solution up to the final resolution, refined after the last
    // regrid (NS_XCTS_driver), as the companion holes (BH_XCTS_driver)
    ns_sequence tmp_seq{};
    verify_ns_fixing_values(bconfig, tmp_seq);
    bool const boost = bconfig.set_stage(FUKA_Config::STAGES::BIN_BOOST);
    bconfig.set_stage(FUKA_Config::STAGES::BIN_BOOST) = false;
    // a boosted star is never refined, only its stationary stages are
    auto const& stages = bconfig.return_stages();
    if (bconfig.control(FUKA_Config::CONTROLS::REFINE) && rank == 0 &&
        !stages[FUKA_Config::STAGES::NOROT_BC] &&
        !stages[FUKA_Config::STAGES::UNIFORM_ROT] &&
        !stages[FUKA_Config::STAGES::DIFF_ROT])
        std::cout << "Warning: refinement skipped: a boosted star is not "
                     "refined, only its stationary stages (norot_bc, "
                     "uniform_rot, diff_rot), and none is enabled"
                  << std::endl;
    auto res{resolution};
    NS_XCTS_driver(bconfig, tmp_seq, res, outputdir);
    bconfig.set_stage(FUKA_Config::STAGES::BIN_BOOST) = boost;

    require_solution_file(bconfig, rank);
    std::string const eos_type =
        bconfig.template eos<std::string>(FUKA_Config::EOS_PARAMS::EOSTYPE);
    int const exit_status = FUKA_EOS::EOS_Function_Dispatcher::dispatch<
        NS_XCTS_detail::boost_launcher>(bconfig,
                                        eos_type,
                                        rank,
                                        bconfig,
                                        outputdir,
                                        resolution,
                                        binconfig,
                                        tmp_seq);
    MPI_Barrier(MPI_COMM_WORLD);
    return exit_status;
}

}  // namespace Kadath::FUKA_Solvers
