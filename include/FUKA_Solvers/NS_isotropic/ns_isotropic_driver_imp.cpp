/**
 * @file ns_isotropic_driver_imp.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Quasi-isotropic NS solvers: driver implementation.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <functional>
#include <stdexcept>
#include <string>
#include "EOS/FUKA_EOS_Utilities.hh"
#include "FUKA_Solvers/utilities/sequences/ns_sequence.hpp"
#include "FUKA_Solvers/utilities/sequences/sequence_config.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"

/**
 * \addtogroup NS_isotropic
 * \ingroup FUKA
 * @{*/

namespace Kadath {
namespace FUKA_Solvers {

template <class config_t>
config_t ns_isotropic_sequence_setup(config_t& seqconfig,
                                     std::string outputdir) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    config_t bconfig = generate_sequence_config(seqconfig, outputdir);

    update_eos_parameters(seqconfig, bconfig);
    update_diffrot_parameters(seqconfig, bconfig);

    if (rank == 0)
        bconfig.write_config();
    return bconfig;
}

template <class Res_t, class config_t>
config_t ns_isotropic_sequence(config_t& seqconfig,
                               ns_sequence const& seq,
                               Res_t& resolution,
                               std::string outputdir) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    using namespace Kadath::FUKA_EOS;

    // Ensure fixed values are initialized
    seqconfig.set(seq.mass_idx()) = seq.mass_val();
    seqconfig.set(seq.spin_idx()) = seq.spin_val();

    // Initialize sequence variables
    auto sequence_var_indices = seq.get_indices();
    auto resolution_indices = resolution.get_indices();

    auto const& dx = seq.step_size();

    // Initialize full configurator
    config_t base_config = ns_isotropic_sequence_setup(seqconfig, outputdir);
    base_config.set(resolution_indices) = resolution.init();

    if (!(base_config.control(FUKA_Config::CONTROLS::SEQUENCES) ||
          base_config.control(FUKA_Config::CONTROLS::RESOLVE))) {
        base_config = seqconfig;
        base_config.set(FUKA_Config::BCO_PARAMS::CHI) = 0;
    }
    auto mass_fixing = seq.mass_idx();
    auto spin_fixing = seq.spin_idx();

    // a sequence over a parameter without a value: start at its first value
    if (seq.is_set() && std::isnan(base_config.set(sequence_var_indices))) {
        base_config.set(sequence_var_indices) = seq.init();
        if (ns_seq_is_mass_fixing(seq))
            mass_fixing = std::get<0>(sequence_var_indices);
    }

    // the requested mass: a star near or above the maximum TOV mass is set
    // up below it (ITERATIVE_M)
    double const final_mass = base_config(mass_fixing);
    base_config.control(FUKA_Config::CONTROLS::ITERATIVE_M) = false;
    config_t bconfig{base_config};

    const std::string eos_type =
        bconfig.template eos<std::string>(FUKA_Config::EOS_PARAMS::EOSTYPE);
    if (bconfig.control(FUKA_Config::CONTROLS::SEQUENCES) ||
        bconfig.control(FUKA_Config::CONTROLS::RESOLVE)) {
        int n_shells =
            (std::isnan(bconfig.set(FUKA_Config::BCO_PARAMS::NSHELLS)))
                ? 0
                : bconfig.set(FUKA_Config::BCO_PARAMS::NSHELLS);
        // the 2D code is very sensitive to the initial domain decomposition.
        // Although polytropic laws are very stable, tabulated solution are more
        // sensitive.
        bconfig.set(FUKA_Config::BCO_PARAMS::NSHELLS) = 0.;
        auto star = tov_setup_star_t::TARGET;
        run_on_root("NS initial guess", [&] {
            star = FUKA_EOS::EOS_Function_Dispatcher::dispatch<
                setup_2dns_isotropic_functor>(bconfig,
                                              eos_type,
                                              bconfig,
                                              mass_fixing);
        });
        broadcast_value_from_root(star);
        // make sure all ranks have the same config
        bconfig.open_config();
        bconfig.set(FUKA_Config::BCO_PARAMS::NSHELLS) = n_shells;

        bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_M) =
            star != tov_setup_star_t::TARGET;
        if (star == tov_setup_star_t::ABOVE_MAXIMUM &&
            std::fabs(bconfig(spin_fixing)) < 1e-3) {
            std::stringstream msg;
            msg << "Cannot solve TOV for mass " << final_mass
                << " without spin: no static star has this mass";
            throw Collective_error(msg.str());
        }
        bconfig.control(FUKA_Config::CONTROLS::SEQUENCES) = true;
    }

    // Need to get a rotating solution before increasing the
    // NS mass up to final_mass
    std::array<bool, FUKA_Config::NUM_STAGES>& stage_enabled =
        bconfig.return_stages();
    auto [last_stage, last_stage_idx] =
        FUKA_Config_Utils::get_last_enabled(FUKA_Config::MSTAGE, stage_enabled);
    if (bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_M)) {
        // Only obtain the iterative solution at the initial_resolution
        auto const res_init{resolution.init()};
        Parameter_sequence tmp_res("res", FUKA_Config::BCO_PARAMS::BCO_RES);
        tmp_res.set(res_init, res_init, res_init);

        ns_isotropic_base_solution_driver(bconfig, outputdir, &seq);

        bconfig.control(FUKA_Config::CONTROLS::SEQUENCES) = false;
        if (last_stage_idx == FUKA_Config::STAGES::DIFF_ROT &&
            mass_fixing == FUKA_Config::BCO_PARAMS::MADM &&
            (final_mass - bconfig(FUKA_Config::BCO_PARAMS::MADM)) > 1e-1) {
            ns_sequence tmp_seq("madm", FUKA_Config::BCO_PARAMS::MADM);
            tmp_seq.set(bconfig(FUKA_Config::BCO_PARAMS::MADM),
                        bconfig(FUKA_Config::BCO_PARAMS::MADM),
                        final_mass);

            // at most 5 steps of at most 0.1
            auto const step_size =
                std::min((final_mass - bconfig(FUKA_Config::BCO_PARAMS::MADM)) /
                             5.,
                         0.1);
            tmp_seq.set_N(std::ceil(
                (final_mass - bconfig(FUKA_Config::BCO_PARAMS::MADM)) /
                step_size));
            for (auto val = tmp_seq.init(); tmp_seq.loop_condition(val);
                 val += tmp_seq.step_size()) {
                stage_enabled[last_stage_idx] = true;
                bconfig.set(tmp_seq.get_indices()) = val;
                ns_isotropic_driver(bconfig, tmp_res, outputdir, &tmp_seq);
            }
        }

        // Update config such that the next solving round uses
        // the final mass and spin
        bconfig.set(mass_fixing) = final_mass;
    }
    ns_isotropic_base_solution_driver(bconfig, outputdir, &seq);

    // Ensure only the final stage is used
    // e.g. avoid NOROT stage
    stage_enabled.fill(false);
    stage_enabled[last_stage_idx] = true;

    base_config = bconfig;
    if (seq.is_set() && std::isnan(bconfig.set(sequence_var_indices)))
        bconfig.set(sequence_var_indices) = seq.init();
#ifdef DEBUG
    std::cout << seq << std::endl;
    std::cout << resolution << std::endl;
#endif
    auto single_seq = [&](auto val) {
        stage_enabled[last_stage_idx] = true;
        auto old_val = bconfig(sequence_var_indices);
        if (seq.is_set())
            bconfig.set(sequence_var_indices) = val;
        if (std::get<0>(sequence_var_indices) == FUKA_Config::BCO_PARAMS::CHI) {
            bconfig.seq_setting(FUKA_Config::SEQ_SETTINGS::FINAL_CHI) =
                bconfig(FUKA_Config::BCO_PARAMS::CHI);
            if (std::fabs(old_val) < 0.1 && val > 0.2) {
                bconfig.control(FUKA_Config::CONTROLS::SEQUENCES) = true;
                ns_isotropic_driver(bconfig, resolution, outputdir, &seq);
            }
        }
        ns_isotropic_driver(bconfig, resolution, outputdir, &seq);
        resolution.set(resolution.final(),
                       resolution.final(),
                       resolution.final());
    };

    // Loop if a valid sequence is set
    if (seq.is_set() && std::fabs(dx) > 0) {
        for (auto val = seq.init(); seq.loop_condition(val); val += dx) {
            single_seq(val);
        }
    } else if (seq.is_set()) {
        single_seq(seq.init());
    } else {
        single_seq(0);
    }
    return bconfig;
}

template <typename config_t>
void ns_isotropic_base_solution_driver(config_t& bconfig,
                                       std::string outputdir,
                                       ns_sequence const* seq) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    if (std::abs(bconfig(FUKA_Config::BCO_PARAMS::CHI)) > 0.7)
        throw Collective_error(
            "NS_isotropic cannot solve |chi| = " +
            std::to_string(std::abs(bconfig(FUKA_Config::BCO_PARAMS::CHI))) +
            " > 0.7");
    // We need to store the final desired CHI in case of iterative chi
    bconfig.seq_setting(FUKA_Config::SEQ_SETTINGS::FINAL_CHI) =
        bconfig(FUKA_Config::BCO_PARAMS::CHI);

    // In the event we wish to solve for a highly spinning solution
    // we need to do an initial slow rotating solution before going to
    // faster rotations otherwise the solution will diverge.
    bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_CHI) =
        bconfig.control(FUKA_Config::CONTROLS::SEQUENCES) &&
        std::fabs(bconfig.seq_setting(FUKA_Config::SEQ_SETTINGS::FINAL_CHI)) >
            0.2;

    // Lower chi in case of iterative chi
    bconfig(FUKA_Config::BCO_PARAMS::CHI) =
        (bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_CHI))
            ? std::copysign(0.1,
                            bconfig.seq_setting(
                                FUKA_Config::SEQ_SETTINGS::FINAL_CHI))
            : bconfig(FUKA_Config::BCO_PARAMS::CHI);

    outputdir = prepare_outputdir(outputdir, rank);

    require_solution_file(bconfig, rank, false);
    std::array<bool, FUKA_Config::NUM_STAGES> stage_enabled =
        bconfig.return_stages();
    auto [last_stage, last_stage_idx] =
        FUKA_Config_Utils::get_last_enabled(FUKA_Config::MSTAGE, stage_enabled);
    // every enabled stage in turn, each from the solution of the last
    if (stage_enabled[FUKA_Config::STAGES::NOROT_BC]) {
        double const omega = bconfig.set(FUKA_Config::BCO_PARAMS::OMEGA);
        double const chi = bconfig.set(FUKA_Config::BCO_PARAMS::CHI);
        bconfig.set(FUKA_Config::BCO_PARAMS::OMEGA) = 0.;
        bconfig.set(FUKA_Config::BCO_PARAMS::CHI) = 0.;

        ns_isotropic_norot_stationary_driver(bconfig, outputdir, seq);
        stage_enabled[FUKA_Config::STAGES::NOROT_BC] = false;
        bconfig.set(FUKA_Config::BCO_PARAMS::OMEGA) = omega;
        bconfig.set(FUKA_Config::BCO_PARAMS::CHI) = chi;
        bconfig.return_stages() = stage_enabled;
        MPI_Barrier(MPI_COMM_WORLD);
        if (last_stage_idx == FUKA_Config::STAGES::NOROT_BC)
            return;
    }
    if (stage_enabled[FUKA_Config::STAGES::UNIFORM_ROT]) {
        ns_isotropic_uniform_rot_stationary_driver(bconfig, outputdir, seq);
        if (last_stage_idx != FUKA_Config::STAGES::UNIFORM_ROT)
            stage_enabled[FUKA_Config::STAGES::UNIFORM_ROT] = false;
        bconfig.return_stages() = stage_enabled;
        MPI_Barrier(MPI_COMM_WORLD);
        if (last_stage_idx == FUKA_Config::STAGES::UNIFORM_ROT)
            return;
    }
    if (stage_enabled[FUKA_Config::STAGES::DIFF_ROT]) {
        ns_isotropic_diff_rot_stationary_driver(bconfig, outputdir, seq);
        bconfig.return_stages() = stage_enabled;
        MPI_Barrier(MPI_COMM_WORLD);
    }
}

template <class config_t, class Res_t>
inline void ns_isotropic_driver(config_t& bconfig,
                                Res_t& resolution,
                                std::string outputdir,
                                ns_sequence const* seq) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    require_solution_file(bconfig, rank, false);

    auto resolution_indices = resolution.get_indices();
    bconfig.set(resolution_indices) = resolution.init();

    std::array<bool, FUKA_Config::NUM_STAGES>& stage_enabled =
        bconfig.return_stages();
    auto [last_stage, last_stage_idx] =
        FUKA_Config_Utils::get_last_enabled(FUKA_Config::MSTAGE, stage_enabled);

    std::function<void(config_t&, Res_t&, std::string, ns_sequence const*)>
        final_stage_driver;
    if (rank == 0)
        std::cout << "Last stage: " << last_stage << '\n';
    switch (last_stage_idx) {
        case FUKA_Config::STAGES::NOROT_BC:
            final_stage_driver = &ns_isotropic_norot_driver<config_t, Res_t>;
            break;
        case FUKA_Config::STAGES::UNIFORM_ROT:
            final_stage_driver =
                &ns_isotropic_uniform_rot_driver<config_t, Res_t>;
            break;
        case FUKA_Config::STAGES::DIFF_ROT:
            final_stage_driver = &ns_isotropic_diff_rot_driver<config_t, Res_t>;
            break;
    }

    final_stage_driver(bconfig, resolution, outputdir, seq);
}

/** @}*/
}  // namespace FUKA_Solvers
}  // namespace Kadath
