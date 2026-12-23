/**
 * @file ns_isotropic_diff_rot_driver_imp.cpp
 * @author Samuel Tootle
 * @brief Quasi-isotropic, differentially rotating NS: driver implementation.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
/**
 * \addtogroup NS_isotropic
 * \ingroup FUKA
 * @{*/
#include <stdexcept>
#include <string>
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"

namespace Kadath {
namespace FUKA_Solvers {

template <typename config_t>
void initialize_fields_diff(config_t& bconfig) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::string spacein = bconfig.space_filename();
    FILE* ff1 = fopen(spacein.c_str(), "r");
    if (ff1 == nullptr) {
        throw std::runtime_error("cannot open " + spacein + " on rank " +
                                 std::to_string(rank));
    }
    Space_polar_adapted space(ff1);

    // load the fields from non-rotating solution
    Scalar lap_Aterm(space, ff1);
    Scalar nu(space, ff1);
    Scalar logh(space, ff1);
    Scalar lap_Bterm(space, ff1);
    Scalar lap_wterm(space, ff1);
    fclose(ff1);

    // Construct initial guess for Omega field
    Scalar Omega(space);
    Omega = (std::fabs(bconfig(FUKA_Config::BCO_PARAMS::OMEGA)) < 1e-7)
                ? 1e-7
                : bconfig(FUKA_Config::BCO_PARAMS::OMEGA);
    Omega.std_base();

    bconfig.set_filename("initns_diffrot");
    bconfig.set_field(FUKA_Config::BCO_FIELDS::DIFF_OMEGA) = true;
    bconfig.control(FUKA_Config::CONTROLS::SEQUENCES) = true;
    if (rank == 0)
        bco_utils::save_to_file(space,
                                bconfig,
                                lap_Aterm,
                                nu,
                                logh,
                                lap_Bterm,
                                lap_wterm,
                                Omega);
    MPI_Barrier(MPI_COMM_WORLD);
}

/**
 * @brief EOS-dispatched solve of the differentially rotating stage. With
 * ITERATIVE_RRATIO the rotation-law ratio steps down to its final value, one
 * solve per step, after one regrid.
 * @tparam eos_t EOS type
 */
template <class eos_t>
class launch_diff_rot_solver {
    /// Regrid the current solution to the resolution of bconfig (written on
    /// rank 0 as ns_regrid, read by every rank), enable only the DIFF_ROT
    /// stage and set regridded.
    template <class config_t>
    void regrid(config_t& bconfig, bool& regridded) {
        std::string fname{"ns_regrid"};
        std::array<bool, FUKA_Config::NUM_STAGES>& stage_enabled =
            bconfig.return_stages();

        run_on_root("NS_isotropic regrid",
                    [&] { ns_isotropic_diff_rot_regrid(bconfig, fname); });
        bconfig.set_filename(fname);
        bconfig.open_config();

        stage_enabled.fill(false);
        stage_enabled[FUKA_Config::STAGES::DIFF_ROT] = true;
        regridded = true;
    }

   public:
    /**
     * @param rank MPI rank
     * @param bconfig NS config; updated to the solution
     * @param outputdir output directory
     * @param regridded whether the solution was regridded already (set)
     * @param seq mass and spin sequence
     * @return whether to solve again (from the updated config)
     */
    template <class config_t>
    bool operator()(const int rank,
                    config_t& bconfig,
                    std::string outputdir,
                    bool& regridded,
                    ns_sequence const* seq) {

        std::string spacein = bconfig.space_filename();

        require_solution_file(bconfig, rank);
        FILE* ff1 = fopen(spacein.c_str(), "r");
        if (ff1 == nullptr) {
            throw std::runtime_error("cannot open " + spacein + " on rank " +
                                     std::to_string(rank));
        }
        Space_polar_adapted space(ff1);

        // load the fields defined on the space
        Scalar lap_Aterm(space, ff1);
        Scalar nu(space, ff1);
        Scalar logh(space, ff1);
        Scalar lap_Bterm(space, ff1);
        Scalar lap_wterm(space, ff1);
        Scalar Omega(space, ff1);
        fclose(ff1);

        if (outputdir != "") {
            bconfig.set_outputdir(outputdir);
        }

        NS_isotropic_DIFF_ROT<eos_t, decltype(bconfig), decltype(space)>
            ns_solver(bconfig,
                      space,
                      nu,
                      lap_Aterm,
                      logh,
                      lap_Bterm,
                      lap_wterm,
                      Omega);
        ns_solver.solve(seq);

        if (!bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_RRATIO))
            return false;
        if (!regridded) {
            regrid(bconfig, regridded);
            return true;
        }
        double const rr = bconfig.template diffrot<double>(
                              FUKA_Config::DIFFROT_PARAMS::DIFF_RRATIO) -
                          0.05;
        double const final_rr =
            bconfig.seq_setting(FUKA_Config::SEQ_SETTINGS::FINAL_RRATIO);
        bconfig.set_diffrot(FUKA_Config::DIFFROT_PARAMS::DIFF_RRATIO) =
            std::max(rr, final_rr);
        bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_RRATIO) = rr >
                                                                   final_rr;
        regridded = false;
        return true;
    };
};

/**
 * @brief Solve for the ratios between uniform rotation and the uryu8 law of
 * the config (uryu8_start_ratios), at the current axis ratio.
 * @param bconfig NS config; updated to the last solution, rotation law and
 * controls as before
 * @param solve_step solves the star of bconfig
 */
template <typename config_t, typename solve_step_t>
void solve_uryu8_start_ratios(config_t& bconfig,
                              solve_step_t const& solve_step) {
    using FUKA_Config::DIFFROT_PARAMS;
    auto const lambda1 = bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_LAMBDA1);
    auto const lambda2 = bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_LAMBDA2);
    bool const iterative_R_ratio =
        bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_RRATIO);
    bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_RRATIO) = false;
    for (auto const& ratios : uryu8_start_ratios(bconfig)) {
        bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_LAMBDA1) = ratios.lambda1;
        bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_LAMBDA2) = ratios.lambda2;
        solve_step();
    }
    bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_LAMBDA1) = lambda1;
    bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_LAMBDA2) = lambda2;
    bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_RRATIO) =
        iterative_R_ratio;
}

/**
 * @brief Driver to compute a stationary solution for a given resolution
 *
 * @tparam config_t Config file type
 * @param bconfig NS config file
 * @param outputdir directory to store solutions in
 */
template <typename config_t>
void ns_isotropic_diff_rot_stationary_driver(config_t& bconfig,
                                             std::string outputdir,
                                             ns_sequence const* seq) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    using namespace Kadath::FUKA_EOS;

    if (outputdir == "./")
        outputdir = std::filesystem::current_path().string();

    // Make sure fields needed for rotating solution are initialized before
    // opening files
    bool const uniform_start =
        !bconfig.field(FUKA_Config::BCO_FIELDS::DIFF_OMEGA);
    if (uniform_start)
        initialize_fields_diff(bconfig);

    bconfig.seq_setting(FUKA_Config::SEQ_SETTINGS::FINAL_RRATIO) =
        bconfig.template diffrot<double>(
            FUKA_Config::DIFFROT_PARAMS::DIFF_RRATIO);

    bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_RRATIO) =
        bconfig.seq_setting(FUKA_Config::SEQ_SETTINGS::FINAL_RRATIO) < 0.9 &&
        bconfig.control(FUKA_Config::CONTROLS::SEQUENCES);

    bconfig.set_diffrot(FUKA_Config::DIFFROT_PARAMS::DIFF_RRATIO) =
        (bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_RRATIO))
            ? 0.9
            : bconfig.seq_setting(FUKA_Config::SEQ_SETTINGS::FINAL_RRATIO);

    const std::string eos_type =
        bconfig.template eos<std::string>(FUKA_Config::EOS_PARAMS::EOSTYPE);
    bool regridded = false;
    auto const solve_step = [&] {
        bool const solve_again =
            FUKA_EOS::EOS_Function_Dispatcher::dispatch<launch_diff_rot_solver>(
                bconfig,
                eos_type,
                rank,
                bconfig,
                outputdir,
                regridded,
                seq);
        MPI_Barrier(MPI_COMM_WORLD);
        return solve_again;
    };
    if (uniform_start)
        solve_uryu8_start_ratios(bconfig, solve_step);
    while (solve_step()) {}
    bconfig.control(FUKA_Config::CONTROLS::SEQUENCES) = false;
}

template <class config_t, class Res_t>
inline void ns_isotropic_diff_rot_driver(config_t& bconfig,
                                         Res_t& resolution,
                                         std::string outputdir,
                                         ns_sequence const* seq) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    bool res_inc = (resolution.final() > resolution.init());
    auto resolution_indices = resolution.get_indices();
    auto const& final_res = resolution.final();

    std::array<bool, FUKA_Config::NUM_STAGES>& stage_enabled =
        bconfig.return_stages();
    auto [last_stage, last_stage_idx] =
        FUKA_Config_Utils::get_last_enabled(FUKA_Config::MSTAGE, stage_enabled);

    ns_isotropic_diff_rot_stationary_driver(bconfig, outputdir, seq);

    auto regrid = [&]() {
        std::string fname{"ns_regrid"};

        run_on_root("NS_isotropic regrid",
                    [&] { ns_isotropic_diff_rot_regrid(bconfig, fname); });
        bconfig.set_filename(fname);
        bconfig.open_config();

        stage_enabled.fill(false);
        stage_enabled[FUKA_Config::STAGES::DIFF_ROT] = true;
    };
    // Since the 2D code focuses on sequences, we always regrid to make sure
    // we start/end on an optimal grid structure.
    regrid();
    ns_isotropic_diff_rot_stationary_driver(bconfig, outputdir, seq);

    while (res_inc) {
        int const res = bconfig(resolution_indices);
        int next_res = bco_utils::next_resolution(res, int(final_res));
        if (next_res == res)
            next_res = int(final_res);
        // iterative res increase
        if (next_res >= final_res) {
            bconfig.set(resolution_indices) = next_res;
            res_inc = false;
        } else {
            bconfig.set(resolution_indices) = next_res;
        }
        regrid();

        ns_isotropic_diff_rot_stationary_driver(bconfig, outputdir, seq);
    }
}

/** @}*/
}  // namespace FUKA_Solvers
}  // namespace Kadath
