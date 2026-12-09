/**
 * @file ns_isotropic_uniform_rot_driver_imp.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Quasi-isotropic, uniformly rotating NS: driver implementation.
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
void initialize_fields(config_t& bconfig) {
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
    fclose(ff1);

    Scalar lap_wterm(space);
    lap_wterm.annule_hard();
    lap_wterm.std_base();
    bconfig.set_filename("initns_rot");
    bconfig.set_field(FUKA_Config::BCO_FIELDS::LAP_WTERM) = true;
    if (rank == 0)
        bco_utils::save_to_file(space,
                                bconfig,
                                lap_Aterm,
                                nu,
                                logh,
                                lap_Bterm,
                                lap_wterm);
    MPI_Barrier(MPI_COMM_WORLD);
}

template <class eos_t>
struct launch_uniform_rot_solver {
    template <class config_t>
    void operator()(const int rank,
                    config_t& bconfig,
                    std::string outputdir,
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
        fclose(ff1);

        if (outputdir != "") {
            bconfig.set_outputdir(outputdir);
        }

        NS_isotropic_UNIFORM_ROT<eos_t, decltype(bconfig), decltype(space)>
            ns_solver(bconfig,
                      space,
                      nu,
                      lap_Aterm,
                      logh,
                      lap_Bterm,
                      lap_wterm);
        ns_solver.solve(seq);
    };
};

/**
 * @brief Driver to compute a stationary solution for a given resolution
 *
 * @tparam config_t Config file type
 * @param bconfig NS config file
 * @param outputdir directory to store solutions in
 */
template <typename config_t>
void ns_isotropic_uniform_rot_stationary_driver(config_t& bconfig,
                                                std::string outputdir,
                                                ns_sequence const* seq) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    using namespace Kadath::FUKA_EOS;

    if (outputdir == "./")
        outputdir = std::filesystem::current_path().string();

    // Make sure fields needed for rotating solution are initialized before
    // opening files
    if (!bconfig.field(FUKA_Config::BCO_FIELDS::LAP_BTERM) ||
        !bconfig.field(FUKA_Config::BCO_FIELDS::LAP_WTERM))
        initialize_fields(bconfig);

    const std::string eos_type =
        bconfig.template eos<std::string>(FUKA_Config::EOS_PARAMS::EOSTYPE);

    FUKA_EOS::EOS_Function_Dispatcher::dispatch<launch_uniform_rot_solver>(
        bconfig,
        eos_type,
        rank,
        bconfig,
        outputdir,
        seq);
    MPI_Barrier(MPI_COMM_WORLD);
}

template <class config_t, class Res_t>
inline void ns_isotropic_uniform_rot_driver(config_t& bconfig,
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

    ns_isotropic_uniform_rot_stationary_driver(bconfig, outputdir, seq);
    // We now have a "low" resolution solution for the NS of interest
    // Set this to false to avoid iterative M and CHI
    bconfig.control(FUKA_Config::CONTROLS::SEQUENCES) = false;

    auto regrid = [&]() {
        std::string fname{"ns_regrid"};

        run_on_root("NS_isotropic regrid",
                    [&] { ns_isotropic_uniform_rot_regrid(bconfig, fname); });
        bconfig.set_filename(fname);
        bconfig.open_config();

        stage_enabled[FUKA_Config::STAGES::NOROT_BC] = false;
        stage_enabled[FUKA_Config::STAGES::UNIFORM_ROT] = true;
    };

    // Since the 2D code focuses on sequences, we always regrid to make sure
    // we start/end on an optimal grid structure.
    regrid();
    ns_isotropic_uniform_rot_stationary_driver(bconfig, outputdir, seq);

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

        ns_isotropic_uniform_rot_stationary_driver(bconfig, outputdir, seq);
    }
}

/** @}*/
}  // namespace FUKA_Solvers
}  // namespace Kadath
