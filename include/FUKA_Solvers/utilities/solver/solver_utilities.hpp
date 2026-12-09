/**
 * @file solver_utilities.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Helpers shared by the FUKA solvers: EOS name and operators,
 * iteration limit, solution files, resolution steps.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <mpi.h>
#include <algorithm>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include "Configurator/config_binary.hpp"
#include "Configurator/configurator_boost.hpp"
#include "EOS/FUKA_EOS_Utilities.hh"
#include "FUKA_Solvers/utilities/solver/fuka_main.hpp"
#include "bco_utilities.hpp"

namespace Kadath::FUKA_Solvers {
/**
 * @brief Name of a config's EOS: its EOS file name without directory and
 * extension.
 *
 * @tparam config_t Configurator type
 * @tparam bco_idx optional index type for binary Configs
 * @param bconfig the config
 * @param bco optional index for binary Configs
 * @return the EOS name
 */
template <typename config_t, typename... bco_idx>
std::string extract_eos_name(config_t& bconfig, bco_idx... bco) {
    const std::string eos_file_abs =
        bconfig.template eos<std::string>(FUKA_Config::EOSFILE, bco...);
    const std::string eos_file = extract_filename(eos_file_abs);
    return eos_file.substr(0, eos_file.find("."));
}

/**
 * @brief Whether a file exists on every rank. Collective when MPI is running
 * (serial readers do not start it), so all ranks get the same answer.
 *
 * @param filename file to check
 * @return true if the file exists on every rank
 */
inline bool file_on_all_ranks(std::string const& filename) {
    int const here = std::filesystem::exists(filename) ? 1 : 0;
    int everywhere = here;
    int initialized = 0, finalized = 0;
    MPI_Initialized(&initialized);
    MPI_Finalized(&finalized);
    if (initialized && !finalized)
        MPI_Allreduce(&here, &everywhere, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    return everywhere == 1;
}

/**
 * @brief Check that a file exists on every rank. Collective when MPI is
 * running (serial readers do not start it).
 *
 * @param filename file to check
 * @param what what the file is, for the message (e.g. "config file")
 * @throws Collective_error on every rank if the file is missing on any rank
 */
inline void require_file(std::string const& filename, std::string const& what) {
    if (!file_on_all_ranks(filename)) {
        bool const here = std::filesystem::exists(filename);
        throw Collective_error(what + " " + filename + " not found" +
                               (here ? " on another rank" : ""));
    }
}

/**
 * @brief Check that the solution file of a config exists on every rank
 * (require_file) and, optionally, print the config (rank 0).
 *
 * @tparam config_t Configurator type
 * @param bconfig config of the solution
 * @param rank MPI rank
 * @param print print the config and file names on rank 0
 * @throws Collective_error on every rank if the file is missing on any rank
 */
template <class config_t>
void require_solution_file(config_t& bconfig,
                           int const rank,
                           bool const print = true) {
    std::string const spacein = bconfig.space_filename();
    require_file(spacein, "solution file");
    if (print && rank == 0)
        std::cout << "Config File: " << bconfig.config_filename_abs()
                  << std::endl
                  << "Fields File: " << spacein << std::endl
                  << bconfig << std::endl;
}

/**
 * @brief Absolute output directory ("./" becomes the current directory),
 * created if it does not exist.
 *
 * @param outputdir output directory as given by the user
 * @param rank MPI rank (rank 0 prints the directory)
 * @return the absolute output directory
 * @throws std::filesystem::filesystem_error if it cannot be created
 */
inline std::string prepare_outputdir(std::string outputdir, int const rank) {
    if (outputdir == "./")
        outputdir = std::filesystem::current_path().string();
    if (rank == 0)
        std::cout << "Solutions will be stored in: " << outputdir << "\n"
                  << "Directory will be created if it doesn't exist.\n";
    std::filesystem::create_directory(outputdir);
    return outputdir;
}

/**
 * @brief Resolution part `r<res>` (two digits) of a converged file name.
 * @param res resolution (BCO_RES or BIN_RES)
 * @return the tag
 */
inline std::string resolution_tag(int const res) {
    std::stringstream ss;
    ss << "r" << std::setfill('0') << std::setw(2) << res;
    return ss.str();
}

/**
 * @brief Domain part `s<nshells>.r<res>` of the converged file name of an
 * isolated object, so that solutions with different shell counts never
 * share a name.
 * @param nshells number of shells (NSHELLS)
 * @param res resolution (BCO_RES)
 * @return the tag
 */
inline std::string shells_resolution_tag(int const nshells, int const res) {
    return "s" + std::to_string(nshells) + "." + resolution_tag(res);
}

/// Broadcast a string from rank `root` (default 0) to every rank of
/// MPI_COMM_WORLD.
inline void broadcast_from_root(std::string& s, int const root = 0) {
    int len = static_cast<int>(s.size());
    MPI_Bcast(&len, 1, MPI_INT, root, MPI_COMM_WORLD);
    s.resize(len);
    if (len > 0)
        MPI_Bcast(s.data(), len, MPI_CHAR, root, MPI_COMM_WORLD);
}

/**
 * @brief Broadcast a trivially copyable value (e.g. an enum) from rank 0 to
 * every rank of MPI_COMM_WORLD.
 * @tparam value_t trivially copyable type
 * @param value the value (set on ranks > 0)
 */
template <class value_t>
void broadcast_value_from_root(value_t& value) {
    static_assert(std::is_trivially_copyable_v<value_t>);
    MPI_Bcast(&value, int(sizeof(value_t)), MPI_BYTE, 0, MPI_COMM_WORLD);
}

/**
 * @brief Run work on rank 0 only, with a collective outcome: a failure on
 * rank 0 is broadcast and thrown on every rank, so no rank waits at a
 * barrier for a rank that has thrown. Ends with a barrier, so rank 0's
 * output (e.g. a written file) is complete before any rank goes on.
 * Collective.
 * @tparam work_t callable without arguments
 * @param what description of the work, for the message
 * @param work the work of rank 0
 * @throws Collective_error on every rank if work threw on rank 0 (its
 * message names the cause)
 */
template <class work_t>
void run_on_root(std::string const& what, work_t&& work) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::string error;
    if (rank == 0) {
        try {
            work();
        } catch (std::exception const& e) {
            error = e.what();
            if (error.empty())
                error = "exception without a message";
        }
    }
    broadcast_from_root(error);
    if (!error.empty())
        throw Collective_error(what + " failed: " + error);
    MPI_Barrier(MPI_COMM_WORLD);
}

/**
 * @brief Run work on every rank, with a collective outcome: if it throws on
 * any rank, the message of the lowest failing rank is broadcast and thrown
 * on every rank, so the failure is reported once even when only some ranks
 * fail (e.g. a config one rank cannot read). Collective.
 * @tparam work_t callable without arguments
 * @param what description of the work, for the message
 * @param work the work of each rank
 * @throws Collective_error on every rank if work threw on any rank (its
 * message names the lowest failing rank and the cause)
 */
template <class work_t>
void run_on_every_rank(std::string const& what, work_t&& work) {
    int rank = 0, nranks = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nranks);
    std::string error;
    try {
        work();
    } catch (std::exception const& e) {
        error = e.what();
        if (error.empty())
            error = "exception without a message";
    }
    int const mine = error.empty() ? nranks : rank;
    int failed = nranks;
    MPI_Allreduce(&mine, &failed, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if (failed == nranks)
        return;
    broadcast_from_root(error, failed);
    throw Collective_error(what + " failed on rank " + std::to_string(failed) +
                           ": " + error);
}

/**
 * @brief Stop when the Newton iterations exceed MAX_ITER without reaching
 * PREC: rank 0 writes a termination checkpoint under `checkpoint_name()`,
 * then every rank throws the same Collective_error. Collective.
 *
 * @tparam config_t Configurator type
 * @tparam name_t callable returning the checkpoint's file name
 * @tparam checkpoint_t callable writing the checkpoint (rank 0 only)
 * @param bconfig config of the solver (MAX_ITER, PREC); its filename is set
 * to the checkpoint's when the iterations are exceeded
 * @param ite current iteration
 * @param conv current convergence (the same on every rank)
 * @param checkpoint_name name of the termination checkpoint, e.g.
 * `converged_filename("termination_chkpt")`
 * @param checkpoint writes the checkpoint
 * @throws Collective_error if the iterations are exceeded (the message
 * names the convergence reached and the checkpoint)
 */
template <class config_t, class name_t, class checkpoint_t>
void check_max_iter_exceeded(config_t& bconfig,
                             int const ite,
                             double const conv,
                             name_t&& checkpoint_name,
                             checkpoint_t&& checkpoint) {
    double const prec = bconfig.seq_setting(FUKA_Config::PREC);
    if (ite <= bconfig.seq_setting(FUKA_Config::MAX_ITER) || conv < prec)
        return;

    bconfig.set_filename(checkpoint_name());
    run_on_root("termination checkpoint", checkpoint);

    std::stringstream msg;
    msg << "Max iterations exceeded at precision " << conv << " (PREC " << prec
        << ")";
    if (conv < 10. * prec)
        msg << "; precision < 10 PREC, running at higher resolution may help";
    msg << ". Termination checkpoint: " << bconfig.config_filename();
    throw Collective_error(msg.str());
}

/// Start of the message System_of_eqs::do_newton throws on every rank, after
/// a reduction, when the residual is not finite (src_par/do_newton.cpp).
constexpr std::string_view nonfinite_residual_error =
    "Newton: the residual is not finite";

/**
 * @brief One Newton step of a system (System_of_eqs::do_newton) whose
 * non-finite residual error, raised on every rank together, is rethrown as a
 * Collective_error. Collective.
 * @param syst the system
 * @param prec convergence threshold
 * @param conv residual of the step (set)
 * @return whether the system converged
 * @throws Collective_error if the residual is not finite
 */
inline bool newton_step(System_of_eqs& syst, double const prec, double& conv) {
    try {
        return syst.do_newton(prec, conv);
    } catch (std::runtime_error const& e) {
        if (std::string_view(e.what()).substr(
                0,
                nonfinite_residual_error.size()) == nonfinite_residual_error)
            throw Collective_error(e.what());
        throw;
    }
}

/**
 * @brief Step the config's resolution towards the final order of a resolution
 * sequence, from the resolution the current space already has (`floor`, its
 * measured domains' orders), not from the config: the next order above the
 * floor (bco_utils::next_resolution, the final order when no approved
 * order lies between them), unless the space already has the final order. A
 * refined or reloaded solution is regridded only if some domain lies below
 * the target; the sequence's initial order only decides the first solve.
 *
 * @tparam res_seq_t resolution sequence type (Parameter_sequence)
 * @tparam config_t Configurator type
 * @param resolution resolution sequence
 * @param bconfig config whose resolution is stepped (unchanged when no step
 * is needed)
 * @param floor largest resolution every measured domain of the current space
 * has (refinement::solver_floor_order)
 * @return whether the resolution was stepped (a regrid is needed)
 */
template <class res_seq_t, class config_t>
bool step_resolution(res_seq_t const& resolution,
                     config_t& bconfig,
                     int const floor) {
    int const final_res = resolution.final();
    if (floor >= final_res)
        return false;
    int const next = ::Kadath::bco_utils::next_resolution(floor, final_res);
    bconfig.set(resolution.get_indices()) = next > floor ? next : final_res;
    return true;
}

/**
 * @brief Lower the config's resolution to `floor` if it asks for more
 * (FUKA_Solver_base::match_resolution_to_space).
 *
 * @tparam res_seq_t resolution sequence type (Parameter_sequence)
 * @tparam config_t Configurator type
 * @param resolution resolution sequence (its config indices)
 * @param bconfig config whose resolution is lowered
 * @param floor largest resolution every measured domain of the loaded space
 * has (refinement::solver_floor_order)
 */
template <class res_seq_t, class config_t>
void lower_resolution_to(res_seq_t const& resolution,
                         config_t& bconfig,
                         int const floor) {
    auto const indices = resolution.get_indices();
    if (int(bconfig(indices)) > floor)
        bconfig.set(indices) = floor;
}

/**
 * @brief Add the EOS operators eps, press, rho and dHdlnrho to a system.
 *
 * @tparam eos_t EOS type (polytrope or table)
 * @param syst system of equations
 * @param p parameter of the operators (unused by them, but required by
 * add_ope; the system keeps a pointer, so it must outlive the system)
 */
template <class eos_t>
inline void set_eos_ope(System_of_eqs& syst, Param& p) {
    syst.add_ope("eps", &EOS<eos_t, EPSILON>::action, &p);
    syst.add_ope("press", &EOS<eos_t, PRESSURE>::action, &p);
    syst.add_ope("rho", &EOS<eos_t, DENSITY>::action, &p);
    syst.add_ope("dHdlnrho", &EOS<eos_t, DHDRHO>::action, &p);
}

/// Rest-mass density and pressure of a specific enthalpy h
/// (refinement::Constraint_matter::eos).
using eos_function_t = void (*)(double h, double& rho, double& press);

/**
 * @brief Rest-mass density and pressure of the specific enthalpy h from the
 * EOS (the eos_function_t of a solver with matter).
 * @tparam eos_t EOS type
 * @param h specific enthalpy
 * @param rho rest-mass density (set)
 * @param press pressure (set)
 */
template <class eos_t>
void eos_density_pressure(double const h, double& rho, double& press) {
    rho = EOS<eos_t, DENSITY>::get(h);
    press = EOS<eos_t, PRESSURE>::get(h);
}

/**
 * @brief Initialize the EOS of a config (FUKA_EOS::EOS_initialize). Every
 * rank reads the same config and EOS file, so an unknown EOS type or an
 * invalid EOS file fails on every rank.
 *
 * @tparam config_t Configurator type
 * @tparam idx_t optional index type for binary Configs
 * @param bconfig the config
 * @param BCOidx optional index of the companion in a binary config
 * @throws Collective_error for an unknown EOS type or an invalid EOS file
 */
template <class config_t, typename... idx_t>
inline void init_eos(config_t& bconfig, idx_t... BCOidx) {
    try {
        ::Kadath::FUKA_EOS::EOS_initialize::init(bconfig, BCOidx...);
    } catch (std::exception const& e) {
        throw Collective_error(e.what());
    }
}

/**
 * @brief Initialize the EOS of a solver's config (FUKA_EOS::EOS_initialize).
 *
 * @tparam solver_t solver type
 * @tparam idx_t optional index type for binary Configs
 * @param solver the solver
 * @param BCOidx optional index of the companion in a binary config
 */
template <class solver_t, typename... idx_t>
inline void initialize_EOS(solver_t& solver, idx_t... BCOidx) {
    init_eos(*(solver.get_bconfig()), BCOidx...);
}

/**
 * @brief Default differential rotation law: "keh" with DIFF_ARATIO 1e6 and
 * DIFF_RRATIO 1.
 *
 * @tparam bconfig_t Configurator type
 * @tparam idx_t optional index type for binary Configs
 * @param bconfig config whose differential rotation parameters are set
 * @param BCOidx optional index of the companion in a binary config
 */
template <class bconfig_t, typename... idx_t>
inline void initialize_diffrot(bconfig_t& bconfig, idx_t... BCOidx) {
    using namespace Kadath::FUKA_Config;
    using namespace Kadath::FUKA_Solvers;
    bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_LAW, BCOidx...) = "keh";
    bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_ARATIO, BCOidx...) = 1e6;
    bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_RRATIO, BCOidx...) = 1.0;
}
}  // namespace Kadath::FUKA_Solvers