/**
 * @file FUKA_XCTS_Solver_base.hpp
 * @author Samuel Tootle
 * @brief Common state and solve loop of the FUKA XCTS solvers, and the
 * interface of their solution-driven refinement.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <mpi.h>
#include <array>
#include <cmath>
#include <iomanip>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "FUKA_Solvers/FUKA_Solver_base.hpp"
#include "FUKA_Solvers/utilities/refinement/binary_layout.hpp"
#include "FUKA_Solvers/utilities/refinement/sampled_constraints.hpp"
#include "FUKA_Solvers/utilities/refinement/spherical_layout.hpp"
#include "FUKA_Solvers/utilities/sequences/sequence_utilities.hpp"
#include "FUKA_Solvers/utilities/solver/fuka_path_tools.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"

/** \addtogroup Solver_base
 * \ingroup FUKA
 * @{
 */
namespace Kadath::FUKA_Solvers {

/**
 * @brief State and methods shared by the XCTS solvers: the solver owns its
 * space, resolution sequence, support containers and system; the config is
 * owned by the driver.
 *
 * Derived solvers own their solution fields, implement the virtual interface
 * of FUKA_Solver_base and of the refinement (refinement::refine_solution:
 * has_layout, layout_of_space, refinement_domains, refinement_fields,
 * refinement_scale_groups, excised_domains, constraint_matter,
 * refinement_globals, write_layout_solution) and list the members a revert needs in the static
 * `snapshot_members()`, the space first (see
 * utilities/solver/solution_snapshot.hpp).
 *
 * @tparam space_t numerical space type
 * @tparam config_t Configurator type
 * @tparam layout_t refinement layout of the space (refinement::
 * Spherical_layout for isolated objects, refinement::Binary_layout for
 * binaries)
 * @tparam res_params_t parameter enum of the resolution (BCO_PARAMS for
 * BCO_RES, BIN_PARAMS for BIN_RES)
 */
template <class space_t,
          class config_t,
          class layout_t = refinement::Spherical_layout,
          class res_params_t = FUKA_Config::BCO_PARAMS>
struct FUKA_XCTS_Solver_base : public FUKA_Solver_base {
    using base_space_t = space_t;
    using base_config_t = config_t;
    using cfgen_t = CoordFields<base_space_t>;
    using cfary_t = std::array<std::optional<Vector>, NUM_VECTORS>;
    using res_seq_t = Parameter_sequence<res_params_t>;
    using layout_type = layout_t;
    using domains_t = typename layout_t::domains_t;

    // each member macro ends with `public:` (codes_utilities.hpp), so they
    // all come before the protected section
    ptr_data_member(base_space_t, space, unique);
    /// Resolution sequence (BCO_RES or BIN_RES).
    ptr_data_member(res_seq_t, resolution, unique);
    // Support containers, rebuilt from the space and fields
    ptr_data_member(Base_tensor, basis, unique);
    ptr_data_member(Metric_flat, fmet, unique);
    ptr_data_member(System_of_eqs, syst, unique);
    ptr_data_member(cfgen_t, cfields, unique);
    ptr_data_member(cfary_t, coord_vectors, unique);
    /// File name do_newton writes the converged solution under instead of
    /// converged_filename(stage) when not empty (a refinement pass).
    internal_variable(std::string, converged_name);

   public:
    base_config_t* get_bconfig() const { return bconfig; }

   protected:
    /// Non-owning: the driver owns the config and must outlive the solver.
    base_config_t* bconfig;

    /**
     * @param config_ config of the solution (owned by the caller)
     * @param res_ resolution sequence
     * @param outputdir_ output directory
     * @param rank_ MPI rank
     */
    FUKA_XCTS_Solver_base(base_config_t* config_,
                          res_seq_t const& res_,
                          std::string const& outputdir_,
                          int const rank_)
        : FUKA_Solver_base(),
          resolution(std::make_unique<res_seq_t>(res_)),
          bconfig(config_) {
        this->rank = rank_;
        this->outputdir = outputdir_;
        auto& stage_enabled = bconfig->return_stages();
        auto [last_stage_, last_stage_idx_] =
            FUKA_Config_Utils::get_last_enabled_no_throw(FUKA_Config::MSTAGE,
                                                         stage_enabled);
        this->last_stage_idx = last_stage_idx_;
    }

    /// Release the containers that refer to the space; the system goes first.
    virtual void reset_support_containers() {
        syst.reset(nullptr);
        basis.reset(nullptr);
        fmet.reset(nullptr);
        cfields.reset(nullptr);
        coord_vectors.reset(nullptr);
    }

    /// Update the coordinate fields of the system; isolated object at the
    /// origin by default.
    virtual void update_coordinate_fields() {
        update_fields_co(*cfields, *coord_vectors, {}, 0., syst);
    }

    /// Called after every Newton step, before the diagnostics and checkpoint.
    virtual void post_newton_step() {}

    /// Whether a converged solution found on disk may replace the current one.
    virtual bool is_compatible_solution(base_config_t& /*old_config*/) {
        return true;
    }

    /// Copy the parameters this run prescribes for a later stage into the
    /// config of a reused solution, which replaces the run's config (none by
    /// default).
    virtual void keep_prescribed_parameters(
        base_config_t& /*old_config*/) const {}

    /**
     * @brief Step the config's resolution towards the final order of the
     * resolution sequence from the orders the current space has
     * (step_resolution with refinement::solver_floor_order).
     * @return whether the resolution was stepped (a regrid is needed)
     */
    bool step_resolution_to_space() {
        return step_resolution(*resolution,
                               *bconfig,
                               refinement::solver_floor_order(*this));
    }

    /**
     * @brief Check that the config's resolution `res` gives orders Kadath
     * and FFTW3 admit: `res` odd and at least 5 (require_odd_resolution, a
     * clear error for an even `res`: Kadath needs odd N_r and N_theta and an
     * even periodic N_phi = res - 1), and (bco_utils::admissible_points)
     * N_r, N_theta (and every bispheric direction) res of the form
     * 2^a 3^b 5^c + 1, a periodic N_phi res - 1 of the form 2^a 3^b 5^c.
     * @param caller name in the error message
     * @throws Collective_error if res is not admissible (every rank checks
     * the same config)
     */
    void require_admissible_resolution(std::string const& caller) const {
        int const res = int((*bconfig)(resolution->get_indices()));
        require_odd_resolution(res, caller + ": resolution");
        if (bco_utils::admissible_points(res, false) &&
            bco_utils::admissible_points(res - 1, true))
            return;
        std::stringstream msg;
        msg << caller << ": resolution " << res
            << " is not admissible for FFTW3 (use one of";
        for (int const n : bco_utils::approved_resolutions())
            msg << " " << n;
        msg << ")";
        throw Collective_error(msg.str());
    }

    /**
     * @brief Write the current solution regridded to `target` when the space
     * has the same orders in every domain (rank 0 only): new domain bounds
     * from the solution, fields imported.
     * @param target config of the regridded solution, filename and outputdir
     * set
     */
    virtual void write_uniform_regrid(base_config_t& target) const = 0;

    /**
     * @brief Regrid of a refined solution (rank 0 only): keep its domains,
     * raise every measured domain to at least the target's resolution
     * (refinement::raise_to; orders above it are kept) and save it
     * (write_layout_solution).
     * @param target config of the regridded solution, filename and outputdir
     * set
     */
    void write_raised_layout(base_config_t& target) const {
        layout_t const layout = layout_of_space();
        layout_t raised = layout;
        refinement::raise_to(raised,
                             refinement_domains(),
                             int(target(resolution->get_indices())));
        refinement::print_layout_table(
            "Regrid (refined layout kept, raised to the target resolution)",
            *space,
            layout,
            raised,
            std::cout);
        write_layout_solution(target, raised);
    }

   public:
    /**
     * @name Refinement interface (refinement::refine_solution)
     * @{
     */

    /// Whether the space has a layout (layout_of_space); false for spaces
    /// the refinement does not handle (a star with inner shells).
    [[nodiscard]] virtual bool has_layout() const { return true; }

    /**
     * @brief Layout (orders per domain, radii) of the current space.
     * @throws std::invalid_argument if the space has no layout (has_layout)
     */
    [[nodiscard]] virtual layout_t layout_of_space() const = 0;

    /// Domains the refinement measures and may split.
    [[nodiscard]] virtual domains_t refinement_domains() const = 0;

    /// Fields the refinement measures and carries over: conformal factor,
    /// lapse, shift components, then the matter fields, if any.
    [[nodiscard]] virtual std::vector<Scalar const*> refinement_fields()
        const = 0;

    /// Scale group of each refinement field (fields of a group share the
    /// normalization of their spectra; the shift components share one).
    [[nodiscard]] virtual std::vector<int> refinement_scale_groups() const = 0;

    /// Domains inside an excision surface, where the metric fields are held
    /// at zero: the sampled constraints skip points that lie there (none
    /// without holes).
    [[nodiscard]] virtual std::vector<int> excised_domains() const = 0;

    /// Matter of the sampled constraints (needs the stage's system); vacuum by
    /// default.
    [[nodiscard]] virtual refinement::Constraint_matter constraint_matter()
        const {
        return {};
    }

    /// Global quantities of the current system (after setup_syst) for the
    /// refinement log: name, value.
    [[nodiscard]] virtual std::vector<std::pair<std::string, double>>
    refinement_globals() const = 0;

    /**
     * @brief Write the solution carried over exactly (refinement::
     * transfer_fields) to `layout` (same radii plus splits, new orders) as
     * `target`'s file, with the config describing it. Rank 0 only.
     * @param target config of the new solution, filename and outputdir set
     * @param layout the new layout
     * @throws std::runtime_error on non-finite carried-over values
     */
    virtual void write_layout_solution(base_config_t& target,
                                       layout_t const& layout) const = 0;

    /** @}*/

    /// Lower the config's resolution to the largest one every measured domain
    /// of the loaded space has (lower_resolution_to).
    void match_resolution_to_space() override {
        lower_resolution_to(*resolution,
                            *bconfig,
                            refinement::solver_floor_order(*this));
    }

   public:
    std::string converged_filename(const std::string stage) const override = 0;

    /// Write the current solution with only the current stage enabled
    /// (rank 0 only).
    void checkpoint() const {
        auto& stages = bconfig->return_stages();
        auto const final_stages{stages};
        stages.fill(false);
        stages[this->solver_stage] = true;

        save_solution_to_file();

        stages = final_stages;
    }

    /**
     * @brief Look for the converged solution of the current stage in the
     * output directory, the config's directory, then the central COs
     * directory (SAVE_COS). When found, the config is replaced by the
     * solution's config, keeping the current stages, controls and settings
     * and the parameters of keep_prescribed_parameters.
     *
     * Rank 0 decides and broadcasts the path: the config's directory can
     * differ between ranks (only rank 0 writes and updates it), and every
     * rank must take the same branch.
     *
     * Every rank reads the solution's `.info` file. A refined solution
     * (REFINED_LAYOUT) is accepted whatever its domain count; otherwise
     * is_compatible_solution decides. The names of isolated solutions carry
     * the shell count (shells_resolution_tag), so one with another count is
     * not found in the first place.
     *
     * @return true if a compatible solution was found
     */
    bool solution_exists() {
        std::string const prev_name{converged_filename(stagename)};
        std::string path{};
        if (rank == 0) {
            auto found = [](std::string const& p) {
                return fs::exists(p + ".info") && fs::exists(p + ".dat");
            };
            std::array<std::string, 3> const candidates{
                (fs::path(outputdir) / prev_name).string(),
                bconfig->config_outputdir() + prev_name,
                bconfig->control(FUKA_Config::SAVE_COS)
                    ? get_cos_path() + prev_name
                    : ""};
            for (auto const& c : candidates) {
                if (!c.empty() && found(c)) {
                    path = c;
                    break;
                }
            }
        }
        broadcast_from_root(path);
        if (path.empty())
            return false;

        base_config_t old_solution(path + ".info");
        // a refined solution has its own domain counts (split shells)
        bool const refined =
            old_solution.control(FUKA_Config::CONTROLS::REFINED_LAYOUT);
        if (!refined && !is_compatible_solution(old_solution))
            return false;

        for (auto idx = 0; idx < FUKA_Config::STAGES::NUM_STAGES; ++idx)
            old_solution.set_stage(idx) = bconfig->set_stage(idx);
        for (auto idx : FUKA_Config::CONTROLS_ARY)
            old_solution.control(idx) = bconfig->control(idx);
        old_solution.control(FUKA_Config::CONTROLS::REFINED_LAYOUT) = refined;
        for (auto idx : FUKA_Config::SEQ_SETTINGS_ARY)
            old_solution.seq_setting(idx) = bconfig->seq_setting(idx);
        keep_prescribed_parameters(old_solution);

        auto [last_stage_name, last_idx] =
            FUKA_Config_Utils::get_last_enabled(FUKA_Config::MSTAGE,
                                                bconfig->return_stages());
        // the current stage is done, unless it is the last one
        if (solver_stage != last_idx)
            old_solution.set_stage(solver_stage) = false;
        *bconfig = old_solution;
        return true;
    }

    /**
     * @brief Reload a converged solution of the current stage if one exists
     * and RESOLVE is off. The eccentricity reduction (ECC_RED) is always
     * solved: its orbit, part of the file name, can be a PN estimate that is
     * only made in the stage's setup.
     *
     * @return true if the solution was reloaded (no solve needed)
     */
    bool reuse_previous_solution() {
        if (solver_stage == FUKA_Config::STAGES::ECC_RED ||
            bconfig->control(FUKA_Config::RESOLVE) || !solution_exists())
            return false;
        if (rank == 0)
            std::cout << "Solved previously: " << bconfig->config_filename_abs()
                      << std::endl;
        reload();
        return true;
    }

    /**
     * @brief Solve the current stage unless a converged solution can be
     * reused (reuse_previous_solution). Collective.
     * @return true if the stage was solved, false if a solution was reused
     */
    bool solve() {
        if (reuse_previous_solution())
            return false;
        solve_current_space();
        return true;
    }

    /**
     * @brief Solve the current stage on the loaded space without looking for
     * a converged solution. After a regrid that keeps the resolution, the
     * stage's converged file has the same name and holds the space before the
     * regrid: solve() would reload it and discard the regrid. Collective.
     */
    void solve_current_space() {
        setup_syst();
        do_newton();
    }

    /**
     * @brief Fit the decomposition to the solution after a solve: step the
     * resolution up to the final one (increment_resolution; regrid and solve
     * at every step) or, when no step follows and `fit_same_resolution`,
     * regrid once at the same resolution and solve the regridded space
     * (solve_current_space). Both regrids set the domain bounds from the
     * solution (e.g. the outer radius of a star). A refined layout
     * (refinement::is_refined) is kept by its regrids and never takes the
     * same-resolution one. Collective.
     * @param fit_same_resolution whether to regrid at the same resolution
     * when no resolution step follows
     * @return whether the space was regridded
     */
    bool step_resolution_or_fit(bool const fit_same_resolution) {
        if (increment_resolution()) {
            do {
                regrid();
                solve();
            } while (increment_resolution());
            return true;
        }
        if (!fit_same_resolution || refinement::is_refined(*this))
            return false;
        regrid();
        solve_current_space();
        return true;
    }

    /**
     * @brief Newton iterations of the current system; writes checkpoints
     * `<stage>_ckpt_<n>` (CHECKPOINT) and the converged solution, then
     * releases the system. Collective.
     * @throws Collective_error if the residual is not finite or the
     * iterations exceed MAX_ITER (check_max_iter_exceeded)
     */
    void do_newton() override {
        bool endloop = false;
        int ite = 1;
        double conv = std::nan("1");
        if (rank == 0)
            print_diagnostics(ite - 1, conv);

        while (!endloop) {
            endloop = newton_step(*syst,
                                  bconfig->seq_setting(FUKA_Config::PREC),
                                  conv);

            update_config_quantities();
            post_newton_step();

            std::stringstream ss;
            ss << stagename << "_ckpt_" << ite - 1;
            bconfig->set_filename(ss.str());
            if (rank == 0) {
                print_diagnostics(ite, conv);
                std::cout << std::endl;
                if (bconfig->control(FUKA_Config::CHECKPOINT))
                    checkpoint();
            }

            // the domain extents may have changed
            update_coordinate_fields();

            ite++;
            check_max_iter_exceeded(
                *bconfig,
                ite,
                conv,
                [&] { return converged_filename("termination_chkpt"); },
                [&] { checkpoint(); });
        }

        bconfig->set_filename(converged_name.empty()
                                  ? converged_filename(stagename)
                                  : converged_name);
        if (rank == 0)
            checkpoint();
        // rank 0 moved its config to the output directory while saving
        bconfig->set_outputdir(outputdir);
        syst.reset(nullptr);
        MPI_Barrier(MPI_COMM_WORLD);
    }

    /**
     * @brief Write the current solution regridded to `target` (its
     * resolution and domain settings) as `target`'s file: a refined space
     * keeps its domains (write_raised_layout), a uniform one is rebuilt
     * (write_uniform_regrid). Called on rank 0 only; the solver itself is
     * unchanged, so its state can still be kept (e.g. in a Solution_snapshot)
     * before the regridded file is loaded.
     *
     * @param target config of the regridded solution, filename and outputdir
     * set
     */
    void write_regridded_solution(base_config_t& target) const {
        if (refinement::is_refined(*this))
            write_raised_layout(target);
        else
            write_uniform_regrid(target);
    }

    /**
     * @brief Load the solution written by write_regridded_solution on every
     * rank.
     * @param filename name of the solution in the output directory
     */
    void load_regridded_solution(std::string const& filename) {
        bconfig->set_outputdir(outputdir);
        bconfig->set_filename(filename);
        bconfig->open_config();
        reload();
    }

    /**
     * @brief Regrid to the resolution in the config: rank 0 writes
     * `filename`, then every rank loads it. Collective.
     * @param filename name of the regridded solution
     * @throws Collective_error on every rank if rank 0 could not write the
     * regridded solution (its message names the cause)
     */
    void regrid_to(std::string const& filename) {
        base_config_t target{*bconfig};
        target.set_outputdir(outputdir);
        target.set_filename(filename);
        run_on_root("regrid to " + filename,
                    [&] { write_regridded_solution(target); });
        load_regridded_solution(filename);
    }

    /// Rebuild the support containers after the space or fields were
    /// replaced from outside, e.g. by Solution_snapshot::restore.
    void rebuild_support_containers() {
        reset_support_containers();
        ndom = space->get_nbr_domains();
        initialize_support_containers();
    }
};

/** @}*/
}  // namespace Kadath::FUKA_Solvers
