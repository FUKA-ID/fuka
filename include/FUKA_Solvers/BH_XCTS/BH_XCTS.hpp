/**
 * @file BH_XCTS.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Isolated black hole in the XCTS formulation (conformally flat,
 * maximal slicing), excised with apparent-horizon boundary conditions.
 *
 * Equations: arXiv:2103.09911 (FUKA) and arXiv:0805.4192.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "FUKA_Solvers/FUKA_XCTS_Solver_base.hpp"
#include "FUKA_Solvers/utilities/refinement/sampled_constraints.hpp"
#include "FUKA_Solvers/utilities/refinement/spherical_layout.hpp"
#include "FUKA_Solvers/utilities/sequences/parameter_sequence.hpp"
#include "kadath_adapted_bh.hpp"
#include "utilities/BH_XCTS_setup.hpp"

/**
 * \addtogroup BH_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

/**
 * @brief Space, solution fields (conformal factor, lapse, shift), I/O, regrid
 * and diagnostics shared by the BH stages.
 */
struct BH_XCTS_base
    : public FUKA_XCTS_Solver_base<
          Space_adapted_bh,
          FUKA_Config::kadath_config_boost<FUKA_Config::BCO_BH_INFO>> {
    using solver_base_t = FUKA_XCTS_Solver_base<
        Space_adapted_bh,
        FUKA_Config::kadath_config_boost<FUKA_Config::BCO_BH_INFO>>;
    using typename solver_base_t::res_seq_t;

    // Solution
    ptr_data_member(Scalar, conformal_factor, unique);
    ptr_data_member(Scalar, lapse, unique);
    ptr_data_member(Vector, shift, unique);

   protected:
    /// First domain with solution fields (the horizon shell).
    static constexpr int first_solved_dom = BH_XCTS_detail::nucleus + 2;

    /// Horizon and asymptotic quantities of the current system.
    struct Diagnostics {
        double r;     ///< coordinate radius of the excision surface
        double Madm;  ///< ADM mass
        double Mk;    ///< Komar mass
        double Mirr;  ///< irreducible mass
        double S;     ///< quasi-local spin
        double Mch;   ///< Christodoulou mass
    };

    /// Diagnostics of the current system (after setup_syst).
    [[nodiscard]] Diagnostics diagnostics() const;

    /**
     * @brief Load the solution of `config_` and build its support fields.
     *
     * @param config_ config of the solution to load (owned by the caller)
     * @param res_ resolution sequence
     * @param outputdir_ output directory
     * @param rank_ MPI rank
     * @throws std::runtime_error if the solution file cannot be opened
     */
    BH_XCTS_base(base_config_t* config_,
                 res_seq_t const& res_,
                 std::string const& outputdir_,
                 int const rank_);

    void initialize_support_containers() override;
    void save_solution_to_file() const override;
    /// @throws std::runtime_error if the solution file cannot be opened
    void load_solution_from_file() override;
    void update_config_quantities() override;
    void print_diagnostics(const int ite, const double conv) const override;
    void write_uniform_regrid(base_config_t& target) const override;

    /// Definitions of the spin integrand and of the constraint equations.
    void add_constraint_definitions();
    /**
     * @brief Constraint equations, boundary conditions at infinity and on the
     * excision surface, horizon mass and spin fixing.
     *
     * @param lapse_bc lapse condition on the excision surface
     * @param shift_inf_bc shift condition at infinity
     * @param shift_bh_bc shift condition on the excision surface
     */
    void add_equations(std::string const& lapse_bc,
                       std::string const& shift_inf_bc,
                       std::string const& shift_bh_bc);

   public:
    /// Members a revert needs (Solution_snapshot).
    static constexpr auto snapshot_members() {
        return std::make_tuple(&BH_XCTS_base::space,
                               &BH_XCTS_base::bconfig,
                               &BH_XCTS_base::conformal_factor,
                               &BH_XCTS_base::lapse,
                               &BH_XCTS_base::shift);
    }

    /// `BH_<stage>.<MCH>.<CHI>.s<NSHELLS>.r<BCO_RES>`
    std::string converged_filename(const std::string stage) const override;
    void syst_init() override;
    void reset_all_ptrs() override;
    bool increment_resolution() override;
    /// @throws std::invalid_argument if BCO_RES is not admissible for FFTW3
    void regrid() override;

    // Solution-driven refinement (refinement::refine_solution)
    [[nodiscard]] refinement::Spherical_layout layout_of_space() const override;

    /// Measured and splittable domains: from the horizon shell on.
    [[nodiscard]] refinement::Spherical_domains refinement_domains()
        const override {
        return {first_solved_dom, first_solved_dom};
    }

    /// Conformal factor, lapse and shift components.
    [[nodiscard]] std::vector<Scalar const*> refinement_fields() const override;

    /// The nucleus and the outer homothetic shell (inside the horizon).
    [[nodiscard]] std::vector<int> excised_domains() const override {
        std::vector<int> v;
        for (int d = BH_XCTS_detail::nucleus; d < first_solved_dom; ++d)
            v.push_back(d);
        return v;
    }

    /// Scale group of each refinement field: the shift components share one.
    [[nodiscard]] std::vector<int> refinement_scale_groups() const override {
        return {0, 1, 2, 2, 2};
    }

    void write_layout_solution(
        base_config_t& target,
        refinement::Spherical_layout const& layout) const override;

    /// Global quantities of the current system (after setup_syst).
    [[nodiscard]] std::vector<std::pair<std::string, double>>
    refinement_globals() const override;
};

/**
 * @brief Stationary BH stages, selected with set_solver_stage() and
 * set_stagename() before solve(): TOTAL (fixed lapse on the horizon),
 * TOTAL_BC (von Neumann lapse condition) and LINBOOST (TOTAL_BC with the
 * linear boost BVELX, BVELY of the shift at infinity).
 *
 * TOTAL_BC is the default stage. TOTAL runs before it when `total on` is set
 * in the stages of the BH config, LINBOOST after it when `linboost on` is set
 * (BH_XCTS_driver).
 */
struct BH_XCTS : public BH_XCTS_base {
    /**
     * @brief Load the solution of `config_`; stage TOTAL_BC.
     *
     * @param config_ config of the solution to load (owned by the caller)
     * @param res_ resolution sequence
     * @param outputdir_ output directory
     * @param rank_ MPI rank
     * @throws std::runtime_error if the solution file cannot be opened
     */
    BH_XCTS(base_config_t* config_,
            res_seq_t const& res_,
            std::string const& outputdir_,
            int const rank_);

    /// @throws std::invalid_argument if the solver stage is not TOTAL,
    /// TOTAL_BC or LINBOOST
    void setup_syst() override;
};

/** @}*/
}  // namespace Kadath::FUKA_Solvers

#include "BH_XCTS_imp.cpp"
#include "stages/BH_XCTS_stages.cpp"
#include "utilities/BH_XCTS_refinement.cpp"
#include "utilities/BH_XCTS_regrid.cpp"
