/**
 * @file NS_XCTS.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Isolated neutron stars in the XCTS formulation: non-rotating,
 * uniformly and differentially rotating stages.
 *
 * Equations: arXiv:2103.09911 (FUKA).
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <array>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "codes_utilities.hpp"
#include "kadath.hpp"
#include "kadath_adapted.hpp"

#include "Configurator/config_bco.hpp"
#include "EOS/EOS.hh"
#include "FUKA_Solvers/FUKA_XCTS_Solver_base.hpp"
#include "FUKA_Solvers/utilities/refinement/sampled_constraints.hpp"
#include "FUKA_Solvers/utilities/refinement/spherical_layout.hpp"
#include "FUKA_Solvers/utilities/sequences/ns_sequence.hpp"
#include "FUKA_Solvers/utilities/sequences/parameter_sequence.hpp"
#include "bco_utilities.hpp"
#include "coord_fields.hpp"

/**
 * \addtogroup NS_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

/**
 * @brief Space, solution fields (conformal factor, lapse, shift,
 * log-enthalpy and, for differential rotation, the angular velocity field),
 * the mass / spin sequence, I/O, regrid, diagnostics and refinement hooks
 * shared by the NS stages. The stellar surface is the outer boundary of
 * domain 1 (the matter domains are 0 and 1).
 */
struct NS_XCTS_base
    : public FUKA_XCTS_Solver_base<
          Space_spheric_adapted,
          FUKA_Config::kadath_config_boost<FUKA_Config::BCO_NS_INFO>> {
    using solver_base_t = FUKA_XCTS_Solver_base<
        Space_spheric_adapted,
        FUKA_Config::kadath_config_boost<FUKA_Config::BCO_NS_INFO>>;
    using res_t = Parameter_sequence<FUKA_Config::BCO_PARAMS>;

    /// Mass and spin sequence (or fixing values) of the star.
    ptr_data_member(ns_sequence const, seq, unique);

    // Solution
    ptr_data_member(Scalar, conformal_factor, unique);
    ptr_data_member(Scalar, lapse, unique);
    ptr_data_member(Vector, shift, unique);
    ptr_data_member(Scalar, logh, unique);
    /// Angular velocity field (differential rotation only).
    ptr_data_member(Scalar, diff_omega, unique);

   protected:
    /// Last domain holding matter; its outer boundary is the stellar surface.
    static constexpr int surface_dom = 1;

    /// Global quantities of the current system.
    struct Diagnostics {
        double Mb;       ///< baryonic mass
        double Madm;     ///< ADM mass
        double Madm_ql;  ///< ADM mass from the radial derivative of P
        double Mk;       ///< Komar mass
        double rmin;     ///< smallest coordinate radius of the surface
        double rmax;     ///< largest coordinate radius of the surface
    };

    /// Diagnostics of the current system (after setup_syst).
    [[nodiscard]] Diagnostics diagnostics() const;

    /// ADM angular momentum of the current system (rotating stages, after
    /// setup_syst).
    [[nodiscard]] double adm_angular_momentum() const;

    /**
     * @brief Print the diagnostics common to every stage.
     * @param ite Newton iteration
     * @param conv error of the iteration
     * @param d diagnostics of the current system
     */
    void print_common_diagnostics(int const ite,
                                  double const conv,
                                  Diagnostics const& d) const;

    /// Matter fields in file order: log-enthalpy, then the angular velocity
    /// field if any.
    [[nodiscard]] std::vector<Scalar const*> matter_fields() const;

    /// Every solution field in file order: refinement_fields, then the
    /// angular velocity field if any.
    [[nodiscard]] std::vector<Scalar const*> solution_fields() const;

    /**
     * @param config_ config of the solution (owned by the caller)
     * @param seq_ mass and spin sequence
     * @param res_ resolution sequence
     * @param outputdir_ output directory
     * @param rank_ MPI rank
     */
    NS_XCTS_base(base_config_t* config_,
                 ns_sequence const& seq_,
                 res_t const& res_,
                 std::string const& outputdir_,
                 int const rank_);

    void save_solution_to_file() const override;
    /// @throws std::runtime_error if the solution file cannot be opened
    void load_solution_from_file() override;
    void initialize_support_containers() override;
    void write_uniform_regrid(base_config_t& target) const override;

    /// EOS of the stage (eos_density_pressure<eos_t>) for the sampled
    /// constraints.
    [[nodiscard]] virtual eos_function_t constraint_eos_function() const = 0;

   public:
    /// Members a revert needs (Solution_snapshot).
    static constexpr auto snapshot_members() {
        return std::make_tuple(&NS_XCTS_base::space,
                               &NS_XCTS_base::bconfig,
                               &NS_XCTS_base::conformal_factor,
                               &NS_XCTS_base::lapse,
                               &NS_XCTS_base::shift,
                               &NS_XCTS_base::logh,
                               &NS_XCTS_base::diff_omega);
    }

    void reset_all_ptrs() override;
    bool increment_resolution() override;
    /// Step the sequence parameter (last stage only).
    /// @return whether there is another element
    bool increment_seq();
    /// @throws std::invalid_argument if BCO_RES is not admissible for FFTW3
    void regrid() override;

    // Solution-driven refinement (refinement::refine_solution)
    /// Layout of the space; the stellar surface radius is its maximum.
    [[nodiscard]] refinement::Spherical_layout layout_of_space() const override;

    /// All domains are measured; shells from the inner adapted one on may
    /// be split; the nucleus keeps the adapted pair's angular orders.
    [[nodiscard]] refinement::Spherical_domains refinement_domains()
        const override {
        return {0, 2, -1, true};
    }

    /// Conformal factor, lapse, shift components and log-enthalpy (the
    /// matter field is measured too: an unresolved surface region would
    /// otherwise feed Gibbs oscillations into the solution).
    [[nodiscard]] std::vector<Scalar const*> refinement_fields() const override;

    /// Scale group of each refinement field: the shift components share one.
    [[nodiscard]] std::vector<int> refinement_scale_groups() const override {
        return {0, 1, 2, 2, 2, 3};
    }

    /// None: a star has no excision surface.
    [[nodiscard]] std::vector<int> excised_domains() const override {
        return {};
    }

    /// The new adapted pair follows the current stellar surface.
    void write_layout_solution(
        base_config_t& target,
        refinement::Spherical_layout const& layout) const override;

    /// Matter of the sampled constraints: star domains 0 and 1, 4 pi G, the
    /// stage's EOS, no rotation (NOROT_BC), uniform Omega or the
    /// differential-rotation field.
    [[nodiscard]] refinement::Constraint_matter constraint_matter()
        const override;

    /// Global quantities of the current system (after setup_syst).
    [[nodiscard]] std::vector<std::pair<std::string, double>>
    refinement_globals() const override;
};

/**
 * @brief NOROT_BC stage: static, non-rotating star (TOV in XCTS form), mass
 * fixed by the sequence's mass parameter.
 * @tparam eos_t EOS type
 */
template <class eos_t>
struct NS_XCTS_NOROT : NS_XCTS_base {
    /**
     * @brief Load the solution of `config_`.
     * @param config_ config of the solution (owned by the caller)
     * @param seq_ mass sequence
     * @param res_ resolution sequence
     * @param outputdir_ output directory
     * @param rank_ MPI rank
     * @throws std::runtime_error if the solution file cannot be opened
     */
    NS_XCTS_NOROT(base_config_t* config_,
                  ns_sequence const& seq_,
                  res_t const& res_,
                  std::string const& outputdir_,
                  int const rank_);

    void syst_init() override;
    void setup_syst() override;
    /// `NS_NOROT_BC.<eos>.<mass key>.<mass>.0.s<NSHELLS>.r<BCO_RES>`
    std::string converged_filename(const std::string stage) const override;

   protected:
    void print_diagnostics(const int ite, const double conv) const override;
    void update_config_quantities() override;

    [[nodiscard]] eos_function_t constraint_eos_function() const override {
        return &eos_density_pressure<eos_t>;
    }
};

/**
 * @brief UNIFORM_ROT stage: uniformly rotating star, mass and spin fixed by
 * the sequence; a star without rotation is spun up in steps.
 * @tparam eos_t EOS type
 */
template <class eos_t>
struct NS_XCTS_UNIFORM_ROT : NS_XCTS_base {
    /// Spin-up sequence (null if none is needed).
    ptr_data_member(Parameter_sequence<FUKA_Config::BCO_PARAMS>,
                    spinup,
                    unique);

   public:
    /**
     * @brief Load the solution of `config_` and set up the spin-up.
     * @param config_ config of the solution (owned by the caller)
     * @param seq_ mass and spin sequence
     * @param res_ resolution sequence
     * @param outputdir_ output directory
     * @param rank_ MPI rank
     * @throws std::runtime_error if the solution file cannot be opened
     */
    NS_XCTS_UNIFORM_ROT(base_config_t* config_,
                        ns_sequence const& seq_,
                        res_t const& res_,
                        std::string const& outputdir_,
                        int const rank_);

    void syst_init() override;
    void setup_syst() override;
    /// Step the spin-up. @return whether there is another step
    bool increment_spin();
    /// `NS_UNIFORM_ROT.<eos>.<mass key>.<mass>.<spin key>.<spin>.
    /// s<NSHELLS>.r<BCO_RES>`
    std::string converged_filename(const std::string stage) const override;

   protected:
    void print_diagnostics(const int ite, const double conv) const override;
    void update_config_quantities() override;

    [[nodiscard]] eos_function_t constraint_eos_function() const override {
        return &eos_density_pressure<eos_t>;
    }

   private:
    void initialize_spinup();
};

/**
 * @brief DIFF_ROT stage: differentially rotating star (KEH law, A / R_eq and
 * R_pole / R_eq fixed), mass fixed by the sequence.
 * @tparam eos_t EOS type
 */
template <class eos_t>
struct NS_XCTS_DIFF_ROT : NS_XCTS_base {
    using diffparams_t =
        std::array<double, FUKA_Config::DIFFROT_PARAMS::NUM_DIFFROT_PARAMS>;
    /// Differential rotation parameters of the config.
    internal_variable(diffparams_t, diffrot_params);
    /// Constant field 1 (support of the KEH equations).
    ptr_data_member(Kadath::Scalar, ones, unique);
    /// Collocation point (0, 0, 0) of the nucleus: the centre of the star.
    ptr_data_member(Kadath::Index, pos_origin, unique);
    /// Collocation point on the stellar surface at the equator.
    ptr_data_member(Kadath::Index, pos_eq, unique);
    /// Collocation point on the stellar surface at the pole.
    ptr_data_member(Kadath::Index, pos_pole, unique);
    /// KEH parameter A (A / R_eq times the equatorial radius).
    internal_variable(double, diffA);
    /// Rotation law (lower case).
    internal_variable(std::string, law);

   public:
    /**
     * @brief Load the solution of `config_`.
     * @param config_ config of the solution (owned by the caller)
     * @param seq_ mass sequence
     * @param res_ resolution sequence
     * @param outputdir_ output directory
     * @param rank_ MPI rank
     * @throws std::runtime_error if the solution file cannot be opened
     */
    NS_XCTS_DIFF_ROT(base_config_t* config_,
                     ns_sequence const& seq_,
                     res_t const& res_,
                     std::string const& outputdir_,
                     int const rank_);

    void syst_init() override;
    void setup_syst() override;
    /// `NS_DIFF_ROT.<eos>.<law>.<mass key>.<mass>[.Ar.<A ratio>.Rr.<R
    /// ratio>].s<NSHELLS>.r<BCO_RES>`
    std::string converged_filename(const std::string stage) const override;
    void reset_all_ptrs() override;

   protected:
    void initialize_support_containers() override;
    void print_diagnostics(const int ite, const double conv) const override;
    void update_config_quantities() override;

    [[nodiscard]] eos_function_t constraint_eos_function() const override {
        return &eos_density_pressure<eos_t>;
    }

   private:
    void initialize_diffrot_params();
};

/** @}*/
}  // namespace Kadath::FUKA_Solvers

#include "NS_XCTS_imp.cpp"
#include "stages/NS_XCTS_DIFF_ROT.cpp"
#include "stages/NS_XCTS_NOROT.cpp"
#include "stages/NS_XCTS_UNIFORM_ROT.cpp"
#include "utilities/NS_XCTS_refinement.cpp"
#include "utilities/NS_XCTS_regrid.cpp"
