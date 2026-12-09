/**
 * @file BHNS_XCTS.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Black hole - neutron star binaries in the XCTS formulation
 * (conformally flat, maximal slicing), the hole excised with apparent-horizon
 * boundary conditions.
 * @date 2026-12-08
 *
 * Equations: arXiv:2103.09911 (FUKA).
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <array>
#include <string>
#include <utility>
#include <vector>

#include "FUKA_Solvers/FUKA_XCTS_Binary_base.hpp"
#include "FUKA_Solvers/utilities/binary/binary_syst.hpp"
#include "kadath_bhns.hpp"

/**
 * \addtogroup BHNS_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

/**
 * @brief Space, solution, I/O, diagnostics and the equations shared by the
 * BHNS stages (EOS independent). The neutron star is companion 1, the black
 * hole companion 2.
 */
struct BHNS_XCTS_base
    : public FUKA_XCTS_Binary_matter_base<Kadath::Space_bhns> {
    using binary_base_t = FUKA_XCTS_Binary_matter_base<Kadath::Space_bhns>;

   protected:
    /// Central log enthalpy (hydrostatic stage variable).
    internal_variable(double, loghc);

    /**
     * @param config_ config of the solution (owned by the caller)
     * @param res_ resolution sequence (BIN_RES)
     * @param outputdir_ output directory
     * @param rank_ MPI rank
     */
    BHNS_XCTS_base(base_config_t* config_,
                   bin_res_seq_t const& res_,
                   std::string const& outputdir_,
                   int const rank_);

    /**
     * @brief Config values that follow the solution: for a corotating binary
     * the star's ADM mass at infinite separation (not known: the quasi-local
     * mass replaces it); for a corotating hole or one with a fixed spin
     * frequency (FIXED_BCOMEGA) its Christodoulou mass (bco_utils::syst_mch,
     * on the horizon).
     */
    void update_config_quantities() override;

    /// Stellar spin and horizon shift conditions.
    void add_spin_equations();
    /**
     * @brief Apparent-horizon conditions (von Neumann lapse), horizon area
     * fixed by the irreducible mass, and the excised domains.
     */
    void add_horizon_equations();

   public:
    void syst_init() override;

    /// Quantities of the current system: asymptotic ones, the star's and the
    /// hole's.
    struct Diagnostics {
        Asymptotic_diagnostics asymptotic;  ///< ADM quantities at infinity
        Star_diagnostics star;              ///< the star (companion 1)
        Hole_diagnostics hole;              ///< the hole (companion 2)
    };

    /// Diagnostics of the current system (after setup_syst).
    [[nodiscard]] Diagnostics diagnostics() const;

    /// Global quantities of the current system (after setup_syst).
    [[nodiscard]] std::vector<std::pair<std::string, double>>
    refinement_globals() const override;

    void print_diagnostics(const int ite, const double conv) const override;
};

/**
 * @brief BHNS stages, dispatched on the stage and FIXED_GOMEGA:
 * hydro rescaling (TOTAL_BC with FIXED_GOMEGA, ECC_RED) and hydrostatic
 * equilibrium (TOTAL_BC).
 * @tparam eos_t EOS type
 */
template <class eos_t>
struct BHNS_XCTS : public BHNS_XCTS_base {
    /**
     * @brief Load the solution of `config_`, build its support fields and
     * the EOS.
     * @param config_ config of the solution to load (owned by the caller)
     * @param res_ resolution sequence (BIN_RES)
     * @param outputdir_ output directory
     * @param rank_ MPI rank
     * @throws std::runtime_error if the solution file cannot be opened
     */
    BHNS_XCTS(base_config_t* config_,
              bin_res_seq_t const& res_,
              std::string const& outputdir_,
              int const rank_)
        : BHNS_XCTS_base(config_, res_, outputdir_, rank_) {
        reload();
        initialize_EOS(*this, FUKA_Config::NODES::BCO1);
    }

    void setup_syst() override {
        if (solver_stage == FUKA_Config::STAGES::ECC_RED ||
            bconfig->control(FUKA_Config::CONTROLS::FIXED_GOMEGA))
            setup_hydro_rescaling_syst();
        else
            setup_hydrostatic_equilibrium_syst();
    }

   protected:
    /// BHNS_XCTS_base::update_config_quantities, then the star's central
    /// enthalpy and density (update_central_quantities).
    void update_config_quantities() override;

    [[nodiscard]] eos_function_t constraint_eos_function() const override {
        return &eos_density_pressure<eos_t>;
    }

   private:
    void setup_hydro_rescaling_syst();
    void setup_hydrostatic_equilibrium_syst();
};

/** @}*/
}  // namespace Kadath::FUKA_Solvers

#include "BHNS_XCTS_imp.cpp"

#include "stages/BHNS_XCTS_hydro_rescaling.cpp"
#include "stages/BHNS_XCTS_hydrostatic_equilibrium.cpp"

#include "utilities/BHNS_XCTS_diagnostics.cpp"
#include "utilities/BHNS_XCTS_refinement.cpp"
