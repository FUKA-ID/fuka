/**
 * @file BNS_XCTS.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Binary neutron stars in the XCTS formulation (conformally flat,
 * maximal slicing), irrotational, spinning or corotating.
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
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "FUKA_Solvers/FUKA_XCTS_Binary_base.hpp"
#include "FUKA_Solvers/utilities/binary/binary_syst.hpp"
#include "kadath_bin_ns.hpp"

/**
 * \addtogroup BNS_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

/**
 * @brief Space, solution, I/O, diagnostics and the definitions shared by the
 * BNS stages (EOS independent).
 */
struct BNS_XCTS_base
    : public FUKA_XCTS_Binary_matter_base<Kadath::Space_bin_ns> {
    using binary_base_t = FUKA_XCTS_Binary_matter_base<Kadath::Space_bin_ns>;

   protected:
    /**
     * @param config_ config of the solution (owned by the caller)
     * @param res_ resolution sequence (BIN_RES)
     * @param outputdir_ output directory
     * @param rank_ MPI rank
     */
    BNS_XCTS_base(base_config_t* config_,
                  bin_res_seq_t const& res_,
                  std::string const& outputdir_,
                  int const rank_);

    /// Reads the stars' surfaces from the file unless NEW_ID.
    std::unique_ptr<base_space_t> read_space(FILE* ff) const override;

    /**
     * @brief Dimensionless spins of the stars, normalized by their ADM masses
     * at infinite separation, on the spheres just outside them (unless their
     * spin frequency is fixed).
     */
    void add_star_spin_equations();

   public:
    void syst_init() override;

    /// Quantities of the current system: asymptotic ones and the stars'.
    struct Diagnostics {
        Asymptotic_diagnostics asymptotic;     ///< ADM quantities at infinity
        std::array<Star_diagnostics, 2> star;  ///< star 1, star 2
    };

    /// Diagnostics of the current system (after setup_syst).
    [[nodiscard]] Diagnostics diagnostics() const;

    /// Global quantities of the current system (after setup_syst).
    [[nodiscard]] std::vector<std::pair<std::string, double>>
    refinement_globals() const override;

    void print_diagnostics(const int ite, const double conv) const override;
};

/**
 * @brief BNS stages: hydro rescaling (PRE, TOTAL_BC, HEADON, ECC_RED) and
 * hydrostatic equilibrium (TOTAL).
 * @tparam eos_t EOS type
 */
template <class eos_t>
struct BNS_XCTS : public BNS_XCTS_base {
    /**
     * @brief Load the solution of `config_`, build its support fields and
     * the EOS.
     * @param config_ config of the solution to load (owned by the caller)
     * @param res_ resolution sequence (BIN_RES)
     * @param outputdir_ output directory
     * @param rank_ MPI rank
     * @throws std::runtime_error if the solution file cannot be opened
     */
    BNS_XCTS(base_config_t* config_,
             bin_res_seq_t const& res_,
             std::string const& outputdir_,
             int const rank_)
        : BNS_XCTS_base(config_, res_, outputdir_, rank_) {
        reload();
        initialize_EOS(*this, FUKA_Config::NODES::BCO1);
    }

    void setup_syst() override {
        if (solver_stage == FUKA_Config::STAGES::TOTAL)
            setup_hydrostatic_equilibrium_syst();
        else
            setup_hydro_rescaling_syst();
    }

   protected:
    /// HEADON (no hydrostatic stage before it): the stars' radii, central
    /// enthalpy and density, and quasi-local masses follow the solution.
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

#include "BNS_XCTS_imp.cpp"

#include "stages/BNS_XCTS_hydro_rescaling.cpp"
#include "stages/BNS_XCTS_hydrostatic_equilibrium.cpp"

#include "utilities/BNS_XCTS_diagnostics.cpp"
#include "utilities/BNS_XCTS_refinement.cpp"
