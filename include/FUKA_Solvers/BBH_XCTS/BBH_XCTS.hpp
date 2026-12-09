/**
 * @file BBH_XCTS.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Binary black holes in the XCTS formulation (conformally flat,
 * maximal slicing), both holes excised with apparent-horizon boundary
 * conditions.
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
#include "kadath_bin_bh.hpp"

/**
 * \addtogroup BBH_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

/**
 * @brief BBH solver: TOTAL_BC (quasi-equilibrium, first at a fixed orbital
 * frequency for a new setup) and ECC_RED (fixed orbital frequency and radial
 * velocity), both with vanishing ADM linear momentum.
 */
struct BBH_XCTS : public FUKA_XCTS_Binary_base<Kadath::Space_bin_bh> {
    using binary_base_t = FUKA_XCTS_Binary_base<Kadath::Space_bin_bh>;

    /**
     * @brief Load the solution of `config_` and build its support fields.
     * @param config_ config of the solution to load (owned by the caller)
     * @param res_ resolution sequence (BIN_RES)
     * @param outputdir_ output directory
     * @param rank_ MPI rank
     * @throws std::runtime_error if the solution file cannot be opened
     */
    BBH_XCTS(base_config_t* config_,
             bin_res_seq_t const& res_,
             std::string const& outputdir_,
             int const rank_);

   protected:
    /// With a fixed spin frequency (or corotation), the Christodoulou mass of
    /// a hole follows from the solution.
    void update_config_quantities() override;

   public:
    void syst_init() override;
    void setup_syst() override;

    /// Quantities of the current system: asymptotic ones and the holes'.
    struct Diagnostics {
        Asymptotic_diagnostics asymptotic;     ///< ADM quantities at infinity
        std::array<Hole_diagnostics, 2> hole;  ///< hole 1, hole 2
    };

    /// Diagnostics of the current system (after setup_syst).
    [[nodiscard]] Diagnostics diagnostics() const;

    /// Global quantities of the current system (after setup_syst).
    [[nodiscard]] std::vector<std::pair<std::string, double>>
    refinement_globals() const override;

    void print_diagnostics(const int ite, const double conv) const override;
};

/** @}*/
}  // namespace Kadath::FUKA_Solvers

#include "BBH_XCTS_imp.cpp"

#include "stages/BBH_XCTS_stages.cpp"

#include "utilities/BBH_XCTS_diagnostics.cpp"
#include "utilities/BBH_XCTS_refinement.cpp"
