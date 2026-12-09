/**
 * @file BBH_XCTS_refinement.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief BBH_XCTS hooks of the solution-driven refinement (the others are
 * shared by the binaries in FUKA_XCTS_Binary_base).
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <string>
#include <utility>
#include <vector>

namespace Kadath::FUKA_Solvers {

inline std::vector<std::pair<std::string, double>>
BBH_XCTS::refinement_globals() const {
    auto const d = diagnostics();
    auto g = binary_globals(d.asymptotic);
    add_hole_globals(g, "BH1", d.hole[0], FUKA_Config::NODES::BCO1);
    add_hole_globals(g, "BH2", d.hole[1], FUKA_Config::NODES::BCO2);
    return g;
}

}  // namespace Kadath::FUKA_Solvers
