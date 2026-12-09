/**
 * @file BBH_XCTS_diagnostics.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief BBH_XCTS diagnostics: ADM quantities at infinity and the holes'
 * horizon quantities.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <iostream>
#include <string>

namespace Kadath::FUKA_Solvers {

inline BBH_XCTS::Diagnostics BBH_XCTS::diagnostics() const {
    auto const [c1, c2] = refinement::companions(*space);
    return {asymptotic_diagnostics(),
            {hole_diagnostics(c1, "intSm", INNER_BC),
             hole_diagnostics(c2, "intSp", INNER_BC)}};
}

inline void BBH_XCTS::print_diagnostics(const int ite,
                                        const double conv) const {
    auto const d = diagnostics();
    std::ios_base::fmtflags f(std::cout.flags());
    print_binary_diagnostics(ite, conv, d.asymptotic);
    print_hole_diagnostics("BH1", d.hole[0], FUKA_Config::NODES::BCO1);
    print_hole_diagnostics("BH2", d.hole[1], FUKA_Config::NODES::BCO2);
    std::cout.flags(f);
    std::cout << std::string(42, '=') << std::endl;
}

}  // namespace Kadath::FUKA_Solvers
