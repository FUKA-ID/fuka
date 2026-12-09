/**
 * @file BHNS_XCTS_diagnostics.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief BHNS_XCTS diagnostics: ADM quantities at infinity, the star's and
 * the hole's quantities.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <iostream>
#include <string>

namespace Kadath::FUKA_Solvers {

inline BHNS_XCTS_base::Diagnostics BHNS_XCTS_base::diagnostics() const {
    auto const [ns, bh] = refinement::companions(*space);
    return {asymptotic_diagnostics(),
            star_diagnostics(ns, "intS1"),
            hole_diagnostics(bh, "intS2", OUTER_BC)};
}

inline void BHNS_XCTS_base::print_diagnostics(const int ite,
                                              const double conv) const {
    auto const d = diagnostics();
    std::ios_base::fmtflags f(std::cout.flags());
    print_binary_diagnostics(ite, conv, d.asymptotic);
    print_star_diagnostics("NS", d.star, FUKA_Config::NODES::BCO1);
    print_hole_diagnostics("BH", d.hole, FUKA_Config::NODES::BCO2);
    std::cout.flags(f);
    std::cout << std::string(42, '=') << std::endl;
}

}  // namespace Kadath::FUKA_Solvers
