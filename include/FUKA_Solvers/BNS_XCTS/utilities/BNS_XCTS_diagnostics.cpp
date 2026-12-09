/**
 * @file BNS_XCTS_diagnostics.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief BNS_XCTS diagnostics: ADM quantities at infinity and the stars'
 * quantities.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <iostream>
#include <string>

namespace Kadath::FUKA_Solvers {

inline BNS_XCTS_base::Diagnostics BNS_XCTS_base::diagnostics() const {
    auto const [ns1, ns2] = refinement::companions(*space);
    return {asymptotic_diagnostics(),
            {star_diagnostics(ns1, "intS1"), star_diagnostics(ns2, "intS2")}};
}

inline void BNS_XCTS_base::print_diagnostics(const int ite,
                                             const double conv) const {
    auto const d = diagnostics();
    std::ios_base::fmtflags f(std::cout.flags());
    print_binary_diagnostics(ite, conv, d.asymptotic);
    print_star_diagnostics("NS1", d.star[0], FUKA_Config::NODES::BCO1);
    print_star_diagnostics("NS2", d.star[1], FUKA_Config::NODES::BCO2);
    std::cout.flags(f);
    std::cout << std::string(42, '=') << std::endl;
}

}  // namespace Kadath::FUKA_Solvers
