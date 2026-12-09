/**
 * @file BBH_XCTS_setup.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief New BBH setup (BBH_XCTS_setup.hpp).
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <mpi.h>
#include <array>
#include <string>

#include "FUKA_Solvers/utilities/binary/binary_setup.hpp"
#include "FUKA_Solvers/utilities/config/config_utils.hpp"
#include "FUKA_Solvers/utilities/drivers/solve_BH_for_binary.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"
#include "kadath_bin_bh.hpp"

namespace Kadath::FUKA_Solvers {

template <class config_t>
void BBH_XCTS_setup_bin_config(config_t& bconfig) {
    setup_binary_config(bconfig,
                        bconfig(FUKA_Config::BCO_PARAMS::MCH,
                                FUKA_Config::NODES::BCO1),
                        bconfig(FUKA_Config::BCO_PARAMS::MCH,
                                FUKA_Config::NODES::BCO2));
}

template <class config_t>
void BBH_XCTS_setup_space(config_t& bconfig) {
    std::array<std::string, 2> const filenames{
        solve_BH_for_binary(bconfig, FUKA_Config::NODES::BCO1),
        solve_BH_for_binary(bconfig, FUKA_Config::NODES::BCO2)};
    run_on_root("BBH initial guess",
                [&] { BBH_XCTS_superimposed_import(bconfig, filenames); });
    bconfig.open_config();
}

inline void BBH_XCTS_superimposed_import(
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig,
    std::array<std::string, 2> const& co_filenames) {
    FUKA_Config::kadath_config_boost<FUKA_Config::BCO_BH_INFO> bh1config(
        co_filenames[0]);
    FUKA_Config::kadath_config_boost<FUKA_Config::BCO_BH_INFO> bh2config(
        co_filenames[1]);
    binary_setup::Isolated_BH bh1(bh1config);
    binary_setup::Isolated_BH bh2(bh2config);
    binary_setup::write_superposed_guess<Space_bin_bh>(bconfig, bh1, bh2);
}

}  // namespace Kadath::FUKA_Solvers
