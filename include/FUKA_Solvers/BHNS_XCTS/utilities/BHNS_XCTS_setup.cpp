/**
 * @file BHNS_XCTS_setup.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief New BHNS setup (BHNS_XCTS_setup.hpp).
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <mpi.h>
#include <array>
#include <string>

#include "EOS/FUKA_EOS_Utilities.hh"
#include "FUKA_Solvers/utilities/binary/binary_setup.hpp"
#include "FUKA_Solvers/utilities/config/config_utils.hpp"
#include "FUKA_Solvers/utilities/drivers/solve_BH_for_binary.hpp"
#include "FUKA_Solvers/utilities/drivers/solve_NS_for_binary.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"
#include "kadath_bhns.hpp"

namespace Kadath::FUKA_Solvers {

template <class config_t>
void BHNS_XCTS_setup_bin_config(config_t& bconfig) {
    setup_binary_config(bconfig,
                        bconfig(FUKA_Config::BCO_PARAMS::MADM,
                                FUKA_Config::NODES::BCO1),
                        bconfig(FUKA_Config::BCO_PARAMS::MCH,
                                FUKA_Config::NODES::BCO2));
}

template <class config_t>
void BHNS_XCTS_setup_space(config_t& bconfig) {
    std::array<std::string, 2> const filenames{
        solve_NS_for_binary(bconfig, FUKA_Config::NODES::BCO1),
        solve_BH_for_binary(bconfig, FUKA_Config::NODES::BCO2)};
    run_on_root("BHNS initial guess",
                [&] { BHNS_XCTS_superimposed_import(bconfig, filenames); });
    bconfig.open_config();
}

namespace BHNS_XCTS_detail {
/// Superposed initial guess of a star with EOS eos_t and a hole (EOS
/// dispatch).
template <class eos_t>
struct superimpose {
    void operator()(
        FUKA_Config::kadath_config_boost<FUKA_Config::BCO_NS_INFO>& nsconfig,
        FUKA_Config::kadath_config_boost<FUKA_Config::BCO_BH_INFO>& bhconfig,
        FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig) {
        binary_setup::Isolated_NS<eos_t> ns(nsconfig);
        binary_setup::Isolated_BH bh(bhconfig);
        binary_setup::write_superposed_guess<Space_bhns>(bconfig, ns, bh);
    }
};
}  // namespace BHNS_XCTS_detail

inline void BHNS_XCTS_superimposed_import(
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig,
    std::array<std::string, 2> const& co_filenames) {
    FUKA_Config::kadath_config_boost<FUKA_Config::BCO_NS_INFO> nsconfig(
        co_filenames[0]);
    FUKA_Config::kadath_config_boost<FUKA_Config::BCO_BH_INFO> bhconfig(
        co_filenames[1]);
    std::string const eos_type =
        nsconfig.eos<std::string>(FUKA_Config::EOS_PARAMS::EOSTYPE);
    FUKA_EOS::EOS_Function_Dispatcher::dispatch<BHNS_XCTS_detail::superimpose>(
        bconfig,
        eos_type,
        nsconfig,
        bhconfig,
        bconfig);
}

}  // namespace Kadath::FUKA_Solvers
