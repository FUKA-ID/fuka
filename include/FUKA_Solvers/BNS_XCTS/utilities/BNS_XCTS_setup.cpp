/**
 * @file BNS_XCTS_setup.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief New BNS setup (BNS_XCTS_setup.hpp).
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
#include "FUKA_Solvers/utilities/drivers/solve_NS_for_binary.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"
#include "kadath_bin_ns.hpp"

namespace Kadath::FUKA_Solvers {

template <class config_t>
void BNS_XCTS_setup_bin_config(config_t& bconfig) {
    setup_binary_config(bconfig,
                        bconfig(FUKA_Config::BCO_PARAMS::MADM,
                                FUKA_Config::NODES::BCO1),
                        bconfig(FUKA_Config::BCO_PARAMS::MADM,
                                FUKA_Config::NODES::BCO2));
}

template <class config_t>
void BNS_XCTS_setup_space(config_t& bconfig) {
    std::array<std::string, 2> const filenames{
        solve_NS_for_binary(bconfig, FUKA_Config::NODES::BCO1),
        solve_NS_for_binary(bconfig, FUKA_Config::NODES::BCO2)};
    run_on_root("BNS initial guess",
                [&] { BNS_XCTS_superimposed_import(bconfig, filenames); });
    bconfig.open_config();
}

namespace BNS_XCTS_detail {
/// Superposed initial guess of two stars with EOS eos_t (EOS dispatch).
template <class eos_t>
struct superimpose {
    void operator()(
        FUKA_Config::kadath_config_boost<FUKA_Config::BCO_NS_INFO>& ns1config,
        FUKA_Config::kadath_config_boost<FUKA_Config::BCO_NS_INFO>& ns2config,
        FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig) {
        binary_setup::Isolated_NS<eos_t> ns1(ns1config);
        binary_setup::Isolated_NS<eos_t> ns2(ns2config);
        binary_setup::write_superposed_guess<Space_bin_ns>(bconfig, ns1, ns2);
    }
};
}  // namespace BNS_XCTS_detail

inline void BNS_XCTS_superimposed_import(
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig,
    std::array<std::string, 2> const& co_filenames) {
    FUKA_Config::kadath_config_boost<FUKA_Config::BCO_NS_INFO> ns1config(
        co_filenames[0]);
    FUKA_Config::kadath_config_boost<FUKA_Config::BCO_NS_INFO> ns2config(
        co_filenames[1]);
    // the preconditioning stage starts an inspiral from the initial guess
    bconfig.set_stage(FUKA_Config::STAGES::PRE) =
        !bconfig.set_stage(FUKA_Config::STAGES::HEADON);
    std::string const eos_type =
        ns1config.eos<std::string>(FUKA_Config::EOS_PARAMS::EOSTYPE);
    FUKA_EOS::EOS_Function_Dispatcher::dispatch<BNS_XCTS_detail::superimpose>(
        bconfig,
        eos_type,
        ns1config,
        ns2config,
        bconfig);
}

}  // namespace Kadath::FUKA_Solvers
