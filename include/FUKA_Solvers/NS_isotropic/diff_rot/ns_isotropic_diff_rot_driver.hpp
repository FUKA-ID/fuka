/**
 * @file ns_isotropic_diff_rot_driver.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Drivers of the quasi-isotropic, differentially rotating NS solver.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2023, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include "FUKA_Solvers/utilities/initializers/setup_2dns_isotropic.hpp"
#include "FUKA_Solvers/utilities/sequences/parameter_sequence.hpp"
#include "FUKA_Solvers/utilities/sequences/sequence_utilities.hpp"
#include "ns_isotropic_diff_rot_regrid.hpp"
#include "ns_isotropic_diff_rot_solver.hpp"

/**
 * \addtogroup NS_isotropic
 * \ingroup FUKA
 * @{*/

namespace Kadath {
namespace FUKA_Solvers {

/**
 * @brief Driver to compute a stationary solution for a given resolution
 *
 * @tparam config_t Configurator type
 * @param bconfig BH config file
 * @param outputdir output location
 */
template <typename config_t>
void ns_isotropic_diff_rot_stationary_driver(config_t& bconfig,
                                             std::string outputdir,
                                             ns_sequence const* seq = nullptr);

/**
 * @brief Driver for computing a NS solution including increasing resolution
 *
 * @tparam config_t Configurator type
 * @tparam Res_t Parameter_sequence for resolution
 * @param bconfig NS config file
 * @param resolution Resolution sequence
 * @param outputdir output location
 */
template <class config_t, class Res_t>
inline void ns_isotropic_diff_rot_driver(config_t& bconfig,
                                         Res_t& resolution,
                                         std::string outputdir,
                                         ns_sequence const* seq = nullptr);
/** @}*/
}  // namespace FUKA_Solvers
}  // namespace Kadath

#include "ns_isotropic_diff_rot_driver_imp.cpp"