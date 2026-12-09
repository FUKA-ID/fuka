/**
 * @file ns_isotropic_driver.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Drivers of the quasi-isotropic NS solvers (all stages, sequences).
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2023, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include "EOS/FUKA_EOS_Utilities.hh"
#include "FUKA_Solvers/utilities/initializers/setup_2dns_isotropic.hpp"
#include "FUKA_Solvers/utilities/sequences/ns_sequence.hpp"
#include "FUKA_Solvers/utilities/sequences/parameter_sequence.hpp"
#include "FUKA_Solvers/utilities/sequences/sequence_utilities.hpp"
#include "diff_rot/ns_isotropic_diff_rot_driver.hpp"
#include "norot/ns_isotropic_norot_driver.hpp"
#include "uniform_rot/ns_isotropic_uniform_rot_driver.hpp"

/**
 * \addtogroup NS_isotropic
 * \ingroup FUKA
 * @{*/

namespace Kadath {
namespace FUKA_Solvers {

/**
 * @brief Setup complete Config file for an NS sequence
 *
 * @tparam config_t Configurator type
 * @param seqconfig Sequence Config object
 * @param outputdir output location
 * @return config_t
 */
template <class config_t>
config_t ns_isotropic_sequence_setup(config_t& seqconfig,
                                     std::string outputdir);

/**
 * @brief Sequence driver for an NS solution
 *
 * @tparam Seq_t Parameter_sequence for an NS sequence
 * @tparam Res_t Parameter_sequence for resolution
 * @tparam config_t Configurator type
 * @param seqconfig Sequence Config object
 * @param seq Parameter sequence
 * @param resolution Resolution sequence
 * @param outputdir output location
 */
template <class Res_t, class config_t>
config_t ns_isotropic_sequence(config_t& seqconfig,
                               ns_sequence const& seq,
                               Res_t& resolution,
                               std::string outputdir);

/**
 * @brief Solve every enabled stage (NOROT_BC, UNIFORM_ROT, DIFF_ROT) at the
 * config's resolution, each from the solution of the last.
 *
 * @tparam config_t Config file type
 * @param bconfig NS config file; updated to the last solution
 * @param outputdir directory to store solutions in
 * @param seq mass and spin sequence (optional)
 * @throws Collective_error for |chi| > 0.7 or a missing solution file
 */
template <typename config_t>
void ns_isotropic_base_solution_driver(config_t& bconfig,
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
 * @param seq mass and spin sequence (optional)
 */
template <class config_t, class Res_t>
inline void ns_isotropic_driver(config_t& bconfig,
                                Res_t& resolution,
                                std::string outputdir,
                                ns_sequence const* seq = nullptr);
/** @}*/
}  // namespace FUKA_Solvers
}  // namespace Kadath

#include "ns_isotropic_driver_imp.cpp"
