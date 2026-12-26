/**
 * @file pn_orbit.hpp
 * @author Samuel Tootle
 * @brief Post-Newtonian quasicircular orbit of a binary with aligned spins and
 * the PN separation of a numerical binary.
 *
 * 3.5PN with spin-orbit, spin-squared and cubic-in-spin terms in ADM-TT
 * coordinates (arXiv:1810.00036 eqs. (A1), (A2), evaluated with NRPyPN and
 * corrected), point particles with the spin-induced multipoles of a black hole.
 * Corrections, energy flux and derivations:
 * include/FUKA_Solvers/utilities/pn_orbit_theory.md.
 * @date 2026-12-22
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <optional>

/**
 * \addtogroup FUKA_BCO_Utils
 * @ingroup FUKA
 * @{*/
namespace Kadath::bco_utils {

/// Largest relative difference between the PN and the coordinate separation
/// that pn_matched_separation accepts.
inline constexpr double default_max_separation_shift = 0.1;

/// Masses and dimensionless spins along the orbital angular momentum of two
/// point particles, in any order (G = c = 1).
struct PN_binary {
    double m1;    ///< mass of the first object
    double m2;    ///< mass of the second object
    double chi1;  ///< dimensionless spin of the first object
    double chi2;  ///< dimensionless spin of the second object
};

/// Quasicircular orbit of a PN_binary at a given separation.
struct PN_orbit {
    double omega;             ///< orbital frequency
    double drdt;              ///< radial velocity, negative for an inspiral
    double angular_momentum;  ///< orbital angular momentum, without the spins
};

/**
 * @brief Quasicircular orbit at a PN separation.
 * @param binary masses and spins
 * @param r ADM-TT separation
 * @return orbital frequency, radial velocity and orbital angular momentum
 */
[[nodiscard]] PN_orbit pn_orbit(PN_binary const& binary, double r);

/**
 * @brief PN separation of a numerical binary: the one at which a PN binary
 * turning with the same orbital frequency has the same total angular momentum.
 * @param binary masses and spins
 * @param j_adm ADM angular momentum of the numerical binary
 * @param omega its orbital frequency, close to the quasicircular one
 * @param distance its coordinate separation
 * @return the ADM-TT separation, or nothing if none lies within
 * default_max_separation_shift of the coordinate separation or omega is not
 * positive
 */
[[nodiscard]] std::optional<double> pn_matched_separation(
    PN_binary const& binary,
    double j_adm,
    double omega,
    double distance);

}  // namespace Kadath::bco_utils

/** @}*/
