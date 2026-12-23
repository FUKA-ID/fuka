/**
 * @file uryu8_profile.hpp
 * @author Samuel Tootle
 * @brief Scaled rotation profile of the uryu8 law, Omega(j) of
 * arXiv:1709.02643 eq. (8), and its first integral.
 * @date 2026-12-23
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <algorithm>
#include <cmath>
#include <complex>
#include <sstream>

#include "FUKA_Solvers/utilities/solver/collective_error.hpp"

/**
 * \addtogroup FUKA_Solvers
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

/**
 * @brief The uryu8 law in units of its equatorial values.
 *
 * With s = j / j_eq and x = x_eq s, the law of arXiv:1709.02643 eq. (8) is
 * Omega = Omega_c F(x), F(x) = (1 + beta x^p) / (1 + x^(p+q)). beta and x_eq
 * are pure numbers fixed by p, q, Omega_max / Omega_c and Omega_eq / Omega_c
 * (derived, rotation_law_theory.md §3).
 */
struct Uryu8_profile {
    /// Exponent p: growth of Omega next to the axis.
    int p;
    /// Exponent q: decay of Omega in the envelope (3: Keplerian).
    int q;
    /// (A^2 / B^2)^p.
    double beta;
    /// j_eq / (A^2 Omega_c).
    double x_eq;

    /**
     * @brief Omega / Omega_c.
     * @param s j / j_eq
     * @return F(x_eq s)
     */
    [[nodiscard]] double omega(double const s) const {
        double const x = x_eq * s;
        // arXiv:1709.02643 eq. (8)
        return (1. + beta * std::pow(x, p)) / (1. + std::pow(x, p + q));
    }

    /**
     * @brief Derivative of omega() with respect to s.
     * @param s j / j_eq
     * @return x_eq F'(x_eq s)
     */
    [[nodiscard]] double domega(double const s) const {
        double const x = x_eq * s;
        int const n = p + q;
        double const denominator = 1. + std::pow(x, n);
        // derived, rotation_law_theory.md §3.1
        return x_eq *
               (beta * p * std::pow(x, p - 1) -
                omega(s) * n * std::pow(x, n - 1)) /
               denominator;
    }

    /**
     * @brief Integral of j dOmega from the axis, in units of Omega_c j_eq.
     * @param s j / j_eq
     * @return s F(x_eq s) - (1 / x_eq) int_0^(x_eq s) F(x) dx; its derivative
     * is s domega(s)
     */
    [[nodiscard]] double integral(double const s) const {
        if (!(x_eq > 0.))
            return 0.;
        // derived, rotation_law_theory.md §4
        return s * omega(s) - antiderivative(x_eq * s) / x_eq;
    }

   private:
    /// int_0^x F(x') dx' by partial fractions over the roots of x^(p+q) = -1.
    [[nodiscard]] double antiderivative(double const x) const {
        int const n = p + q;
        double sum = 0.;
        for (int k = 0; k < n; ++k) {
            auto const root = std::polar(1., M_PI * (2 * k + 1) / n);
            auto const residue = -(root + beta * std::pow(root, p + 1)) /
                                 double(n);
            // derived, rotation_law_theory.md §4.1
            sum += std::real(residue * std::log(1. - x / root));
        }
        return sum;
    }
};

/**
 * @brief Profile with a given maximum and equatorial angular velocity.
 * @param p exponent p, >= 1
 * @param q exponent q, >= 1
 * @param lambda1 Omega_max / Omega_c, >= 1
 * @param lambda2 Omega_eq / Omega_c, 0 < lambda2 <= lambda1
 * @return the profile; lambda1 = lambda2 = 1 is uniform rotation
 * @throws Collective_error If a parameter is out of range (the same on every
 * rank for the same config).
 */
[[nodiscard]] inline Uryu8_profile make_uryu8_profile(int const p,
                                                      int const q,
                                                      double const lambda1,
                                                      double const lambda2) {
    if (p < 1 || q < 1 || !(lambda1 >= 1.) || !(lambda2 > 0.) ||
        !(lambda2 <= lambda1) || !std::isfinite(lambda1)) {
        std::stringstream ss;
        ss << "uryu8 rotation law: need integers p, q >= 1, lambda1 >= 1 and "
              "0 < lambda2 <= lambda1, got p = "
           << p << ", q = " << q << ", lambda1 = " << lambda1
           << ", lambda2 = " << lambda2;
        throw Collective_error(ss.str());
    }
    // derived, rotation_law_theory.md §3.1
    double const x_max =
        std::pow(p * (lambda1 - 1.) / (q * lambda1), 1. / (p + q));
    double const beta = lambda1 * (p + q) / p * std::pow(x_max, q);

    // Omega falls monotonically beyond x_max: bracket and bisect lambda2
    Uryu8_profile profile{p, q, beta, 1.};
    double low = x_max;
    double high = std::max(1., 2. * x_max);
    while (profile.omega(high) > lambda2) {
        low = high;
        high *= 2.;
    }
    for (;;) {
        double const middle = 0.5 * (low + high);
        if (middle <= low || middle >= high)
            break;
        (profile.omega(middle) > lambda2 ? low : high) = middle;
    }
    profile.x_eq = lambda1 > 1. || lambda2 < 1. ? low : 0.;
    return profile;
}

/** @}*/
}  // namespace Kadath::FUKA_Solvers
