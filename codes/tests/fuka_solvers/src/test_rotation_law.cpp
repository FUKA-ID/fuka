/**
 * @file test_rotation_law.cpp
 * @brief Differential rotation laws (rotation_law.hpp): the uryu8 profile and
 * its first integral, their operators on a field, the uniform limit and the
 * laws read from a config. Equations: rotation_law_theory.md.
 *
 * usage: mpirun -np 1 test_rotation_law
 */
#include <mpi.h>
#include <algorithm>
#include <boost/math/quadrature/gauss.hpp>
#include <cmath>
#include <iostream>
#include <string>
#include <tuple>

#include "Configurator/config_bco.hpp"
#include "FUKA_Solvers/utilities/rotation_law/rotation_law.hpp"
#include "kadath_adapted_polar.hpp"

using namespace Kadath;
using namespace Kadath::FUKA_Config;
using namespace Kadath::FUKA_Solvers;

namespace {
int failures = 0;

void check(bool ok, std::string const& what, double const error) {
    if (!ok)
        ++failures;
    std::cout << (ok ? "PASS " : "FAIL ") << what << " (" << error << ")"
              << std::endl;
}

/// Whether f throws a Collective_error.
template <class f_t>
bool throws(f_t&& f) {
    try {
        f();
    } catch (Collective_error const&) {
        return true;
    }
    return false;
}

/// int_0^s F(x_eq s') ds' by Gauss-Legendre quadrature on 16 panels.
double quadrature(Uryu8_profile const& profile, double const s) {
    constexpr int panels = 16;
    double sum = 0.;
    for (int i = 0; i < panels; ++i)
        sum += boost::math::quadrature::gauss<double, 30>::integrate(
            [&](double const t) { return profile.omega(t); },
            i * s / panels,
            (i + 1) * s / panels);
    return sum;
}

/// Elementary antiderivative of F for (p, q) = (1, 3), theory §4.1.
double elementary_13(double const beta, double const x) {
    double const r2 = std::sqrt(2.);
    return (std::atan(r2 * x + 1.) + std::atan(r2 * x - 1.)) / (2. * r2) +
           std::log((x * x + r2 * x + 1.) / (x * x - r2 * x + 1.)) / (4. * r2) +
           0.5 * beta * std::atan(x * x);
}

void test_profile(int const p,
                  int const q,
                  double const lambda1,
                  double const lambda2) {
    auto const profile = make_uryu8_profile(p, q, lambda1, lambda2);
    std::string const tag = "uryu8(" + std::to_string(p) + ", " +
                            std::to_string(q) + ", " + std::to_string(lambda1) +
                            ", " + std::to_string(lambda2) + "): ";
    double largest = 0.;
    double derivative = 0.;
    double integral_derivative = 0.;
    double integral = 0.;
    double elementary = 0.;
    constexpr int samples = 20000;
    constexpr double step = 1e-5;
    for (int i = 0; i <= samples; ++i) {
        double const s = double(i) / samples;
        largest = std::max(largest, profile.omega(s));
        if (i % 100 != 0)
            continue;
        double const difference =
            (profile.omega(s + step) - profile.omega(s - step)) / (2. * step);
        derivative =
            std::max(derivative, std::fabs(difference - profile.domega(s)));
        double const integral_difference =
            (profile.integral(s + step) - profile.integral(s - step)) /
            (2. * step);
        integral_derivative =
            std::max(integral_derivative,
                     std::fabs(integral_difference - s * profile.domega(s)));
        integral =
            std::max(integral,
                     std::fabs(profile.integral(s) - s * profile.omega(s) +
                               quadrature(profile, s)));
        if (p == 1 && q == 3)
            elementary =
                std::max(elementary,
                         std::fabs(
                             profile.integral(s) - s * profile.omega(s) +
                             elementary_13(profile.beta, profile.x_eq * s) /
                                 profile.x_eq));
    }
    double const equator = std::fabs(profile.omega(1.) - lambda2);
    check(equator < 1e-13, tag + "Omega_eq / Omega_c", equator);
    check(std::fabs(profile.omega(0.) - 1.) < 1e-15,
          tag + "Omega on the axis",
          profile.omega(0.) - 1.);
    check(std::fabs(largest - lambda1) < 1e-7,
          tag + "Omega_max / Omega_c",
          largest - lambda1);
    check(derivative < 1e-7, tag + "derivative", derivative);
    check(integral_derivative < 1e-7,
          tag + "derivative of the integral",
          integral_derivative);
    check(integral < 1e-13, tag + "integral, quadrature", integral);
    if (p == 1 && q == 3)
        check(elementary < 1e-13, tag + "integral, elementary", elementary);
}

/// Operators of (p, q) = (1, 3) on a field j / j_eq = r^2 sin^2(theta) / R^2:
/// values against the law and its integral written out, variations against a
/// finite difference of the operators.
void test_operators() {
    Dim_array res(2);
    res.set(0) = 17;
    res.set(1) = 17;
    Array<double> bounds(3);
    bounds.set(0) = 0.5;
    bounds.set(1) = 1.;
    bounds.set(2) = 2.;
    Point center(2);
    center.set(1) = 0.;
    center.set(2) = 0.;
    Space_polar_adapted space(CHEB_TYPE, center, res, bounds);
    auto const profile = make_uryu8_profile(1, 3, 2., 0.5);
    Param params;
    params.add_double(profile.p, 0);
    params.add_double(profile.q, 1);
    params.add_double(profile.beta, 2);
    params.add_double(profile.x_eq, 3);

    Scalar one(space);
    one = 1.;
    one.std_base();
    constexpr double step = 1e-5;
    double value = 0.;
    double variation = 0.;
    for (int d = 0; d <= 1; ++d) {
        Scalar s(one);
        s.set_domain(d) =
            one(d).mult_r().mult_r().mult_sin_theta().mult_sin_theta();
        Scalar ds(one);
        ds.set_domain(d) = 0.3 * s(d);
        Term_eq const term(d, s, ds);
        auto const omega = rotation_law_detail::uryu8_omega(term, &params);
        auto const integral =
            rotation_law_detail::uryu8_integral(term, &params);
        Scalar const above(s + step * ds);
        Scalar const below(s - step * ds);
        Term_eq const term_above(d, above);
        Term_eq const term_below(d, below);
        auto const difference = [&](auto const& ope) {
            return Tensor((ope(term_above, &params).get_val_t() -
                           ope(term_below, &params).get_val_t()) /
                          (2. * step));
        };
        auto const omega_difference =
            difference(rotation_law_detail::uryu8_omega);
        auto const integral_difference =
            difference(rotation_law_detail::uryu8_integral);
        Index pos(space.get_domain(d)->get_nbr_points());
        do {
            double const x = profile.x_eq * s(d)(pos);
            double const law = (1. + profile.beta * x) / (1. + std::pow(x, 4));
            double const law_integral =
                s(d)(pos) * law - elementary_13(profile.beta, x) / profile.x_eq;
            auto const at = [&](Tensor const& t) {
                return t()(d)(pos);
            };
            value =
                std::max({value,
                          std::fabs(at(omega.get_val_t()) - law),
                          std::fabs(at(integral.get_val_t()) - law_integral)});
            variation = std::max(
                {variation,
                 std::fabs(at(omega.get_der_t()) - at(omega_difference)),
                 std::fabs(at(integral.get_der_t()) -
                           at(integral_difference))});
        } while (pos.inc());
    }
    check(value < 1e-13, "operators: value", value);
    check(variation < 1e-7, "operators: variation", variation);
}

void test_config() {
    using config_t = kadath_config_boost<BCO_NS_INFO>;
    config_t bconfig;
    bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_RRATIO) = 0.6;
    bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_ARATIO) = 1.;
    bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_LAW) = "KEH";
    auto const keh = make_rotation_law(bconfig);
    check(keh->name() == "keh" && keh->filename_tag() == "Ar.1.Rr.0.6.",
          "config: keh",
          0.);
    bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_LAW) = "uryu8";
    check(throws([&] { (void)make_rotation_law(bconfig); }),
          "config: uryu8 without lambda1 and lambda2 is an error",
          0.);
    bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_LAMBDA1) = 2.;
    bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_LAMBDA2) = 0.5;
    auto const uryu8 = make_rotation_law(bconfig);
    check(uryu8->filename_tag() == "p.1.q.3.l1.2.l2.0.5.Rr.0.6.",
          "config: uryu8, default p and q",
          0.);
    for (auto const idx : {DIFFROT_PARAMS::DIFF_P, DIFFROT_PARAMS::DIFF_Q}) {
        auto const preset = bconfig.set_diffrot(idx);
        bconfig.set_diffrot(idx) = 0.;
        check(throws([&] { (void)make_rotation_law(bconfig); }),
              "config: a given p or q of 0 is an error",
              0.);
        bconfig.set_diffrot(idx) = preset;
    }
    bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_P) = 1.5;
    check(throws([&] { (void)make_rotation_law(bconfig); }),
          "config: a non-integer p is an error",
          0.);
    bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_LAW) = "unknown";
    check(throws([&] { (void)make_rotation_law(bconfig); }),
          "config: an unknown law is an error",
          0.);
}
}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);

    for (auto const& [p, q, lambda1, lambda2] : {std::tuple(1, 3, 2., 0.5),
                                                 std::tuple(2, 3, 2., 0.5),
                                                 std::tuple(1, 3, 1.5, 1.),
                                                 std::tuple(1, 3, 1., 0.5),
                                                 std::tuple(3, 4, 1.2, 0.3)})
        test_profile(p, q, lambda1, lambda2);

    auto const uniform = make_uryu8_profile(1, 3, 1., 1.);
    check(uniform.omega(0.7) == 1. && uniform.integral(0.7) == 0. &&
              uniform.domega(0.7) == 0.,
          "uniform rotation for lambda1 = lambda2 = 1",
          uniform.x_eq);
    check(throws([] { (void)make_uryu8_profile(1, 3, 0.9, 0.5); }) &&
              throws([] { (void)make_uryu8_profile(1, 3, 2., 0.); }) &&
              throws([] { (void)make_uryu8_profile(1, 3, 1.5, 1.6); }) &&
              throws([] { (void)make_uryu8_profile(0, 3, 2., 0.5); }),
          "parameters out of range are errors",
          0.);

    test_operators();
    test_config();

    std::cout << (failures == 0 ? "ALL PASS" : "FAILURES") << std::endl;
    MPI_Finalize();
    return failures == 0 ? 0 : 1;
}
