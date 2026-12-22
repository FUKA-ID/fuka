/**
 * @file test_scaled_derivatives.cpp
 * @brief Derivatives of a field multiplied by a constant: -f, x f, n f and
 * f / x must not keep the derivatives already computed for f. Checked per
 * domain (nucleus and shell of a spherical space) for the derivatives with
 * respect to the numerical and to the Cartesian coordinates, also through a sum
 * with a field flagged zero, which returns the scaled field itself.
 *
 * usage: test_scaled_derivatives
 */
#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include "kadath.hpp"

using namespace Kadath;

namespace {
int failures = 0;

void check(double const error, std::string const& what) {
    bool const ok = error < 1e-10;
    if (!ok)
        ++failures;
    std::cout << (ok ? "PASS " : "FAIL ") << what << ": max error " << error
              << std::endl;
}

/// x + z^2, whose derivatives are known to round-off.
Val_domain test_field(Domain const* dom) {
    Val_domain f(dom->get_cart(1) + dom->get_cart(3) * dom->get_cart(3));
    f.std_base();
    return f;
}

/// Largest |a - factor b| over the collocation points.
double max_error(Val_domain const& a,
                 double const factor,
                 Val_domain const& b) {
    double worst = 0.;
    Index pos(a.get_domain()->get_nbr_points());
    do
        worst = std::max(worst, std::fabs(a(pos) - factor * b(pos)));
    while (pos.inc());
    return worst;
}

void test_domain(Domain const* dom, std::string const& name) {
    Val_domain const f(test_field(dom));
    Val_domain zero(dom);
    zero.set_zero();
    // fills the derivatives stored in f, which every copy below starts from
    f.der_abs(1);

    std::vector<std::pair<std::string, std::pair<Val_domain, double>>> const
        scaled{{"-f", {-f, -1.}},
               {"f * 0.25", {f * 0.25, 0.25}},
               {"0. * f", {0. * f, 0.}},
               {"f * 3", {f * 3, 3.}},
               {"f * 5L", {f * 5L, 5.}},
               {"f / 4.", {f / 4., 0.25}},
               {"0 + f * 0.25", {zero + f * 0.25, 0.25}},
               {"0 - f", {zero - f, -1.}}};
    for (auto const& [label, field] : scaled) {
        auto const& [g, factor] = field;
        double numerical = 0.;
        double cartesian = 0.;
        for (int i = 1; i <= dom->get_ndim(); ++i) {
            numerical = std::max(numerical,
                                 max_error(g.der_var(i), factor, f.der_var(i)));
            cartesian = std::max(cartesian,
                                 max_error(g.der_abs(i), factor, f.der_abs(i)));
        }
        check(numerical, name + ", numerical derivatives of " + label);
        check(cartesian, name + ", Cartesian derivatives of " + label);
    }
}
}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    {
        Point centre(3);
        for (int i = 1; i <= 3; ++i)
            centre.set(i) = 0.;
        Dim_array res(3);
        res.set(0) = 9;
        res.set(1) = 5;
        res.set(2) = 4;
        Array<double> bounds(2);
        bounds.set(0) = 1.;
        bounds.set(1) = 2.;
        Space_spheric const space(CHEB_TYPE, centre, res, bounds);
        test_domain(space.get_domain(0), "nucleus");
        test_domain(space.get_domain(1), "shell");
    }
    std::cout << (failures == 0 ? "ALL PASS" : "FAILURES") << std::endl;
    MPI_Finalize();
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
