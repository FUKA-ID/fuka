/**
 * @file rotation_law_imp.cpp
 * @author Samuel Tootle
 * @brief Differential rotation laws: implementation.
 * @date 2026-12-23
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <variant>

#include "FUKA_Solvers/utilities/solver/format_settings.hpp"
#include "name_tools.hpp"

namespace Kadath::FUKA_Solvers {

namespace rotation_law_detail {
/**
 * @brief f(value) times weight at every collocation point.
 * @param value argument of f
 * @param weight factor (the variation of value), or nullptr for 1
 * @param f function of a double
 */
template <class function_t>
Val_domain map_domain(Val_domain const& value,
                      Val_domain const* weight,
                      function_t const& f) {
    if (weight != nullptr && weight->check_if_zero())
        return *weight;
    bool const zero = value.check_if_zero();
    if (!zero)
        value.coef_i();
    if (weight != nullptr)
        weight->coef_i();

    Val_domain result(value.get_domain());
    result.allocate_conf();
    Index pos(value.get_domain()->get_nbr_points());
    do {
        result.set(pos) = f(zero ? 0. : value(pos)) *
                          (weight == nullptr ? 1. : (*weight)(pos));
    } while (pos.inc());

    if (weight != nullptr)
        result.set_base() = weight->get_base();
    else if (zero)
        result.std_base();
    else
        result.set_base() = value.get_base();
    return result;
}

/**
 * @brief Operator of a System_of_eqs: a function of a scalar and its
 * variation.
 * @param term scalar argument
 * @param f function
 * @param df derivative of f
 * @throws std::invalid_argument If term is not a scalar field.
 */
template <class function_t, class derivative_t>
Term_eq scalar_function(Term_eq const& term,
                        function_t const& f,
                        derivative_t const& df) {
    if (term.get_type_data() != TERM_T || term.get_val_t().get_valence() != 0)
        throw std::invalid_argument(
            "rotation law: the argument of the profile is not a scalar field");
    int const dom = term.get_dom();
    Scalar const argument(term.get_val_t());
    Scalar result(argument, false);
    result.set_domain(dom) = map_domain(argument(dom), nullptr, f);
    if (term.get_p_der_t() == nullptr)
        return Term_eq(dom, result);

    Scalar const variation(term.get_der_t());
    Scalar result_variation(variation, false);
    result_variation.set_domain(dom) =
        map_domain(argument(dom), &variation(dom), df);
    return Term_eq(dom, result, result_variation);
}

/// Profile stored in the operator parameters by Uryu8_law.
inline Uryu8_profile profile_of(Param const& params) {
    return {static_cast<int>(params.get_double(0)),
            static_cast<int>(params.get_double(1)),
            params.get_double(2),
            params.get_double(3)};
}

/// Operator `lawOmega`: Uryu8_profile::omega.
inline Term_eq uryu8_omega(Term_eq const& s, Param* params) {
    auto const profile = profile_of(*params);
    return scalar_function(
        s,
        [&](double const x) { return profile.omega(x); },
        [&](double const x) { return profile.domega(x); });
}

/// Operator `lawInt`: Uryu8_profile::integral.
inline Term_eq uryu8_integral(Term_eq const& s, Param* params) {
    auto const profile = profile_of(*params);
    return scalar_function(
        s,
        [&](double const x) { return profile.integral(x); },
        [&](double const x) { return x * profile.domega(x); });
}
}  // namespace rotation_law_detail

inline Index Rotation_law::equator(Space const& space) {
    auto const npts = space.get_domain(1)->get_nbr_points();
    Index pos(npts);
    pos.set(0) = npts(0) - 1;
    pos.set(1) = npts(1) - 1;
    return pos;
}

inline Index Rotation_law::pole(Space const& space) {
    Index pos(equator(space));
    pos.set(1) = 0;
    return pos;
}

inline std::string Rotation_law::filename_tag() const {
    std::stringstream ss;
    ss << parameter_tag() << "Rr." << R_ratio << ".";
    return ss.str();
}

inline void Rotation_law::add_definitions(System_of_eqs& syst,
                                          double& omega_c,
                                          double& R_eq) {
    Space const& space = syst.get_space();
    auto const& radius = space.get_domain(1)->get_radius();
    R_eq = radius(equator(space));
    initial_R_ratio = radius(pole(space)) / R_eq;
    omega_center = &omega_c;
    R_equator = &R_eq;

    // constants enter pointwise equations through a field equal to 1
    Scalar one(space);
    one = 1.;
    one.std_base();
    syst.add_cst("one", one);
    syst.add_cst("Rratio", R_ratio);
    syst.add_var("omec", omega_c);
    syst.add_var("R0", R_eq);
    syst.add_def("r = multr(one)");
    add_law_definitions(syst);
}

inline void Rotation_law::add_closing_equations(System_of_eqs& syst) const {
    Space const& space = syst.get_space();

    add_law_equations(syst);
    // coordinate radii of the surface: derived, rotation_law_theory.md §5
    syst.add_eq_val(1, "r/R0 - 1", equator(space));
    syst.add_eq_val(1, "r/R0 - Rratio", pole(space));
}

inline void Rotation_law::print_setup(std::ostream& os) const {
    os << "###################################\n"
       << "Differentially rotating star, law " << name() << "\n"
       << first_integral() << "\n";
    print_parameters(os);
    os << "Fixed Rp / Re: " << R_ratio << "\n"
       << "Initial Rp / Re: " << initial_R_ratio << "\n"
       << "Initial R0: " << *R_equator << "\n"
       << "###################################\n\n";
}

inline std::string KEH_law::parameter_tag() const {
    std::stringstream ss;
    ss << "Ar." << A_ratio << ".";
    return ss.str();
}

inline std::string KEH_law::first_integral() const {
    // arXiv:2601.05176 eq. (47)
    return "firstint = (H + log(N) - log(W)) - 0.5 * j^2 / diffA^2";
}

inline void KEH_law::add_law_definitions(System_of_eqs& syst) {
    A = A_ratio * *R_equator;
    syst.add_cst("diffAratio", A_ratio);
    syst.add_var("diffA", A);
    syst.add_def("diffAField = one * diffA");
    syst.add_def("omelaw = omec - j / diffA^2");  // arXiv:2601.05176 eq. (46)
}

inline void KEH_law::add_law_equations(System_of_eqs& syst) const {
    Index const center(syst.get_space().get_domain(0)->get_nbr_points());
    syst.add_eq_val(0, "diffAField/R0 - diffAratio", center);
}

inline void KEH_law::print_parameters(std::ostream& os) const {
    os << "Fixed A / R0: " << A_ratio << "\n";
}

inline void KEH_law::print_scales(std::ostream& os) const {
    os << FORMAT << "diff_A: " << A << "\n";
}

inline Rotation_law_scales KEH_law::scales() const {
    constexpr double none = std::numeric_limits<double>::quiet_NaN();
    return {none, none};
}

inline std::string Uryu8_law::parameter_tag() const {
    std::stringstream ss;
    ss << "p." << profile.p << ".q." << profile.q << ".l1." << lambda1 << ".l2."
       << lambda2 << ".";
    return ss.str();
}

inline std::string Uryu8_law::first_integral() const {
    // arXiv:1709.02643 eqs. (3) and (7); the integral is derived,
    // rotation_law_theory.md §4
    return "firstint = (H + log(N) - log(W)) + omec * jeq * lawInt(jratio)";
}

inline void Uryu8_law::add_law_definitions(System_of_eqs& syst) {
    j_eq = syst.give_val_def("j")()(1)(equator(syst.get_space()));
    if (!(std::fabs(j_eq) > 0.) || !std::isfinite(j_eq))
        throw Collective_error(
            "uryu8 rotation law: the initial star does not rotate at the "
            "equator (enable uniform_rotation with chi = 0.1)");

    if (profile_params.get_n_double() == 0) {
        profile_params.add_double(profile.p, 0);
        profile_params.add_double(profile.q, 1);
        profile_params.add_double(profile.beta, 2);
        profile_params.add_double(profile.x_eq, 3);
    }
    syst.add_ope("lawOmega",
                 &rotation_law_detail::uryu8_omega,
                 &profile_params);
    syst.add_ope("lawInt",
                 &rotation_law_detail::uryu8_integral,
                 &profile_params);
    syst.add_var("jeq", j_eq);
    for (int d = 0; d <= 1; ++d) {
        syst.add_def(d, "jratio = j / jeq");
        // arXiv:1709.02643 eq. (8), scaled: rotation_law_theory.md §3
        syst.add_def(d, "omelaw = omec * lawOmega(jratio)");
    }
}

inline void Uryu8_law::add_law_equations(System_of_eqs& syst) const {
    // derived, rotation_law_theory.md §3.2
    syst.add_eq_val(1, "jratio - 1", equator(syst.get_space()));
}

inline void Uryu8_law::print_parameters(std::ostream& os) const {
    os << "Fixed p, q: " << profile.p << ", " << profile.q << "\n"
       << "Fixed Omega_max / Omega_c: " << lambda1 << "\n"
       << "Fixed Omega_eq / Omega_c: " << lambda2 << "\n";
}

inline void Uryu8_law::print_scales(std::ostream& os) const {
    auto const [A, B] = scales();
    os << FORMAT << "diff_A: " << A << "\n"
       << FORMAT << "diff_B: " << B << "\n"
       << FORMAT << "j_eq: " << j_eq << "\n";
}

inline Rotation_law_scales Uryu8_law::scales() const {
    constexpr double none = std::numeric_limits<double>::quiet_NaN();
    if (!(profile.x_eq > 0.))
        return {none, none};
    // derived, rotation_law_theory.md §3.2
    double const A = std::sqrt(j_eq / (profile.x_eq * *omega_center));
    double const B =
        profile.beta > 0. ? A * std::pow(profile.beta, -0.5 / profile.p) : none;
    return {A, B};
}

template <class config_t>
std::unique_ptr<Rotation_law> make_rotation_law(config_t& bconfig) {
    using namespace FUKA_Config;
    auto const value = [&](DIFFROT_PARAMS const idx) {
        return bconfig.template diffrot<double>(idx);
    };
    // value() reads a missing parameter as 0: only a missing exponent (NaN in
    // the config) takes its preset, a given 0 is out of range
    auto const missing = [&](DIFFROT_PARAMS const idx) {
        auto const* const stored =
            std::get_if<double>(&bconfig.set_diffrot(idx));
        return stored && std::isnan(*stored);
    };
    auto const exponent = [&](DIFFROT_PARAMS const idx, int const preset) {
        if (missing(idx))
            return preset;
        double const v = value(idx);
        if (v != std::floor(v))
            throw Collective_error(
                "uryu8 rotation law: p and q must be integers");
        return static_cast<int>(v);
    };
    std::string const law = str_tolower(
        bconfig.template diffrot<std::string>(DIFFROT_PARAMS::DIFF_LAW));
    double const R_ratio = value(DIFFROT_PARAMS::DIFF_RRATIO);
    if (law == "keh")
        return std::make_unique<KEH_law>(value(DIFFROT_PARAMS::DIFF_ARATIO),
                                         R_ratio);
    if (law == "uryu8")
        return std::make_unique<Uryu8_law>(exponent(DIFFROT_PARAMS::DIFF_P, 1),
                                           exponent(DIFFROT_PARAMS::DIFF_Q, 3),
                                           value(DIFFROT_PARAMS::DIFF_LAMBDA1),
                                           value(DIFFROT_PARAMS::DIFF_LAMBDA2),
                                           R_ratio);
    throw Collective_error("unknown differential rotation law '" + law +
                           "' (known: keh, uryu8)");
}

template <class config_t>
std::vector<Uryu8_ratios> uryu8_start_ratios(config_t& bconfig) {
    using namespace FUKA_Config;
    if (make_rotation_law(bconfig)->name() != "uryu8")
        return {};
    double const change1 =
        bconfig.template diffrot<double>(DIFFROT_PARAMS::DIFF_LAMBDA1) - 1.;
    double const change2 =
        bconfig.template diffrot<double>(DIFFROT_PARAMS::DIFF_LAMBDA2) - 1.;
    int const steps = static_cast<int>(
        std::ceil(std::max(std::fabs(change1) / default_lambda1_step,
                           std::fabs(change2) / default_lambda2_step)));
    std::vector<Uryu8_ratios> ratios;
    for (int i = 1; i < steps; ++i)
        ratios.push_back({1. + change1 * i / steps, 1. + change2 * i / steps});
    return ratios;
}
}  // namespace Kadath::FUKA_Solvers
