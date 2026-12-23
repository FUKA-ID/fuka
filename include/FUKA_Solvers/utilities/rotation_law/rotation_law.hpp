/**
 * @file rotation_law.hpp
 * @author Samuel Tootle
 * @brief Differential rotation laws of the isolated neutron star solvers
 * (NS_isotropic and NS_XCTS): unknowns, definitions and closing equations.
 * @date 2026-12-23
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "Configurator/config_enums.hpp"
#include "FUKA_Solvers/utilities/rotation_law/uryu8_profile.hpp"
#include "kadath.hpp"

/**
 * \addtogroup FUKA_Solvers
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

/// Length scales of a rotation law; NaN where the law has none.
struct Rotation_law_scales {
    /// Scale A.
    double A;
    /// Scale B.
    double B;
};

/**
 * @brief Differential rotation law Omega(j) of a star of given axis ratio.
 *
 * A stage defines the specific angular momentum `j` (j = u^t u_phi) and the
 * unknown field `Omega`, then calls add_definitions(), uses `omelaw` and
 * first_integral() in the star (domains 0 and 1) and closes the system with
 * add_closing_equations(). The object holds unknowns of the system, so it must
 * outlive it. Equations: rotation_law_theory.md.
 */
class Rotation_law {
   public:
    /**
     * @param R_ratio_ polar over equatorial coordinate radius of the surface
     */
    explicit Rotation_law(double const R_ratio_) : R_ratio(R_ratio_) {}

    virtual ~Rotation_law() = default;
    Rotation_law(Rotation_law const&) = delete;
    Rotation_law& operator=(Rotation_law const&) = delete;

    /// Name of the law in the config and in file names.
    [[nodiscard]] virtual std::string name() const = 0;

    /// Parameters of the star in file names: the law's own (`<key>.<value>.`
    /// each), then `Rr.<R ratio>.`
    [[nodiscard]] std::string filename_tag() const;

    /// Definition of `firstint`, the first integral of the Euler equation.
    [[nodiscard]] virtual std::string first_integral() const = 0;

    /**
     * @brief Add the unknowns and definitions of the law: `one`, `Rratio`,
     * `omec`, `R0`, `r` and `omelaw`, the angular velocity as a function of
     * `j`.
     * @param syst system of a star whose surface bounds domain 1; `j` and
     * `Omega` are defined
     * @param omega_c central angular velocity (unknown; must outlive syst)
     * @param R_eq equatorial coordinate radius (unknown; must outlive syst);
     * set to the radius of the grid
     */
    void add_definitions(System_of_eqs& syst, double& omega_c, double& R_eq);

    /**
     * @brief Add the equations that fix the unknowns of add_definitions().
     * @param syst system passed to add_definitions()
     */
    void add_closing_equations(System_of_eqs& syst) const;

    /**
     * @brief Print the law, its fixed parameters and the initial radii.
     * @param os output stream
     */
    void print_setup(std::ostream& os) const;

    /**
     * @brief Print the current values of the unknown scales, one per line.
     * @param os output stream
     */
    virtual void print_scales(std::ostream& os) const = 0;

    /// Current length scales, written to the config as results.
    [[nodiscard]] virtual Rotation_law_scales scales() const = 0;

   protected:
    /// Parameters of the law itself in file names, `<key>.<value>.` each.
    [[nodiscard]] virtual std::string parameter_tag() const = 0;

    /**
     * @brief Unknowns and definitions of the law itself.
     * @param syst system with `one`, `omec` and `R0` defined
     */
    virtual void add_law_definitions(System_of_eqs& syst) = 0;

    /**
     * @brief Equations of the unknowns of add_law_definitions().
     * @param syst system passed to add_law_definitions()
     */
    virtual void add_law_equations(System_of_eqs& syst) const = 0;

    /**
     * @brief Print the fixed parameters of the law, one per line.
     * @param os output stream
     */
    virtual void print_parameters(std::ostream& os) const = 0;

    /**
     * @brief Collocation point of the stellar surface at the equator.
     * @param space space of the star
     * @return index in domain 1
     */
    [[nodiscard]] static Index equator(Space const& space);

    /// Central angular velocity (unknown of the system).
    double const* omega_center = nullptr;
    /// Equatorial radius (unknown of the system).
    double const* R_equator = nullptr;

   private:
    /**
     * @brief Collocation point of the stellar surface at the pole.
     * @param space space of the star
     * @return index in domain 1
     */
    [[nodiscard]] static Index pole(Space const& space);

    /// Polar over equatorial coordinate radius of the surface.
    double R_ratio;
    /// The axis ratio of the grid when the system was set up.
    double initial_R_ratio = 0.;
};

/**
 * @brief The j-constant (KEH) law Omega = Omega_c - j / A^2,
 * arXiv:2601.05176 eq. (46), with A / R_eq fixed.
 */
class KEH_law final : public Rotation_law {
   public:
    /**
     * @param A_ratio_ A over the equatorial coordinate radius
     * @param R_ratio_ polar over equatorial coordinate radius of the surface
     */
    KEH_law(double const A_ratio_, double const R_ratio_)
        : Rotation_law(R_ratio_), A_ratio(A_ratio_) {}

    [[nodiscard]] std::string name() const override { return "keh"; }

    [[nodiscard]] std::string first_integral() const override;
    void print_scales(std::ostream& os) const override;
    /// None: the config holds A over the equatorial radius.
    [[nodiscard]] Rotation_law_scales scales() const override;

   protected:
    /// `Ar.<A ratio>.`
    [[nodiscard]] std::string parameter_tag() const override;
    void add_law_definitions(System_of_eqs& syst) override;
    void add_law_equations(System_of_eqs& syst) const override;
    void print_parameters(std::ostream& os) const override;

   private:
    /// A over the equatorial coordinate radius.
    double A_ratio;
    /// A (unknown of the system).
    double A = 0.;
};

/**
 * @brief The uryu8 law, arXiv:1709.02643 eq. (8), with Omega_max / Omega_c and
 * Omega_eq / Omega_c fixed.
 */
class Uryu8_law final : public Rotation_law {
   public:
    /**
     * @param p_ exponent p
     * @param q_ exponent q
     * @param lambda1_ Omega_max / Omega_c
     * @param lambda2_ Omega_eq / Omega_c
     * @param R_ratio_ polar over equatorial coordinate radius of the surface
     * @throws Collective_error If a parameter is out of range
     * (make_uryu8_profile).
     */
    Uryu8_law(int const p_,
              int const q_,
              double const lambda1_,
              double const lambda2_,
              double const R_ratio_)
        : Rotation_law(R_ratio_),
          lambda1(lambda1_),
          lambda2(lambda2_),
          profile(make_uryu8_profile(p_, q_, lambda1_, lambda2_)) {}

    [[nodiscard]] std::string name() const override { return "uryu8"; }

    [[nodiscard]] std::string first_integral() const override;
    void print_scales(std::ostream& os) const override;
    /// A and B; no A for uniform rotation, no B for lambda1 = 1 (infinite).
    [[nodiscard]] Rotation_law_scales scales() const override;

   protected:
    /// `p.<p>.q.<q>.l1.<lambda1>.l2.<lambda2>.`
    [[nodiscard]] std::string parameter_tag() const override;
    void add_law_definitions(System_of_eqs& syst) override;
    void add_law_equations(System_of_eqs& syst) const override;
    void print_parameters(std::ostream& os) const override;

   private:
    /// Omega_max / Omega_c.
    double lambda1;
    /// Omega_eq / Omega_c.
    double lambda2;
    /// The law in units of its equatorial values.
    Uryu8_profile profile;
    /// j on the stellar surface at the equator (unknown of the system).
    double j_eq = 0.;
    /// Profile parameters passed to the operators of the system.
    Param profile_params;
};

/**
 * @brief Rotation law of a config (`differential_rotation`: `law` = `keh` or
 * `uryu8` in any case).
 * @tparam config_t Configurator type of an isolated neutron star
 * @param bconfig config; `p` and `q` default to 1 and 3
 * @return the law
 * @throws Collective_error If the law is unknown or a parameter of uryu8 is
 * missing or out of range.
 */
template <class config_t>
[[nodiscard]] std::unique_ptr<Rotation_law> make_rotation_law(
    config_t& bconfig);

/// Omega_max / Omega_c and Omega_eq / Omega_c of the uryu8 law.
struct Uryu8_ratios {
    /// Omega_max / Omega_c.
    double lambda1;
    /// Omega_eq / Omega_c.
    double lambda2;
};

/**
 * @brief Ratios to solve for between a uniformly rotating star and the uryu8
 * law of a config: Newton's method does not converge from a uniformly rotating
 * star to a large change of both ratios.
 * @tparam config_t Configurator type of an isolated neutron star
 * @param bconfig config of the star
 * @return equidistant ratios, at most default_lambda1_step and
 * default_lambda2_step apart, without uniform rotation and the target; empty
 * for the other laws
 */
template <class config_t>
[[nodiscard]] std::vector<Uryu8_ratios> uryu8_start_ratios(config_t& bconfig);

/// Largest step of Omega_max / Omega_c of uryu8_start_ratios().
constexpr double default_lambda1_step = 0.125;
/// Largest step of Omega_eq / Omega_c of uryu8_start_ratios().
constexpr double default_lambda2_step = 0.0625;

/**
 * @brief Write the length scales of a law to the config (`A`, `B`).
 * @tparam config_t Configurator type of an isolated neutron star
 * @param law rotation law of a solved system
 * @param bconfig config; `A` and `B` are set, or unset where the law has none
 */
template <class config_t>
void save_rotation_law_scales(Rotation_law const& law, config_t& bconfig) {
    using namespace FUKA_Config;
    auto const [A, B] = law.scales();
    bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_A) = A;
    bconfig.set_diffrot(DIFFROT_PARAMS::DIFF_B) = B;
}

/** @}*/
}  // namespace Kadath::FUKA_Solvers

#include "rotation_law_imp.cpp"
