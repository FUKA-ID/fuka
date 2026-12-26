/**
 * @file FUKA_XCTS_Binary_base.hpp
 * @author Samuel Tootle
 * @brief State, I/O, regrid and refinement transfer shared by the binary XCTS
 * solvers: the metric part (BBH, BNS, BHNS) and the matter part (BNS, BHNS).
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <iostream>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "Configurator/config_binary.hpp"
#include "EOS/EOS.hh"
#include "FUKA_Solvers/FUKA_XCTS_Solver_base.hpp"
#include "FUKA_Solvers/utilities/binary/binary_setup.hpp"
#include "FUKA_Solvers/utilities/binary/binary_syst.hpp"
#include "FUKA_Solvers/utilities/config/config_utils.hpp"
#include "FUKA_Solvers/utilities/fields/scalar_calculations.hpp"
#include "FUKA_Solvers/utilities/refinement/binary_layout.hpp"
#include "FUKA_Solvers/utilities/sequences/parameter_sequence.hpp"
#include "FUKA_Solvers/utilities/solver/format_settings.hpp"

/** \addtogroup Solver_base
 * \ingroup FUKA
 * @{
 */
namespace Kadath::FUKA_Solvers {

/**
 * @brief Solution fields of a binary on a new space, as the regrid and the
 * refinement write them: conformal factor, lapse, shift and, with matter,
 * log-enthalpy and velocity potential. Not copyable (the fields refer to the
 * basis).
 * @tparam space_t binary space type
 */
template <class space_t>
struct Binary_solution_fields {
    Base_tensor basis;           ///< Cartesian basis of the shift
    Scalar conf;                 ///< conformal factor
    Scalar lapse;                ///< lapse
    Vector shift;                ///< shift
    std::optional<Scalar> logh;  ///< log-enthalpy (with matter)
    std::optional<Scalar> phi;   ///< velocity potential (with matter)

    /**
     * @param space the new space
     * @param matter whether the solution has matter fields
     */
    Binary_solution_fields(space_t const& space, bool const matter)
        : basis(space, CARTESIAN_BASIS),
          conf(space),
          lapse(space),
          shift(space, CON, basis) {
        if (matter) {
            logh.emplace(space);
            phi.emplace(space);
        }
    }

    Binary_solution_fields(Binary_solution_fields const&) = delete;
    Binary_solution_fields& operator=(Binary_solution_fields const&) = delete;

    /// The scalars in the order of refinement_fields: conformal factor,
    /// lapse, shift components, then log-enthalpy and velocity potential.
    [[nodiscard]] std::vector<Scalar*> scalars() {
        std::vector<Scalar*> v{&conf,
                               &lapse,
                               &shift.set(1),
                               &shift.set(2),
                               &shift.set(3)};
        if (logh)
            v.insert(v.end(), {&*logh, &*phi});
        return v;
    }

    /// The metric scalars: conformal factor, lapse, shift components.
    [[nodiscard]] std::vector<Scalar*> metric() {
        auto v = scalars();
        v.resize(5);
        return v;
    }

    /// Standard spectral bases of every field.
    void std_base() {
        conf.std_base();
        lapse.std_base();
        shift.std_base();
        if (logh) {
            logh->std_base();
            phi->std_base();
        }
    }

    /**
     * @brief Save the space and the fields as the config's solution
     * (bco_utils::save_to_file).
     * @tparam config_t Configurator type
     * @param space the space of the fields
     * @param target config of the solution, filename and outputdir set;
     * written
     */
    template <class config_t>
    void save(space_t& space, config_t& target) {
        if (logh)
            bco_utils::save_to_file(space,
                                    target,
                                    conf,
                                    lapse,
                                    shift,
                                    *logh,
                                    *phi);
        else
            bco_utils::save_to_file(space, target, conf, lapse, shift);
    }
};

/// Asymptotic quantities of a binary system.
struct Asymptotic_diagnostics {
    double Px;    ///< ADM linear momentum, x component
    double Py;    ///< ADM linear momentum, y component
    double Pz;    ///< ADM linear momentum, z component
    double Madm;  ///< ADM mass
    double Mk;    ///< Komar mass
};

/// Angular momenta of a binary system.
struct Angular_momenta {
    double Jadm;  ///< ADM angular momentum
    double S1;    ///< quasi-local spin of the first companion
    double S2;    ///< quasi-local spin of the second companion
};

/// Quantities of a black hole on its horizon.
struct Hole_diagnostics {
    double Mirr;  ///< irreducible mass
    double Mch;   ///< Christodoulou mass
    double S;     ///< quasi-local spin
    double R;     ///< equatorial coordinate radius of the horizon
};

/// Stages that carry the resolution steps of a binary solver
/// (FUKA_XCTS_Binary_base::solve_stages).
struct Binary_resolution_stepping {
    /// Stages after which the resolution is stepped, when enabled; when none
    /// of them is, the last enabled stage carries the steps.
    std::vector<FUKA_Config::STAGES> stages;
    /// Without a step, regrid once at the same resolution after a solve of
    /// one of `stages` (step_resolution_or_fit).
    bool fit_same_resolution = false;
    /// Only `stages` carry the resolution steps and the refinement (no
    /// fallback to the last enabled stage): the later stages of a binary
    /// with a star rescale its matter without solving hydrostatic
    /// equilibrium, so they are solved on the grid of `stages`.
    bool stages_only = false;
};

/// Quantities of a neutron star.
struct Star_diagnostics {
    double Mb;    ///< baryonic mass
    double Mql;   ///< quasi-local ADM mass
    double S;     ///< quasi-local spin, just outside the star
    double Rmin;  ///< smallest coordinate radius of the surface
    double Rmax;  ///< largest coordinate radius of the surface
    double Hc;    ///< central specific enthalpy
};

/**
 * @brief Binary solution: conformal factor, lapse and shift on a binary
 * space, the resolution sequence, and the binary coordinate-field update.
 * The solution file starts with (space, P, N, beta); solvers with matter
 * append their fields (load_matter_fields).
 *
 * The companions' domains come from refinement::companions, the layout
 * functions of the space type from bbh_layout.hpp, bns_layout.hpp and
 * bhns_layout.hpp (included through binary_setup.hpp). The base implements,
 * once for every binary, the converged file name, the regrid (uniform:
 * write_uniform_regrid; refined: write_raised_layout), the stage loop with
 * the resolution steps (solve_stages) and the refinement transfer
 * (has_layout, layout_of_space, refinement_domains, write_layout_solution);
 * a solver overrides refinement_globals.
 *
 * @tparam space_t binary space (Space_bin_bh, Space_bin_ns, Space_bhns)
 */
template <class space_t>
struct FUKA_XCTS_Binary_base
    : public FUKA_XCTS_Solver_base<
          space_t,
          FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>,
          refinement::Binary_layout,
          FUKA_Config::BIN_PARAMS> {
    using solver_base_t = FUKA_XCTS_Solver_base<
        space_t,
        FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>,
        refinement::Binary_layout,
        FUKA_Config::BIN_PARAMS>;
    using typename solver_base_t::base_config_t;
    using typename solver_base_t::base_space_t;
    using typename solver_base_t::cfary_t;
    using typename solver_base_t::cfgen_t;
    using bin_res_seq_t = typename solver_base_t::res_seq_t;
    using fields_t = Binary_solution_fields<space_t>;

    // Solution
    ptr_data_member(Scalar, conformal_factor, unique);
    ptr_data_member(Scalar, lapse, unique);
    ptr_data_member(Vector, shift, unique);

    // x-coordinates of the companions' centers and of the outer domains
    internal_variable(double, xc1);
    internal_variable(double, xc2);
    internal_variable(double, xo);

   protected:
    using solver_base_t::basis;
    using solver_base_t::bconfig;
    using solver_base_t::cfields;
    using solver_base_t::coord_vectors;
    using solver_base_t::fmet;
    using solver_base_t::ndom;
    using solver_base_t::outputdir;
    using solver_base_t::rank;
    using solver_base_t::resolution;
    using solver_base_t::solver_stage;
    using solver_base_t::space;
    using solver_base_t::syst;

    /// Solver prefix of the file names (BBH, BNS, BHNS).
    std::string const prefix;

    /**
     * @param config_ config of the solution (owned by the caller)
     * @param res_ resolution sequence (BIN_RES)
     * @param outputdir_ output directory
     * @param rank_ MPI rank
     * @param prefix_ solver prefix of the file names
     */
    FUKA_XCTS_Binary_base(base_config_t* config_,
                          bin_res_seq_t const& res_,
                          std::string const& outputdir_,
                          int const rank_,
                          std::string const& prefix_)
        : solver_base_t(config_, res_, outputdir_, rank_),
          xc1(0),
          xc2(0),
          xo(0),
          prefix(prefix_) {
        if (rank == 0)
            std::cout << *resolution << std::endl;
    }

    /// Whether a companion is a star (the solution has matter fields).
    [[nodiscard]] static bool has_matter(space_t const& s) {
        auto const c = refinement::companions(s);
        return !c[0].hole || !c[1].hole;
    }

    /// Whether each companion of a space is a black hole.
    [[nodiscard]] static std::array<bool, 2> holes(space_t const& s) {
        auto const c = refinement::companions(s);
        return {c[0].hole, c[1].hole};
    }

    /// Masses of the companions: Christodoulou mass of a hole, ADM mass at
    /// infinite separation of a star.
    [[nodiscard]] std::array<double, 2> companion_masses() const {
        auto const h = holes(*space);
        auto const mass = [&](int const c, FUKA_Config::NODES const bco) {
            return (*bconfig)(h[c] ? FUKA_Config::BCO_PARAMS::MCH
                                   : FUKA_Config::BCO_PARAMS::MADM,
                              bco);
        };
        return {mass(0, FUKA_Config::NODES::BCO1),
                mass(1, FUKA_Config::NODES::BCO2)};
    }

    /// Read the space from an open solution file.
    virtual std::unique_ptr<base_space_t> read_space(FILE* ff) const {
        return std::make_unique<base_space_t>(ff);
    }

    void initialize_support_containers() override {
        basis = std::make_unique<Base_tensor>(shift->get_basis());
        fmet = std::make_unique<Metric_flat>(*space, *basis);
        cfields = std::make_unique<cfgen_t>(*space);
        coord_vectors =
            std::make_unique<cfary_t>(default_binary_vector_ary(*space));

        auto const [c1, c2] = refinement::companions(*space);
        xc1 = bco_utils::get_center(*space, c1.nucleus);
        xc2 = bco_utils::get_center(*space, c2.nucleus);
        xo = bco_utils::get_center(*space, ndom - 1);
    }

    void save_solution_to_file() const override {
        bconfig->set_outputdir(outputdir);
        Kadath::bco_utils::save_to_file(*space,
                                        *bconfig,
                                        *conformal_factor,
                                        *lapse,
                                        *shift);
    }

    /// Read the fields stored after (P, N, beta).
    virtual void load_matter_fields(FILE* /*ff*/) {}

    /// @throws std::runtime_error if the solution file cannot be opened
    void load_solution_from_file() override {
        std::string const spacein{bconfig->space_filename()};
        FILE* ff1 = fopen(spacein.c_str(), "r");
        if (ff1 == nullptr)
            throw std::runtime_error("cannot open " + spacein);

        space = read_space(ff1);
        conformal_factor = std::make_unique<Scalar>(*space, ff1);
        lapse = std::make_unique<Scalar>(*space, ff1);
        shift = std::make_unique<Vector>(*space, ff1);
        load_matter_fields(ff1);
        fclose(ff1);

        conformal_factor->coef();
        lapse->coef();
        shift->coef();

        ndom = space->get_nbr_domains();
    }

    void update_coordinate_fields() override {
        Kadath::update_fields(*cfields,
                              *coord_vectors,
                              {},
                              xo,
                              xc1,
                              xc2,
                              syst.get());
    }

    /// A solution with other shell counts around the companions or inside
    /// the stars is not reused (binary_setup::same_shell_counts).
    bool is_compatible_solution(base_config_t& old_config) override {
        return binary_setup::same_shell_counts(*bconfig, old_config);
    }

    /// The orbit of the eccentricity reduction (ADOT, ECC_OMEGA) is this
    /// run's, set or unset, whatever the reused solution's file states.
    void keep_prescribed_parameters(base_config_t& old_config) const override {
        for (auto const idx : {FUKA_Config::BIN_PARAMS::ADOT,
                               FUKA_Config::BIN_PARAMS::ECC_OMEGA})
            old_config.set(idx) = bconfig->set(idx);
    }

    /**
     * @brief Integral of a definition of the current system over a domain
     * boundary.
     * @param def name of the definition
     * @param dom the domain
     * @param bc its boundary (INNER_BC, OUTER_BC)
     * @return the integral
     */
    [[nodiscard]] double surface_integral(char const* def,
                                          int const dom,
                                          int const bc) const {
        Val_domain integrand(syst->give_val_def(def)()(dom));
        return space->get_domain(dom)->integ(integrand, bc);
    }

    /// ADM linear momentum, ADM and Komar masses at infinity (needs the
    /// stage's system).
    [[nodiscard]] Asymptotic_diagnostics asymptotic_diagnostics() const {
        int const outer = ndom - 1;
        return {surface_integral("intPx", outer, OUTER_BC),
                surface_integral("intPy", outer, OUTER_BC),
                surface_integral("intPz", outer, OUTER_BC),
                surface_integral("intMadm", outer, OUTER_BC),
                surface_integral("intMk", outer, OUTER_BC)};
    }

    /**
     * @brief Total and spin angular momenta of the loaded solution, whatever
     * its stage. The coordinate fields must be up to date.
     * @return ADM angular momentum, quasi-local spins on the horizon of a hole
     * or just outside a star
     */
    [[nodiscard]] Angular_momenta measure_angular_momenta() const {
        System_of_eqs measured(*space, 0, ndom - 1);
        fmet->set_system(measured, "f");
        measured.add_cst("4piG", (*bconfig)(FUKA_Config::BIN_PARAMS::QPIG));
        binary_syst::add_coordinate_fields(measured, *coord_vectors);
        measured.add_cst("P", *conformal_factor);
        measured.add_cst("N", *lapse);
        measured.add_cst("bet", *shift);
        binary_syst::add_metric_defs(measured);

        auto const integral =
            [&](char const* def, int const dom, int const bc) {
                Val_domain integrand(measured.give_val_def(def)()(dom));
                return space->get_domain(dom)->integ(integrand, bc);
            };
        auto const spin_boundary = [](refinement::Companion_domains const& c) {
            return c.hole ? INNER_BC : OUTER_BC;
        };
        auto const [c1, c2] = refinement::companions(*space);
        // arXiv:2103.09911 eq. (28)
        measured.add_def(c1.surface + 1,
                         "intS1 = A_ij * mm^i * sm^j / 2. / 4piG");
        measured.add_def(c2.surface + 1,
                         "intS2 = A_ij * mp^i * sp^j / 2. / 4piG");
        // rotation about the center of mass (-xaxis, yaxis)
        auto const shift_of = [&](FUKA_Config::BIN_PARAMS const axis) {
            double const value = bconfig->set(axis);
            return std::isnan(value) ? 0. : value;
        };
        measured.add_cst("xaxis", shift_of(FUKA_Config::BIN_PARAMS::COM));
        measured.add_cst("yaxis", shift_of(FUKA_Config::BIN_PARAMS::COMY));
        measured.add_def("Morb^i = mg^i + xaxis * ey^i + yaxis * ex^i");
        // arXiv:2103.09911 eq. (25)
        measured.add_def(ndom - 1,
                         "intJ = multr(A_ij * Morb^i * einf^j) / 2. / 4piG");
        return {integral("intJ", ndom - 1, OUTER_BC),
                integral("intS1", c1.surface + 1, spin_boundary(c1)),
                integral("intS2", c2.surface + 1, spin_boundary(c2))};
    }

    /**
     * @brief PN estimate of ECC_OMEGA and ADOT: the 3.5PN orbit at the
     * separation that reproduces the ADM angular momentum of the loaded
     * solution (bco_utils::pn_matched_separation), with its quasi-local spins.
     * For the initial guess, or without such a separation, the orbit at the
     * coordinate distance. Every rank gets the values of rank 0. Collective.
     */
    void estimate_ecc_red_orbit() {
        update_coordinate_fields();
        auto& cfg = *bconfig;
        auto const [M1, M2] = companion_masses();
        double const distance = cfg(FUKA_Config::BIN_PARAMS::DIST);
        auto pn = configured_pn_binary(cfg, M1, M2);
        std::optional<double> matched;
        bool const is_guess = fs::path(cfg.config_filename()).stem() ==
                              binary_guess_name;
        if (!is_guess) {
            auto const [J, S1, S2] = measure_angular_momenta();
            pn.chi1 = S1 / (M1 * M1);
            pn.chi2 = S2 / (M2 * M2);
            matched = bco_utils::pn_matched_separation(
                pn,
                J,
                cfg.set(FUKA_Config::BIN_PARAMS::GOMEGA),
                distance);
        }
        double const separation = matched.value_or(distance);
        auto const orbit = bco_utils::pn_orbit(pn, separation);
        // the radial velocity is adot times the coordinate position:
        // pn_orbit_theory.md eq. (4)
        std::array<double, 2> estimate{orbit.omega, orbit.drdt / distance};
        // every rank solves for the same orbit and forms the same file name
        MPI_Bcast(estimate.data(), 2, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        cfg.set(FUKA_Config::BIN_PARAMS::ECC_OMEGA) = estimate[0];
        cfg.set(FUKA_Config::BIN_PARAMS::ADOT) = estimate[1];

        if (rank != 0)
            return;
        std::ios_base::fmtflags const flags(std::cout.flags());
        std::cout << "### Using PN estimate for adot and omega! ###\n"
                  << FORMAT << "PN separation: " << separation
                  << (matched ? " (matched to the ADM angular momentum)"
                              : " (coordinate distance: none matched)")
                  << '\n'
                  << FORMAT << "Distance: " << distance << '\n'
                  << FORMAT << "Spins: " << pn.chi1 << ", " << pn.chi2 << '\n'
                  << FORMAT << "PN omega: " << estimate[0] << '\n'
                  << FORMAT << "PN adot: " << estimate[1] << std::endl;
        if (orbit.drdt >= 0.)
            std::cout << "Warning: no PN inspiral at this separation (inside "
                         "the innermost stable orbit); set ecc_omega and adot"
                      << std::endl;
        std::cout.flags(flags);
    }

    /**
     * @brief Orbital frequency and radial velocity of the eccentricity
     * reduction: the configured pair if both are set and USE_PN is off,
     * otherwise the PN estimate of both (estimate_ecc_red_orbit). GOMEGA is set to
     * ECC_OMEGA. Call it once, on the solution the first ECC_RED solve starts
     * from: resolution steps and refinement passes keep the orbit. Collective.
     */
    void set_ecc_red_orbit() {
        auto& cfg = *bconfig;
        if (std::isnan(cfg.set(FUKA_Config::BIN_PARAMS::ECC_OMEGA)) ||
            std::isnan(cfg.set(FUKA_Config::BIN_PARAMS::ADOT)) ||
            cfg.control(FUKA_Config::CONTROLS::USE_PN))
            estimate_ecc_red_orbit();
        cfg.set(FUKA_Config::BIN_PARAMS::GOMEGA) =
            cfg(FUKA_Config::BIN_PARAMS::ECC_OMEGA);
    }

    /**
     * @brief Quantities of a hole (needs the stage's system): irreducible
     * mass from intMsq on the horizon, Christodoulou mass, spin from the
     * spin integrand on a boundary of the first shell outside the horizon.
     * @param c the hole's domains
     * @param spin name of its spin integrand
     * @param spin_bc boundary of the spin integral (INNER_BC: the horizon)
     * @return the quantities
     */
    [[nodiscard]] Hole_diagnostics hole_diagnostics(
        refinement::Companion_domains const& c,
        char const* spin,
        int const spin_bc) const {
        Hole_diagnostics h{};
        double const mirrsq =
            surface_integral("intMsq", c.surface + 1, INNER_BC);
        h.Mirr = std::sqrt(mirrsq);
        h.S = surface_integral(spin, c.surface + 1, spin_bc);
        h.Mch = std::sqrt(mirrsq + h.S * h.S / 4. / mirrsq);
        h.R = bco_utils::get_radius(space->get_domain(c.surface), EQUI);
        return h;
    }

    /**
     * @brief Print the header of the diagnostics: iteration, error, orbital
     * frequency (and ADOT if set), center-of-mass shift and ADM momentum.
     * @param ite Newton iteration
     * @param conv error of the iteration
     * @param a asymptotic quantities
     */
    void print_binary_diagnostics(int const ite,
                                  double const conv,
                                  Asymptotic_diagnostics const& a) const {
        auto& cfg = *bconfig;
        std::cout << std::string(42, '=') << std::endl
                  << FORMAT << "Iter: " << ite << std::endl
                  << FORMAT << "Error: " << conv << std::endl
                  << FORMAT << "Omega: " << cfg(FUKA_Config::BIN_PARAMS::GOMEGA)
                  << std::endl;
        if (!std::isnan(cfg.set(FUKA_Config::BIN_PARAMS::ADOT)))
            std::cout << FORMAT
                      << "Adot: " << cfg(FUKA_Config::BIN_PARAMS::ADOT)
                      << std::endl;
        std::cout << FORMAT << "Axis: " << cfg(FUKA_Config::BIN_PARAMS::COM)
                  << std::endl
                  << FORMAT << "Padm: " << "[" << a.Px << ", " << a.Py << ", "
                  << a.Pz << "]\n";
    }

    /**
     * @brief Print the quantities of a hole.
     * @param name name of the hole (prefix of every line)
     * @param h its quantities
     * @param bco its companion node (spin frequency OMEGA)
     */
    void print_hole_diagnostics(std::string const& name,
                                Hole_diagnostics const& h,
                                FUKA_Config::NODES const bco) const {
        std::cout << "\n"
                  << FORMAT << (name + "-Mirr: ") << h.Mirr << std::endl
                  << FORMAT << (name + "-Mch: ") << h.Mch << std::endl
                  << FORMAT << (name + "-R: ") << h.R << std::endl
                  << FORMAT << (name + "-S: ") << h.S << std::endl
                  << FORMAT << (name + "-Chi: ") << h.S / h.Mch / h.Mch
                  << std::endl
                  << FORMAT << (name + "-Omega: ")
                  << (*bconfig)(FUKA_Config::BCO_PARAMS::OMEGA, bco)
                  << std::endl;
    }

    /**
     * @brief Global quantities of the binary for the refinement log: ADM and
     * Komar masses, orbital frequency, center-of-mass shift, ADM momentum Py.
     * @param a asymptotic quantities
     * @return name, value
     */
    [[nodiscard]] std::vector<std::pair<std::string, double>> binary_globals(
        Asymptotic_diagnostics const& a) const {
        return {{"Madm", a.Madm},
                {"Mk", a.Mk},
                {"Omega", (*bconfig)(FUKA_Config::BIN_PARAMS::GOMEGA)},
                {"Axis", (*bconfig)(FUKA_Config::BIN_PARAMS::COM)},
                {"Py", a.Py}};
    }

    /**
     * @brief Append a hole's quantities to the refinement globals: Mirr,
     * chi, R, Omega (prefixed with the hole's name).
     * @param g the globals
     * @param name name of the hole
     * @param h its quantities
     * @param bco its companion node
     */
    void add_hole_globals(std::vector<std::pair<std::string, double>>& g,
                          std::string const& name,
                          Hole_diagnostics const& h,
                          FUKA_Config::NODES const bco) const {
        g.insert(g.end(),
                 {{name + "-Mirr", h.Mirr},
                  {name + "-chi", h.S / h.Mch / h.Mch},
                  {name + "-R", h.R},
                  {name + "-Omega",
                   (*bconfig)(FUKA_Config::BCO_PARAMS::OMEGA, bco)}});
    }

    /**
     * @brief Uniform regrid (rank 0 only): a new space at the target's
     * BIN_RES with bounds from the current solution, the fields imported.
     *
     * Unless USE_CONFIG_VARS, the companions' radii come from the solution
     * (bco_utils::update_config_BH_radii / update_config_NS_radii) and the
     * domain radii are reset (binary_setup::set_domain_radii: REXT = 2 DIST,
     * the companions' outer and minimal shell radii). The companions' shells
     * follow the radial derivative of the conformal factor outside their
     * interiors (bco_utils::set_arb_boundsv3). Before the import, the metric
     * fields are extended into the excised shells and the velocity potential
     * across the stellar surfaces; the new adapted pairs follow the current
     * stellar surfaces. After it, the matter is zero outside the stars and
     * the metric inside the horizons.
     *
     * @param target config of the regridded solution, filename and outputdir
     * set; Q, OUTER_SHELLS and the radii above are written
     */
    void write_uniform_regrid(base_config_t& target) const override {
        auto const comps = refinement::companions(*space);
        std::array<FUKA_Config::NODES, 2> const node{FUKA_Config::NODES::BCO1,
                                                     FUKA_Config::NODES::BCO2};
        bool const use_config =
            target.control(FUKA_Config::CONTROLS::USE_CONFIG_VARS);

        // fields are extended before the import: work on copies so the
        // solver keeps its state
        std::vector<Scalar> old;
        for (Scalar const* f : this->refinement_fields())
            old.push_back(*f);

        for (int c = 0; c < 2; ++c) {
            if (use_config)
                break;
            if (comps[c].hole)
                bco_utils::update_config_BH_radii(*space,
                                                  target,
                                                  comps[c].surface,
                                                  old[0],
                                                  node[c]);
            else
                bco_utils::update_config_NS_radii(*space,
                                                  target,
                                                  comps[c].surface,
                                                  node[c]);
        }
        if (std::isnan(target.set(FUKA_Config::BIN_PARAMS::OUTER_SHELLS)))
            target.set(FUKA_Config::BIN_PARAMS::OUTER_SHELLS) = 0;
        binary_setup::set_mass_ratio(target, holes(*space));
        if (!use_config)
            binary_setup::set_domain_radii(target);

        std::vector<int> interiors;
        for (auto const& c : comps)
            for (int const d : refinement::interior_domains(c))
                interiors.push_back(d);
        Scalar drPsi(compute_drPsi(*space,
                                   old[0],
                                   Metric_flat(*space, shift->get_basis()),
                                   interiors,
                                   space->OUTER));
        std::array<std::vector<double>, 2> bounds;
        for (int c = 0; c < 2; ++c)
            bounds[c] = bco_utils::set_arb_boundsv3(target,
                                                    drPsi,
                                                    comps[c].surface + 1,
                                                    node[c]);

        space_t new_space(
            binary_setup::uniform_binary_space<space_t>(target,
                                                        space->get_type_base(),
                                                        bounds,
                                                        holes(*space)));
        refinement::print_layout_table("Regrid", *space, new_space);

        bool const matter = has_matter(*space);
        for (auto const& c : comps) {
            if (c.hole) {
                std::vector<Scalar*> metric;
                for (int q = 0; q < 5; ++q)
                    metric.push_back(&old[q]);
                extend_into_excision(*space, c.nucleus, metric);
            } else {
                bco_utils::update_adapted_field(
                    old[6],
                    c.surface,
                    c.surface + 1,
                    &domain_as<Domain_shell_inner_adapted>(*space,
                                                           c.surface + 1),
                    INNER_BC);
            }
        }
        refinement::map_star_surfaces(*space, new_space);

        fields_t f(new_space, matter);
        auto const fields = f.scalars();
        for (Scalar* s : fields)
            s->annule_hard();
        f.conf = 1.;
        f.lapse = 1.;
        for (std::size_t q = 0; q < fields.size(); ++q)
            fields[q]->import(old[q]);
        if (matter)
            annule_domains({&*f.logh, &*f.phi},
                           refinement::domains_outside_stars(new_space));
        annule_domains(f.metric(), refinement::excised_domains(new_space));
        f.std_base();
        f.save(new_space, target);
    }

   public:
    /// Members a revert needs (Solution_snapshot).
    static constexpr auto snapshot_members() {
        return std::make_tuple(&FUKA_XCTS_Binary_base::space,
                               &FUKA_XCTS_Binary_base::bconfig,
                               &FUKA_XCTS_Binary_base::conformal_factor,
                               &FUKA_XCTS_Binary_base::lapse,
                               &FUKA_XCTS_Binary_base::shift);
    }

    /**
     * @brief Converged filename
     * `<prefix>[_<stage>].[<eos>.]<dist>.<chi1>.<chi2>.<Mtot>.q<q>.r<res>`,
     * in the eccentricity reduction (ECC_RED) with its orbit
     * `.o<ECC_OMEGA>.a<ADOT>` before `.r<res>` (res: BIN_RES;
     * masses: Christodoulou mass of a hole, ADM mass of a star; the EOS of
     * the first companion with matter). Sets Q in the config
     * (binary_setup::set_mass_ratio).
     * @param stage stage name (none if empty)
     * @return the file name, without extension
     */
    std::string converged_filename(std::string const stage) const override {
        auto& cfg = *bconfig;
        auto const h = holes(*space);
        binary_setup::set_mass_ratio(cfg, h);
        auto const [m1, m2] = companion_masses();

        std::stringstream ss;
        ss << prefix;
        if (!stage.empty())
            ss << "_" << stage;
        ss << ".";
        if (!h[0])
            ss << extract_eos_name(cfg, FUKA_Config::NODES::BCO1) << ".";
        else if (!h[1])
            ss << extract_eos_name(cfg, FUKA_Config::NODES::BCO2) << ".";
        ss << cfg(FUKA_Config::BIN_PARAMS::DIST) << "."
           << cfg(FUKA_Config::BCO_PARAMS::CHI, FUKA_Config::NODES::BCO1) << "."
           << cfg(FUKA_Config::BCO_PARAMS::CHI, FUKA_Config::NODES::BCO2) << "."
           << m1 + m2 << ".q" << cfg(FUKA_Config::BIN_PARAMS::Q) << ".";
        if (this->solver_stage == FUKA_Config::STAGES::ECC_RED)
            ss << "o" << cfg(FUKA_Config::BIN_PARAMS::ECC_OMEGA) << ".a"
               << cfg(FUKA_Config::BIN_PARAMS::ADOT) << ".";
        ss << resolution_tag(int(cfg(FUKA_Config::BIN_PARAMS::BIN_RES)));
        return ss.str();
    }

    /**
     * @brief Step the resolution towards the final one
     * (step_resolution_to_space). solve_stages decides after which stages.
     * @return whether a regrid is needed
     */
    bool increment_resolution() override {
        return this->step_resolution_to_space();
    }

    /**
     * @brief Solve the enabled stages in solve order with the resolution
     * steps and the refinement, one rule for every binary: after a stepping
     * stage the resolution is stepped up to the final one
     * (step_resolution_or_fit: regrid and solve that stage again at each
     * step), and after the last stepping stage the solution is refined
     * (CONTROLS::REFINE). The stepping stages are the enabled ones of
     * `stepping.stages`, or, if none of them is enabled, the last enabled
     * stage (none with `stepping.stages_only`). So the stages before the
     * first stepping stage are solved at the initial resolution only, the
     * stages after the last one on its final (refined) grid. Collective.
     *
     * The orbit of ECC_RED is set once, before its first solve
     * (set_ecc_red_orbit).
     *
     * @tparam solve_stage_f bool f(STAGES): solve one stage (its file
     * names and variants), return false if a converged solution was reused
     * @tparam refine_f void f(): refine the current solution
     * @param order the solver's stages in solve order
     * @param stepping the solver's stepping stages
     * @param solve_stage the stage solve
     * @param refine the refinement (refinement::refine_solution)
     * @throws Collective_error with `stepping.stages_only` if the resolution
     * sequence has steps left and none of `stepping.stages` is enabled
     */
    template <class solve_stage_f, class refine_f>
    void solve_stages(std::vector<FUKA_Config::STAGES> const& order,
                      Binary_resolution_stepping const& stepping,
                      solve_stage_f&& solve_stage,
                      refine_f&& refine) {
        // a reused solution replaces the config's stages: decide up front
        auto const enabled = bconfig->return_stages();
        auto const is_enabled = [&](FUKA_Config::STAGES const s) {
            return bool(enabled[s]);
        };
        auto const is_stepping = [&](FUKA_Config::STAGES const s) {
            return std::find(stepping.stages.begin(),
                             stepping.stages.end(),
                             s) != stepping.stages.end();
        };
        bool const own_stage = std::any_of(stepping.stages.begin(),
                                           stepping.stages.end(),
                                           is_enabled);
        auto const last =
            std::find_if(order.rbegin(), order.rend(), is_enabled);
        auto const carries = [&](FUKA_Config::STAGES const s) {
            return own_stage ? is_stepping(s)
                             : !stepping.stages_only && s == *last;
        };
        auto const last_carrier =
            std::find_if(order.rbegin(),
                         order.rend(),
                         [&](FUKA_Config::STAGES const s) {
                             return is_enabled(s) && carries(s);
                         });
        bool const refine_on = bconfig->control(FUKA_Config::CONTROLS::REFINE);
        if (last_carrier == order.rend()) {
            std::string const why =
                " is only done in a stage that solves hydrostatic "
                "equilibrium (" +
                binary_setup::stage_names(stepping.stages).substr(1) +
                "); the later stages only rescale the matter";
            int const res = int((*bconfig)(this->resolution->get_indices()));
            if (res < int(this->resolution->final()))
                throw Collective_error(
                    prefix + "_XCTS: stepping the resolution to " +
                    std::to_string(int(this->resolution->final())) + why +
                    ", and none is enabled");
            if (refine_on && this->rank == 0)
                std::cout << "Warning: refinement skipped: refinement" << why
                          << ", and none is enabled" << std::endl;
        }

        for (FUKA_Config::STAGES const s : order) {
            if (!is_enabled(s))
                continue;
            if (s == FUKA_Config::STAGES::ECC_RED)
                set_ecc_red_orbit();
            bool const solved = solve_stage(s);
            if (!carries(s))
                continue;
            this->step_resolution_or_fit(
                own_stage && stepping.fit_same_resolution && solved);
            if (refine_on && s == *last_carrier)
                refine();
        }
    }

    /**
     * @brief Regrid to the config's BIN_RES (regrid_to, file
     * `<prefix>_regrid` in lower case): a uniform space is rebuilt
     * (write_uniform_regrid), a refined one keeps its domains
     * (write_raised_layout). Collective.
     * @throws std::invalid_argument if BIN_RES is not admissible
     * (require_admissible_resolution)
     * @throws std::runtime_error if rank 0 could not write the regridded
     * solution
     */
    void regrid() override {
        this->require_admissible_resolution(prefix + "_XCTS::regrid");
        std::string name{prefix + "_regrid"};
        std::transform(name.begin(), name.end(), name.begin(), [](char c) {
            return char(std::tolower(static_cast<unsigned char>(c)));
        });
        this->regrid_to(name);
    }

    /// Whether the space has a layout (refinement::has_layout: false for a
    /// star with inner shells).
    [[nodiscard]] bool has_layout() const override {
        return refinement::has_layout(*space);
    }

    /**
     * @brief Layout (orders per domain, radii; a stellar surface at its
     * largest radius) of the current space (refinement::layout_of_space).
     * @return the layout
     * @throws std::invalid_argument for a star with inner shells
     */
    [[nodiscard]] refinement::Binary_layout layout_of_space() const override {
        return refinement::layout_of_space(*space);
    }

    /// Measured and splittable domains (refinement::binary_domains of the
    /// space type).
    [[nodiscard]] refinement::Binary_domains refinement_domains()
        const override {
        return refinement::binary_domains<space_t>(this->layout_of_space());
    }

    /// Fields refinement measures and carries over: conformal factor, lapse,
    /// shift components (the order write_layout_solution writes them).
    [[nodiscard]] std::vector<Scalar const*> refinement_fields()
        const override {
        return {conformal_factor.get(),
                lapse.get(),
                &(*shift)(1),
                &(*shift)(2),
                &(*shift)(3)};
    }

    /// Scale group of each refinement field: the shift components share one.
    [[nodiscard]] std::vector<int> refinement_scale_groups() const override {
        return {0, 1, 2, 2, 2};
    }

    /// Domains inside the horizons (refinement::excised_domains).
    [[nodiscard]] std::vector<int> excised_domains() const override {
        return refinement::excised_domains(*space);
    }

    /**
     * @brief Save the solution carried over exactly (refinement::
     * transfer_fields) onto a layout with the same bispheric region, with the
     * config describing it (binary_setup::set_layout_config). The stellar
     * surfaces are mapped onto the new adapted pairs, the metric is zero in
     * the excised domains. Rank 0 only.
     * @param target config of the new solution, filename and outputdir set
     * @param layout the new layout
     * @throws std::runtime_error on non-finite carried-over values
     */
    void write_layout_solution(
        base_config_t& target,
        refinement::Binary_layout const& layout) const override {
        space_t new_space(
            refinement::make_space<space_t>(space->get_type_base(), layout));
        refinement::map_star_surfaces(*space, new_space);
        fields_t f(new_space, has_matter(*space));
        auto const fields = f.scalars();
        refinement::transfer_fields(
            refinement::map_domains(this->layout_of_space(), layout),
            this->refinement_fields(),
            fields);
        annule_domains(f.metric(), refinement::excised_domains(new_space));
        f.std_base();
        refinement::require_finite(fields, "write_layout_solution");

        binary_setup::set_layout_config(target,
                                        layout,
                                        refinement::measured_floor_order(
                                            layout,
                                            refinement::binary_domains<space_t>(
                                                layout)));
        f.save(new_space, target);
    }

    void reset_all_ptrs() override {
        this->reset_support_containers();

        conformal_factor.reset(nullptr);
        lapse.reset(nullptr);
        shift.reset(nullptr);

        space.reset(nullptr);
    }
};

/**
 * @brief Binary solution with neutron-star matter: logarithmic enthalpy and
 * velocity potential after (P, N, beta) in the solution file, the EOS
 * operators' parameter, the enthalpy rescaling of the hydro-rescaling
 * stages, and the matter of the sampled constraints.
 *
 * @tparam space_t binary space (Space_bin_ns, Space_bhns)
 */
template <class space_t>
struct FUKA_XCTS_Binary_matter_base : public FUKA_XCTS_Binary_base<space_t> {
    using binary_base_t = FUKA_XCTS_Binary_base<space_t>;
    using typename binary_base_t::base_config_t;
    using typename binary_base_t::bin_res_seq_t;
    using typename binary_base_t::fields_t;

    ptr_data_member(Scalar, logh, unique);
    ptr_data_member(Scalar, phi, unique);
    /// Unscaled enthalpy of the hydro-rescaling stages (system constant).
    ptr_data_member(Scalar, logh_const, unique);

   protected:
    using binary_base_t::bconfig;
    using binary_base_t::conformal_factor;
    using binary_base_t::lapse;
    using binary_base_t::outputdir;
    using binary_base_t::shift;
    using binary_base_t::space;
    using binary_base_t::syst;

    /// Parameter of the EOS operators; System_of_eqs::add_ope keeps a
    /// pointer, so it lives as long as the solver.
    Param eos_param;
    /// Residual scaling factors of the stars' enthalpies (hydro-rescaling
    /// stages), per companion.
    std::array<double, 2> H_scale{};

    using binary_base_t::binary_base_t;

    void reset_support_containers() override {
        // refers to the space, rebuilt by the hydro-rescaling setup
        logh_const.reset(nullptr);
        binary_base_t::reset_support_containers();
    }

    void save_solution_to_file() const override {
        bconfig->set_outputdir(outputdir);
        Kadath::bco_utils::save_to_file(*space,
                                        *bconfig,
                                        *conformal_factor,
                                        *lapse,
                                        *shift,
                                        *logh,
                                        *phi);
    }

    void load_matter_fields(FILE* ff) override {
        logh = std::make_unique<Scalar>(*space, ff);
        phi = std::make_unique<Scalar>(*space, ff);
        logh->coef();
        phi->coef();
    }

    /// The hydro-rescaling stages solve for a rescaled enthalpy H: keep it.
    void post_newton_step() override {
        if (logh_const)
            *logh = syst->give_val_def("H");
    }

    /// EOS of the stars (eos_density_pressure<eos_t>) for the sampled
    /// constraints.
    [[nodiscard]] virtual eos_function_t constraint_eos_function() const = 0;

    /**
     * @brief Enthalpy of the hydro-rescaling stages: the previous solution's
     * H (constant Hconst) rescaled in each star, H = Hconst (1 + Hscale<n>)
     * for companion n with the variable Hscale<n> fixing its baryonic mass,
     * and H = Hconst outside the stars. Call before syst_init.
     */
    void add_rescaled_enthalpy() {
        logh_const = std::make_unique<Scalar>(*logh);
        logh_const->std_base();
        syst->add_cst("Hconst", *logh_const);

        auto const comps = refinement::companions(*space);
        for (int c = 0; c < 2; ++c) {
            if (comps[c].hole)
                continue;
            std::string const scale{"Hscale" + std::to_string(c + 1)};
            H_scale[c] = 0.;
            syst->add_var(scale.c_str(), H_scale[c]);
            // arXiv:2103.09911 eq. (66)
            std::string const def{"H = Hconst * (1. + " + scale + ")"};
            for (int const d : refinement::interior_domains(comps[c]))
                syst->add_def(d, def.c_str());
        }
        for (int const d : refinement::domains_outside_stars(*space))
            syst->add_def(d, "H = Hconst");
    }

    /**
     * @brief Field equations of every domain: binary_syst::add_matter_eqdefs
     * inside the stars, binary_syst::add_vacuum_eqdefs outside them.
     * @param zero_enthalpy hold H at zero outside the stars (stages where H
     * is a variable)
     */
    void add_field_eqdefs(bool const zero_enthalpy) {
        bool const corot = bconfig->control(FUKA_Config::CONTROLS::COROT_BIN);
        auto const outside = refinement::domains_outside_stars(*space);
        for (int d = 0; d < this->ndom; ++d) {
            if (std::find(outside.begin(), outside.end(), d) != outside.end())
                binary_syst::add_vacuum_eqdefs(*syst, d, corot, zero_enthalpy);
            else
                binary_syst::add_matter_eqdefs(*syst, d, corot);
        }
    }

    /**
     * @brief Stellar surface conditions: H = 0 and, unless corotating, the
     * velocity potential's surface condition and equations
     * (binary_syst::add_velocity_potential_eqs).
     */
    void add_star_surface_equations() {
        bool const corot = bconfig->control(FUKA_Config::CONTROLS::COROT_BIN);
        for (auto const& c : refinement::companions(*space)) {
            if (c.hole)
                continue;
            // arXiv:2103.09911 eqs. (56), (57)
            syst->add_eq_bc(c.surface, OUTER_BC, "H = 0");
            if (corot)
                continue;
            syst->add_eq_bc(c.surface, OUTER_BC, "V^i * D_i H = 0");
            binary_syst::add_velocity_potential_eqs(*syst,
                                                    c.nucleus,
                                                    c.surface);
        }
    }

    /**
     * @brief Write a star's central enthalpy HC and density NC (EOS eos_t)
     * from the solution's log-enthalpy at its center.
     * @tparam eos_t EOS type
     * @param c the star's domains
     * @param bco its companion node; HC and NC are set
     */
    template <class eos_t>
    void update_central_quantities(refinement::Companion_domains const& c,
                                   FUKA_Config::NODES const bco) {
        auto& cfg = *bconfig;
        cfg.set(FUKA_Config::BCO_PARAMS::HC, bco) =
            std::exp(bco_utils::get_boundary_val(c.nucleus, *logh, INNER_BC));
        cfg.set(FUKA_Config::BCO_PARAMS::NC, bco) =
            EOS<eos_t, DENSITY>::get(cfg(FUKA_Config::BCO_PARAMS::HC, bco));
    }

    /// Baryonic mass of companion n fixed to Mb<n> (each star).
    void add_baryonic_mass_equations() {
        auto const comps = refinement::companions(*space);
        for (int c = 0; c < 2; ++c) {
            if (comps[c].hole)
                continue;
            // arXiv:2103.09911 eq. (33)
            std::string const eq{"integvolume(intMb) = Mb" +
                                 std::to_string(c + 1)};
            space->add_eq_int_volume(*syst,
                                     comps[c].nucleus,
                                     comps[c].surface,
                                     eq.c_str());
        }
    }

    /**
     * @brief Quantities of a star (needs the stage's system): baryonic and
     * quasi-local ADM masses over its interior, spin from its spin integrand
     * just outside the surface, surface radii, central enthalpy.
     * @param c the star's domains
     * @param spin name of its spin integrand
     * @return the quantities
     */
    [[nodiscard]] Star_diagnostics star_diagnostics(
        refinement::Companion_domains const& c,
        char const* spin) const {
        Star_diagnostics s{};
        for (int const d : refinement::interior_domains(c)) {
            s.Mb += syst->give_val_def("intMb")()(d).integ_volume();
            s.Mql += syst->give_val_def("intM")()(d).integ_volume();
        }
        s.S = this->surface_integral(spin, c.surface + 1, OUTER_BC);
        auto const r = bco_utils::get_rmin_rmax(*space, c.surface);
        s.Rmin = r[0];
        s.Rmax = r[1];
        s.Hc =
            std::exp(bco_utils::get_boundary_val(c.nucleus, *logh, INNER_BC));
        return s;
    }

    /**
     * @brief Print the quantities of a star; chi is normalized by the ADM
     * mass at infinite separation, chi_ql by the quasi-local mass.
     * @param name name of the star (prefix of every line)
     * @param s its quantities
     * @param bco its companion node (MADM, spin frequency OMEGA)
     */
    void print_star_diagnostics(std::string const& name,
                                Star_diagnostics const& s,
                                FUKA_Config::NODES const bco) const {
        double const madm = (*bconfig)(FUKA_Config::BCO_PARAMS::MADM, bco);
        std::cout << "\n"
                  << FORMAT << (name + "-Mb: ") << s.Mb << std::endl
                  << FORMAT << (name + "-Mql: ") << s.Mql << std::endl
                  << FORMAT << (name + "-S: ") << s.S << std::endl
                  << FORMAT << (name + "-Chi: ") << s.S / madm / madm
                  << std::endl
                  << FORMAT << (name + "-Chi_ql: ") << s.S / s.Mql / s.Mql
                  << std::endl
                  << FORMAT << (name + "-Omega: ")
                  << (*bconfig)(FUKA_Config::BCO_PARAMS::OMEGA, bco)
                  << std::endl
                  << FORMAT << (name + "-R: ") << s.Rmin << " " << s.Rmax
                  << std::endl
                  << FORMAT << (name + "-Hc: ") << s.Hc << std::endl;
    }

    /**
     * @brief Append a star's quantities to the refinement globals: Mb, Mql,
     * Rmin, Rmax, Hc, chi, Omega (prefixed with the star's name).
     * @param g the globals
     * @param name name of the star
     * @param s its quantities
     * @param bco its companion node
     */
    void add_star_globals(std::vector<std::pair<std::string, double>>& g,
                          std::string const& name,
                          Star_diagnostics const& s,
                          FUKA_Config::NODES const bco) const {
        double const madm = (*bconfig)(FUKA_Config::BCO_PARAMS::MADM, bco);
        g.insert(g.end(),
                 {{name + "-Mb", s.Mb},
                  {name + "-Mql", s.Mql},
                  {name + "-Rmin", s.Rmin},
                  {name + "-Rmax", s.Rmax},
                  {name + "-Hc", s.Hc},
                  {name + "-chi", s.S / madm / madm},
                  {name + "-Omega",
                   (*bconfig)(FUKA_Config::BCO_PARAMS::OMEGA, bco)}});
    }

   public:
    /// Members a revert needs (Solution_snapshot).
    static constexpr auto snapshot_members() {
        return std::tuple_cat(
            binary_base_t::snapshot_members(),
            std::make_tuple(&FUKA_XCTS_Binary_matter_base::logh,
                            &FUKA_XCTS_Binary_matter_base::phi));
    }

    /// Gravitational refinement fields, then the log-enthalpy and the velocity
    /// potential (zero for corotation).
    [[nodiscard]] std::vector<Scalar const*> refinement_fields()
        const override {
        auto fields = binary_base_t::refinement_fields();
        fields.push_back(logh.get());
        fields.push_back(phi.get());
        return fields;
    }

    /// Scale group of each refinement field: the shift components share one.
    [[nodiscard]] std::vector<int> refinement_scale_groups() const override {
        return {0, 1, 2, 2, 2, 3, 4};
    }

    /**
     * @brief Matter of the sampled constraints: the stars' interiors, the
     * system's coupling QPIG, fluid velocity U (needs the stage's system) and
     * the EOS (constraint_eos_function).
     * @return the matter
     */
    [[nodiscard]] refinement::Constraint_matter constraint_matter()
        const override {
        refinement::Constraint_matter m;
        m.present = true;
        for (auto const& c : refinement::companions(*space))
            if (!c.hole)
                for (int const d : refinement::interior_domains(c))
                    m.domains.push_back(d);
        m.qpig = (*bconfig)(FUKA_Config::BIN_PARAMS::QPIG);
        m.velocity = std::make_shared<Tensor const>(syst->give_val_def("U"));
        m.eos = constraint_eos_function();
        return m;
    }

    void reset_all_ptrs() override {
        // the system refers to the fields: release it first
        reset_support_containers();
        logh.reset(nullptr);
        phi.reset(nullptr);
        binary_base_t::reset_all_ptrs();
    }
};

/** @}*/
}  // namespace Kadath::FUKA_Solvers
