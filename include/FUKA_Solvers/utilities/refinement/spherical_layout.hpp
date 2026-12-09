/**
 * @file spherical_layout.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Layout of an isolated compact-object space (nucleus, adapted shells,
 * shells, compactified domain): one set of orders and the domain radii, its
 * solution-driven refinement and the transfer of fields between layouts.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "Configurator/config_enums.hpp"
#include "FUKA_Solvers/utilities/refinement/sampled_constraints.hpp"
#include "FUKA_Solvers/utilities/refinement/spectral_refinement.hpp"
#include "bco_utilities.hpp"
#include "kadath.hpp"

/** \addtogroup Solver_utils
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers::refinement {

/// Domains of an isolated space that are not shells beyond the adapted ones:
/// nucleus, two adapted shells, compactified domain (NSHELLS = ndom - 4).
inline constexpr int isolated_fixed_domains = 4;

/// Orders (N_r, N_theta, N_phi) of one domain.
using Domain_orders = std::array<int, 3>;

/**
 * @brief Orders of a domain as "(N_r,N_theta,N_phi)" (bco_utils::
 * orders_string).
 * @param o the orders
 * @return the orders in parentheses
 */
[[nodiscard]] inline std::string orders_string(Domain_orders const& o) {
    return bco_utils::orders_string(std::vector<int>(o.begin(), o.end()));
}

/**
 * @brief Whether a domain's orders are admissible for FFTW3 and Kadath's
 * spectral bases (bco_utilities::admissible_points): N_r and N_theta odd, of
 * the form 2^a 3^b 5^c + 1; N_phi even, of the form 2^a 3^b 5^c, or odd and
 * 2^a 3^b 5^c + 1 if phi is not periodic (bispheric domains). The parity is
 * enforced by admissible_points from 3.0 on; a user resolution is checked
 * earlier by require_odd_resolution.
 */
[[nodiscard]] inline bool admissible_orders(Domain_orders const& o,
                                            bool const periodic_phi = true) {
    return bco_utils::admissible_points(o[0], false) &&
           bco_utils::admissible_points(o[1], false) &&
           bco_utils::admissible_points(o[2], periodic_phi);
}

/// Collocation points of domains with these orders.
[[nodiscard]] inline long orders_npts(
    std::vector<Domain_orders> const& orders) {
    long n = 0;
    for (auto const& o : orders)
        n += long(o[0]) * o[1] * o[2];
    return n;
}

/// Sum over the domains of the squared points: the size of the Jacobian,
/// which is dense inside a domain.
[[nodiscard]] inline double orders_cost(
    std::vector<Domain_orders> const& orders) {
    double c = 0.;
    for (auto const& o : orders)
        c += std::pow(double(o[0]) * o[1] * o[2], 2);
    return c;
}

/// Orders of every domain, as the space constructors take them.
[[nodiscard]] inline std::vector<Dim_array> orders_dim_arrays(
    std::vector<Domain_orders> const& orders) {
    std::vector<Dim_array> v;
    for (auto const& o : orders) {
        Dim_array a(3);
        for (int i = 0; i < 3; ++i)
            a.set(i) = o[i];
        v.push_back(a);
    }
    return v;
}

/// Whether two domain radii are equal to round-off (infinities included).
[[nodiscard]] inline bool same_radius(double const a, double const b) {
    // an infinite radius matches only another (the tolerance below would be
    // infinite too)
    if (std::isinf(a) || std::isinf(b))
        return std::isinf(a) && std::isinf(b);
    return std::fabs(a - b) <= 1e-12 * std::max(1., std::fabs(b));
}

/// First of the two adapted shells of an isolated space (nucleus, then these
/// two). Named as in Kadath after their variable boundary: domain 1 is the
/// outer adapted shell (Domain_shell_outer_adapted, from the nucleus to the
/// variable surface), domain 2 the inner adapted shell
/// (Domain_shell_inner_adapted, from the surface outwards). They share the
/// unknowns of the surface and so their angular orders.
inline constexpr int first_adapted_domain = 1;

/**
 * @brief Angular group of a domain of the initial layout (or of the domain a
 * split piece came from): the inner adapted shell (domain 2) joins the outer
 * one (domain 1).
 * @param d domain
 * @return the angular group (its first domain)
 */
[[nodiscard]] inline int angular_group_of(int const d) {
    return d == first_adapted_domain + 1 ? first_adapted_domain : d;
}

struct Spherical_domains;

/**
 * @brief Orders (N_r, N_theta, N_phi) of each domain and the radii
 * bounds[d - 1] .. bounds[d] of domain d (the nucleus ends at bounds[0], the
 * compactified domain starts at bounds.back()). For adapted domains the
 * radius of the variable surface is a reference value only (the surface
 * itself is carried over from the solution).
 *
 * The radial orders are free. The angular orders are free per domain
 * except for the two adapted shells, which share the unknowns of their
 * variable surface (angular_group_of): neighbours with equal angular orders
 * match mode by mode, others by evaluating the neighbour's expansion at the
 * interface (System_of_eqs::add_eq_matching_interface).
 */
struct Spherical_layout {
    /// Measured and splittable domains of this layout type.
    using domains_t = Spherical_domains;

    std::vector<Domain_orders> orders;  ///< orders of each domain
    /// radii between the domains: domain d spans bounds[d - 1] .. bounds[d]
    std::vector<double> bounds;

    /// Layout with the same orders in every domain.
    [[nodiscard]] static Spherical_layout make_uniform(
        Domain_orders const& res,
        std::vector<double> bounds) {
        Spherical_layout L;
        L.orders.assign(bounds.size() + 1, res);
        L.bounds = std::move(bounds);
        return L;
    }

    /// Number of domains.
    [[nodiscard]] int ndom() const { return int(bounds.size()) + 1; }

    /// Collocation points of domain d.
    [[nodiscard]] long npts(int const d) const {
        return long(orders[d][0]) * orders[d][1] * orders[d][2];
    }

    /// Collocation points of all domains.
    [[nodiscard]] long npts() const { return orders_npts(orders); }

    /// Domains whose orders FFTW3 does not admit (admissible_orders).
    [[nodiscard]] std::vector<int> inadmissible_domains() const {
        std::vector<int> v;
        for (int d = 0; d < ndom(); ++d)
            if (!admissible_orders(orders[d]))
                v.push_back(d);
        return v;
    }

    /// Sum of the squared points (orders_cost).
    [[nodiscard]] double cost() const { return orders_cost(orders); }

    /// Whether every domain has the same orders.
    [[nodiscard]] bool uniform() const {
        for (auto const& o : orders)
            if (o != orders[0])
                return false;
        return true;
    }

    /// Whether all domains have the same angular orders.
    [[nodiscard]] bool shared_angular() const {
        for (auto const& o : orders)
            if (o[1] != orders[0][1] || o[2] != orders[0][2])
                return false;
        return true;
    }

    /// Orders of every domain, as the space constructors take them.
    [[nodiscard]] std::vector<Dim_array> dim_arrays() const {
        return orders_dim_arrays(orders);
    }

    /// Inner radius of domain d (0 for the nucleus).
    [[nodiscard]] double inner(int const d) const {
        return d == 0 ? 0. : bounds[d - 1];
    }

    /// Outer radius of domain d (infinity for the compactified domain).
    [[nodiscard]] double outer(int const d) const {
        return d == ndom() - 1 ? std::numeric_limits<double>::infinity()
                               : bounds[d];
    }

    [[nodiscard]] bool operator==(Spherical_layout const& o) const {
        return orders == o.orders && bounds == o.bounds;
    }

    [[nodiscard]] bool operator!=(Spherical_layout const& o) const {
        return !(*this == o);
    }
};

/**
 * @brief Layout of an existing space: the orders of every domain and the
 * inner radius of every domain from 1 on; the radius of a variable surface
 * is taken at the equator (bco_utils::get_radius).
 * @param space the space
 * @return its layout
 */
inline Spherical_layout layout_of_space(Space const& space) {
    Spherical_layout L;
    for (int d = 0; d < space.get_nbr_domains(); ++d) {
        Dim_array const& np = space.get_domain(d)->get_nbr_points();
        L.orders.push_back({np(0), np(1), np(2)});
        if (d > 0)
            L.bounds.push_back(
                bco_utils::get_radius(space.get_domain(d), INNER_BC));
    }
    return L;
}

/**
 * @brief Print a layout on one line: orders, points, sum of squared points
 * and radii (rank 0 callers only).
 * @param tag line prefix
 * @param L the layout
 * @param out stream
 */
inline void print_layout(std::string const& tag,
                         Spherical_layout const& L,
                         std::ostream& out = std::cout) {
    std::ios_base::fmtflags const f(out.flags());
    std::streamsize const prec = out.precision();
    out << tag << ": " << L.ndom() << " domains, (N_r, N_theta, N_phi):";
    for (auto const& o : L.orders)
        out << " " << orders_string(o);
    out << ", " << L.npts() << " points, sum points^2 " << std::scientific
        << std::setprecision(3) << L.cost() << std::defaultfloat << ", bounds:";
    for (double b : L.bounds)
        out << " " << std::setprecision(6) << b;
    out << std::endl;
    out.flags(f);
    out.precision(prec);
}

/// Domains a refinement measures and may split.
struct Spherical_domains {
    int dom_min = 0;  ///< first domain with solution fields
    /// first domain that may be split (BH_XCTS and NS_XCTS: 2, the inner
    /// adapted or homothetic shell, whose inner boundary is the variable
    /// surface: the horizon or the stellar surface)
    int split_min = 2;
    /// last domain that may be split; -1: the last shell before the
    /// compactified domain
    int split_max = -1;
    /// a star nucleus (domain 0, measured): after every pass it has at least
    /// the angular orders of the adapted pair next to it (import matching
    /// onto a coarser nucleus is one-sided: the value condition sits on the
    /// nucleus nodes, where the pair's high modes alias)
    bool nucleus_floor = false;
};

/**
 * @brief Largest resolution `res` every measured domain has at least: orders
 * (res, res, res - 1).
 * @param L the layout
 * @param doms its measured domains (from doms.dom_min on)
 * @return the resolution
 */
inline int measured_floor_order(Spherical_layout const& L,
                                Spherical_domains const& doms) {
    int m = std::numeric_limits<int>::max();
    for (int d = doms.dom_min; d < L.ndom(); ++d) {
        auto const& o = L.orders[d];
        m = std::min({m, o[0], o[1], o[2] + 1});
    }
    return m;
}

/**
 * @brief Largest resolution `res` every domain of a space has at least:
 * orders (res, res, res - 1).
 * @tparam space_t space type
 * @param space the space
 * @return the resolution
 */
template <class space_t>
int space_floor_order(space_t const& space) {
    int m = std::numeric_limits<int>::max();
    for (int d = 0; d < space.get_nbr_domains(); ++d) {
        Dim_array const& np = space.get_domain(d)->get_nbr_points();
        m = std::min({m, np(0), np(1), np(2) + 1});
    }
    return m;
}

/**
 * @brief measured_floor_order of a solver's current space (layout_of_space,
 * refinement_domains; the spherical or binary overload is found by
 * argument-dependent lookup); space_floor_order for a space without a
 * layout.
 * @tparam solver_t solver (FUKA_XCTS_Solver_base)
 * @param s the solver
 * @return the resolution every measured domain has at least
 */
template <class solver_t>
int solver_floor_order(solver_t const& s) {
    if (!s.has_layout())
        return space_floor_order(*s.get_space());
    return measured_floor_order(s.layout_of_space(), s.refinement_domains());
}

/**
 * @brief Whether a solver's space is a refined layout, kept by its regrids:
 * written by the refinement (REFINED_LAYOUT), or with orders that differ
 * between domains (also a binary set up from refined isolated solutions).
 * @tparam solver_t solver (FUKA_XCTS_Solver_base)
 * @param s the solver
 * @return whether its space is refined
 */
template <class solver_t>
bool is_refined(solver_t const& s) {
    return s.get_bconfig()->control(FUKA_Config::CONTROLS::REFINED_LAYOUT) ||
           (s.has_layout() && !s.layout_of_space().uniform());
}

/**
 * @brief Raise every measured domain to at least the orders of resolution
 * res, orders above it are kept; the domains below doms.dom_min keep their
 * radial orders and take the angular orders of the first measured domain (as
 * refine_chain).
 * @param L layout; updated
 * @param doms measured domains
 * @param res resolution
 */
inline void raise_to(Spherical_layout& L,
                     Spherical_domains const& doms,
                     int const res) {
    for (int d = doms.dom_min; d < L.ndom(); ++d) {
        auto& o = L.orders[d];
        o[0] = std::max(o[0], res);
        o[1] = std::max(o[1], res);
        o[2] = std::max(o[2], res - 1);
    }
    for (int d = 0; d < doms.dom_min; ++d) {
        L.orders[d][1] = L.orders[doms.dom_min][1];
        L.orders[d][2] = L.orders[doms.dom_min][2];
    }
}

/**
 * @brief Store a layout's size in a config: BCO_RES = measured_floor_order()
 * (as BIN_RES of a binary: a resolution step regrids only below it), NSHELLS
 * = ndom - isolated_fixed_domains. The orders and radii themselves live in
 * the solution file.
 * @tparam config_t Configurator type
 * @tparam idx_t optional index type of a binary config
 * @param L the layout
 * @param doms its measured domains
 * @param bconfig config; BCO_RES and NSHELLS are overwritten
 * @param bco optional companion index of a binary config
 */
template <class config_t, class... idx_t>
void write_layout_to_config(Spherical_layout const& L,
                            Spherical_domains const& doms,
                            config_t& bconfig,
                            idx_t... bco) {
    bconfig.set(FUKA_Config::BCO_PARAMS::BCO_RES, bco...) =
        measured_floor_order(L, doms);
    bconfig.set(FUKA_Config::BCO_PARAMS::NSHELLS, bco...) =
        L.ndom() - isolated_fixed_domains;
}

/// Groups of a layout refinement that are not refined any more (their
/// refinement stalled or was reverted): the angular orders of each angular
/// group and the radial order (and split) of each domain.
struct Refine_freeze {
    /// Angular group key of each domain of the layout (domains with the same
    /// key are adjacent and share their angular orders); missing:
    /// angular_group_of(d).
    std::vector<int> angular_key;
    std::vector<bool> angular;  ///< per angular group key; missing = not frozen
    std::vector<bool>
        radial;  ///< per domain of the layout; missing = not frozen
    /// N_theta tried without success per angular group key (a look-ahead
    /// goes beyond it); 0 = none.
    std::vector<int> angular_tried;
    /// N_r tried without success per domain; 0 = none.
    std::vector<int> radial_tried;
    /// Per domain: its sampled constraints ask for refinement although its
    /// tails may not (missing = no).
    std::vector<bool> radial_requested;

    /// Angular group key of domain d.
    [[nodiscard]] int key(int const d) const {
        return d >= 0 && d < int(angular_key.size()) ? angular_key[d]
                                                     : angular_group_of(d);
    }

    /// Whether the angular group with key k is frozen.
    [[nodiscard]] bool angular_frozen(int const k) const {
        return k >= 0 && k < int(angular.size()) && angular[k];
    }

    /// N_theta tried without success by the group with key k (0: none).
    [[nodiscard]] int angular_tried_at(int const k) const {
        return k >= 0 && k < int(angular_tried.size()) ? angular_tried[k] : 0;
    }

    /// Whether the radial order of domain d is frozen.
    [[nodiscard]] bool domain(int const d) const {
        return d >= 0 && d < int(radial.size()) && radial[d];
    }

    /// N_r tried without success by domain d (0: none).
    [[nodiscard]] int tried(int const d) const {
        return d >= 0 && d < int(radial_tried.size()) ? radial_tried[d] : 0;
    }

    /// Whether the sampled constraints of domain d ask for refinement.
    [[nodiscard]] bool requested(int const d) const {
        return d >= 0 && d < int(radial_requested.size()) &&
               radial_requested[d];
    }
};

/// Outcome of a layout refinement: the angular orders of each angular group
/// (adjacent measured domains, Refine_freeze::key), the radial order of each
/// measured domain, the split domains (indices of the old layout) and the old
/// domain of every new domain.
struct Spherical_refinement {
    std::vector<Refine_group> angular;  ///< angular groups (N_theta, N_phi)
    std::vector<int> angular_key;       ///< key of each angular group
    std::vector<Refine_group> radial;   ///< one group per measured domain
    std::vector<int> split;             ///< split domains of the old layout
    std::vector<int> origin;  ///< old domain of each domain of the new layout

    /// Domain d of the old layout changed (radial order or split).
    [[nodiscard]] bool domain_changed(int const d) const {
        for (auto const& g : radial)
            if (g.dom_min == d && g.new_res[R_DIR] != g.res[R_DIR])
                return true;
        return std::find(split.begin(), split.end(), d) != split.end();
    }

    /// The angular orders of group i changed.
    [[nodiscard]] bool angular_changed(std::size_t const i) const {
        return angular[i].new_res[THETA_DIR] != angular[i].res[THETA_DIR] ||
               angular[i].new_res[PHI_DIR] != angular[i].res[PHI_DIR];
    }

    /// Whether any order changed or any domain was split.
    [[nodiscard]] bool changed() const {
        bool c = !split.empty();
        for (std::size_t i = 0; i < angular.size(); ++i)
            c = c || angular_changed(i);
        for (auto const& g : radial)
            c = c || g.new_res[R_DIR] != g.res[R_DIR];
        return c;
    }
};

/**
 * @brief Solution-driven refinement of a chain of concentric domains (radii
 * radii[d] .. radii[d + 1] of domain d; 0 and infinity allowed at the ends):
 * angular orders per angular group, a radial order per domain.
 *
 * The measured domains [doms.dom_min, ndom - 1] form angular groups of
 * adjacent domains with the same Refine_freeze::key (a domain, the pieces of
 * a split domain, the adapted pair); the angular orders of each group follow
 * refine_group_orders on that group (worst domain). The radial order of each
 * measured domain follows refine_group_orders on that domain alone. Where a
 * shell's radial order would grow (doms.split_min to doms.split_max), it is
 * split at the geometric mean of its radii instead, if each half keeps an
 * outer / inner radius ratio of at least settings.min_split_ratio, when the
 * raise would exceed settings.shell_cap (whether the tails or the sampled
 * constraints ask for it) or, with the tail above the tolerance at its
 * current order, when two halves at the current order cost less than one
 * domain at the order the extrapolated tails ask for (cost: squared points,
 * the dense Jacobian block of a domain, at the domain's new angular orders);
 * the halves' tails are measured by the next pass. A compactified domain (the
 * last one when radii.back() is infinite) follows the same rule; its split
 * adds an outer shell from its inner radius r to outer_shell_ratio * r, at
 * its current orders, in front of it (recorded as a split of it), and the
 * compactified domain starts at outer_shell_ratio * r. Domains below
 * doms.dom_min keep their radial orders and take the angular orders of the
 * first group.
 *
 * Angular groups take one ladder step per pass (an extrapolated jump assumes
 * geometric decay, which a star shell's theta spectrum lacks), up to
 * settings.angular_cap; a group whose worst domain has a Gibbs-limited theta
 * spectrum stops at settings.angular_gibbs_cap. With doms.nucleus_floor the
 * star nucleus then takes at least the adapted pair's new angular orders, and
 * the star's outer adapted shell (domain first_adapted_domain, from the
 * nucleus to the surface) stops radially at settings.angular_gibbs_cap too.
 *
 * @param orders orders of the chain's domains; updated
 * @param radii ndom + 1 radii of the chain; updated (split radii inserted)
 * @param spec spectra of the solution, indexed by domain of the chain
 * @param doms measured and splittable domains
 * @param settings cap, tolerance, step rules
 * @param freeze angular groups, groups that keep their orders (and radii),
 * orders tried without success (a raised order at or below them becomes the
 * next ladder order above: look-ahead) and domains whose sampled constraints
 * ask for refinement: a domain that is not frozen and whose tails keep its
 * radial order is raised one radial ladder step (beyond an order tried
 * without success); such a shell is split only above settings.shell_cap
 * (for a compactified domain: an outer shell is added in front of it)
 * @param angular_floor per domain of the chain (missing or 0: none): the
 * smallest N_theta of its angular group after the pass (N_phi at least one
 * less), applied even to frozen groups
 * @return the refinement record
 */
inline Spherical_refinement refine_chain(
    std::vector<Domain_orders>& orders,
    std::vector<double>& radii,
    std::vector<Domain_spectra> const& spec,
    Spherical_domains const& doms,
    Refine_settings const& settings,
    Refine_freeze const& freeze = {},
    std::vector<int> const& angular_floor = {}) {
    Spherical_refinement out;
    int const ndom = int(orders.size());
    if (int(radii.size()) != ndom + 1)
        throw std::invalid_argument(
            "refinement::refine_chain: ndom + 1 radii expected");
    int const last_shell = doms.split_max >= 0 ? doms.split_max : ndom - 2;

    // angular groups (first), then one radial group per measured domain
    std::vector<Refine_group> groups;
    std::vector<int> ang_of(ndom, 0);  // angular group of each domain
    for (int d = doms.dom_min; d < ndom; ++d) {
        int const k = freeze.key(d);
        if (d == doms.dom_min || k != out.angular_key.back()) {
            Refine_group g;
            g.name = "angular " + std::to_string(k);
            g.dom_min = d;
            g.res = orders[d];
            g.frozen = freeze.angular_frozen(k);
            groups.push_back(g);
            out.angular_key.push_back(k);
        }
        groups.back().dom_max = d;
        if (orders[d][THETA_DIR] != groups.back().res[THETA_DIR] ||
            orders[d][PHI_DIR] != groups.back().res[PHI_DIR])
            throw std::invalid_argument(
                "refinement::refine_chain: an angular group has "
                "different angular orders");
        ang_of[d] = int(groups.size()) - 1;
    }
    int const nang = int(groups.size());
    for (int i = 0; i < nang; ++i) {
        Refine_group& a = groups[i];
        int cap = settings.angular_cap > 0
                      ? std::min(settings.cap, settings.angular_cap)
                      : settings.cap;
        if (settings.angular_gibbs_cap > 0) {
            int worst = a.dom_min;
            double worst_tail = -1.;
            for (int d = a.dom_min; d <= a.dom_max && d < int(spec.size());
                 ++d) {
                double const t = group_tail(
                    spec,
                    Refine_group{"", d, d, a.res, false, a.phi_extra},
                    THETA_DIR,
                    a.res[THETA_DIR]);
                if (t > worst_tail) {
                    worst_tail = t;
                    worst = d;
                }
            }
            if (worst < int(spec.size()) &&
                algebraic_exponent(spec[worst][THETA_DIR], theta_skip_top) <
                    settings.angular_q_gibbs)
                cap = std::min(cap, settings.angular_gibbs_cap);
        }
        a.cap = cap;
    }
    for (int d = doms.dom_min; d < ndom; ++d) {
        Refine_group g;
        g.name = "domain " + std::to_string(d);
        g.dom_min = d;
        g.dom_max = d;
        g.res = orders[d];
        g.frozen = freeze.domain(d);
        // a star's outer adapted shell (nucleus to surface) cannot be split
        // and its matter fields converge algebraically (EOS kinks, H^n at
        // the surface): its radial order is Gibbs-limited like the star's
        // angular orders
        if (doms.nucleus_floor && d == first_adapted_domain &&
            settings.angular_gibbs_cap > 0)
            g.cap = std::min(settings.cap, settings.angular_gibbs_cap);
        groups.push_back(g);
    }
    auto radial = [&](int const d) -> Refine_group& {
        return groups[nang + d - doms.dom_min];
    };
    refine_group_orders(groups, spec, settings);
    Refine_settings extrapolated = settings;
    extrapolated.slow_decay_ratio = 0.;
    auto full = groups;
    for (auto& g : full)
        g.frozen = false;
    refine_group_orders(full, spec, extrapolated);

    // angular groups: one ladder step per pass; look-ahead: an order tried
    // without success is skipped
    for (int i = 0; i < nang; ++i) {
        Refine_group& a = groups[i];
        for (int const dir : {THETA_DIR, PHI_DIR}) {
            auto const cand = ladder_candidates(dir, a.res[dir], a.cap);
            if (cand.size() > 1 && a.new_res[dir] > cand[1]) {
                a.new_res[dir] = cand[1];
                a.new_tail[dir] = std::nan("");
            }
        }
        int const t = freeze.angular_tried_at(out.angular_key[i]);
        if (!a.frozen && a.new_res[THETA_DIR] > a.res[THETA_DIR] &&
            a.new_res[THETA_DIR] <= t) {
            int const next =
                bco_utils::next_resolution(t, a.cap > 0 ? a.cap : settings.cap);
            // nothing beyond the tried order fits under the cap: no step;
            // else N_phi follows N_theta (orders (n, n - 1))
            int const n_theta = next > t ? next : a.res[THETA_DIR];
            int const n_phi = next > t ? std::max(a.new_res[PHI_DIR], next - 1)
                                       : a.res[PHI_DIR];
            a.new_res[THETA_DIR] = n_theta;
            a.new_res[PHI_DIR] = n_phi;
            a.new_tail[THETA_DIR] = a.new_tail[PHI_DIR] = std::nan("");
        }
        // the radial orders are per domain (radial groups)
        a.new_res[R_DIR] = a.res[R_DIR];
        a.new_tail[R_DIR] = a.tail[R_DIR];
        int floor = 0;
        for (int d = a.dom_min; d <= a.dom_max && d < int(angular_floor.size());
             ++d)
            floor = std::max(floor, angular_floor[d]);
        for (int const dir : {THETA_DIR, PHI_DIR}) {
            int const o = dir == PHI_DIR ? floor - 1 : floor;
            if (a.new_res[dir] < o) {
                a.new_res[dir] = o;
                a.new_tail[dir] = std::nan("");
            }
        }
    }
    // star nucleus floor (Spherical_domains::nucleus_floor), frozen or not
    if (doms.nucleus_floor && doms.dom_min == 0 && nang > 1 &&
        groups[1].dom_min == first_adapted_domain)
        for (int const dir : {THETA_DIR, PHI_DIR})
            if (groups[0].new_res[dir] < groups[1].new_res[dir]) {
                groups[0].new_res[dir] = groups[1].new_res[dir];
                groups[0].new_tail[dir] = std::nan("");
            }
    for (int d = doms.dom_min; d < ndom; ++d) {
        Refine_group& g = radial(d);
        int const cap = g.cap > 0 ? g.cap : settings.cap;
        int const tr = freeze.tried(d);
        if (!g.frozen && g.new_res[R_DIR] > g.res[R_DIR] &&
            g.new_res[R_DIR] <= tr) {
            // nothing beyond the tried order fits under the cap: no step
            int const next = bco_utils::next_resolution(tr, cap);
            g.new_res[R_DIR] = next > tr ? next : g.res[R_DIR];
            if (next <= tr)
                g.new_tail[R_DIR] = g.tail[R_DIR];
        }
        int const from = std::max(g.res[R_DIR], tr);
        int const step = bco_utils::next_resolution(from, cap);
        if (!g.frozen && freeze.requested(d) &&
            g.new_res[R_DIR] == g.res[R_DIR] && step > from)
            g.new_res[R_DIR] = step;
    }
    out.angular.assign(groups.begin(), groups.begin() + nang);

    std::vector<Domain_orders> new_orders;
    std::vector<double> new_radii{radii[0]};
    for (int d = 0; d < ndom; ++d) {
        Refine_group const& a = out.angular[d >= doms.dom_min ? ang_of[d] : 0];
        int const n_theta = a.new_res[THETA_DIR];
        int const n_phi = a.new_res[PHI_DIR];
        double const n_ang = double(n_theta) * n_phi;
        int n_r = orders[d][R_DIR];
        bool split = false;
        bool const compactified = d == ndom - 1 && std::isinf(radii[ndom]);
        if (d >= doms.dom_min) {
            Refine_group& g = radial(d);
            int const raised = g.new_res[R_DIR];
            // the compactified domain splits off an outer shell by the
            // shells' rule (any radius ratio fits in front of it)
            bool const splittable =
                compactified ||
                (d >= doms.split_min && d <= last_shell &&
                 radii[d + 1] / radii[d] >=
                     settings.min_split_ratio * settings.min_split_ratio);
            if (raised > n_r && splittable) {
                int const needed =
                    std::max(raised,
                             full[nang + d - doms.dom_min].new_res[R_DIR]);
                double const raise_cost = std::pow(double(needed) * n_ang, 2);
                double const split_cost = 2. * std::pow(double(n_r) * n_ang, 2);
                bool const above_shell_cap = settings.shell_cap > 0 &&
                                             raised > settings.shell_cap;
                // a raise asked for by the sampled constraints alone (tails
                // below the tolerance) gives no cost reason to split
                split = above_shell_cap || (g.tail[R_DIR] > settings.tol &&
                                            split_cost < raise_cost);
            }
            if (split) {
                g.split_request = raised;
                g.new_res[R_DIR] = n_r;
                g.new_tail[R_DIR] = std::nan("");
                out.split.push_back(d);
            } else {
                n_r = raised;
            }
            out.radial.push_back(g);
        }
        if (split) {
            new_orders.push_back({n_r, n_theta, n_phi});
            new_radii.push_back(compactified
                                    ? outer_shell_ratio * radii[d]
                                    : std::sqrt(radii[d] * radii[d + 1]));
            out.origin.push_back(d);
        }
        new_orders.push_back({n_r, n_theta, n_phi});
        new_radii.push_back(radii[d + 1]);
        out.origin.push_back(d);
    }
    orders = std::move(new_orders);
    radii = std::move(new_radii);
    return out;
}

/**
 * @brief Solution-driven refinement of an isolated layout (refine_chain on
 * its domains, from the centre to infinity).
 *
 * @param L layout of the solution; updated
 * @param spec spectra of the solution, indexed by domain
 * @param doms measured and splittable domains
 * @param settings cap, tolerance, step rules
 * @param freeze frozen groups, tried orders and constraint requests
 * @return the refinement record
 */
inline Spherical_refinement refine_spherical_layout(
    Spherical_layout& L,
    std::vector<Domain_spectra> const& spec,
    Spherical_domains const& doms,
    Refine_settings const& settings,
    Refine_freeze const& freeze = {}) {
    std::vector<double> radii{0.};
    radii.insert(radii.end(), L.bounds.begin(), L.bounds.end());
    radii.push_back(std::numeric_limits<double>::infinity());
    auto out = refine_chain(L.orders, radii, spec, doms, settings, freeze);
    L.bounds.assign(radii.begin() + 1, radii.end() - 1);
    return out;
}

/**
 * @name Layout interface of the refinement driver (refine_solution)
 * Overloaded for each layout type (Spherical_layout, Binary_layout). The
 * driver tracks the domains of the initial layout ("origin" domains): their
 * frozen radial orders and, per angular key, frozen angular orders.
 * @{
 */

/**
 * @brief Measured domains: from doms.dom_min on.
 * @param L the layout
 * @param doms measured domains
 * @return the measured domains, ascending
 */
inline std::vector<int> measured_domains(Spherical_layout const& L,
                                         Spherical_domains const& doms) {
    std::vector<int> v;
    for (int d = doms.dom_min; d < L.ndom(); ++d)
        v.push_back(d);
    return v;
}

/**
 * @brief Angular key of domain o of the initial layout (angular_group_of).
 * @param o domain of the initial layout
 * @return its angular key
 */
inline int angular_key_of(Spherical_layout const&, int const o) {
    return angular_group_of(o);
}

/**
 * @brief Sample points of the measured domains of the layout's space
 * (make_sample_points).
 * @param space the space of the layout
 * @param measured measured domains
 * @param nbulk bulk points per domain
 * @return the sample points
 */
inline Sample_points layout_sample_points(Space const& space,
                                          Spherical_layout const&,
                                          std::vector<int> const& measured,
                                          int const nbulk) {
    return make_sample_points(space, measured, nbulk);
}

/**
 * @brief Check that a refinement kept the layout admissible for FFTW3: every
 * order it chooses lies on the resolution ladder, so a layout whose orders
 * were all admissible stays so (orders off the ladder that the start already
 * had are left to the user, see refine_solution).
 *
 * @param before layout before the refinement
 * @param after refined layout
 * @throws std::logic_error if after has an inadmissible domain and before
 * had none
 */
template <class layout_t>
void require_admissible_refinement(layout_t const& before,
                                   layout_t const& after) {
    auto const bad = after.inadmissible_domains();
    if (bad.empty() || !before.inadmissible_domains().empty())
        return;
    std::stringstream msg;
    msg << "refinement::require_admissible_refinement: the refined orders of "
           "domain "
        << bad.front() << " (" << after.orders[bad.front()][0] << ", "
        << after.orders[bad.front()][1] << ", " << after.orders[bad.front()][2]
        << ") are not admissible for FFTW3";
    throw std::logic_error(msg.str());
}

/**
 * @brief Refine the layout (refine_spherical_layout,
 * require_admissible_refinement).
 * @param L layout of the solution; updated
 * @param spec spectra of the solution, indexed by domain
 * @param doms measured and splittable domains
 * @param settings cap, tolerance, step rules
 * @param freeze frozen groups, tried orders and constraint requests
 * @return the refinement record
 * @throws std::logic_error if the refinement makes an admissible layout
 * inadmissible
 * @throws std::invalid_argument if an angular group has different angular
 * orders (refine_chain)
 */
inline Spherical_refinement refine_layout(
    Spherical_layout& L,
    std::vector<Domain_spectra> const& spec,
    Spherical_domains const& doms,
    Refine_settings const& settings,
    Refine_freeze const& freeze) {
    Spherical_layout const before = L;
    auto rec = refine_spherical_layout(L, spec, doms, settings, freeze);
    require_admissible_refinement(before, L);
    return rec;
}

/// Angular group whose orders a refinement changed.
struct Changed_angular_group {
    int key;    ///< angular key of the group (Refine_freeze::key)
    int order;  ///< its new N_theta
};

/**
 * @brief Angular groups whose orders a layout refinement changed.
 *
 * @param r record of the refinement (refine_layout)
 * @return key and new N_theta of each changed group
 */
inline std::vector<Changed_angular_group> changed_angular_groups(
    Spherical_refinement const& r) {
    std::vector<Changed_angular_group> v;
    for (std::size_t i = 0; i < r.angular.size(); ++i)
        if (r.angular_changed(i))
            v.push_back({r.angular_key[i], r.angular[i].new_res[THETA_DIR]});
    return v;
}

/**
 * @brief Whether domain d of the layout that was refined changed its radial
 * order or was split.
 * @param r record of the refinement
 * @param d domain of the layout before the refinement
 * @return whether it changed
 */
inline bool domain_changed(Spherical_refinement const& r,
                           Spherical_layout const&,
                           int const d) {
    return r.domain_changed(d);
}

/**
 * @brief Radial order domain d of the layout that was refined tried: its new
 * order, or the order its split was asked for.
 * @param r record of the refinement
 * @param d domain of the layout before the refinement
 * @return the order, 0 if d is not measured
 */
inline int radial_order(Spherical_refinement const& r,
                        Spherical_layout const&,
                        int const d) {
    for (auto const& g : r.radial)
        if (g.dom_min == d)
            return g.split_request > 0 ? g.split_request : g.new_res[R_DIR];
    return 0;
}

/** @}*/

/**
 * @brief Print a layout refinement (rank 0 callers only).
 * @param title title line
 * @param r record of the refinement
 * @param tol tolerance of the tails
 * @param out stream
 */
inline void print_refinement(std::string const& title,
                             Spherical_refinement const& r,
                             double const tol,
                             std::ostream& out = std::cout) {
    std::vector<Refine_group> all = r.angular;
    all.insert(all.end(), r.radial.begin(), r.radial.end());
    print_refinement(title +
                         " (first the angular orders per angular group, "
                         "then the radial order per domain)",
                     all,
                     tol,
                     out);
    if (!r.split.empty()) {
        out << "  split domains:";
        for (int d : r.split)
            out << " " << d;
        out << std::endl;
    }
}

/**
 * @brief For every domain of a new layout, the domain of the old layout that
 * contains it, and whether both have the same radii. The new layout must
 * keep every old radius (it may add radii).
 */
struct Domain_map {
    std::vector<int> parent;  ///< old domain containing each new domain
    std::vector<bool> same;   ///< whether it has the radii of its parent
};

/**
 * @brief Domain map of a new layout onto an old one.
 *
 * @param old_l old layout
 * @param new_l new layout, keeping every radius of old_l
 * @return the map
 * @throws std::runtime_error If a new domain is not inside an old one.
 */
inline Domain_map map_domains(Spherical_layout const& old_l,
                              Spherical_layout const& new_l) {
    Domain_map m;
    for (int d = 0; d < new_l.ndom(); ++d) {
        double const lo = new_l.inner(d), hi = new_l.outer(d);
        int parent = -1;
        for (int od = 0; od < old_l.ndom() && parent < 0; ++od) {
            double const olo = old_l.inner(od), ohi = old_l.outer(od);
            bool const inside = (lo >= olo || same_radius(lo, olo)) &&
                                (hi <= ohi || same_radius(hi, ohi));
            if (inside)
                parent = od;
        }
        if (parent < 0)
            throw std::runtime_error(
                "refinement::map_domains: a new domain is not inside an old "
                "one");
        m.parent.push_back(parent);
        m.same.push_back(same_radius(lo, old_l.inner(parent)) &&
                         same_radius(hi, old_l.outer(parent)));
    }
    return m;
}

namespace detail {
/// One row of a layout table.
struct Layout_row {
    std::string region;  ///< region of a binary (empty for isolated objects)
    std::string type;    ///< domain type (bco_utils::domain_kind)
    /// inner and outer radius (NaN: none, e.g. a bispheric domain)
    double r_in, r_out;
    /// outer radius before a regrid that moved it (NaN: unchanged)
    double r_out_before;
    Domain_orders before;  ///< orders before (of the parent of a split piece)
    Domain_orders after;   ///< orders after
    std::string note;      ///< e.g. the domain a piece was split from
};

/// A radius as text: "-" for NaN, "inf" for infinity.
inline std::string radius_string(double const r) {
    std::stringstream ss;
    if (std::isnan(r))
        ss << "-";
    else if (std::isinf(r))
        ss << "inf";
    else
        ss << std::setprecision(6) << r;
    return ss.str();
}

/**
 * @brief Print layout rows as a table under a title line, then the points and
 * the dense-block cost before and after (rank 0 callers only). The columns
 * are as wide as their longest entry; the region column is left out when no
 * row has a region.
 * @param title title line
 * @param rows one row per domain after the change
 * @param before orders of every domain before
 * @param after orders of every domain after
 * @param out stream
 */
inline void print_layout_rows(std::string const& title,
                              std::vector<Layout_row> const& rows,
                              std::vector<Domain_orders> const& before,
                              std::vector<Domain_orders> const& after,
                              std::ostream& out) {
    bool const changed = before != after;
    bool const regions = std::any_of(rows.begin(), rows.end(), [](auto& r) {
        return !r.region.empty();
    });
    auto r_out = [](Layout_row const& r) {
        return std::isnan(r.r_out_before) ||
                       radius_string(r.r_out_before) == radius_string(r.r_out)
                   ? radius_string(r.r_out)
                   : radius_string(r.r_out_before) + " -> " +
                         radius_string(r.r_out);
    };
    std::size_t w_region = 6, w_type = 4, w_in = 4, w_out = 5, w_ord = 6;
    for (auto const& r : rows) {
        w_region = std::max(w_region, r.region.size());
        w_type = std::max(w_type, r.type.size());
        w_in = std::max(w_in, radius_string(r.r_in).size());
        w_out = std::max(w_out, r_out(r).size());
        w_ord = std::max(w_ord, orders_string(r.before).size());
    }
    auto col = [](std::size_t const w) {
        return std::setw(int(w) + 2);
    };
    std::ios_base::fmtflags const f(out.flags());
    std::streamsize const prec = out.precision();
    out << title << " " << std::string(20, '-') << "\n"
        << std::left << "  " << std::setw(5) << "dom";
    if (regions)
        out << col(w_region) << "region";
    out << col(w_type) << "type" << col(w_in) << "r_in" << col(w_out) << "r_out"
        << (changed ? "orders before / after" : "orders") << "\n";
    for (std::size_t d = 0; d < rows.size(); ++d) {
        auto const& r = rows[d];
        out << "  " << std::setw(5) << d;
        if (regions)
            out << col(w_region) << r.region;
        out << col(w_type) << r.type << col(w_in) << radius_string(r.r_in)
            << col(w_out) << r_out(r) << col(w_ord) << orders_string(r.before);
        if (changed)
            out << col(w_ord)
                << (r.after != r.before ? orders_string(r.after)
                                        : std::string("="));
        out << r.note << "\n";
    }
    out << std::right << "  " << before.size() << " domains, "
        << orders_npts(before) << " points, sum points^2 " << std::scientific
        << std::setprecision(3) << orders_cost(before);
    if (changed)
        out << "  ->  " << after.size() << " domains, " << orders_npts(after)
            << " points, sum points^2 " << orders_cost(after);
    out << std::endl;
    out.flags(f);
    out.precision(prec);
}

/**
 * @brief Type of domain d of a refined layout: that of its parent domain in
 * the space of the layout before the refinement; the pieces of a split domain
 * beyond the first are shells, and the compactified domain stays last (a
 * split of it adds a shell in front of it).
 * @param space space of the layout before the refinement
 * @param map domain map of the layouts (map_domains)
 * @param d domain of the refined layout
 * @param compactified whether d is the compactified domain of the refined
 * layout
 * @return the domain type (bco_utils::domain_kind)
 */
inline std::string piece_kind(Space const& space,
                              Domain_map const& map,
                              int const d,
                              bool const compactified) {
    int const p = map.parent[d];
    std::string const kind = bco_utils::domain_kind(space.get_domain(p));
    if (map.same[d])
        return kind;
    bool const first_piece = d == 0 || map.parent[d - 1] != p;
    if (compactified)
        return kind;
    return first_piece && kind != "compact" ? kind : "shell";
}

/// Orders of every domain of a space.
inline std::vector<Domain_orders> space_orders_of(Space const& space) {
    std::vector<Domain_orders> v;
    for (int d = 0; d < space.get_nbr_domains(); ++d) {
        Dim_array const& np = space.get_domain(d)->get_nbr_points();
        v.push_back({np(0), np(1), np(2)});
    }
    return v;
}
}  // namespace detail

/**
 * @brief Print a layout, or its change (a refinement pass or a regrid that
 * keeps the domains), as a table: per domain of the new layout its type,
 * radii and orders before and after; a domain split off an old one shows
 * that one's orders as before. Rank 0 callers only.
 *
 * @param title title line
 * @param space space of the layout before the change (domain types)
 * @param before layout before the change
 * @param after layout after the change (keeps every radius of before)
 * @param out stream
 * @throws std::runtime_error if a domain of after is not inside one of
 * before (map_domains)
 */
inline void print_layout_table(std::string const& title,
                               Space const& space,
                               Spherical_layout const& before,
                               Spherical_layout const& after,
                               std::ostream& out = std::cout) {
    Domain_map const m = map_domains(before, after);
    std::vector<detail::Layout_row> rows;
    for (int d = 0; d < after.ndom(); ++d) {
        int const p = m.parent[d];
        bool const compactified = std::isinf(after.outer(d));
        rows.push_back(
            {"",
             detail::piece_kind(space, m, d, compactified),
             after.inner(d),
             after.outer(d),
             std::nan(""),
             before.orders[p],
             after.orders[d],
             m.same[d] ? std::string() : "  split of d" + std::to_string(p)});
    }
    detail::print_layout_rows(title, rows, before.orders, after.orders, out);
}

/**
 * @brief Print a regrid onto a new space as a table: per domain (paired by
 * index) its type and radii in the new space (the old outer radius too where
 * it moved) and the orders before and after. Bispheric domains have no
 * radii. Rank 0 callers only.
 *
 * @param title title line
 * @param old_space space before the regrid
 * @param new_space space after the regrid
 * @param out stream
 */
inline void print_layout_table(std::string const& title,
                               Space const& old_space,
                               Space const& new_space,
                               std::ostream& out = std::cout) {
    auto const before = detail::space_orders_of(old_space);
    auto const after = detail::space_orders_of(new_space);
    double const nan = std::nan("");
    std::vector<detail::Layout_row> rows;
    for (int d = 0; d < int(after.size()); ++d) {
        Domain const* dom = new_space.get_domain(d);
        std::string const kind = bco_utils::domain_kind(dom);
        bool const radial = kind.find("bispheric") == std::string::npos;
        bool const paired = d < int(before.size()) &&
                            bco_utils::domain_kind(old_space.get_domain(d)) ==
                                kind;
        rows.push_back(
            {"",
             kind,
             radial ? bco_utils::get_radius(dom, INNER_BC) : nan,
             radial ? bco_utils::get_radius(dom, OUTER_BC) : nan,
             radial && paired
                 ? bco_utils::get_radius(old_space.get_domain(d), OUTER_BC)
                 : nan,
             d < int(before.size()) ? before[d] : Domain_orders{0, 0, 0},
             after[d],
             d < int(before.size()) ? std::string() : "  new domain"});
    }
    detail::print_layout_rows(title, rows, before, after, out);
}

/**
 * @brief Carry fields over to a new space by summing the old spectral
 * expansions at the new collocation points (no Scalar::import: domains with
 * the same radii use the same numerical coordinates, which covers interfaces,
 * variable surfaces and the point at infinity; split pieces locate their
 * points in the old domain). Domains whose old parent field is zero stay
 * zero. The caller sets the bases (std_base) afterwards.
 *
 * @param map domain map of the layouts (map_domains)
 * @param old_fields fields on the old space (coefficients computed here)
 * @param new_fields fields on the new space, same order
 */
inline void transfer_fields(Domain_map const& map,
                            std::vector<Scalar const*> const& old_fields,
                            std::vector<Scalar*> const& new_fields) {
    if (old_fields.size() != new_fields.size())
        throw std::invalid_argument("refinement::transfer_fields: sizes");
    for (std::size_t q = 0; q < old_fields.size(); ++q) {
        Scalar const& of = *old_fields[q];
        Scalar& nf = *new_fields[q];
        Space const& old_space = of.get_space();
        Space const& new_space = nf.get_space();
        for (int d = 0; d < new_space.get_nbr_domains(); ++d) {
            int const od = map.parent[d];
            Val_domain const& v = of(od);
            if (v.check_if_zero()) {
                nf.set_domain(d).annule_hard();
                continue;
            }
            v.coef();
            Array<double> const cf = v.get_coef();
            Domain const* dom = new_space.get_domain(d);
            Domain const* odom = old_space.get_domain(od);
            std::array<Array<double>, 3> const coloc{dom->get_coloc(1),
                                                     dom->get_coloc(2),
                                                     dom->get_coloc(3)};
            // a compactified domain inside an old one (an outer shell was
            // added in front of it): its points at infinity have no
            // Cartesian coordinates; with num = 1 - 2 r_in / r in both
            // domains, num_old = 1 - (r_in,old / r_in,new) (1 - num_new)
            bool const both_compact =
                !map.same[d] &&
                dynamic_cast<Domain_compact const*>(dom) != nullptr &&
                dynamic_cast<Domain_compact const*>(odom) != nullptr;
            double const r_in_ratio =
                both_compact ? bco_utils::get_radius(odom, INNER_BC) /
                                   bco_utils::get_radius(dom, INNER_BC)
                             : 1.;
            nf.set_domain(d).allocate_conf();
            Index pos(dom->get_nbr_points());
            do {
                Point num(3);
                if (map.same[d] || both_compact) {
                    for (int i = 0; i < 3; ++i)
                        num.set(i + 1) = coloc[i](pos(i));
                    if (both_compact)
                        num.set(1) = 1. - r_in_ratio * (1. - num(1));
                } else {
                    Point p(3);
                    for (int i = 1; i <= 3; ++i)
                        p.set(i) = dom->get_cart(i)(pos);
                    num = odom->absol_to_num(p);
                }
                nf.set_domain(d).set(pos) = v.get_base().summation(num, cf);
            } while (pos.inc());
        }
    }
}

/**
 * @brief Number of non-finite collocation values of a field.
 * @param f the field
 * @return the count over all domains
 */
inline long count_nonfinite(Scalar const& f) {
    long n = 0;
    for (int d = 0; d < f.get_space().get_nbr_domains(); ++d) {
        Val_domain const& v = f(d);
        if (v.check_if_zero())
            continue;
        Index pos(f.get_space().get_domain(d)->get_nbr_points());
        do
            if (!std::isfinite(v(pos)))
                ++n;
        while (pos.inc());
    }
    return n;
}

/**
 * @brief Check carried-over fields for non-finite collocation values (a
 * regrid gone wrong otherwise shows only as error = NaN in the first Newton
 * step).
 *
 * @param fields fields on the new space
 * @param caller name in the error message
 * @throws std::runtime_error if any value is not finite, naming the field
 * (its index in fields), the first domain with such values and the count
 */
inline void require_finite(std::vector<Scalar*> const& fields,
                           std::string const& caller) {
    for (std::size_t q = 0; q < fields.size(); ++q) {
        Scalar const& f = *fields[q];
        long const n = count_nonfinite(f);
        if (n == 0)
            continue;
        int first = -1;
        for (int d = 0; d < f.get_space().get_nbr_domains() && first < 0; ++d)
            if (!f(d).check_if_zero()) {
                Index pos(f.get_space().get_domain(d)->get_nbr_points());
                do
                    if (!std::isfinite(f(d)(pos)))
                        first = d;
                while (first < 0 && pos.inc());
            }
        std::stringstream msg;
        msg << caller << ": " << n
            << " non-finite carried-over values in field " << q
            << " (first in domain " << first << ")";
        throw std::runtime_error(msg.str());
    }
}

}  // namespace Kadath::FUKA_Solvers::refinement

/** @}*/
