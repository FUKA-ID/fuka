/**
 * @file binary_layout.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Layout of a binary space (two objects, five bispheric domains, outer
 * shells and the compactified domain): per-domain orders and the radii of the
 * concentric domains, the map of an old layout onto a refined one and the
 * refinement of a layout. The layouts of the binary spaces are in
 * bbh_layout.hpp, bns_layout.hpp and bhns_layout.hpp.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <mpi.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "FUKA_Solvers/utilities/refinement/sampled_constraints.hpp"
#include "FUKA_Solvers/utilities/refinement/spherical_layout.hpp"
#include "bco_utilities.hpp"
#include "space_orders.hpp"

/** \addtogroup Solver_utils
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers::refinement {

/// Domains of the bispheric region between the objects and the outer shells.
inline constexpr int bispheric_domains = space_orders::bispheric_domains;

/// Seed offset of the bispheric sample points (sample_seed + this), so that
/// they differ from those of the concentric domains.
inline constexpr unsigned long long bispheric_seed_offset = 104729ULL;

/// Proposals per bulk sample point of a bispheric domain before
/// make_binary_sample_points gives up filling it.
inline constexpr long bispheric_tries_per_point = 1000L;

struct Binary_domains;

/**
 * @brief Orders of every domain of a binary space and the radii of its
 * concentric domains, in the order of the space's domains:
 *  - object 1: object[0].size() domains with radii object[0][k - 1] ..
 *    object[0][k] (the first one, the nucleus, from 0); the bounds vector is
 *    the one the space constructor takes (for a hole: nucleus radius, horizon,
 *    homothetic shell, shells),
 *  - object 2: likewise,
 *  - five bispheric domains, fixed by dist, the objects' outermost radii and
 *    outer[0],
 *  - outer: outer.size() domains with radii outer[i] .. outer[i + 1], the last
 *    one compactified.
 *
 * Radii of variable surfaces (horizons, stellar surfaces) are those of the
 * space the layout was taken from: the surface itself is carried over with the
 * fields.
 */
struct Binary_layout {
    /// Measured and splittable domains of this layout type.
    using domains_t = Binary_domains;

    double dist{0.};  ///< distance of the objects' centres
    /// outer radius of each domain of object 1 and object 2
    std::array<std::vector<double>, 2> object;
    /// inner radius of each outer domain (the last one compactified)
    std::vector<double> outer;
    std::vector<Domain_orders> orders;  ///< orders of every domain

    /// Domains whose orders FFTW3 does not admit (admissible_orders; the
    /// phi of bispheric domains is not periodic).
    [[nodiscard]] std::vector<int> inadmissible_domains() const {
        std::vector<int> v;
        for (int d = 0; d < int(orders.size()); ++d)
            if (!admissible_orders(orders[d], region(d) != Region::bispheric))
                v.push_back(d);
        return v;
    }

    /// Region of a domain: object 0 or 1, the bispheric block or the outer
    /// shells.
    enum class Region { object1, object2, bispheric, outer };

    /// First domain of a region.
    [[nodiscard]] int first(Region const r) const {
        switch (r) {
            case Region::object1:
                return 0;
            case Region::object2:
                return int(object[0].size());
            case Region::bispheric:
                return int(object[0].size() + object[1].size());
            case Region::outer:
                return int(object[0].size() + object[1].size()) +
                       bispheric_domains;
        }
        return -1;
    }

    /// Number of domains.
    [[nodiscard]] int ndom() const {
        return first(Region::outer) + int(outer.size());
    }

    /// Region of domain d.
    [[nodiscard]] Region region(int const d) const {
        if (d < first(Region::object2))
            return Region::object1;
        if (d < first(Region::bispheric))
            return Region::object2;
        if (d < first(Region::outer))
            return Region::bispheric;
        return Region::outer;
    }

    /// Inner and outer radius of a concentric domain (about its region's
    /// centre); NaN for the bispheric domains.
    [[nodiscard]] std::array<double, 2> radii(int const d) const {
        double const nan = std::numeric_limits<double>::quiet_NaN();
        int const k = d - first(region(d));
        switch (region(d)) {
            case Region::object1:
            case Region::object2: {
                auto const& b = object[region(d) == Region::object1 ? 0 : 1];
                return {k == 0 ? 0. : b[k - 1], b[k]};
            }
            case Region::outer:
                return {outer[k],
                        k + 1 < int(outer.size())
                            ? outer[k + 1]
                            : std::numeric_limits<double>::infinity()};
            default:
                return {nan, nan};
        }
    }

    /// Collocation points of all domains.
    [[nodiscard]] long npts() const { return orders_npts(orders); }

    /// Sum of the squared points (orders_cost).
    [[nodiscard]] double cost() const { return orders_cost(orders); }

    /// Largest order of any domain, N_phi counted as N_phi + 1 outside the
    /// bispheric block (orders res, res, res - 1 there).
    [[nodiscard]] int max_order() const {
        int m = 0;
        for (int d = 0; d < ndom(); ++d) {
            auto const& o = orders[d];
            int const extra_phi = region(d) == Region::bispheric ? 0 : 1;
            m = std::max({m, o[0], o[1], o[2] + extra_phi});
        }
        return m;
    }

    /// Largest resolution `res` every domain has at least: orders (res, res,
    /// res - 1), bispheric (res, res, res).
    [[nodiscard]] int floor_order() const {
        int m = std::numeric_limits<int>::max();
        for (int d = 0; d < ndom(); ++d) {
            auto const& o = orders[d];
            int const extra_phi = region(d) == Region::bispheric ? 0 : 1;
            m = std::min({m, o[0], o[1], o[2] + extra_phi});
        }
        return m;
    }

    /// Every domain has the orders of one resolution (floor_order() ==
    /// max_order()).
    [[nodiscard]] bool uniform() const { return floor_order() == max_order(); }

    /// Raise every domain to at least the orders of resolution res; orders
    /// above it are kept.
    void raise_to(int const res) {
        for (int d = 0; d < ndom(); ++d) {
            int const extra_phi = region(d) == Region::bispheric ? 0 : 1;
            auto& o = orders[d];
            o[0] = std::max(o[0], res);
            o[1] = std::max(o[1], res);
            o[2] = std::max(o[2], res - extra_phi);
        }
    }

    /// Orders of every domain, as the space constructors take them.
    [[nodiscard]] std::vector<Dim_array> dim_arrays() const {
        return orders_dim_arrays(orders);
    }

    [[nodiscard]] bool operator==(Binary_layout const& o) const {
        return dist == o.dist && object == o.object && outer == o.outer &&
               orders == o.orders;
    }

    [[nodiscard]] bool operator!=(Binary_layout const& o) const {
        return !(*this == o);
    }
};

/**
 * @brief Layout of a binary space whose domains are object 1, object 2, the
 * five bispheric domains (from space.OUTER on), the outer shells and the
 * compactified domain: the orders of every domain, the outer radius of each
 * object domain, the inner radius of each outer domain and the distance of
 * the objects' centres.
 * @tparam space_t binary space (Space_bin_bh, Space_bin_ns, Space_bhns)
 * @param space the space
 * @param object_first first domain (the nucleus) of each object
 * @param surface outer adapted shell of each object (a stellar surface), whose
 * radius is the largest radius of its variable outer boundary (a split of the
 * shell above it stays outside the star); -1 for none (a hole)
 * @return the layout of the space
 */
template <class space_t>
Binary_layout binary_layout_of_space(space_t const& space,
                                     std::array<int, 2> const& object_first,
                                     std::array<int, 2> const& surface) {
    Binary_layout L;
    int const ndom = space.get_nbr_domains();
    for (int d = 0; d < ndom; ++d) {
        Dim_array const& np = space.get_domain(d)->get_nbr_points();
        L.orders.push_back({np(0), np(1), np(2)});
    }
    std::array<int, 3> const first{object_first[0],
                                   object_first[1],
                                   space.OUTER};
    for (int o = 0; o < 2; ++o)
        for (int d = first[o]; d < first[o + 1]; ++d)
            L.object[o].push_back(
                d == surface[o]
                    ? bco_utils::get_rmin_rmax(space, d)[1]
                    : bco_utils::get_radius(space.get_domain(d), OUTER_BC));
    for (int d = space.OUTER + bispheric_domains; d < ndom; ++d)
        L.outer.push_back(bco_utils::get_radius(space.get_domain(d), INNER_BC));
    L.dist = std::fabs(space.get_domain(object_first[1])->get_center()(1) -
                       space.get_domain(object_first[0])->get_center()(1));
    return L;
}

/**
 * @brief Orders of an object's concentric chain in a binary from the
 * (refined) layout of the isolated object: initial binary layout.
 *
 * The binary chain keeps its own radii (radii[k]: outer radius of domain k).
 * The radii are compared as scale * radii (isolated radii): each binary
 * domain from first_shell on takes, per direction, the largest order of the
 * isolated domains from first_shell on (the compactified one included) that
 * overlap it. The domains below first_shell (excised domains, the inner
 * shell of a variable surface pair) keep the isolated radial orders and take
 * the angular orders of domain first_shell.
 *
 * @param iso layout of the isolated object
 * @param radii outer radii of the binary chain's domains
 * @param first_shell first domain compared by radius (same index in both
 * chains)
 * @param scale isolated radius per binary radius
 * @return the orders of the binary chain's domains
 * @throws std::invalid_argument if a chain is too short for first_shell
 */
inline std::vector<Domain_orders> orders_from_isolated(
    Spherical_layout const& iso,
    std::vector<double> const& radii,
    int const first_shell,
    double const scale) {
    int const n = int(radii.size());
    if (first_shell < 1 || first_shell >= n || first_shell >= iso.ndom() - 1)
        throw std::invalid_argument(
            "refinement::orders_from_isolated: chains too short");
    auto iso_lo = [&](int const j) {
        return iso.bounds[j - 1];
    };
    auto iso_hi = [&](int const j) {
        return j < int(iso.bounds.size())
                   ? iso.bounds[j]
                   : std::numeric_limits<double>::infinity();
    };
    std::vector<Domain_orders> out(n);
    for (int k = first_shell; k < n; ++k) {
        double const lo = radii[k - 1] * scale, hi = radii[k] * scale;
        Domain_orders o{0, 0, 0};
        for (int j = first_shell; j < iso.ndom(); ++j)
            if (iso_lo(j) < hi && iso_hi(j) > lo)
                for (int dir = 0; dir < 3; ++dir)
                    o[dir] = std::max(o[dir], iso.orders[j][dir]);
        out[k] = o;
    }
    for (int k = 0; k < first_shell; ++k)
        out[k] = {iso.orders[k][R_DIR],
                  out[first_shell][THETA_DIR],
                  out[first_shell][PHI_DIR]};
    return out;
}

/**
 * @brief For every domain of a new binary layout, the domain of the old one
 * containing it and whether both have the same radii.
 * @param old_l layout of the old space
 * @param new_l layout of the new space
 * @return parent domain in old_l and same-radii flag of every domain of new_l
 * @pre The bispheric block is unchanged (same distance, objects' outermost
 * radii and inner outer radius: same numerical coordinates); the concentric
 * regions may add radii (split domains) but keep every old radius.
 * @throws std::invalid_argument if the bispheric block differs
 * @throws std::runtime_error if a new domain is not inside an old one
 */
inline Domain_map map_domains(Binary_layout const& old_l,
                              Binary_layout const& new_l) {
    using Region = Binary_layout::Region;
    if (!same_radius(old_l.dist, new_l.dist) ||
        !same_radius(old_l.object[0].back(), new_l.object[0].back()) ||
        !same_radius(old_l.object[1].back(), new_l.object[1].back()) ||
        !same_radius(old_l.outer[0], new_l.outer[0]))
        throw std::invalid_argument(
            "refinement::map_domains: the bispheric region of the layouts "
            "differs");
    Domain_map m;
    for (int d = 0; d < new_l.ndom(); ++d) {
        Region const r = new_l.region(d);
        if (r == Region::bispheric) {
            m.parent.push_back(old_l.first(r) + d - new_l.first(r));
            m.same.push_back(true);
            continue;
        }
        auto const [lo, hi] = new_l.radii(d);
        int parent = -1;
        int const old_end =
            r == Region::outer ? old_l.ndom() : old_l.first(Region(int(r) + 1));
        for (int od = old_l.first(r); od < old_end && parent < 0; ++od) {
            auto const [olo, ohi] = old_l.radii(od);
            if ((lo >= olo || same_radius(lo, olo)) &&
                (hi <= ohi || same_radius(hi, ohi)))
                parent = od;
        }
        if (parent < 0)
            throw std::runtime_error(
                "refinement::map_domains: a new domain is not inside an old "
                "one");
        auto const [olo, ohi] = old_l.radii(parent);
        m.parent.push_back(parent);
        m.same.push_back(same_radius(lo, olo) && same_radius(hi, ohi));
    }
    return m;
}

/**
 * @brief Print a binary layout, or its change (a refinement pass or a regrid
 * that keeps the domains), as a table: per domain its region, type, radii
 * about the region's centre (none in the bispheric block) and orders before
 * and after. Rank 0 callers only.
 *
 * @param title title line
 * @param space space of the layout before the change (domain types)
 * @param before layout before the change
 * @param after layout after the change (keeps every radius of before)
 * @param out stream
 * @throws std::invalid_argument if the bispheric blocks differ (map_domains)
 */
inline void print_layout_table(std::string const& title,
                               Space const& space,
                               Binary_layout const& before,
                               Binary_layout const& after,
                               std::ostream& out = std::cout) {
    using Region = Binary_layout::Region;
    Domain_map const m = map_domains(before, after);
    std::vector<detail::Layout_row> rows;
    for (int d = 0; d < after.ndom(); ++d) {
        auto const [r_in, r_out] = after.radii(d);
        Region const r = after.region(d);
        int const p = m.parent[d];
        rows.push_back(
            {r == Region::object1     ? "object 1"
             : r == Region::object2   ? "object 2"
             : r == Region::bispheric ? "bispheric"
                                      : "outer",
             detail::piece_kind(space, m, d, std::isinf(r_out)),
             r_in,
             r_out,
             std::nan(""),
             before.orders[p],
             after.orders[d],
             m.same[d] ? std::string() : "  split of d" + std::to_string(p)});
    }
    std::stringstream t;
    t << title << " (distance " << after.dist << ")";
    detail::print_layout_rows(t.str(), rows, before.orders, after.orders, out);
}

/**
 * @brief Print a binary layout on one line: orders, points, sum of squared
 * points and radii (rank 0 callers only).
 * @param tag line prefix
 * @param L the layout
 * @param out stream
 */
inline void print_layout(std::string const& tag,
                         Binary_layout const& L,
                         std::ostream& out = std::cout) {
    std::ios_base::fmtflags const f(out.flags());
    std::streamsize const prec = out.precision();
    out << tag << ": " << L.ndom() << " domains, dist " << L.dist
        << ", (N_r, N_theta, N_phi):";
    for (auto const& o : L.orders)
        out << " " << orders_string(o);
    out << ", " << L.npts() << " points, sum points^2 " << std::scientific
        << std::setprecision(3) << L.cost() << std::defaultfloat
        << ", radii object 1:";
    for (double b : L.object[0])
        out << " " << std::setprecision(6) << b;
    out << ", object 2:";
    for (double b : L.object[1])
        out << " " << b;
    out << ", outer:";
    for (double b : L.outer)
        out << " " << b;
    out << std::endl;
    out.flags(f);
    out.precision(prec);
}

/**
 * @brief Binary space of a layout: the space type's layout constructor
 * (type_base, distance, object radii, outer radii, orders of every domain).
 * Construct the result in place (`space_t s(make_space<space_t>(...))`): a
 * Kadath space must not be copied.
 * @tparam space_t binary space (Space_bin_bh, Space_bin_ns, Space_bhns)
 * @param type_base type of the spectral basis
 * @param L the layout (stars without inner shells)
 * @return the space, with the layout's radii and orders; stellar surfaces are
 * spherical at the layout's reference radii (map_star_surfaces maps those of
 * a solution onto it)
 * @throws std::invalid_argument if the orders break the rules of the space
 * (bispheric block, adapted and homothetic pairs)
 */
template <class space_t>
space_t make_space(int const type_base, Binary_layout const& L) {
    return space_t(type_base,
                   L.dist,
                   L.object[0],
                   L.object[1],
                   L.outer,
                   L.dim_arrays());
}

/// Domains of one companion of a binary space.
struct Companion_domains {
    bool hole;    ///< a black hole (excised) or a neutron star (matter)
    int nucleus;  ///< its nucleus
    /// the domain whose outer boundary is the horizon or the stellar surface
    /// (outer homothetic or outer adapted shell)
    int surface;
};

/**
 * @brief Domains of the two companions of a binary space; specialized in
 * bbh_layout.hpp, bns_layout.hpp and bhns_layout.hpp.
 * @tparam space_t binary space type
 * @param space the space
 * @return companion 1, companion 2
 */
template <class space_t>
std::array<Companion_domains, 2> companions(space_t const& space);

/**
 * @brief Domains inside a companion's horizon or stellar surface (its nucleus
 * to its surface domain).
 * @param c the companion
 * @return the domains, ascending
 */
inline std::vector<int> interior_domains(Companion_domains const& c) {
    std::vector<int> v;
    for (int d = c.nucleus; d <= c.surface; ++d)
        v.push_back(d);
    return v;
}

/**
 * @brief Domains inside the horizons of a binary space, where the solvers
 * hold the metric fields at zero.
 * @tparam space_t binary space type
 * @param space the space
 * @return the domains (none for two stars)
 */
template <class space_t>
std::vector<int> excised_domains(space_t const& space) {
    std::vector<int> v;
    for (auto const& c : companions(space))
        if (c.hole)
            for (int const d : interior_domains(c))
                v.push_back(d);
    return v;
}

/**
 * @brief Domains of a binary space outside its stars, where the matter fields
 * are zero.
 * @tparam space_t binary space type
 * @param space the space
 * @return the domains, ascending
 */
template <class space_t>
std::vector<int> domains_outside_stars(space_t const& space) {
    std::vector<bool> star(space.get_nbr_domains(), false);
    for (auto const& c : companions(space))
        if (!c.hole)
            for (int const d : interior_domains(c))
                star[d] = true;
    std::vector<int> v;
    for (int d = 0; d < int(star.size()); ++d)
        if (!star[d])
            v.push_back(d);
    return v;
}

/**
 * @brief Map the stellar surfaces of old_space onto the adapted pairs of
 * new_space (same companions, any orders); specialized in bbh_layout.hpp
 * (no stars), bns_layout.hpp and bhns_layout.hpp.
 * @tparam space_t binary space type
 * @param old_space space whose stellar surfaces are taken
 * @param new_space space whose adapted pairs are mapped
 */
template <class space_t>
void map_star_surfaces(space_t const& old_space, space_t const& new_space);

/**
 * @brief Measured and splittable domains of a layout of a binary space type
 * (hole_chain / star_chain per companion, outer_chain); specialized in
 * bbh_layout.hpp, bns_layout.hpp and bhns_layout.hpp.
 * @tparam space_t binary space type
 * @param L the layout
 * @return the domains of each chain
 */
template <class space_t>
Binary_domains binary_domains(Binary_layout const& L);

/**
 * @brief Uniform space of a binary space type: every domain at orders (res,
 * res, res - 1), the bispheric ones (res, res, res); specialized in
 * bbh_layout.hpp, bns_layout.hpp and bhns_layout.hpp. Construct the result in
 * place: a Kadath space must not be copied.
 * @tparam space_t binary space type
 * @param type_base type of the spectral basis
 * @param dist distance of the companions' centres
 * @param bounds radii of each companion's concentric domains
 * @param outer radii of the outer domains
 * @param res resolution
 * @param inner_shells shells inside each star (ignored for holes)
 * @return the space
 */
template <class space_t>
space_t make_uniform_space(int type_base,
                           double dist,
                           std::array<std::vector<double>, 2> const& bounds,
                           std::vector<double> const& outer,
                           int res,
                           std::array<int, 2> const& inner_shells);

/// Concentric chains of a binary layout: object 1, object 2, outer.
inline constexpr int binary_chains = 3;

/// Domains a binary refinement measures and may split, per concentric chain
/// (indices within the chain). The bispheric block is always measured.
struct Binary_domains {
    /// object 1, object 2, outer chain
    std::array<Spherical_domains, binary_chains> chain;
};

/// Chain index of a hole's horizon shell: the inner homothetic shell, which
/// starts at the horizon.
inline constexpr int hole_horizon_shell = first_adapted_domain + 1;

/**
 * @brief Measured and splittable domains of a hole's chain: the horizon shell
 * on is measured and may be split up to the outermost shell (its outer radius
 * is fixed by the bispheric block); the excised nucleus and the outer
 * homothetic shell follow the horizon shell's angular orders.
 * @param ndom domains of the chain
 * @return the domains
 */
[[nodiscard]] inline Spherical_domains hole_chain(int const ndom) {
    return {hole_horizon_shell, hole_horizon_shell, ndom - 1};
}

/**
 * @brief Measured and splittable domains of a star's chain without inner
 * shells (nucleus, adapted pair, shells): every domain is measured (the
 * matter fields and the metric are solved in all of them); the inner adapted
 * shell and the shells beyond may be split up to the outermost shell (above
 * the stellar surface, as in the isolated star; the outer radius is fixed by
 * the bispheric block); the nucleus and the outer adapted shell keep their
 * radii (the surface is the variable boundary between them) and the nucleus
 * keeps at least its adapted pair's angular orders.
 * @param ndom domains of the chain
 * @return the domains
 */
[[nodiscard]] inline Spherical_domains star_chain(int const ndom) {
    return {0, first_adapted_domain + 1, ndom - 1, true};
}

/// Measured and splittable domains of the outer chain: every domain is
/// measured and the shells may be split (the inner radius is fixed by the
/// bispheric block).
[[nodiscard]] inline Spherical_domains outer_chain() {
    return {0, 0, -1};
}

/// Groups of a binary refinement that are not refined any more, per chain,
/// and the bispheric block (see Refine_freeze).
struct Binary_freeze {
    std::array<Refine_freeze, binary_chains> chain;
    bool bispheric = false;   ///< the bispheric order is frozen
    int bispheric_tried = 0;  ///< order tried without success; 0 none
};

/**
 * @brief Outcome of a binary refinement: the record of each chain (domain
 * indices within the chain), the bispheric group (orders (n, n, n - 1) with
 * one extra phi point, N_r = N_theta) and the old domain of every domain of
 * the new layout.
 */
struct Binary_refinement {
    /// record of each chain (object 1, object 2, outer)
    std::array<Spherical_refinement, binary_chains> chain;
    Refine_group bispheric;   ///< the bispheric group
    std::vector<int> origin;  ///< old domain of each domain of the new layout
    /// angular key of the bispheric block in the driver (refine_layout)
    int bispheric_key = -1;

    /// Whether the bispheric order changed.
    [[nodiscard]] bool bispheric_changed() const {
        return bispheric.new_res != bispheric.res;
    }

    /// Whether any order changed or any domain was split.
    [[nodiscard]] bool changed() const {
        bool c = bispheric_changed();
        for (auto const& r : chain)
            c = c || r.changed();
        return c;
    }
};

/// First domain of chain c (0: object 1, 1: object 2, 2: outer).
[[nodiscard]] inline int chain_first(Binary_layout const& L, int const c) {
    return L.first(c == 0   ? Binary_layout::Region::object1
                   : c == 1 ? Binary_layout::Region::object2
                            : Binary_layout::Region::outer);
}

/**
 * @brief Initial layout of a binary from the isolated companions' (refined)
 * layouts: each companion's chain takes its orders from the isolated layout
 * (orders_from_isolated from the shell outside the variable surface, the
 * hole's horizon shell or the star's inner adapted shell). A hole's radii are
 * compared in units of its horizon. A star's are compared as they are: the
 * binary star chain is built around the isolated star in the same
 * coordinates (binary_setup::companion_bounds), while its nucleus radius may
 * differ from the isolated one (fixed at the isolated star's last uniform
 * regrid). A star's nucleus and outer adapted shell keep the isolated radial
 * orders; its adapted pair shares the larger angular orders of the binary's
 * inner adapted shell and the isolated outer adapted shell (one surface), and
 * its nucleus has at least those and the isolated nucleus's (star_chain's
 * nucleus floor). Every domain has at least res (raise_to: the bispheric
 * block and the outer domains at res).
 * @param L layout of the binary's uniform space (its radii are kept)
 * @param iso layouts of the isolated companions (object 1, object 2)
 * @param star whether each companion is a star (else a hole)
 * @param res resolution every domain has at least
 * @return the initial layout
 * @throws std::invalid_argument if a chain is too short
 * (orders_from_isolated)
 * @note The binary solvers call it through initial_layout, overloaded on the
 * space type in bbh_layout.hpp, bns_layout.hpp and bhns_layout.hpp.
 */
inline Binary_layout initial_layout_from_isolated(
    Binary_layout L,
    std::array<Spherical_layout, 2> const& iso,
    std::array<bool, 2> const& star,
    int const res) {
    // shell outside the variable surface: the hole's horizon shell, the
    // star's inner adapted shell
    int const shell = first_adapted_domain + 1;
    for (int o = 0; o < 2; ++o) {
        auto const& radii = L.object[o];
        double const scale =
            star[o] ? 1. : iso[o].bounds[shell - 1] / radii[shell - 1];
        auto orders = orders_from_isolated(iso[o], radii, shell, scale);
        if (star[o])
            for (int const dir : {THETA_DIR, PHI_DIR}) {
                int const n =
                    std::max(orders[shell][dir],
                             iso[o].orders[first_adapted_domain][dir]);
                orders[first_adapted_domain][dir] = n;
                orders[shell][dir] = n;
                orders[0][dir] = std::max(n, iso[o].orders[0][dir]);
            }
        std::copy(orders.begin(),
                  orders.end(),
                  L.orders.begin() + chain_first(L, o));
    }
    L.raise_to(res);
    return L;
}

/// Number of domains of chain c.
[[nodiscard]] inline int chain_size(Binary_layout const& L, int const c) {
    return c < 2 ? int(L.object[c].size()) : int(L.outer.size());
}

/// Radii of chain c: ndom + 1 values, from 0 (objects) or to infinity
/// (outer).
[[nodiscard]] inline std::vector<double> chain_radii(Binary_layout const& L,
                                                     int const c) {
    std::vector<double> r;
    if (c < 2) {
        r.push_back(0.);
        r.insert(r.end(), L.object[c].begin(), L.object[c].end());
    } else {
        r = L.outer;
        r.push_back(std::numeric_limits<double>::infinity());
    }
    return r;
}

/**
 * @brief Solution-driven refinement of a binary layout.
 *
 * Each concentric chain (the objects and the outer shells) is refined by
 * refine_chain with its spectra, measured and splittable domains and freeze
 * (angular groups per chain: the freeze's angular_key; without it
 * angular_group_of in the objects, which joins the homothetic pair, and one
 * group per domain in the outer chain). Split radii stay inside
 * the chain: the objects' outermost and the outer chain's innermost radius,
 * which fix the bispheric block, are kept.
 *
 * The five bispheric domains form one group with orders (n, n, n): when
 * their tails at n ask for more points, the order takes one ladder step per
 * pass up to min(settings.cap, settings.angular_cap), beyond an order tried
 * without success (look-ahead). Constraint requests do not move the block:
 * its constraints cannot be attributed to it (its edge sets lie on both
 * objects and the outer sphere). The domains next to the block (each
 * object's outermost, the outer chain's innermost) keep N_theta >= n and
 * N_phi >= n - 1: their import-matched interface leaves a normal-derivative
 * jump between the nodes of a coarser shell.
 *
 * @param L layout of the solution; updated
 * @param spec spectra indexed by domain of L
 * @param doms measured and splittable domains of each chain
 * @param settings cap, tolerance, step rules
 * @param freeze frozen groups, tried orders and constraint requests
 * @return the refinement record
 */
inline Binary_refinement refine_binary_layout(
    Binary_layout& L,
    std::vector<Domain_spectra> const& spec,
    Binary_domains const& doms,
    Refine_settings const& settings,
    Binary_freeze const& freeze = {}) {
    using Region = Binary_layout::Region;
    Binary_refinement out;
    // bispheric block: one order n for all directions and domains
    int const b0 = L.first(Region::bispheric);
    int const n = L.orders[b0][R_DIR];
    for (int d = b0; d < b0 + bispheric_domains; ++d)
        if (L.orders[d] != Domain_orders{n, n, n})
            throw std::invalid_argument(
                "refinement::refine_binary_layout: the bispheric domains need "
                "orders (n, n, n)");
    int const cap = settings.angular_cap > 0
                        ? std::min(settings.cap, settings.angular_cap)
                        : settings.cap;
    Refine_group& g = out.bispheric;
    g.name = "bispheric";
    g.dom_min = b0;
    g.dom_max = b0 + bispheric_domains - 1;
    g.res = {n, n, n - 1};
    g.equal_r_theta = true;
    g.phi_extra = 1;
    g.cap = cap;
    g.frozen = freeze.bispheric;
    std::vector<Refine_group> bg{g};
    refine_group_orders(bg, spec, settings);
    g = bg[0];
    bool const asks = g.new_res[R_DIR] > n || g.new_res[THETA_DIR] > n ||
                      g.new_res[PHI_DIR] > n - 1;
    // look-ahead beyond an order tried without success; nothing beyond it
    // under the cap: no step
    int const from = std::max(n, freeze.bispheric_tried);
    int const next = bco_utils::next_resolution(from, cap);
    int const n_new = !g.frozen && asks && next > from ? next : n;
    for (int dir = 0; dir < 3; ++dir) {
        int const o = dir == PHI_DIR ? n_new - 1 : n_new;
        if (g.new_res[dir] != o) {
            g.new_res[dir] = o;
            g.new_tail[dir] = o == g.res[dir] ? g.tail[dir] : std::nan("");
        }
    }

    // concentric chains; the domains next to the bispheric block (each
    // object's outermost, the outer chain's innermost) keep angular orders of
    // at least the bispheric order
    std::array<std::vector<Domain_orders>, binary_chains> orders;
    std::array<std::vector<double>, binary_chains> radii;
    for (int c = 0; c < binary_chains; ++c) {
        int const first = chain_first(L, c);
        int const nc = chain_size(L, c);
        orders[c].assign(L.orders.begin() + first,
                         L.orders.begin() + first + nc);
        radii[c] = chain_radii(L, c);
        std::vector<Domain_spectra> chain_spec;
        for (int d = first; d < first + nc; ++d)
            chain_spec.push_back(d < int(spec.size()) ? spec[d]
                                                      : Domain_spectra{});
        // the outer chain has no adapted pair: one angular group per domain
        Refine_freeze fz = freeze.chain[c];
        if (c == 2 && fz.angular_key.empty())
            for (int d = 0; d < nc; ++d)
                fz.angular_key.push_back(d);
        std::vector<int> floor(nc, 0);
        floor[c < 2 ? nc - 1 : 0] = n_new;
        out.chain[c] = refine_chain(orders[c],
                                    radii[c],
                                    chain_spec,
                                    doms.chain[c],
                                    settings,
                                    fz,
                                    floor);
    }

    Binary_layout R;
    R.dist = L.dist;
    R.object[0].assign(radii[0].begin() + 1, radii[0].end());
    R.object[1].assign(radii[1].begin() + 1, radii[1].end());
    R.outer.assign(radii[2].begin(), radii[2].end() - 1);
    for (int c = 0; c < 2; ++c) {
        R.orders.insert(R.orders.end(), orders[c].begin(), orders[c].end());
        for (int const o : out.chain[c].origin)
            out.origin.push_back(chain_first(L, c) + o);
    }
    for (int d = 0; d < bispheric_domains; ++d) {
        R.orders.push_back({n_new, n_new, n_new});
        out.origin.push_back(b0 + d);
    }
    R.orders.insert(R.orders.end(), orders[2].begin(), orders[2].end());
    for (int const o : out.chain[2].origin)
        out.origin.push_back(chain_first(L, 2) + o);
    L = R;
    return out;
}

/**
 * @brief Measured domains of a binary layout: each chain's domains from its
 * dom_min on (the excised domains of a hole are not), and the bispheric block.
 * @param L the layout
 * @param doms measured and splittable domains of each chain
 * @return the measured domains, ascending
 */
inline std::vector<int> measured_domains(Binary_layout const& L,
                                         Binary_domains const& doms) {
    std::vector<int> v;
    for (int c = 0; c < binary_chains; ++c) {
        int const first = chain_first(L, c);
        int const n = chain_size(L, c);
        if (c == 2)
            for (int d = 0; d < bispheric_domains; ++d)
                v.push_back(L.first(Binary_layout::Region::bispheric) + d);
        for (int d = doms.chain[c].dom_min; d < n; ++d)
            v.push_back(first + d);
    }
    return v;
}

/**
 * @brief Largest resolution `res` every measured domain has at least: orders
 * (res, res, res - 1), bispheric (res, res, res). Unlike floor_order(), the
 * excised domains of a hole do not count.
 * @param L the layout
 * @param doms measured domains of each chain
 * @return the resolution
 */
inline int measured_floor_order(Binary_layout const& L,
                                Binary_domains const& doms) {
    int m = std::numeric_limits<int>::max();
    for (int const d : measured_domains(L, doms)) {
        auto const& o = L.orders[d];
        int const extra_phi =
            L.region(d) == Binary_layout::Region::bispheric ? 0 : 1;
        m = std::min({m, o[0], o[1], o[2] + extra_phi});
    }
    return m;
}

/**
 * @brief Raise every domain to at least the orders of resolution res
 * (Binary_layout::raise_to; the overload of the spherical raise_to for the
 * solvers' regrid of a refined layout).
 * @param L layout; updated
 * @param res resolution
 */
inline void raise_to(Binary_layout& L, Binary_domains const&, int const res) {
    L.raise_to(res);
}

/**
 * @brief Sample points of the measured domains of a binary space. The
 * concentric domains are drawn in their numerical coordinates
 * (make_sample_points). The bispheric domains are drawn in space and assigned
 * to the domain containing them (the last one, Domain::is_in):
 *  - bulk: nbulk points per domain from three proposals in turn, uniform in
 *    the ball of radius outer[0] and log-uniform in the distance from either
 *    object (uniform direction), so that the small domains next to a small
 *    object are filled too,
 *  - edges: nbulk / sample_edge_divisor proposals in the shell of relative
 *    width sample_edge_width outside each object (regions "inner (object
 *    k)") and inside the sphere outer[0] (region "outer"), each point in the
 *    region of the bispheric domain containing it.
 * Same points on every rank. A bispheric domain that is still short of
 * nbulk / 2 bulk points after bispheric_tries_per_point proposals per point
 * gets a warning (rank 0): its region counts in the judge with fewer points.
 *
 * @param space the space of the layout
 * @param L its layout
 * @param measured measured domains (measured_domains)
 * @param nbulk bulk points per domain
 * @return the sample points (regions, their domains and points)
 */
inline Sample_points make_binary_sample_points(Space const& space,
                                               Binary_layout const& L,
                                               std::vector<int> const& measured,
                                               int const nbulk) {
    using Region = Binary_layout::Region;
    std::vector<int> concentric, bispheric;
    for (int const d : measured)
        (L.region(d) == Region::bispheric ? bispheric : concentric)
            .push_back(d);
    Sample_points sp = make_sample_points(space, concentric, nbulk);
    if (bispheric.empty())
        return sp;

    auto domain_of = [&](Point const& p) {
        return domain_containing(space, p);
    };
    auto measured_bispheric = [&](int const l) {
        return std::find(bispheric.begin(), bispheric.end(), l) !=
               bispheric.end();
    };
    std::array<Point, 2> const centre{
        space.get_domain(L.first(Region::object1))->get_center(),
        space.get_domain(L.first(Region::object2))->get_center()};
    Point origin(3);
    std::array<double, 2> const radius{L.object[0].back(), L.object[1].back()};
    double const rext = L.outer[0];
    std::mt19937_64 gen(sample_seed + bispheric_seed_offset);
    std::uniform_real_distribution<double> U(0., 1.);
    auto at = [&](Point const& c, double const r) {
        double const ct = 2. * U(gen) - 1.;
        double const st = std::sqrt(std::max(0., 1. - ct * ct));
        double const ph = 2. * M_PI * U(gen);
        Point p(3);
        p.set(1) = c(1) + r * st * std::cos(ph);
        p.set(2) = c(2) + r * st * std::sin(ph);
        p.set(3) = c(3) + r * ct;
        return p;
    };

    std::map<int, std::vector<Point>> bulk;
    std::map<std::pair<int, std::string>, std::vector<Point>> edge;
    int filled = 0;
    long const max_tries = bispheric_tries_per_point * nbulk *
                           long(bispheric.size());
    for (long t = 0; t < max_tries && filled < int(bispheric.size()); ++t) {
        int const kind = int(t % 3);
        Point p(3);
        if (kind == 0)
            p = at(origin, rext * std::cbrt(U(gen)));
        else {
            int const o = kind - 1;
            p = at(centre[o],
                   radius[o] * std::pow((rext + L.dist) / radius[o], U(gen)));
        }
        int const l = domain_of(p);
        if (!measured_bispheric(l) || int(bulk[l].size()) >= nbulk)
            continue;
        bulk[l].push_back(p);
        if (int(bulk[l].size()) == nbulk)
            ++filled;
    }
    int const nedge = std::max(1, nbulk / sample_edge_divisor);
    for (int o = 0; o < 2; ++o)
        for (int i = 0; i < nedge; ++i) {
            Point const p =
                at(centre[o], radius[o] * (1. + sample_edge_width * U(gen)));
            int const l = domain_of(p);
            if (measured_bispheric(l))
                edge[{l, "inner (object " + std::to_string(o + 1) + ")"}]
                    .push_back(p);
        }
    for (int i = 0; i < nedge; ++i) {
        Point const p = at(origin, rext * (1. - sample_edge_width * U(gen)));
        int const l = domain_of(p);
        if (measured_bispheric(l))
            edge[{l, "outer"}].push_back(p);
    }

    auto add =
        [&](int const d, std::string const& name, std::vector<Point> pts) {
            sp.regions.push_back("domain " + std::to_string(d) + " " + name);
            sp.domains.push_back(d);
            sp.points.push_back(std::move(pts));
        };
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    for (int const d : bispheric) {
        if (rank == 0 && 2 * int(bulk[d].size()) < nbulk)
            std::cout << "WARNING: bispheric domain " << d << " has "
                      << bulk[d].size() << " of " << nbulk
                      << " bulk sample points" << std::endl;
        add(d, "bulk", bulk[d]);
        for (auto& [key, pts] : edge)
            if (key.first == d)
                add(d, key.second, pts);
    }
    return sp;
}

/**
 * @name Layout interface of the refinement driver (see spherical_layout.hpp)
 * The bispheric block is one angular group of the driver (key: its first
 * domain): its single order is frozen and tried like the angular
 * orders of a concentric group.
 * @{
 */

/**
 * @brief Angular key of domain o of the initial layout: an object's variable
 * surface pair (the homothetic pair of a hole, the adapted pair of a star)
 * shares one (angular_group_of within the chain), the bispheric block has
 * one, every other domain its own.
 * @param L0 initial layout
 * @param o domain of L0
 * @return the angular key
 */
inline int angular_key_of(Binary_layout const& L0, int const o) {
    using Region = Binary_layout::Region;
    switch (L0.region(o)) {
        case Region::object1:
        case Region::object2: {
            int const first = L0.first(L0.region(o));
            return first + angular_group_of(o - first);
        }
        case Region::bispheric:
            return L0.first(Region::bispheric);
        default:
            return o;
    }
}

/**
 * @brief Sample points of the measured domains (make_binary_sample_points).
 * @param space the space of the layout
 * @param L its layout
 * @param measured measured domains
 * @param nbulk bulk points per domain
 * @return the sample points
 */
inline Sample_points layout_sample_points(Space const& space,
                                          Binary_layout const& L,
                                          std::vector<int> const& measured,
                                          int const nbulk) {
    return make_binary_sample_points(space, L, measured, nbulk);
}

/**
 * @brief Refine a binary layout with the driver's freeze (indexed by the
 * domains of L and by angular key): sliced per chain; the bispheric block
 * takes the angular state of its key (constraint requests of its domains are
 * not used, see refine_binary_layout). Checked by
 * require_admissible_refinement.
 * @param L layout of the solution; updated
 * @param spec spectra indexed by domain of L
 * @param doms measured and splittable domains of each chain
 * @param settings cap, tolerance, step rules
 * @param g the driver's freeze
 * @return the refinement record
 * @throws std::logic_error if the refinement makes an admissible layout
 * inadmissible
 * @throws std::invalid_argument if the bispheric domains do not have orders
 * (n, n, n) (refine_binary_layout)
 */
inline Binary_refinement refine_layout(Binary_layout& L,
                                       std::vector<Domain_spectra> const& spec,
                                       Binary_domains const& doms,
                                       Refine_settings const& settings,
                                       Refine_freeze const& g) {
    Binary_freeze fz;
    for (int c = 0; c < binary_chains; ++c) {
        int const first = chain_first(L, c);
        int const n = chain_size(L, c);
        Refine_freeze& f = fz.chain[c];
        f.angular = g.angular;
        f.angular_tried = g.angular_tried;
        for (int d = first; d < first + n; ++d) {
            f.angular_key.push_back(g.key(d));
            f.radial.push_back(g.domain(d));
            f.radial_tried.push_back(g.tried(d));
            f.radial_requested.push_back(g.requested(d));
        }
    }
    int const b0 = L.first(Binary_layout::Region::bispheric);
    int const key = g.key(b0);
    fz.bispheric = g.angular_frozen(key);
    fz.bispheric_tried = g.angular_tried_at(key);
    Binary_layout const before = L;
    Binary_refinement r = refine_binary_layout(L, spec, doms, settings, fz);
    require_admissible_refinement(before, L);
    r.bispheric_key = key;
    return r;
}

/// Angular groups whose orders changed: those of every chain and the
/// bispheric block (key bispheric_key).
inline std::vector<Changed_angular_group> changed_angular_groups(
    Binary_refinement const& r) {
    std::vector<Changed_angular_group> v;
    for (auto const& c : r.chain) {
        auto const cv = changed_angular_groups(c);
        v.insert(v.end(), cv.begin(), cv.end());
    }
    if (r.bispheric_changed())
        v.push_back({r.bispheric_key, r.bispheric.new_res[R_DIR]});
    return v;
}

/// Chain of domain d of L and its index in the chain; chain -1 for the
/// bispheric block.
inline std::pair<int, int> chain_domain(Binary_layout const& L, int const d) {
    for (int c = 0; c < binary_chains; ++c) {
        int const first = chain_first(L, c);
        int const n = chain_size(L, c);
        if (d >= first && d < first + n)
            return {c, d - first};
    }
    return {-1, d - L.first(Binary_layout::Region::bispheric)};
}

/**
 * @brief Whether domain d of the layout L that was refined (before the
 * refinement) changed: split or new orders; false for the bispheric block,
 * which changes as a whole (bispheric_changed).
 * @param r record of the refinement
 * @param L layout before the refinement
 * @param d domain of L
 * @return whether it changed
 */
inline bool domain_changed(Binary_refinement const& r,
                           Binary_layout const& L,
                           int const d) {
    auto const [c, k] = chain_domain(L, d);
    return c >= 0 && r.chain[c].domain_changed(k);
}

/**
 * @brief Radial order domain d of the layout L that was refined (before the
 * refinement) tried (see the spherical overload); the new order for the
 * bispheric block.
 * @param r record of the refinement
 * @param L layout before the refinement
 * @param d domain of L
 * @return the order, 0 if d is not measured
 */
inline int radial_order(Binary_refinement const& r,
                        Binary_layout const& L,
                        int const d) {
    auto const [c, k] = chain_domain(L, d);
    if (c < 0)
        return r.bispheric.new_res[R_DIR];
    return radial_order(r.chain[c], Spherical_layout{}, k);
}

/** @}*/

/**
 * @brief Print a binary refinement (rank 0 callers only).
 * @param title title line
 * @param r record of the refinement
 * @param tol tolerance of the tails
 * @param out stream
 */
inline void print_refinement(std::string const& title,
                             Binary_refinement const& r,
                             double const tol,
                             std::ostream& out = std::cout) {
    char const* const names[binary_chains] = {"object 1", "object 2", "outer"};
    for (int c = 0; c < binary_chains; ++c)
        print_refinement(title + ", " + names[c] + " (domains of the chain)",
                         r.chain[c],
                         tol,
                         out);
    print_refinement(title + ", bispheric block (orders (n, n, n))",
                     std::vector<Refine_group>{r.bispheric},
                     tol,
                     out);
}

}  // namespace Kadath::FUKA_Solvers::refinement

/** @}*/
