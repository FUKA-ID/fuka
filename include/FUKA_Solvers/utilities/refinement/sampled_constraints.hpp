/**
 * @file sampled_constraints.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Hamiltonian and momentum constraints of an XCTS solution at random
 * points, evaluated pointwise from the solution's own spectral expansions:
 * the solution-based measure of the refinement's accept / revert decision.
 *
 * Every field (conformal factor P, lapse N, shift beta^i) and its Cartesian
 * first and second derivatives (exact spectral derivatives of the expansion)
 * are summed at the point and the constraints of the conformally flat,
 * maximally sliced data (arXiv:2103.09911) are formed there:
 *   Ham   = D^i D_i P + A_ij A^ij / (8 P^7) + 4 pi G / 2 P^5 E,
 *   Mom^i = D_j D^j beta^i + D^i D_j beta^j / 3 - 2 A^ij D_j (N / P^6)
 *           - 16 pi G N P^4 rho h W^2 U^i,
 * with A^ij = (D^i beta^j + D^j beta^i - 2/3 delta^ij D_k beta^k) P^6 / (2 N)
 * and, in the matter domains, E = rho h W^2 - p,
 * U^i = (beta^i + Omega m^i) / N, W^2 = 1 / (1 - P^4 U_i U^i). Equation
 * numbers and derivations: utilities/refinement_theory.md. Unlike the
 * collocation residual (zero at the collocation points by construction) and
 * the solver's weighted residuals, this tests the solution between
 * collocation points.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "adapted.hpp"
#include "kadath.hpp"

/** \addtogroup Solver_utils
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers::refinement {

/// Default number of random points in the bulk of each domain.
inline constexpr int default_sample_points = 1600;
/// Each edge set (inner, outer) has nbulk / sample_edge_divisor points.
inline constexpr int sample_edge_divisor = 4;
/// Fraction of the radial numerical range next to each boundary covered by
/// its edge set.
inline constexpr double sample_edge_width = 0.02;
/// Seed of the sample points (one stream per domain).
inline constexpr unsigned long long sample_seed = 20261118ULL;
/// Seed stride between the domains' streams (a prime).
inline constexpr unsigned long long sample_seed_stride = 7919ULL;
/// Numerical radius of the outermost samples of the compactified domain
/// (1 - this): the constraints are sampled at a finite radius.
inline constexpr double compact_sample_margin = 1e-3;

/// Matter of the constraints: none for vacuum solvers.
struct Constraint_matter {
    bool present = false;  ///< whether the solution holds matter
    /// Matter domains are 0 .. last_domain (the star's nucleus and the shell
    /// below its surface).
    int last_domain = 1;
    /// Matter domains when not empty (binaries: each star's domains); replaces
    /// last_domain.
    std::vector<int> domains;
    /// 4 pi G of the config.
    double qpig = 0.;
    /// Uniform angular velocity about the z axis (used when omega_field is
    /// null).
    double omega = 0.;
    /// Differential rotation: Omega as a field.
    Scalar const* omega_field = nullptr;
    /// Rest-mass density and pressure of the specific enthalpy h (h > 1
    /// inside).
    std::function<void(double h, double& rho, double& press)> eos;
    /// Fluid velocity U^i (Cartesian components) in the matter domains; null:
    /// rigid rotation about the z axis, U^i = (beta^i + Omega m^i) / N.
    std::shared_ptr<Tensor const> velocity;

    /// Whether domain d holds matter.
    [[nodiscard]] bool holds(int const d) const {
        if (!present)
            return false;
        return domains.empty() ? d <= last_domain
                               : std::find(domains.begin(), domains.end(), d) !=
                                     domains.end();
    }
};

/// Sample points, one set per region (bulk and edges of the domains of the
/// solution that defines them).
struct Sample_points {
    std::vector<std::string> regions;  ///< name of each region
    std::vector<int> domains;  ///< domain of each region in the defining space
    std::vector<std::vector<Point>> points;  ///< absolute points of each region
    /// Whether each region holds matter in the defining space (set by
    /// mark_matter_regions; missing: Constraint_matter::holds of its domain,
    /// valid while the matter domains keep their indices).
    std::vector<bool> matter;

    /// Whether no points were drawn.
    [[nodiscard]] bool empty() const { return regions.empty(); }
};

namespace detail {
/// Absolute point of numerical coordinates (xi, theta, phi) in a spherical
/// domain; rcoef / rbase: radius expansion of an adapted domain, else null.
inline Point num_to_abs(Domain const* dom,
                        Array<double> const* rcoef,
                        Base_spectral const* rbase,
                        Point const& num) {
    double r;
    if (auto const* c = dynamic_cast<Domain_compact const*>(dom))
        r = 1. / c->get_alpha() / (num(1) - 1.);
    else if (rcoef != nullptr)
        r = rbase->summation(num, *rcoef);
    else if (dynamic_cast<Domain_nucleus const*>(dom) != nullptr)
        r = dom->get_rmax() * num(1);
    else
        r = 0.5 * (dom->get_rmin() + dom->get_rmax()) +
            0.5 * (dom->get_rmax() - dom->get_rmin()) * num(1);
    Point const c = dom->get_center();
    Point p(3);
    p.set(1) = c(1) + r * std::sin(num(2)) * std::cos(num(3));
    p.set(2) = c(2) + r * std::sin(num(2)) * std::sin(num(3));
    p.set(3) = c(3) + r * std::cos(num(2));
    return p;
}
}  // namespace detail

/// Domain of a space containing the absolute point p (the last one), -1
/// outside.
[[nodiscard]] inline int domain_containing(Space const& space, Point const& p) {
    for (int l = space.get_nbr_domains() - 1; l >= 0; --l)
        if (space.get_domain(l)->is_in(p))
            return l;
    return -1;
}

/// Domain of the bispheric block of a binary space (not drawn in numerical
/// coordinates).
[[nodiscard]] inline bool is_bispheric(Domain const* dom) {
    return dynamic_cast<Domain_bispheric_chi_first const*>(dom) != nullptr ||
           dynamic_cast<Domain_bispheric_rect const*>(dom) != nullptr ||
           dynamic_cast<Domain_bispheric_eta_first const*>(dom) != nullptr;
}

/**
 * @brief Random points of spherical domains (nucleus, shells, adapted shells,
 * compactified domain), uniform in the numerical coordinates: a bulk set of
 * nbulk points and inner / outer edge sets of nbulk / sample_edge_divisor
 * points (no inner set in the nucleus; the compactified domain stops short of
 * infinity). Same points on every rank.
 *
 * @param space space of the solution
 * @param domains domains to draw, in increasing order
 * @param nbulk bulk points per domain
 * @return the points, three regions per domain (two in the nucleus)
 * @throws std::invalid_argument If a domain is bispheric.
 */
inline Sample_points make_sample_points(Space const& space,
                                        std::vector<int> const& domains,
                                        int const nbulk) {
    Sample_points sp;
    int const nedge = std::max(1, nbulk / sample_edge_divisor);
    for (int const d : domains) {
        Domain const* dom = space.get_domain(d);
        if (is_bispheric(dom))
            throw std::invalid_argument(
                "refinement::make_sample_points: bispheric domain " +
                std::to_string(d) + " (use make_binary_sample_points)");
        Array<double> const xi = dom->get_coloc(1), th = dom->get_coloc(2);
        double xmin = xi(0), xmax = xi(xi.get_size(0) - 1);
        double tmin = th(0), tmax = th(th.get_size(0) - 1);
        if (xmin > xmax)
            std::swap(xmin, xmax);
        if (tmin > tmax)
            std::swap(tmin, tmax);
        bool const compact = dynamic_cast<Domain_compact const*>(dom) !=
                             nullptr;
        bool const nucleus = dynamic_cast<Domain_nucleus const*>(dom) !=
                             nullptr;
        if (compact)
            xmax = 1. - compact_sample_margin;
        std::unique_ptr<Array<double>> rcoef;
        std::unique_ptr<Base_spectral> rbase;
        if (dynamic_cast<Domain_shell_outer_adapted const*>(dom) != nullptr ||
            dynamic_cast<Domain_shell_inner_adapted const*>(dom) != nullptr) {
            Val_domain r = dom->get_radius();
            r.coef();
            rcoef = std::make_unique<Array<double>>(r.get_coef());
            rbase = std::make_unique<Base_spectral>(r.get_base());
        }
        std::mt19937_64 gen(sample_seed +
                            sample_seed_stride * static_cast<unsigned>(d));
        std::uniform_real_distribution<double> U(0., 1.);
        auto draw = [&](double x0, double x1, int n, std::string const& name) {
            std::vector<Point> pts;
            for (int i = 0; i < n; ++i) {
                Point num(3);
                num.set(1) = x0 + (x1 - x0) * U(gen);
                num.set(2) = tmin + (tmax - tmin) * U(gen);
                num.set(3) = 2. * M_PI * U(gen);
                Point const p =
                    detail::num_to_abs(dom, rcoef.get(), rbase.get(), num);
                if (std::isfinite(p(1)) && std::isfinite(p(2)) &&
                    std::isfinite(p(3)))
                    pts.push_back(p);
            }
            sp.regions.push_back("domain " + std::to_string(d) + " " + name);
            sp.domains.push_back(d);
            sp.points.push_back(std::move(pts));
        };
        double const w = sample_edge_width * (xmax - xmin);
        draw(xmin, xmax, nbulk, "bulk");
        if (!nucleus)
            draw(xmin, xmin + w, nedge, "inner");
        draw(xmax - w, xmax, nedge, "outer");
    }
    return sp;
}

/// Names of the sampled constraint components.
inline std::vector<std::string> const& sampled_components() {
    static std::vector<std::string> const c = {"Ham", "Mom"};
    return c;
}

/// Root mean square and largest |value| of each component in each region, and
/// the rms of each component relative to the magnitude of its terms, with the
/// Laplacians taken term by term (sum_j |d_j d_j P| + |A_ij A^ij / (8 P^7)| +
/// |4 pi G / 2 P^5 E| for Ham, likewise for Mom; |D^i D_i P| itself vanishes
/// in vacuum and would make the ratio ~1 there): comparable between domains
/// whose terms differ by orders of magnitude (e.g. star interior and exterior).
struct Sampled_norms {
    std::vector<std::vector<double>> max;      ///< [region][component]
    std::vector<std::vector<double>> rms;      ///< [region][component]
    std::vector<std::vector<double>> rel_rms;  ///< [region][component]
    long skipped = 0;  ///< points on the other side of the stellar surface
    /// points inside an excision surface of the evaluated space (in an
    /// excised domain, where the metric fields are held at zero)
    long excised = 0;
    /// constraint values that are NaN / Inf, or whose terms are (not in the
    /// norms)
    long nonfinite = 0;
    /// [region]: the non-finite values of each region
    std::vector<long> nonfinite_region;
};

/// Constraints at one point, the magnitude of their terms (Laplacians term
/// by term, see Sampled_norms) and the matter term of Ham (4 pi G / 2 P^5 E).
struct Constraint_values {
    double ham = 0.;                     ///< Hamiltonian constraint residual
    double ham_scale = 0.;               ///< magnitude of its terms
    double ham_matter = 0.;              ///< its matter term
    double mom[3] = {0., 0., 0.};        ///< momentum constraint residuals
    double mom_scale[3] = {0., 0., 0.};  ///< magnitudes of their terms
};

/**
 * @brief Pointwise Hamiltonian and momentum constraints of a solution, from
 * the exact spectral first and second derivatives of its fields. The
 * constraints are those of the XCTS system in arXiv:2103.09911 (equations:
 * file docstring, utilities/refinement_theory.md).
 *
 * @param fields P, N, beta^1, beta^2, beta^3 and, with matter, the
 * log-enthalpy H (refinement_fields of the solvers)
 * @param matter matter terms; matter.present = false for vacuum
 * @throws std::invalid_argument if fields has fewer than 5 fields, or 6 with
 * matter
 */
class Constraint_evaluator {
   public:
    Constraint_evaluator(std::vector<Scalar const*> const& fields,
                         Constraint_matter const& matter)
        : space_(require_fields(fields, matter)[0]->get_space()),
          matter_(matter) {
        for (int k = 0; k < 5; ++k) {
            Scalar const& F = *fields[k];
            s_.push_back(F);
            std::vector<Scalar> d;
            for (int j = 1; j <= 3; ++j)
                d.push_back(F.der_abs(j));
            for (auto const& x : d)
                s_.push_back(x);
            for (int i = 0; i < 3; ++i)
                for (int j = i; j < 3; ++j)
                    s_.push_back(d[i].der_abs(j + 1));
        }
        ih_ = int(s_.size());
        if (matter_.present)
            s_.push_back(*fields[5]);
        iom_ = int(s_.size());
        if (matter_.present && matter_.omega_field != nullptr)
            s_.push_back(*matter_.omega_field);
        iu_ = int(s_.size());
        if (matter_.present && matter_.velocity)
            for (int i = 1; i <= 3; ++i)
                s_.push_back((*matter_.velocity)(i));
        for (auto& x : s_)
            x.coef();
    }

    /// Space of the fields.
    [[nodiscard]] Space const& space() const { return space_; }

   private:
    static std::vector<Scalar const*> const& require_fields(
        std::vector<Scalar const*> const& fields,
        Constraint_matter const& matter) {
        std::size_t const need = matter.present ? 6 : 5;
        if (fields.size() < need)
            throw std::invalid_argument(
                "Constraint_evaluator: " + std::to_string(fields.size()) +
                " fields, needs " + std::to_string(need));
        return fields;
    }

   public:
    /// Domain containing the absolute point p (domain_containing).
    [[nodiscard]] int domain_of(Point const& p) const {
        return domain_containing(space_, p);
    }

    /// Whether domain ld holds matter.
    [[nodiscard]] bool in_matter(int const ld) const {
        return matter_.holds(ld);
    }

    /// Constraints at the absolute point p of domain ld.
    [[nodiscard]] Constraint_values at(int const ld, Point const& p) {
        Point const num = space_.get_domain(ld)->absol_to_num(p);
        auto f = [&](int field, int k) {
            return eval(field * nper + k, ld, num);
        };
        double const P = f(0, 0), N = f(1, 0);
        double dP[3], dN[3], lapP = 0., beta[3], db[3][3], hb[3][3][3],
                             div = 0.;
        for (int j = 0; j < 3; ++j) {
            dP[j] = f(0, 1 + j);
            dN[j] = f(1, 1 + j);
            lapP += f(0, hidx(j, j));
        }
        for (int i = 0; i < 3; ++i) {
            beta[i] = f(2 + i, 0);
            for (int j = 0; j < 3; ++j) {
                db[i][j] = f(2 + i, 1 + j);  // d_j beta^i
                for (int k = 0; k < 3; ++k)
                    hb[i][j][k] = f(2 + i, hidx(j, k));  // d_j d_k beta^i
            }
            div += db[i][i];
        }
        double const P6 = std::pow(P, 6), Nt = N / P6;
        double dNt[3];
        for (int j = 0; j < 3; ++j)
            dNt[j] = dN[j] / P6 - 6. * N * dP[j] / (P6 * P);
        double A[3][3], AA = 0.;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                // arXiv:2103.09911 eqs. (11)-(13)
                A[i][j] =
                    (db[j][i] + db[i][j] - (i == j ? 2. / 3. * div : 0.)) / 2. /
                    Nt;
                AA += A[i][j] * A[i][j];
            }
        Constraint_values c;
        // arXiv:2103.09911 eq. (8)
        c.ham = lapP + AA / std::pow(P, 7) / 8.;
        // derived, refinement_theory.md §2
        c.ham_scale = std::fabs(AA / std::pow(P, 7) / 8.);
        for (int j = 0; j < 3; ++j)
            c.ham_scale += std::fabs(f(0, hidx(j, j)));
        for (int i = 0; i < 3; ++i) {
            double lapb = 0., graddiv = 0., adn = 0.;
            for (int j = 0; j < 3; ++j) {
                lapb += hb[i][j][j];
                graddiv += hb[j][i][j];  // d_i d_j beta^j
                adn += A[i][j] * dNt[j];
            }
            // arXiv:2103.09911 eq. (10)
            c.mom[i] = lapb + graddiv / 3. - 2. * adn;
            // derived, refinement_theory.md §2
            for (int j = 0; j < 3; ++j)
                c.mom_scale[i] += std::fabs(hb[i][j][j]) +
                                  std::fabs(hb[j][i][j]) / 3. +
                                  2. * std::fabs(A[i][j] * dNt[j]);
        }
        if (in_matter(ld)) {
            double const h = std::exp(eval(ih_, ld, num));
            double rho = 0., press = 0.;
            if (h > 1.)
                matter_.eos(h, rho, press);
            double const om = (matter_.omega_field != nullptr)
                                  ? eval(iom_, ld, num)
                                  : matter_.omega;
            double const mg[3] = {-p(2), p(1), 0.};
            double U[3], U2 = 0.;
            for (int i = 0; i < 3; ++i) {
                // derived, refinement_theory.md §1.1
                U[i] = matter_.velocity ? eval(iu_ + i, ld, num)
                                        : (beta[i] + om * mg[i]) / N;
                U2 += U[i] * U[i];
            }
            U2 *= std::pow(P, 4);
            // arXiv:2103.09911 eq. (40)
            double const W2 = 1. / (1. - U2);
            // arXiv:2103.09911 eq. (37)
            double const E = rho * h * W2 - press;
            // arXiv:2103.09911 eq. (8)
            c.ham_matter = matter_.qpig / 2. * std::pow(P, 5) * E;
            c.ham += c.ham_matter;
            c.ham_scale += std::fabs(c.ham_matter);
            for (int i = 0; i < 3; ++i) {
                // arXiv:2103.09911 eqs. (10), (39)
                double const src = 4. * matter_.qpig * N * std::pow(P, 4) *
                                   rho * h * W2 * U[i];
                c.mom[i] -= src;
                c.mom_scale[i] += std::fabs(src);
            }
        }
        return c;
    }

   private:
    // value, d_1..3, d_11, d_12, d_13, d_22, d_23, d_33 of P, N, beta^1..3
    static constexpr int nper = 10;

    static int hidx(int i, int j) {
        if (i > j)
            std::swap(i, j);
        static int const t[3][3] = {{4, 5, 6}, {5, 7, 8}, {6, 8, 9}};
        return t[i][j];
    }

    double eval(int k, int d, Point const& num) {
        Val_domain const& v = s_[k](d);
        if (v.check_if_zero())
            return 0.;
        auto const key = std::make_pair(k, d);
        auto it = coefs_.find(key);
        if (it == coefs_.end())
            it = coefs_.emplace(key, v.get_coef()).first;
        return v.get_base().summation(num, it->second);
    }

    Space const& space_;
    Constraint_matter matter_;
    std::vector<Scalar> s_;
    int ih_ = 0, iom_ = 0, iu_ = 0;
    std::map<std::pair<int, int>, Array<double>> coefs_;
};

/// Record which regions hold matter in the space the points were drawn in
/// (its domains shift when a refinement splits domains before them).
inline void mark_matter_regions(Sample_points& points,
                                Constraint_matter const& matter) {
    points.matter.clear();
    for (int const d : points.domains)
        points.matter.push_back(matter.holds(d));
}

/**
 * @brief Hamiltonian and momentum constraints of a solution at the sample
 * points; collective (the points are shared out over the ranks).
 *
 * A point of a matter region (matter.holds(domain) in the defining
 * space) that now lies outside the matter domains, or the reverse, is skipped:
 * the stellar surface moves between resolutions, and the matter terms would
 * mix into the vacuum norms. A point in an excised domain of the fields'
 * space is skipped too (counted in Sampled_norms::excised): the metric
 * fields are zero there, and a horizon that moved outwards since the points
 * were drawn takes in points of the region next to it. Mom: rms over the
 * three components, max of any.
 * A value that is not finite, or whose terms are not, is left out of the
 * norms and counted per region (Sampled_norms::nonfinite_region): the judge
 * of a refinement treats new non-finite values as harm.
 *
 * @param fields P, N, beta^1, beta^2, beta^3 and, with matter, the
 * log-enthalpy H (refinement_fields of the solvers)
 * @param matter matter terms; matter.present = false for vacuum
 * @param excised domains of the fields' space inside an excision surface
 * (the solver's excised_domains(); none without holes)
 * @param points sample points (make_sample_points)
 * @return the norms per region and component
 * @throws std::invalid_argument if fields is too short (Constraint_evaluator)
 */
inline Sampled_norms sample_constraints(
    std::vector<Scalar const*> const& fields,
    Constraint_matter const& matter,
    std::vector<int> const& excised,
    Sample_points const& points) {
    int rank = 0, nproc = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);
    Constraint_evaluator ev(fields, matter);

    std::size_t const nreg = points.regions.size();
    std::size_t const ncomp = sampled_components().size();
    std::vector<double> sum(nreg * ncomp, 0.), mx(nreg * ncomp, 0.),
        cnt(nreg * ncomp, 0.), rsum(nreg * ncomp, 0.);
    long skipped = 0, in_excision = 0;
    std::vector<long> nonfinite(nreg, 0);
    long index = 0;
    for (std::size_t g = 0; g < nreg; ++g) {
        bool const matter_region = matter.present &&
                                   (g < points.matter.size()
                                        ? bool(points.matter[g])
                                        : matter.holds(points.domains[g]));
        for (Point const& p : points.points[g]) {
            if ((index++) % nproc != rank)
                continue;
            int const ld = ev.domain_of(p);
            if (ld < 0)
                continue;
            if (std::find(excised.begin(), excised.end(), ld) !=
                excised.end()) {
                ++in_excision;
                continue;
            }
            if (ev.in_matter(ld) != matter_region) {
                ++skipped;
                continue;
            }
            Constraint_values const c = ev.at(ld, p);
            double const v2[2] = {c.ham * c.ham,
                                  (c.mom[0] * c.mom[0] + c.mom[1] * c.mom[1] +
                                   c.mom[2] * c.mom[2]) /
                                      3.};
            double const vmax[2] = {std::fabs(c.ham),
                                    std::max({std::fabs(c.mom[0]),
                                              std::fabs(c.mom[1]),
                                              std::fabs(c.mom[2])})};
            double const ms =
                std::max({c.mom_scale[0], c.mom_scale[1], c.mom_scale[2]});
            double const scale[2] = {c.ham_scale, ms};
            for (std::size_t k = 0; k < ncomp; ++k) {
                if (!std::isfinite(v2[k]) || !std::isfinite(scale[k])) {
                    ++nonfinite[g];
                    continue;
                }
                if (scale[k] > 0.)
                    rsum[g * ncomp + k] += v2[k] / (scale[k] * scale[k]);
                sum[g * ncomp + k] += v2[k];
                cnt[g * ncomp + k] += 1.;
                mx[g * ncomp + k] = std::max(mx[g * ncomp + k], vmax[k]);
            }
        }
    }
    auto allreduce = [](std::vector<double>& v, MPI_Op const op) {
        MPI_Allreduce(MPI_IN_PLACE,
                      v.data(),
                      int(v.size()),
                      MPI_DOUBLE,
                      op,
                      MPI_COMM_WORLD);
    };
    allreduce(sum, MPI_SUM);
    allreduce(rsum, MPI_SUM);
    allreduce(cnt, MPI_SUM);
    allreduce(mx, MPI_MAX);
    MPI_Allreduce(MPI_IN_PLACE, &skipped, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,
                  &in_excision,
                  1,
                  MPI_LONG,
                  MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,
                  nonfinite.data(),
                  int(nreg),
                  MPI_LONG,
                  MPI_SUM,
                  MPI_COMM_WORLD);

    Sampled_norms out;
    out.skipped = skipped;
    out.excised = in_excision;
    out.nonfinite_region = nonfinite;
    for (long const n : nonfinite)
        out.nonfinite += n;
    out.max.assign(nreg, std::vector<double>(ncomp, 0.));
    out.rms.assign(nreg, std::vector<double>(ncomp, 0.));
    out.rel_rms.assign(nreg, std::vector<double>(ncomp, 0.));
    for (std::size_t g = 0; g < nreg; ++g)
        for (std::size_t k = 0; k < ncomp; ++k) {
            double const n = cnt[g * ncomp + k];
            out.rms[g][k] = n > 0. ? std::sqrt(sum[g * ncomp + k] / n) : 0.;
            out.rel_rms[g][k] = n > 0. ? std::sqrt(rsum[g * ncomp + k] / n)
                                       : 0.;
            out.max[g][k] = mx[g * ncomp + k];
        }
    return out;
}

}  // namespace Kadath::FUKA_Solvers::refinement

/** @}*/
