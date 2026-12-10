/**
 * @file refinement_driver.hpp
 * @author Samuel Tootle
 * @brief Refine-and-resolve passes of an isolated or binary solution with an
 * accept / revert decision from the solution's Hamiltonian and momentum
 * constraints at random points (sampled_constraints.hpp).
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <mpi.h>
#include <sys/resource.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include "FUKA_Solvers/utilities/refinement/binary_layout.hpp"
#include "FUKA_Solvers/utilities/refinement/sampled_constraints.hpp"
#include "FUKA_Solvers/utilities/refinement/spectral_refinement.hpp"
#include "FUKA_Solvers/utilities/refinement/spherical_layout.hpp"
#include "FUKA_Solvers/utilities/solver/fuka_main.hpp"
#include "FUKA_Solvers/utilities/solver/solution_snapshot.hpp"
#include "Linear_solvers/newton_linear_solve.hpp"

/** \addtogroup Solver_utils
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers::refinement {

/// Constraint norms below this, or below residual_relative_floor times the
/// largest norm before refinement, are equal (round-off: second derivatives
/// at order N amplify it by ~N^4; at the default cap 25, 25^4 epsilon ~
/// 1e-10).
inline constexpr double residual_floor = 1e-10;
/// Floor of the constraint norms relative to the largest norm before
/// refinement (see residual_floor).
inline constexpr double residual_relative_floor = 1e-6;
/// A region's growth counts as harm only when it ends above this fraction of
/// the worst rms before the pass: regions far below the limiting error cannot
/// make the solution worse.
inline constexpr double harm_significance = 0.1;
/// Smallest constraint gain of a refined group that makes a pass worth
/// keeping (sampling noise of unchanged regions is well below 10 %).
inline constexpr double keep_gain = 1.1;
/// Growth factor of a region's constraint norms above which a pass is
/// reverted.
inline constexpr double default_accept_factor = 2.;
/// A pass in which a region's constraints grew by g (more than keep_gain) is
/// kept only if another region gained at least g^trade_exponent: the
/// improvement must clearly outweigh what got worse.
inline constexpr double trade_exponent = 2.;
/// Stall factor: a group whose refinement lowered its worst sampled
/// constraint by less than this is frozen. Exponentially converging regions
/// gain far more per ladder step; Gibbs-limited ones (stellar surfaces) gain
/// 1.3-2x at a growing cost.
inline constexpr double default_stall_gain = 2.;
/// Stall factor of a Gibbs-limited group below default_strict_from, frozen
/// after two consecutive failures (its gains alternate from step to step).
inline constexpr double default_stall_low = 1.5;
/// Order from which the stall rule is strict (one failure freezes).
inline constexpr int default_strict_from = 17;
/// Algebraic exponent (algebraic_exponent) below which a domain is
/// Gibbs-limited (NS star shells 3.3-5.5, BH shells 6-10).
inline constexpr double default_q_gibbs = 6.;
/// Top modes of a radial spectrum left out of its algebraic exponent;
/// default_q_gibbs and the exponents quoted with it are measured so.
inline constexpr int radial_q_skip_top = 1;
/// Slow-decay ratio below which a spectrum is not geometric
/// (Refine_settings::slow_decay_ratio).
inline constexpr double default_slow_decay_ratio = 0.7;
/// Largest number of passes: one ladder step per pass from 9 to the default
/// cap (5 steps) plus one pass for a split.
inline constexpr int default_max_passes = 6;
/// Worst relative sampled constraint of a domain above which it asks for
/// refinement even when its tails are resolved.
inline constexpr double default_constraint_tol = 1e-7;
/// Per-pass record of the refinement, appended in the output directory.
inline constexpr char const* refinement_logname = "refinement_log.txt";
/// Subdirectory of the output directory with the intermediate solutions of a
/// refinement (starting solution, passes, regrid setups, checkpoints).
inline constexpr char const* refinement_subdir = "refinement";

/// Refinement settings of a config.
struct Refinement_config {
    Refine_settings settings;  ///< cap, tolerance and step rules of the orders
    double accept_factor = default_accept_factor;  ///< harm growth factor
    double stall_gain = default_stall_gain;        ///< strict stall factor
    double stall_low = default_stall_low;   ///< Gibbs-limited stall factor
    int strict_from = default_strict_from;  ///< order of the strict stall rule
    double q_gibbs = default_q_gibbs;       ///< Gibbs-limited exponent
    int max_passes = default_max_passes;    ///< largest number of passes
    int sample_points = default_sample_points;  ///< bulk points per domain
    /// relative constraint above which a domain asks for refinement
    double constraint_tol = default_constraint_tol;
    /// retry a pass that does not fit in memory with fewer steps instead of
    /// ending the refinement there
    bool memory_retry = false;
};

/**
 * @brief Refinement settings from the config's sequence settings. Unset or
 * non-positive values (some config paths initialize settings to 0) keep the
 * defaults. Gibbs-limited angular groups stop at the strict order.
 *
 * @tparam config_t Configurator type
 * @param bconfig config with the sequence settings MAX_RES, MAX_ANGULAR_RES,
 * MAX_SHELL_RES, REFINE_MIN_SPLIT_RATIO, REFINE_TOL, REFINE_ACCEPT,
 * REFINE_STALL, REFINE_STALL_LOW, REFINE_STRICT_FROM, REFINE_Q_GIBBS,
 * REFINE_PASSES, REFINE_MIN_GAIN, REFINE_SAMPLES, REFINE_SLOW_DECAY,
 * REFINE_CONSTRAINT_TOL and REFINE_MEMORY_RETRY
 * @return the settings
 */
template <class config_t>
Refinement_config read_refinement_config(config_t& bconfig) {
    using FUKA_Config::SEQ_SETTINGS;
    Refinement_config c;
    c.settings.slow_decay_ratio = default_slow_decay_ratio;
    auto read = [&](SEQ_SETTINGS const key, auto& value) {
        double const v = bconfig.seq_setting(key);
        if (std::isfinite(v) && v > 0.)
            value = static_cast<std::decay_t<decltype(value)>>(v);
    };
    read(SEQ_SETTINGS::MAX_RES, c.settings.cap);
    read(SEQ_SETTINGS::MAX_ANGULAR_RES, c.settings.angular_cap);
    read(SEQ_SETTINGS::MAX_SHELL_RES, c.settings.shell_cap);
    read(SEQ_SETTINGS::REFINE_MIN_SPLIT_RATIO, c.settings.min_split_ratio);
    read(SEQ_SETTINGS::REFINE_TOL, c.settings.tol);
    read(SEQ_SETTINGS::REFINE_ACCEPT, c.accept_factor);
    read(SEQ_SETTINGS::REFINE_STALL, c.stall_gain);
    read(SEQ_SETTINGS::REFINE_STALL_LOW, c.stall_low);
    read(SEQ_SETTINGS::REFINE_STRICT_FROM, c.strict_from);
    read(SEQ_SETTINGS::REFINE_Q_GIBBS, c.q_gibbs);
    read(SEQ_SETTINGS::REFINE_PASSES, c.max_passes);
    read(SEQ_SETTINGS::REFINE_MIN_GAIN, c.settings.min_gain);
    read(SEQ_SETTINGS::REFINE_SAMPLES, c.sample_points);
    read(SEQ_SETTINGS::REFINE_SLOW_DECAY, c.settings.slow_decay_ratio);
    read(SEQ_SETTINGS::REFINE_MEMORY_RETRY, c.memory_retry);
    read(SEQ_SETTINGS::REFINE_CONSTRAINT_TOL, c.constraint_tol);
    c.settings.angular_q_gibbs = c.q_gibbs;
    c.settings.angular_gibbs_cap = c.strict_from;
    return c;
}

/**
 * @brief Sampled constraint norms per region and component, the spectral
 * tails of the solution at its own orders (indicator only) and the solver's
 * global quantities.
 */
struct Solution_metrics {
    std::vector<std::string> components;   ///< names of the components
    std::vector<std::vector<double>> max;  ///< [region][component]
    std::vector<std::vector<double>> rms;  ///< [region][component]
    /// [region][component], relative to the magnitude of the terms
    std::vector<std::vector<double>> rel_rms;
    std::array<double, 3> tail{};  ///< largest tails in r, theta, phi
    /// global quantities of the solver (refinement_globals): name, value
    std::vector<std::pair<std::string, double>> globals;
    long skipped = 0;    ///< sample points across the stellar surface
    long excised = 0;    ///< sample points inside an excision surface
    long nonfinite = 0;  ///< NaN / Inf constraint values (not in the norms)
    /// [region]: NaN / Inf constraint values of each region
    std::vector<long> nonfinite_region;

    [[nodiscard]] double worst_rms() const { return worst(rms); }

    [[nodiscard]] double worst_max() const { return worst(max); }

   private:
    static double worst(std::vector<std::vector<double>> const& norms) {
        double w = 0.;
        for (auto const& r : norms)
            for (double v : r)
                w = std::max(w, v);
        return w;
    }
};

/**
 * @brief Largest tails over the measured domains of the solver's solution at
 * their own orders.
 *
 * @tparam solver_t solver with the refinement interface (refine_solution)
 * @param s solver
 * @return tails in r, theta, phi
 */
template <class solver_t>
std::array<double, 3> solution_tails(solver_t const& s) {
    auto const fields = s.refinement_fields();
    auto const L = s.layout_of_space();
    auto const measured = measured_domains(L, s.refinement_domains());
    auto const groups = s.refinement_scale_groups();
    auto const scales = field_scales(fields, measured, &groups);
    std::vector<Domain_spectra> spec;
    accumulate_spectra(fields, measured, spec, &scales);
    std::array<double, 3> t{};
    for (int const d : measured) {
        Refine_group g;
        g.dom_min = d;
        g.dom_max = d;
        for (int dir = 0; dir < 3; ++dir)
            t[dir] =
                std::max(t[dir], group_tail(spec, g, dir, L.orders[d][dir]));
    }
    return t;
}

/**
 * @brief Metrics of the solver's converged solution: sampled Hamiltonian and
 * momentum constraints (with the solver's constraint_matter(), without the
 * points in its excised_domains()), tails and globals. Collective.
 *
 * The matter terms and the globals need the stage's system: it is set up on
 * the current solution (which it leaves unchanged) and released afterwards.
 *
 * @tparam solver_t solver with the refinement interface (refine_solution)
 * @param s converged solver (no system)
 * @param points sample points; drawn in the current space when empty
 * @param nbulk bulk points per domain when the points are drawn
 * @return the metrics
 */
template <class solver_t>
Solution_metrics measure_solution(solver_t& s,
                                  Sample_points& points,
                                  int const nbulk = default_sample_points) {
    Solution_metrics m;
    m.tail = solution_tails(s);
    s.setup_syst();
    Constraint_matter const matter = s.constraint_matter();
    if (points.empty()) {
        auto const L = s.layout_of_space();
        points =
            layout_sample_points(*s.get_space(),
                                 L,
                                 measured_domains(L, s.refinement_domains()),
                                 nbulk);
        mark_matter_regions(points, matter);
    }
    m.components = sampled_components();
    Sampled_norms const n = sample_constraints(s.refinement_fields(),
                                               matter,
                                               s.excised_domains(),
                                               points);
    m.max = n.max;
    m.rms = n.rms;
    m.rel_rms = n.rel_rms;
    m.skipped = n.skipped;
    m.excised = n.excised;
    m.nonfinite = n.nonfinite;
    m.nonfinite_region = n.nonfinite_region;

    m.globals = s.refinement_globals();
    s.get_syst().reset(nullptr);
    return m;
}

/// Floor of the constraint norms of a comparison against `before`
/// (residual_floor, residual_relative_floor times the largest norm before).
inline double constraint_floor(Solution_metrics const& before) {
    return std::max(residual_floor,
                    residual_relative_floor * before.worst_max());
}

/**
 * @brief Worst rms (any region drawn in a sampled domain, any component).
 *
 * @param m metrics
 * @param points sample points of the metrics
 * @param o sampled domain
 * @param relative take the norms relative to the terms, only where the
 * absolute rms is above floor (near infinity the constraint and its terms
 * both vanish and their ratio is round-off)
 * @param floor absolute floor of the relative norms
 * @return the worst rms
 */
inline double domain_worst_rms(Solution_metrics const& m,
                               Sample_points const& points,
                               int const o,
                               bool const relative = false,
                               double const floor = residual_floor) {
    double w = 0.;
    for (std::size_t r = 0; r < m.rms.size(); ++r)
        if (points.domains[r] == o)
            for (std::size_t c = 0; c < m.rms[r].size(); ++c)
                if (!relative)
                    w = std::max(w, m.rms[r][c]);
                else if (m.rms[r][c] > floor)
                    w = std::max(w, m.rel_rms[r][c]);
    return w;
}

/// Verdict of a refinement pass.
struct Refine_verdict {
    bool accept = false;  ///< whether the pass is kept
    std::string reason;   ///< reason for the log
    int region = -1;  ///< sample region whose constraints grew (harm), else -1
    /// no region's constraints improved significantly: the refined groups'
    /// gains are not worth their cost and the groups are frozen
    bool no_gain = false;
};

/**
 * @brief Harm and trade-off test of a refined solution, on every region's
 * constraint norms (max and rms of Ham and Mom, floored at constraint_floor
 * and at harm_significance times the worst rms before): no norm grew beyond
 * factor (harm), some norm gained at least keep_gain (value), and the largest
 * gain is at least the largest growth to the power trade_exponent when a norm
 * grew by more than keep_gain (the improvement must clearly outweigh what got
 * worse). A region with more non-finite constraint values than before is
 * harm: the norms leave such values out, so they cannot count as a gain.
 * Whether each refined group was of value is decided per group
 * (refine_solution).
 *
 * @param before metrics of the solution before the pass
 * @param after metrics of the refined solution, same sample points
 * @param points sample points
 * @param factor accepted growth factor
 * @return the verdict
 */
inline Refine_verdict judge_refinement(Solution_metrics const& before,
                                       Solution_metrics const& after,
                                       Sample_points const& points,
                                       double const factor) {
    double const floor = std::max(constraint_floor(before),
                                  harm_significance * before.worst_rms());
    auto fl = [floor](double v) {
        return std::max(v, floor);
    };
    for (std::size_t r = 0; r < after.nonfinite_region.size(); ++r) {
        long const was =
            r < before.nonfinite_region.size() ? before.nonfinite_region[r] : 0;
        if (after.nonfinite_region[r] > was)
            return {false,
                    points.regions[r] + " has " +
                        std::to_string(after.nonfinite_region[r]) +
                        " non-finite constraint values (" +
                        std::to_string(was) + " before)",
                    int(r)};
    }
    double growth = 1., gain = 1.;
    int grown = -1;
    std::string grown_name;
    for (std::size_t r = 0; r < before.rms.size(); ++r)
        for (std::size_t c = 0; c < before.rms[r].size(); ++c) {
            bool const worse =
                fl(after.max[r][c]) > factor * fl(before.max[r][c]) ||
                fl(after.rms[r][c]) > factor * fl(before.rms[r][c]);
            if (worse)
                return {false,
                        points.regions[r] + " " + before.components[c] +
                            " grew",
                        int(r)};
            for (double const q :
                 {fl(after.max[r][c]) / fl(before.max[r][c]),
                  fl(after.rms[r][c]) / fl(before.rms[r][c])}) {
                gain = std::max(gain, 1. / q);
                if (q > growth) {
                    growth = q;
                    grown = int(r);
                    grown_name = points.regions[r] + " " + before.components[c];
                }
            }
        }
    std::stringstream ss;
    ss << std::setprecision(3);
    if (gain < keep_gain) {
        ss << "no region's constraints improved (largest gain " << gain << ")";
        return {false, ss.str(), -1, true};
    }
    if (growth > keep_gain && gain < std::pow(growth, trade_exponent)) {
        ss << grown_name << " grew " << growth
           << ", not outweighed by the largest gain " << gain;
        return {false, ss.str(), grown};
    }
    ss << "largest gain " << gain << ", largest growth " << growth;
    return {true, ss.str()};
}

/**
 * @brief Print metrics (rank 0 callers only).
 * @param tag line prefix
 * @param m the metrics
 * @param points their sample points
 * @param out stream
 */
inline void print_metrics(std::string const& tag,
                          Solution_metrics const& m,
                          Sample_points const& points,
                          std::ostream& out) {
    std::ios_base::fmtflags const f(out.flags());
    std::streamsize const prec = out.precision();
    out << tag << ": tails r / theta / phi " << std::scientific
        << std::setprecision(2) << m.tail[0] << " / " << m.tail[1] << " / "
        << m.tail[2] << std::endl;
    out << "  region";
    for (auto const& c : m.components)
        out << " | " << c << " max / rms / relative rms";
    out << std::endl;
    for (std::size_t r = 0; r < m.rms.size(); ++r) {
        out << "  " << points.regions[r];
        for (std::size_t c = 0; c < m.rms[r].size(); ++c)
            out << " | " << m.max[r][c] << " / " << m.rms[r][c] << " / "
                << m.rel_rms[r][c];
        out << std::endl;
    }
    if (m.skipped > 0)
        out << "  " << m.skipped
            << " sample points across the stellar surface skipped" << std::endl;
    if (m.excised > 0)
        out << "  " << m.excised
            << " sample points inside the excision surface skipped"
            << std::endl;
    if (m.nonfinite > 0) {
        out << "  WARNING: " << m.nonfinite
            << " sampled constraint values are NaN / Inf (left out of the "
               "norms):";
        for (std::size_t r = 0; r < m.nonfinite_region.size(); ++r)
            if (m.nonfinite_region[r] > 0)
                out << " " << points.regions[r] << " " << m.nonfinite_region[r];
        out << std::endl;
    }
    out << "  globals:";
    out.precision(12);
    for (auto const& [k, v] : m.globals)
        out << " " << k << " " << v;
    out << std::endl;
    out.flags(f);
    out.precision(prec);
}

/// Largest MUMPS memory need per unit of dense-block cost (sum of squared
/// points) that the refinements of this run measured, MB on the fullest node,
/// and the usable memory there: calibrates estimates for systems not yet
/// solved (print_binary_memory_estimate). Zero without a refined MUMPS solve.
struct Memory_calibration {
    double mb_per_cost = 0.;  ///< MB per unit of dense-block cost
    double usable_mb = 0.;    ///< usable memory on the fullest node, MB
};

/// The run's Memory_calibration (the same on every rank).
inline Memory_calibration& memory_calibration() {
    static Memory_calibration c;
    return c;
}

/// Largest growth of the dense-block cost from the initial binary layout to
/// the largest layout a refinement tried in the binary tests (BBH, BNS, BHNS,
/// BNS head-on: 1.5-12x): the conservative guess of a fully refined binary.
inline constexpr double refined_binary_cost_growth = 12.;

/// Safety factor on the companions' memory per unit of cost when applied to a
/// binary: the binaries tested needed 0.76x (BHNS) to 1.15x (BBH) of it, so
/// 1.5 keeps the estimate conservative.
inline constexpr double binary_memory_margin = 1.5;

/**
 * @brief Print a conservative memory estimate of a binary system before its
 * first solve: the MUMPS need on the fullest node of the initial layout and of
 * a fully refined one (refined_binary_cost_growth times the cost), from the
 * companions' memory_calibration with binary_memory_margin, against the usable
 * memory. A warning names the factor of memory to request when either does
 * not fit; the solve is
 * attempted regardless. Nothing is printed without a calibration (no refined
 * MUMPS solve of the companions in this run).
 *
 * @param cost dense-block cost of the initial binary layout
 * @param out stream (rank 0 callers only)
 */
inline void print_binary_memory_estimate(double const cost, std::ostream& out) {
    auto const& c = memory_calibration();
    if (c.mb_per_cost <= 0. || c.usable_mb <= 0.)
        return;
    double const initial = binary_memory_margin * c.mb_per_cost * cost;
    double const refined = initial * refined_binary_cost_growth;
    auto const f = out.flags();
    std::streamsize const prec = out.precision();
    out << std::fixed << std::setprecision(0)
        << "memory estimate (MUMPS need on the fullest node, calibrated on "
           "the companions' refinement): initial binary grid "
        << initial << " MB, fully refined (up to " << refined_binary_cost_growth
        << "x the initial cost) " << refined << " MB; " << c.usable_mb
        << " MB usable" << std::endl;
    if (initial > c.usable_mb)
        out << "WARNING: the initial binary grid is not expected to fit in "
               "memory: rerun with about "
            << std::ceil(initial / c.usable_mb)
            << "x the memory (more nodes at the same ranks per node, or "
               "fewer ranks per node); attempting the solve anyway"
            << std::endl;
    else if (refined > c.usable_mb)
        out << "WARNING: refinement may run out of memory before it "
               "converges: for the full refinement rerun with about "
            << std::ceil(refined / c.usable_mb)
            << "x the memory (more nodes at the same ranks per node, or "
               "fewer ranks per node)"
            << std::endl;
    out.flags(f);
    out.precision(prec);
}

namespace detail {
/// MUMPS analyses recorded by the Newton solvers so far (0 without MUMPS).
inline int mumps_analyses() {
    return linear_solvers::last_mumps_memory().count;
}

/// Memory need and usable memory of the last MUMPS analysis (MB, fullest
/// node; zero without MUMPS).
inline std::pair<double, double> mumps_memory_mb() {
    auto const& m = linear_solvers::last_mumps_memory();
    return {double(m.need_mb), double(m.usable_mb)};
}

/// Peak resident memory of this process so far, in GB.
inline double peak_memory_gb() {
    rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
    return double(usage.ru_maxrss) / (1024. * 1024.);  // ru_maxrss in kB
}

inline void broadcast_layout(Spherical_layout& L) {
    int nb = int(L.bounds.size());
    MPI_Bcast(&nb, 1, MPI_INT, 0, MPI_COMM_WORLD);
    L.bounds.resize(nb);
    L.orders.resize(nb + 1);
    MPI_Bcast(L.bounds.data(), nb, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(L.orders.data()->data(),
              3 * (nb + 1),
              MPI_INT,
              0,
              MPI_COMM_WORLD);
}

inline void broadcast_layout(Binary_layout& L) {
    auto bcast = [](std::vector<double>& v) {
        int n = int(v.size());
        MPI_Bcast(&n, 1, MPI_INT, 0, MPI_COMM_WORLD);
        v.resize(n);
        MPI_Bcast(v.data(), n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    };
    MPI_Bcast(&L.dist, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    bcast(L.object[0]);
    bcast(L.object[1]);
    bcast(L.outer);
    int nd = int(L.orders.size());
    MPI_Bcast(&nd, 1, MPI_INT, 0, MPI_COMM_WORLD);
    L.orders.resize(nd);
    MPI_Bcast(L.orders.data()->data(), 3 * nd, MPI_INT, 0, MPI_COMM_WORLD);
}

inline bool all_true(bool const ok) {
    int v = ok ? 1 : 0, all = 0;
    MPI_Allreduce(&v, &all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    return all == 1;
}

inline bool from_root(bool const v) {
    int i = v ? 1 : 0;
    MPI_Bcast(&i, 1, MPI_INT, 0, MPI_COMM_WORLD);
    return i == 1;
}

/// Settings line at the head of a refinement in the log.
inline std::string settings_summary(Refinement_config const& cfg) {
    std::stringstream ss;
    ss << "(cap " << cfg.settings.cap << ", shell cap "
       << cfg.settings.shell_cap << " (thinnest split half: radius ratio "
       << cfg.settings.min_split_ratio << "), angular cap "
       << cfg.settings.angular_cap
       << " (Gibbs-limited: " << cfg.settings.angular_gibbs_cap
       << "), tolerance " << cfg.settings.tol << ", accept factor "
       << cfg.accept_factor << ", stall factor " << cfg.stall_gain
       << " (Gibbs-limited below " << cfg.strict_from << ": " << cfg.stall_low
       << ", q < " << cfg.q_gibbs << "), passes " << cfg.max_passes
       << ", min_gain " << cfg.settings.min_gain << ", sample points "
       << cfg.sample_points << ", slow decay " << cfg.settings.slow_decay_ratio
       << ", constraint tolerance " << cfg.constraint_tol << ")";
    return ss.str();
}

/// Outcome of solving a refined layout.
struct Refined_solve {
    bool solved = true;  ///< whether the Newton solve converged
    /// false when the MUMPS analysis found that the factors fit in memory
    /// neither in core nor out of core (linear_solvers::Insufficient_memory)
    bool fits = true;
    std::string message;  ///< failure message for the log (empty if solved)
};

/**
 * @brief Solve the loaded refined system. Collective; the outcome is agreed
 * on all ranks.
 * @tparam solver_t solver type
 * @param s solver holding the refined solution (no system)
 * @return the outcome
 */
template <class solver_t>
Refined_solve solve_refined(solver_t& s) {
    Refined_solve r;
    try {
        s.setup_syst();
        s.do_newton();
    } catch (linear_solvers::Insufficient_memory const& e) {
        r = {false,
             false,
             std::string(
                 "refinement: refined system does not fit in memory: ") +
                 e.what()};
    } catch (std::exception const& e) {
        r = {false, true, std::string("refinement: solve failed: ") + e.what()};
    }
    r.solved = all_true(r.solved);
    r.fits = all_true(r.fits);
    return r;
}

/**
 * @brief Stopping state of a refinement, kept on rank 0 (which refines the
 * layouts). Domains are tracked by the domain of the initial layout their
 * sample points were drawn in ("sampled domain"; the pieces of a split share
 * it), angular groups by their key (angular_key_of).
 */
struct Stopping_state {
    std::vector<int> origin;  ///< sampled domain of each current domain
    /// frozen sampled domains (radial) and angular groups (by key)
    std::vector<bool> frozen_radial, frozen_angular;
    /// consecutive failed passes and orders tried without success
    /// (look-ahead)
    std::vector<int> fails_radial, tried_radial, fails_angular, tried_angular;
    /// algebraic exponents of the radial / theta spectra before the pass
    std::vector<double> q_radial, q_theta;

    /// @param ndom domains of the initial layout
    explicit Stopping_state(int const ndom)
        : frozen_radial(ndom, false),
          frozen_angular(ndom, false),
          fails_radial(ndom, 0),
          tried_radial(ndom, 0),
          fails_angular(ndom, 0),
          tried_angular(ndom, 0),
          q_radial(ndom, std::numeric_limits<double>::infinity()),
          q_theta(ndom, std::numeric_limits<double>::infinity()) {
        for (int d = 0; d < ndom; ++d)
            origin.push_back(d);
    }

    /// Number of sampled domains.
    [[nodiscard]] int nsampled() const { return int(frozen_radial.size()); }
};

/**
 * @brief Freeze record of the next pass: the frozen and tried groups, and
 * the domains whose worst relative sampled constraint (regions above
 * residual_floor, not scaled by the largest norm, so that far-field domains,
 * small in absolute terms, count) exceeds cfg.constraint_tol (constraint
 * requests: the tails of a domain can be resolved while its constraints are
 * not).
 *
 * @tparam layout_t layout type
 * @param st stopping state
 * @param initial initial layout of the refinement (angular keys)
 * @param current metrics of the current solution
 * @param points sample points
 * @param cfg refinement settings (constraint_tol)
 * @param requests appended with the requesting sampled domains that are not
 * frozen, for the log
 * @return the freeze record
 */
template <class layout_t>
Refine_freeze next_freeze(Stopping_state const& st,
                          layout_t const& initial,
                          Solution_metrics const& current,
                          Sample_points const& points,
                          Refinement_config const& cfg,
                          std::stringstream& requests) {
    Refine_freeze freeze;
    freeze.angular = st.frozen_angular;
    freeze.angular_tried = st.tried_angular;
    for (int const o : st.origin)
        freeze.angular_key.push_back(angular_key_of(initial, o));
    std::vector<int> listed;
    for (int const o : st.origin) {
        freeze.radial.push_back(st.frozen_radial[o]);
        freeze.radial_tried.push_back(st.tried_radial[o]);
        double const rel = domain_worst_rms(current, points, o, true);
        bool const asks = rel > cfg.constraint_tol;
        freeze.radial_requested.push_back(asks);
        if (asks && !st.frozen_radial[o] &&
            std::find(listed.begin(), listed.end(), o) == listed.end()) {
            listed.push_back(o);
            requests << " " << o << " (" << std::scientific
                     << std::setprecision(1) << rel << ")";
        }
    }
    return freeze;
}

/**
 * @brief Value and stall rules of a judged pass: the gain of each group the
 * pass changed, the "no value" verdict, and the groups to freeze.
 *
 * The gain of a refined domain is the ratio of its worst sampled constraint
 * before and after; that of an angular group (a domain with its split pieces,
 * the adapted pair, a binary's bispheric block) is the gain of its limiting
 * domain (largest relative worst rms before). A pass whose groups all gain
 * less than keep_gain is reverted. A group fails a pass when it gains less
 * than its stall factor: cfg.stall_low and two failures for a Gibbs-limited
 * group (algebraic exponent below cfg.q_gibbs) below cfg.strict_from, else
 * cfg.stall_gain and one failure; after a single failure the next pass tries
 * the next ladder order (look-ahead). Harm is blamed on the radially refined
 * group of the region that grew, else on its angular group if that changed,
 * else on every refined group; an unblamed group that gained enough in a
 * reverted pass is retried, unless no region improved significantly
 * (verdict.no_gain: every refined group is frozen). A gain at the floor
 * before and after is not measured and no failure, but freezes the group when
 * the pass is reverted (the same step would be proposed again). A pass that
 * does not fit in memory or whose refined solve failed freezes its groups. A
 * sampled domain with more non-finite constraint values than before gains
 * nothing.
 *
 * @tparam layout_t layout type (Spherical_layout, Binary_layout)
 * @tparam refinement_t record type of a refinement of it
 * @param st stopping state; failures, tried orders, frozen groups and (for
 * an accepted pass) the sampled domain of each domain are updated
 * @param rec record of the pass
 * @param old_layout layout before the pass
 * @param initial initial layout of the refinement (angular keys)
 * @param current metrics before the pass
 * @param refined metrics of the refined solution (same points; unused when
 * the solve failed)
 * @param points sample points
 * @param solve outcome of the refined solve
 * @param cfg refinement settings
 * @param verdict harm verdict; turned into a revert when no group gained
 * @return log lines of the groups
 */
template <class layout_t, class refinement_t>
std::string apply_stall_rules(Stopping_state& st,
                              refinement_t const& rec,
                              layout_t const& old_layout,
                              layout_t const& initial,
                              Solution_metrics const& current,
                              Solution_metrics const& refined,
                              Sample_points const& points,
                              Refined_solve const& solve,
                              Refinement_config const& cfg,
                              Refine_verdict& verdict) {
    double const floor = constraint_floor(current);
    int const nsampled = st.nsampled();
    std::vector<double> dgain(nsampled, 0.);
    std::vector<bool> unmeasured(nsampled, false);
    // more non-finite values: the norms leave them out, so no gain
    auto more_nonfinite = [&](int const o) {
        for (std::size_t r = 0; r < refined.nonfinite_region.size(); ++r)
            if (points.domains[r] == o &&
                refined.nonfinite_region[r] >
                    (r < current.nonfinite_region.size()
                         ? current.nonfinite_region[r]
                         : 0))
                return true;
        return false;
    };
    if (solve.solved)
        for (int o = 0; o < nsampled; ++o) {
            if (more_nonfinite(o))
                continue;
            double const before = domain_worst_rms(current, points, o);
            double const after = domain_worst_rms(refined, points, o);
            dgain[o] = std::max(before, floor) / std::max(after, floor);
            unmeasured[o] = before <= floor && after <= floor;
        }

    struct Changed_angular {
        int key, limiting, order;
    };

    std::vector<Changed_angular> ang_changed;
    for (auto const& [k, new_order] : changed_angular_groups(rec)) {
        int lim = k;
        double worst_rel = -1.;
        for (int o = 0; o < nsampled; ++o) {
            if (angular_key_of(initial, o) != k)
                continue;
            double const rel = domain_worst_rms(current, points, o, true);
            if (rel > worst_rel) {
                worst_rel = rel;
                lim = o;
            }
        }
        ang_changed.push_back({k, lim, new_order});
    }
    std::vector<int> changed;  // sampled domains of the refined domains
    for (int d = 0; d < int(st.origin.size()); ++d)
        if (domain_changed(rec, old_layout, d) &&
            std::find(changed.begin(), changed.end(), st.origin[d]) ==
                changed.end())
            changed.push_back(st.origin[d]);
    double value = 0.;
    for (auto const& a : ang_changed)
        value = std::max(value, dgain[a.limiting]);
    for (int const o : changed)
        value = std::max(value, dgain[o]);
    if (verdict.accept && value < keep_gain) {
        std::stringstream why;
        why << "no refined group improved its constraints (gain "
            << std::setprecision(3) << value << ")";
        verdict = {false, why.str(), -1, true};
    }

    int const culprit = verdict.region >= 0 ? points.domains[verdict.region]
                                            : -1;
    bool const culprit_refined =
        std::find(changed.begin(), changed.end(), culprit) != changed.end();
    bool const culprit_angular =
        culprit >= 0 &&
        std::any_of(ang_changed.begin(), ang_changed.end(), [&](auto const& a) {
            return a.key == angular_key_of(initial, culprit);
        });
    // the region that grew blames its own radial group when that was refined
    // (also when its angular group was), else its angular group; a region of
    // an unrefined domain blames every refined group
    auto blamed_radial = [&](int const o) {
        return culprit >= 0 &&
               (culprit_refined ? o == culprit : !culprit_angular);
    };
    auto blamed_angular = [&](int const k) {
        return culprit >= 0 && !culprit_refined &&
               (!culprit_angular || k == angular_key_of(initial, culprit));
    };

    std::stringstream ss;
    // returns whether the group is to be frozen
    auto stall_step = [&](std::string const& name,
                          double const g,
                          double const q,
                          int const order,
                          bool const blame,
                          bool const unmeasured_gain,
                          int& fails,
                          int& tried) {
        if (!solve.fits) {
            tried = 0;
            ss << "  " << name << ": order " << order
               << " does not fit in memory, frozen" << std::endl;
            return true;
        }
        if (!solve.solved) {
            // the same step would fail again
            tried = 0;
            ss << "  " << name << ": order " << order
               << ", refined solve failed, frozen" << std::endl;
            return true;
        }
        if (verdict.no_gain) {
            // gains below significance would be proposed again unchanged
            tried = 0;
            ss << "  " << name << ": order " << order << ", constraint gain "
               << g << ", no significant gain in the pass, frozen" << std::endl;
            return true;
        }
        if (unmeasured_gain) {
            // in a reverted pass the same step would be proposed again
            tried = 0;
            ss << "  " << name << ": order " << order
               << ", constraint gain not measured (at the floor " << floor
               << " before and after), "
               << (verdict.accept ? "not frozen" : "frozen (pass reverted)")
               << std::endl;
            return !verdict.accept;
        }
        bool const lenient = q < cfg.q_gibbs && order < cfg.strict_from;
        double const stall = lenient ? cfg.stall_low : cfg.stall_gain;
        int const limit = lenient ? 2 : 1;
        bool const gained = g >= stall && !blame;
        if (gained && verdict.accept)
            fails = 0;
        else if (!gained)
            ++fails;
        bool const freeze = fails >= limit;
        tried = (!verdict.accept && !gained && !freeze) ? order : 0;
        ss << "  " << name << ": order " << order << ", constraint gain " << g
           << ", q " << q << " ("
           << (lenient ? "Gibbs-limited, lenient" : "strict") << ", stall "
           << stall << "), "
           << (freeze           ? "frozen"
               : !gained        ? "look-ahead"
               : verdict.accept ? "continues"
                                : "gained, retried")
           << std::endl;
        return freeze;
    };
    for (auto const& a : ang_changed)
        if (!st.frozen_angular[a.key])
            st.frozen_angular[a.key] =
                stall_step("angular group " + std::to_string(a.key),
                           solve.solved ? dgain[a.limiting] : 0.,
                           st.q_theta[a.limiting],
                           a.order,
                           blamed_angular(a.key),
                           solve.solved && unmeasured[a.limiting],
                           st.fails_angular[a.key],
                           st.tried_angular[a.key]);
    for (int const o : changed) {
        if (st.frozen_radial[o])
            continue;
        // the largest radial order any piece of o tried
        int order = 0;
        for (int d = 0; d < int(st.origin.size()); ++d)
            if (st.origin[d] == o)
                order = std::max(order, radial_order(rec, old_layout, d));
        st.frozen_radial[o] = stall_step("sampled domain " + std::to_string(o),
                                         solve.solved ? dgain[o] : 0.,
                                         st.q_radial[o],
                                         order,
                                         blamed_radial(o),
                                         solve.solved && unmeasured[o],
                                         st.fails_radial[o],
                                         st.tried_radial[o]);
    }
    if (verdict.accept) {
        std::vector<int> next;
        for (int const n : rec.origin)
            next.push_back(st.origin[n]);
        st.origin = next;
    }
    return ss.str();
}

/**
 * @brief Freeze the step of a planned pass that adds the most dense-block
 * cost: of its changed angular groups and refined sampled domains, the one
 * whose freeze gives the cheapest layout (layout_t::cost, sum of squared
 * points per domain). Rank 0.
 *
 * @tparam layout_t layout type
 * @tparam refinement_t record type of a refinement of it
 * @tparam plan_t callable (Stopping_state const&) -> (layout, record)
 * @param st stopping state; the chosen group is frozen
 * @param rec record of the planned pass
 * @param old_layout layout before the pass
 * @param plan the pass planned from a stopping state: (layout, record)
 * @return the frozen group's name, empty when the pass changes nothing
 */
template <class layout_t, class refinement_t, class plan_t>
std::string freeze_costliest_step(Stopping_state& st,
                                  refinement_t const& rec,
                                  layout_t const& old_layout,
                                  plan_t const& plan) {
    struct Candidate {
        bool angular;
        int id;
    };

    std::vector<Candidate> cand;
    for (auto const& a : changed_angular_groups(rec))
        if (!st.frozen_angular[a.key])
            cand.push_back({true, a.key});
    for (int d = 0; d < int(st.origin.size()); ++d) {
        int const o = st.origin[d];
        if (domain_changed(rec, old_layout, d) && !st.frozen_radial[o] &&
            std::none_of(cand.begin(), cand.end(), [&](Candidate const& c) {
                return !c.angular && c.id == o;
            }))
            cand.push_back({false, o});
    }
    auto frozen = [](Stopping_state t, Candidate const& c) {
        (c.angular ? t.frozen_angular : t.frozen_radial)[c.id] = true;
        return t;
    };
    int best = -1;
    double best_cost = std::numeric_limits<double>::infinity();
    for (int i = 0; i < int(cand.size()); ++i) {
        double const cost = plan(frozen(st, cand[i])).first.cost();
        if (cost < best_cost) {
            best_cost = cost;
            best = i;
        }
    }
    if (best < 0)
        return "";
    st = frozen(st, cand[best]);
    return (cand[best].angular ? "angular group " : "sampled domain ") +
           std::to_string(cand[best].id);
}
}  // namespace detail

/**
 * @brief Solution-driven refinement of a solver's converged solution, at most
 * cfg.max_passes refine-and-resolve passes. Collective.
 *
 * A pass: rank 0 refines the layout from the solution's spectra and the
 * constraint requests (refine_layout, detail::next_freeze); the solution is
 * written on the refined layout, the current state is kept in a
 * Solution_snapshot and the refined solution is solved. It is accepted by
 * judge_refinement on the same sample points and the value and stall rules
 * (detail::apply_stall_rules); otherwise, or if solving fails or does not fit
 * in memory, the snapshot is restored and the pass's groups are frozen. A
 * pass that does not fit in memory (predicted from the MUMPS analysis of an
 * earlier refined system, or refused by MUMPS) ends the refinement with the
 * last accepted solution; with cfg.memory_retry, the predicted steps that do
 * not fit are dropped instead, costliest first, before the solve, and a
 * refused pass is retried once without its costliest step (only that group is
 * frozen). Refinement ends when no group that is not frozen asks for
 * refinement, after cfg.max_passes passes, when a pass does not fit in memory
 * (unless cfg.memory_retry), or when writing a refined layout fails. Each pass is appended to
 * refinement_log.txt in outputdir.
 *
 * Files: `<base>` is the name of the starting solution (the converged name
 * of its stage, fixed here: a refined layout changes the orders and settings
 * the solvers name their files by). The intermediate solutions go to
 * outputdir/refinement_subdir: `<base>` (the starting solution, kept if
 * already there), `<base>.ref<p>` per pass (`<base>.ref<p>.reverted` when
 * reverted; p continues after the passes of an earlier refinement of the
 * same solution), the regrid setups and the Newton checkpoints. The final
 * solution is `<base>` in outputdir (written when a pass was accepted or the
 * starting solution came from another directory), and the solver's config is
 * left pointing to it.
 *
 * The layout type is the solver's (Spherical_layout for isolated objects,
 * Binary_layout for binaries); its interface (measured_domains,
 * angular_key_of, layout_sample_points, refine_layout,
 * changed_angular_groups, domain_changed, radial_order) is overloaded per
 * type. The solver provides the refinement interface of
 * FUKA_XCTS_Solver_base (layout_of_space, refinement_domains,
 * refinement_fields, refinement_scale_groups, write_layout_solution,
 * excised_domains, constraint_matter, refinement_globals).
 *
 * @tparam solver_t solver type (FUKA_XCTS_Solver_base)
 * @param s converged solver of the last stage (no system)
 * @param cfg settings
 * @param outputdir output directory
 * @return number of accepted passes
 * @throws Collective_error on every rank if rank 0 cannot set up the
 * refinement directory or write the final solution
 */
template <class solver_t>
int refine_solution(solver_t& s,
                    Refinement_config const& cfg,
                    std::string const& outputdir) {
    namespace fs = std::filesystem;
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::string const base =
        fs::path(s.get_bconfig()->config_filename()).stem().string();
    std::string const subdir =
        (fs::path(outputdir) / refinement_subdir).string();
    std::ofstream log;
    // a refinement of the same solution done before keeps its pass files:
    // the passes are numbered after the last one found
    int first_label = 0;
    bool set_up = true;
    if (rank == 0) {
        try {
            log.open((fs::path(outputdir) / refinement_logname).string(),
                     std::ios::app);
            log << "==== refinement of " << base << " "
                << detail::settings_summary(cfg) << std::endl;
            // a reused starting solution can come from another directory
            fs::path const start_dir = s.get_bconfig()->config_outputdir();
            fs::create_directories(subdir);
            for (char const* ext : {".info", ".dat"})
                fs::copy_file(start_dir / (base + ext),
                              fs::path(subdir) / (base + ext),
                              fs::copy_options::skip_existing);
            std::string const prefix = base + ".ref";
            for (auto const& e : fs::directory_iterator(subdir)) {
                std::string const name = e.path().filename().string();
                if (name.rfind(prefix, 0) != 0)
                    continue;
                std::size_t const end =
                    name.find_first_not_of("0123456789", prefix.size());
                if (end > prefix.size() && end != std::string::npos)
                    first_label =
                        std::max(first_label,
                                 std::stoi(name.substr(prefix.size(),
                                                       end - prefix.size())));
            }
        } catch (std::exception const& e) {
            std::cerr << "refinement: cannot set up " << subdir << ": "
                      << e.what() << std::endl;
            set_up = false;
        }
    }
    if (!detail::from_root(set_up))
        throw Collective_error("refinement: cannot set up " + subdir);
    MPI_Bcast(&first_label, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);
    s.set_outputdir() = subdir;
    auto report = [&](std::string const& line) {
        if (rank == 0) {
            std::cout << line << std::endl;
            log << line << std::endl;
        }
    };

    Sample_points points;
    Solution_metrics current;
    bool have_metrics = false;
    int accepted = 0;
    using layout_t = typename solver_t::layout_type;
    layout_t const initial = s.layout_of_space();
    if (auto const bad = initial.inadmissible_domains(); !bad.empty()) {
        std::stringstream ss;
        ss << "WARNING: orders of domain(s)";
        for (int const d : bad)
            ss << " " << d;
        ss << " are not admissible for FFTW3 (N_r, N_theta: 2^a 3^b 5^c + 1, "
              "N_phi: 2^a 3^b 5^c); the refinement moves them onto the "
              "resolution ladder only where it refines them";
        report(ss.str());
    }
    detail::Stopping_state state(s.get_space()->get_nbr_domains());
    // MUMPS memory of the last refined system: need and usable
    // memory on the fullest node, the cost of its layout, analyses recorded
    // (only those of refined solves: the starting solution may come from
    // another layout)
    int const memory_count_start = detail::mumps_analyses();
    int memory_count = 0;
    double memory_need_mb = 0., memory_usable_mb = 0., memory_cost = 0.;
    bool retried = false;  // this pass was retried without its costliest step
    bool memory_stop = false;  // a pass is predicted not to fit
    for (int pass = 1; pass <= cfg.max_passes; ++pass) {
        layout_t const old_layout = s.layout_of_space();
        layout_t layout = old_layout;
        std::decay_t<decltype(refine_layout(layout,
                                            std::vector<Domain_spectra>{},
                                            s.refinement_domains(),
                                            cfg.settings,
                                            Refine_freeze{}))>
            rec;
        if (!have_metrics) {
            current = measure_solution(s, points, cfg.sample_points);
            have_metrics = true;
            if (rank == 0) {
                std::stringstream ss;
                print_metrics("  before", current, points, ss);
                report(ss.str());
            }
        }
        std::vector<Domain_spectra> spec;
        auto const doms = s.refinement_domains();
        // the pass planned from a stopping state (rank 0, after spec is set)
        auto plan = [&](detail::Stopping_state const& st) {
            std::stringstream unused;
            Refine_freeze const fz =
                detail::next_freeze(st, initial, current, points, cfg, unused);
            layout_t l = old_layout;
            auto r = refine_layout(l, spec, doms, cfg.settings, fz);
            return std::make_pair(l, r);
        };
        if (rank == 0) {
            std::stringstream requests;
            Refine_freeze const freeze = detail::next_freeze(state,
                                                             initial,
                                                             current,
                                                             points,
                                                             cfg,
                                                             requests);
            if (!requests.str().empty()) {
                std::stringstream tol;
                tol << std::scientific << std::setprecision(1)
                    << cfg.constraint_tol;
                report(
                    "  sampled domains whose relative constraints ask for "
                    "refinement (tolerance " +
                    tol.str() + "):" + requests.str());
            }
            auto const fields = s.refinement_fields();
            auto const measured = measured_domains(old_layout, doms);
            auto const groups = s.refinement_scale_groups();
            auto const scales = field_scales(fields, measured, &groups);
            accumulate_spectra(fields, measured, spec, &scales);
            rec = refine_layout(layout, spec, doms, cfg.settings, freeze);
            // memory prediction from the last refined system's MUMPS
            // analysis, scaled by the growth of the dense blocks: the steps
            // that do not fit are dropped, costliest first, and frozen
            while (memory_count > 0 && layout != old_layout) {
                double const predicted = memory_need_mb * layout.cost() /
                                         memory_cost;
                if (predicted <= memory_usable_mb)
                    break;
                if (!cfg.memory_retry) {
                    memory_stop = true;
                    break;
                }
                std::string const name =
                    detail::freeze_costliest_step(state, rec, old_layout, plan);
                if (name.empty())
                    break;
                std::tie(layout, rec) = plan(state);
                std::stringstream ss;
                ss << "  memory: predicted need " << std::fixed
                   << std::setprecision(0) << predicted << " MB > "
                   << memory_usable_mb << " MB available (last MUMPS analysis "
                   << memory_need_mb << " MB at sum points^2 "
                   << std::scientific << std::setprecision(3) << memory_cost
                   << "): step of " << name << " dropped, frozen";
                report(ss.str());
            }
            // regime of each sampled domain before this pass: its worst
            // (smallest exponent) piece
            auto sampled = [&](int const d) {
                return d < int(state.origin.size()) && d < int(spec.size());
            };
            for (int const d : measured)
                if (sampled(d)) {
                    state.q_radial[state.origin[d]] =
                        std::numeric_limits<double>::infinity();
                    state.q_theta[state.origin[d]] =
                        std::numeric_limits<double>::infinity();
                }
            for (int const d : measured)
                if (sampled(d)) {
                    int const o = state.origin[d];
                    state.q_radial[o] =
                        std::min(state.q_radial[o],
                                 algebraic_exponent(spec[d][R_DIR],
                                                    radial_q_skip_top));
                    state.q_theta[o] =
                        std::min(state.q_theta[o],
                                 algebraic_exponent(spec[d][THETA_DIR],
                                                    theta_skip_top));
                }
            std::stringstream ss;
            print_refinement("refinement pass " + std::to_string(pass),
                             rec,
                             cfg.settings.tol,
                             ss);
            print_layout_table("layout of pass " + std::to_string(pass),
                               *s.get_space(),
                               old_layout,
                               layout,
                               ss);
            report(ss.str());
            // compact layouts for the log's readers (analysis scripts)
            print_layout("  from", old_layout, log);
            print_layout("  to  ", layout, log);
        }
        if (detail::from_root(memory_stop)) {
            report("refinement: pass " + std::to_string(pass) +
                   " is predicted not to fit in memory, refinement stopped "
                   "(refine_memory_retry 0)");
            break;
        }
        bool const changed = detail::from_root(layout != old_layout);
        detail::broadcast_layout(layout);
        if (!changed) {
            report("refinement: no group left to refine (resolved or frozen)");
            break;
        }

        std::string const setup_name = "refine_setup" + std::to_string(pass);
        bool written = true;
        if (rank == 0) {
            auto target{*s.get_bconfig()};
            target.set_outputdir(subdir);
            target.set_filename(setup_name);
            target.control(FUKA_Config::CONTROLS::REFINED_LAYOUT) = true;
            try {
                s.write_layout_solution(target, layout);
            } catch (std::exception const& e) {
                written = false;
                report(std::string("refinement: regrid failed: ") + e.what());
            }
        }
        if (!detail::from_root(written))
            break;
        MPI_Barrier(MPI_COMM_WORLD);

        double const t_solve = MPI_Wtime();
        Solution_snapshot<solver_t> previous;
        previous.take(s);
        s.load_regridded_solution(setup_name);
        std::string const pass_name = base + ".ref" +
                                      std::to_string(first_label + pass);
        s.set_converged_name() = pass_name;
        detail::Refined_solve const solve = detail::solve_refined(s);
        if (!solve.message.empty())
            report(solve.message);
        s.set_converged_name() = "";
        if (detail::mumps_analyses() >
            std::max(memory_count, memory_count_start)) {
            memory_count = detail::mumps_analyses();
            std::tie(memory_need_mb, memory_usable_mb) =
                detail::mumps_memory_mb();
            memory_cost = layout.cost();
            auto& calibration = memory_calibration();
            calibration.mb_per_cost =
                std::max(calibration.mb_per_cost, memory_need_mb / memory_cost);
            calibration.usable_mb = memory_usable_mb;
        }
        // does not fit: retried once without the step of the group with the
        // largest dense blocks (only that group is frozen)
        if (!solve.fits && !cfg.memory_retry) {
            report("refinement pass " + std::to_string(pass) +
                   ": does not fit in memory, refinement stopped "
                   "(refine_memory_retry 0)");
            s.get_syst().reset(nullptr);
            previous.restore(s);
            break;
        }
        if (!solve.fits && !retried) {
            std::string name;
            if (rank == 0)
                name =
                    detail::freeze_costliest_step(state, rec, old_layout, plan);
            if (detail::from_root(!name.empty())) {
                report("refinement pass " + std::to_string(pass) +
                       ": does not fit in memory, retried without the step "
                       "of " +
                       name + " (frozen)");
                retried = true;
                s.get_syst().reset(nullptr);
                previous.restore(s);
                --pass;
                continue;
            }
        }
        retried = false;
        double const solve_time = MPI_Wtime() - t_solve;
        double const t_measure = MPI_Wtime();

        Refine_verdict verdict{false,
                               solve.fits
                                   ? "refined solve failed"
                                   : "refined system does not fit in memory"};
        Solution_metrics refined;
        if (solve.solved) {
            refined = measure_solution(s, points, cfg.sample_points);
            if (rank == 0)
                verdict = judge_refinement(current,
                                           refined,
                                           points,
                                           cfg.accept_factor);
            verdict.accept = detail::from_root(verdict.accept);
            if (rank == 0) {
                std::stringstream ss;
                print_metrics("  after ", refined, points, ss);
                report(ss.str());
            }
        }
        if (rank == 0) {
            std::stringstream ss;
            ss << "  pass " << pass << " cost: " << layout.npts()
               << " points, sum points^2 " << std::scientific
               << std::setprecision(3) << layout.cost() << ", solve "
               << std::fixed << std::setprecision(1) << solve_time
               << " s, constraints " << MPI_Wtime() - t_measure
               << " s, rank-0 peak memory " << std::setprecision(2)
               << detail::peak_memory_gb() << " GB";
            report(ss.str());
            std::string const groups = detail::apply_stall_rules(state,
                                                                 rec,
                                                                 old_layout,
                                                                 initial,
                                                                 current,
                                                                 refined,
                                                                 points,
                                                                 solve,
                                                                 cfg,
                                                                 verdict);
            if (!groups.empty())
                report(groups);
        }
        verdict.accept = detail::from_root(verdict.accept);
        report(std::string("refinement pass ") + std::to_string(pass) + ": " +
               (verdict.accept ? "ACCEPTED" : "REVERTED") + " (" +
               verdict.reason + ")");
        if (!verdict.accept) {
            // the reverted pass's files are only kept for inspection: a
            // failed rename is reported, not fatal
            if (rank == 0)
                for (char const* ext : {".info", ".dat"}) {
                    fs::path const solved = fs::path(subdir) /
                                            (pass_name + ext);
                    std::error_code ec;
                    if (fs::exists(solved, ec))
                        fs::rename(solved,
                                   fs::path(subdir) /
                                       (pass_name + ".reverted" + ext),
                                   ec);
                    if (ec)
                        report("refinement: cannot rename " + solved.string() +
                               ": " + ec.message());
                }
            s.get_syst().reset(nullptr);
            previous.restore(s);
            continue;
        }
        previous.clear();
        current = refined;
        ++accepted;
    }
    s.set_outputdir() = outputdir;
    s.get_bconfig()->set_outputdir(outputdir);
    s.get_bconfig()->set_filename(base);
    std::string error;
    if (rank == 0 &&
        (accepted > 0 || !fs::exists(fs::path(outputdir) / (base + ".info")))) {
        try {
            s.checkpoint();
        } catch (std::exception const& e) {
            error = e.what();
            std::cerr << "refinement: cannot write the final solution: "
                      << error << std::endl;
        }
    }
    if (!detail::from_root(error.empty()))
        throw Collective_error("refinement: cannot write the final solution");
    report("refinement: final solution " +
           s.get_bconfig()->config_filename_abs());
    MPI_Barrier(MPI_COMM_WORLD);
    return accepted;
}

}  // namespace Kadath::FUKA_Solvers::refinement

/** @}*/
