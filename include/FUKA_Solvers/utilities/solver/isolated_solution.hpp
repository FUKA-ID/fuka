/**
 * @file isolated_solution.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Solution fields of an isolated object (conformal factor, lapse,
 * shift, matter fields) on a new space, their file I/O, and the layout
 * writer the isolated solvers share.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <cstdio>
#include <deque>
#include <stdexcept>
#include <string>
#include <vector>

#include "FUKA_Solvers/utilities/refinement/spherical_layout.hpp"
#include "bco_utilities.hpp"
#include "kadath.hpp"

/**
 * \addtogroup Solver_utils
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

/**
 * @brief Open a solution file for reading.
 * @param path file name
 * @param caller name in the error message
 * @return the open file; the caller closes it
 * @throws std::runtime_error if the file cannot be opened
 */
inline FILE* open_solution_file(std::string const& path,
                                std::string const& caller) {
    FILE* f = std::fopen(path.c_str(), "r");
    if (f == nullptr)
        throw std::runtime_error(caller + ": cannot open " + path);
    return f;
}

/**
 * @brief Save a space and the fields of an isolated object as the config's
 * solution (bco_utils::save_to_file): conformal factor, lapse, shift, then
 * the matter fields in the given order.
 * @tparam space_t space type
 * @tparam config_t Configurator type
 * @param space the space of the fields
 * @param target config of the solution, filename and outputdir set; written
 * @param conf conformal factor
 * @param lapse lapse
 * @param shift shift
 * @param matter matter fields (at most three)
 * @throws std::invalid_argument for more than three matter fields
 */
template <class space_t, class config_t>
void save_isolated_solution(space_t& space,
                            config_t& target,
                            Scalar const& conf,
                            Scalar const& lapse,
                            Vector const& shift,
                            std::vector<Scalar const*> const& matter) {
    auto const& m = matter;
    switch (m.size()) {
        case 0:
            bco_utils::save_to_file(space, target, conf, lapse, shift);
            break;
        case 1:
            bco_utils::save_to_file(space, target, conf, lapse, shift, *m[0]);
            break;
        case 2:
            bco_utils::save_to_file(space,
                                    target,
                                    conf,
                                    lapse,
                                    shift,
                                    *m[0],
                                    *m[1]);
            break;
        case 3:
            bco_utils::save_to_file(space,
                                    target,
                                    conf,
                                    lapse,
                                    shift,
                                    *m[0],
                                    *m[1],
                                    *m[2]);
            break;
        default:
            throw std::invalid_argument(
                "save_isolated_solution: at most three matter fields");
    }
}

/**
 * @brief Solution fields of an isolated object on a new space: conformal
 * factor, lapse, shift and a number of matter scalars, for regrids and
 * refined layouts.
 * @tparam space_t space type
 */
template <class space_t>
struct Isolated_solution_fields {
    Base_tensor basis;          ///< Cartesian basis of the shift
    Scalar conf;                ///< conformal factor
    Scalar lapse;               ///< lapse
    Vector shift;               ///< shift
    std::deque<Scalar> matter;  ///< matter fields (stable addresses)

    /**
     * @param space the new space
     * @param n_matter number of matter scalars
     */
    Isolated_solution_fields(space_t const& space, std::size_t const n_matter)
        : basis(space, CARTESIAN_BASIS),
          conf(space),
          lapse(space),
          shift(space, CON, basis) {
        for (std::size_t i = 0; i < n_matter; ++i)
            matter.emplace_back(space);
    }

    Isolated_solution_fields(Isolated_solution_fields const&) = delete;
    Isolated_solution_fields& operator=(Isolated_solution_fields const&) =
        delete;

    /// Flat vacuum values: conformal factor and lapse 1, zero shift and
    /// matter (a regrid's import keeps them at the point at infinity).
    void set_flat() {
        conf = 1.;
        lapse = 1.;
        for (int i = 1; i <= 3; ++i)
            shift.set(i).annule_hard();
        for (Scalar& s : matter)
            s.annule_hard();
    }

    /// The scalars: conformal factor, lapse, shift components, matter.
    [[nodiscard]] std::vector<Scalar*> scalars() {
        std::vector<Scalar*> v{&conf,
                               &lapse,
                               &shift.set(1),
                               &shift.set(2),
                               &shift.set(3)};
        for (Scalar& s : matter)
            v.push_back(&s);
        return v;
    }

    /// Standard spectral bases of every field.
    void std_base() {
        conf.std_base();
        lapse.std_base();
        shift.std_base();
        for (Scalar& s : matter)
            s.std_base();
    }

    /**
     * @brief Save the space and the fields as the config's solution
     * (save_isolated_solution).
     * @tparam config_t Configurator type
     * @param space the space of the fields
     * @param target config of the solution, filename and outputdir set;
     * written
     */
    template <class config_t>
    void save(space_t& space, config_t& target) const {
        std::vector<Scalar const*> m;
        for (Scalar const& s : matter)
            m.push_back(&s);
        save_isolated_solution(space, target, conf, lapse, shift, m);
    }
};

/**
 * @brief Write an isolated solution carried over exactly (refinement::
 * transfer_fields) onto `new_space`, built for `layout` by the caller, with
 * the config describing it (refinement::write_layout_to_config; RIN, RMID
 * and ROUT from the layout radii). Rank 0 only.
 * @tparam solver_t isolated solver (layout_of_space, refinement_domains)
 * @tparam space_t space type
 * @param solver the solver holding the current solution
 * @param new_space space of the new layout
 * @param old_fields fields to carry over: conformal factor, lapse, shift
 * components, then the matter fields
 * @param target config of the new solution, filename and outputdir set
 * @param layout the new layout
 * @throws std::runtime_error on non-finite carried-over values
 */
template <class solver_t, class space_t>
void write_isolated_layout_solution(
    solver_t const& solver,
    space_t& new_space,
    std::vector<Scalar const*> const& old_fields,
    typename solver_t::base_config_t& target,
    refinement::Spherical_layout const& layout) {
    using namespace FUKA_Config;
    Isolated_solution_fields<space_t> f(new_space, old_fields.size() - 5);
    auto const fields = f.scalars();
    refinement::transfer_fields(
        refinement::map_domains(solver.layout_of_space(), layout),
        old_fields,
        fields);
    f.std_base();
    refinement::require_finite(fields, "write_layout_solution");

    refinement::write_layout_to_config(layout,
                                       solver.refinement_domains(),
                                       target);
    target.set(BCO_PARAMS::RIN) = layout.bounds[0];
    target.set(BCO_PARAMS::RMID) = layout.bounds[1];
    target.set(BCO_PARAMS::ROUT) = layout.bounds.back();
    f.save(new_space, target);
}

/** @}*/
}  // namespace Kadath::FUKA_Solvers
