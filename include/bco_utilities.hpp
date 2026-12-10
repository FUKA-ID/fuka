/*
 * This file is part of the KADATH library.
 * Author: Samuel Tootle
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
*/

#pragma once
#include <cxxabi.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <sstream>
#include <typeinfo>
#include "Configurator/atomic_file.hpp"
#include "Configurator/config_bco.hpp"
#include "Configurator/config_binary.hpp"
#include "kadath.hpp"
#include "kadath_adapted.hpp"

/**
 * \addtogroup FUKA_BCO_Utils
 * @ingroup FUKA
 * @{*/

namespace Kadath {
namespace bco_utils {

// approximate value of psi on the horizon
// to make coordinate estimates
constexpr double psi = 1.55;
constexpr double psisq = psi * psi;
constexpr double invpsisq = 1. / psisq;

static constexpr double shell_factor = std::log(1.855) /
                                       (100.0 * std::log(2.0));

#define EQUI -11
#define INNER_EQUI -12

// this is in principle a joke and came from the need to have
// a scaling factor (R) s.t. 1.5 < R < 2.
// Since this works well, it embarrassingly persists...
const double gold_ratio = (1 + std::sqrt(5.)) / 2.;

/**
 * bco_utils::KadathPNOrbitalParams \n
 * 3.5 PN orbital parameters for irrotational compact object
 * This is a very rough, but useful guess for any CO
 *
 * @param[in,out] bconfig:  binary Configurator file
 * @param[in]  Madm1: ADM mass (FIXED_MADM or MCH)
 * @param[in]  Madm2: ADM mass (FIXED_MADM or MCH)
 */
void KadathPNOrbitalParams(
    FUKA_Config::kadath_config_boost<FUKA_Config::BIN_INFO>& bconfig,
    double Madm1,
    double Madm2);

/**
 * bco_utils::save_to_file\n
 * Standard print config, space, and fields to their respective files
 * Config is saved to base_fname.info, space and fields in base_fname.dat
 * Output directory is stored in the config file. See config_utils_boost.hpp
 *
 * @tparam config_t Configurator type
 * @tparam space_t Space type
 * @tparam fields_t parameter pack of Kadath field types to save to file
 * @param[in]  base_fname: base filename (no extension)
 * @param[in,out] bconfig:  Configurator file
 * @param[in]  space:  Numerical space
 * @param[in]  fields: Parameter pack of fields to save to file
 */
template <typename space_t, typename config_t, typename... fields_t>
void save_to_file(std::stringstream& base_fname,
                  space_t& space,
                  config_t& bconfig,
                  fields_t&... fields) {
    bconfig.set_filename(base_fname.str());
    bconfig.update_metadata();
    bconfig.write_config();
    std::string kadath_filename = bconfig.space_filename();
    // written under a temporary name and renamed: other ranks read it right
    // after a barrier
    std::string const tmp = FUKA_Config::atomic_tmp_name(kadath_filename);
    FILE* ff = fopen(tmp.c_str(), "w");
    space.save(ff);

    (fields.save(ff), ...);
    fclose(ff);
    FUKA_Config::atomic_commit(tmp, kadath_filename);
}

/**
 * bco_utils::save_to_file
 *
 * Specialization that excludes the base_filename stringstream.\n
 * Standard print config, space, and fields to their respective files.\n
 *  - Config is saved to its set preset filename\n
 *  - Fields are save to the paired filename. See config_utils_boost.hpp.\n
 *
 * @tparam config_t Configurator type
 * @tparam space_t Space type
 * @tparam fields_t parameter pack of Kadath field types to save to file
 * @param[in]  space:  Numerical space
 * @param[in,out] bconfig:  Configurator file
 * @param[in]  fields: Parameter pack of fields to save to file
 */
template <typename space_t, typename config_t, typename... fields_t>
void save_to_file(space_t& space, config_t& bconfig, fields_t&... fields) {
    bconfig.update_metadata();
    bconfig.write_config();

    std::string kadath_filename = bconfig.space_filename();
    // written under a temporary name and renamed: other ranks read it right
    // after a barrier
    std::string const tmp = FUKA_Config::atomic_tmp_name(kadath_filename);
    FILE* ff = fopen(tmp.c_str(), "w");
    space.save(ff);

    (fields.save(ff), ...);
    fclose(ff);
    FUKA_Config::atomic_commit(tmp, kadath_filename);
}

/**
 * bco_utils::get_radius
 *
 * When all we want is a simply radius value (inner or outer radius)
 *
 * Note: For variable domains, this is just R at a single point on the surface
 *
 * @tparam dom_t Domain type
 * @param[in]  dom: pointer to a domain with type dom_t
 * @param[in]  bound: need to know if you want inner or outer radius
 * @return a radius of the domain.   */
template <typename dom_t>
double get_radius(const dom_t* dom, const int bound) {
    auto const npts = dom->get_nbr_points();
    Index pos(npts);
    auto dim = pos.get_ndim();
    switch (bound) {
        case INNER_BC:
            break;
        case OUTER_BC:
            pos.set(0) = npts(0) - 1;
            pos.set(1) = npts(1) - 1;
            if (dim == 3)
                pos.set(2) = npts(2) - 1;
            break;
        case EQUI:
            pos.set(0) = npts(0) - 1;
            pos.set(1) = npts(1) - 1;
            break;
        case INNER_EQUI:
            pos.set(1) = npts(1) - 1;
            break;
        default:
            std::cout << "Unknown bound sent to get_radius: " << bound
                      << std::endl;
            break;
    }
    return dom->get_radius()(pos);
}

/**
 * bco_utils::get_min_max
 *
 * For variable domains, find the min and max of a Scalar field on a boundary
 *
 * @tparam space_t type of numerical space
 * @param[in]  field: Scalar field
 * @param[in]  dom: domain to find min and max of
 * @return {fmin, fmax} std::array containing fmin and fmax
 */
inline std::array<double, 2> get_field_min_max(const Scalar& field,
                                               const int dom,
                                               const int bound = OUTER_BC) {
    const int npts_r = field.get_domain(dom)->get_nbr_points()(0);
    const int dim = field.get_domain(dom)->get_ndim();

    // position index to loop over
    Index pos(field.get_domain(dom)->get_nbr_points());
    // position index to update with a fixed radial boundary
    Index bpos(field.get_domain(dom)->get_nbr_points());

    int r_bound = 0;
    switch (bound) {
        case INNER_BC:
            break;
        case OUTER_BC:
            r_bound = npts_r - 1;
            break;
        default:
            std::cout << "Unknown bound sent to get_field_min_max: " << bound
                      << std::endl;
            break;
    }

    double fmax = field(dom)(pos);
    double fmin = field(dom)(pos);

    // FIXME this currently loops over theta and phi multiple times, but the syntax is straightforward.
    do {
        bpos.set(0) = r_bound;
        bpos.set(1) = pos(1);
        if (dim == 3)
            bpos.set(2) = pos(2);
        double f = field(dom)(bpos);

        if (f > fmax)
            fmax = f;
        if (f < fmin)
            fmin = f;
    } while (pos.inc());
    return std::array<double, 2>{fmin, fmax};
}

/**
 * bco_utils::get_rmin_rmax
 *
 * For variable domains, find the min and max radii
 *
 * @tparam space_t type of numerical space
 * @param[in]  space: Numerical space
 * @param[in]  dom: domain to find min and max radii of
 * @return {rmin, rmax} std::array containing rmin and rmax
 */
template <typename space_t>
std::array<double, 2> get_rmin_rmax(const space_t& space, const int dom) {
    const int npts_r = space.get_domain(dom)->get_nbr_points()(0);
    Index pos(space.get_domain(dom)->get_nbr_points());
    pos.set_start();
    pos.set(0) = npts_r - 1;

    double rmax = space.get_domain(dom)->get_radius()(pos);
    double rmin = space.get_domain(dom)->get_radius()(pos);
    do {
        pos.set(0) = npts_r - 1;
        double r = space.get_domain(dom)->get_radius()(pos);

        if (r > rmax)
            rmax = r;
        if (r < rmin)
            rmin = r;
    } while (pos.inc());
    return std::array<double, 2>{rmin, rmax};
}

/**
 * bco_utils::update_adapted_field
 *
 * extrapolate variable fields to domains that are/should be zero based on the coefficients on the boundary, e.g:
 * 	- extrapolate space-time fields into the horizon of the BH from outside the horizon
 * 	- extrapolate matter fields from inside the star to outside of the star
 *
 * Note 1:\n
 * This is important before importing fields from one numerical space to another as interpolating the fields to the new\n
 * space may have problems if the adjacent domain is zero.  After import, remember to set relevant domains back to zero\n
 *
 * Note 2:\n
 * could be generalized to Tensors.  Currently only done for Scalars
 *
 * @tparam dom_t type of domain.
 * @param[in,out] res: Scalar field with the current solution; on return it
 * holds the values interpolated from from_dom to to_dom
 * @param[in]  from_dom: index of domain to extrapolate FROM
 * @param[in]  to_dom: index of domain to extrapolate TO
 * @param[in]  dom: pointer to domain to extrapolate TO
 * @param[in]  bound: which boundary we extrapolating from (OUTER_BC, INNER_BC)
 */
template <typename dom_t>
void update_adapted_field(Scalar& res,
                          const int from_dom,
                          const int to_dom,
                          const dom_t* dom,
                          const int bound) {
    Tensor* ptr = &res;
    Array<int> doms(2);
    doms.set(0) = from_dom;
    doms.set(1) = to_dom;
    Scalar import = dom->import(to_dom, bound, 1, doms, &ptr);
    ptr->set().set_domain(to_dom) = import(to_dom);
}

/**
 * bco_utils::interp_adapted_mapping\n
 * Update the mapping of an adapted domain based on an old numerical space before importing fields
 *
 * @tparam adapted_t type of adapted domain
 * @param[in]  new_shell: const pointer to adapted domain of the new shell that we're creating a mapping for
 * @param[in]  old_outer_adapted_dom: index of old outer adapted dom that we are creating a mapping from
 * @param[in]  old_radius_field: Scalar field describing the radii of all the fields in the numerical space to interpolate on
 */
template <typename adapted_t>
void interp_adapted_mapping(const adapted_t* new_shell,
                            const int old_outer_adapted_dom,
                            const Scalar& old_radius_field) {
    Val_domain new_mapping = new_shell->get_radius();
    int const ndim = new_shell->get_ndim();

    //Need to normalize by the constant radius at the INNER_BC of the outer_adapted shell in the old space
    auto old_shell =
        old_radius_field.get_space().get_domain(old_outer_adapted_dom);
    int const old_ndim = old_shell->get_ndim();
    double rinner = get_radius(old_shell, INNER_BC);

    Index new_pos(new_shell->get_nbr_points());
    double xc_new = new_shell->get_center()(1);
    double xc_old = old_shell->get_center()(1);
    do {

        auto interp_val = [&](auto const x, auto const y, auto const z) {
            Kadath::Point absol(old_ndim);
            switch (old_ndim) {
                case 2: {
                    auto rsq_xy = x * x + y * y;
                    auto r_xy = std::sqrt(rsq_xy);
                    absol.set(1) = r_xy + xc_old;
                    absol.set(2) = z;
                    break;
                }
                case 3:
                    absol.set(1) = x + xc_old;
                    absol.set(2) = y;
                    absol.set(3) = z;
                    break;
            }
            return old_radius_field.val_point(absol);
        };
        double x, y, z;

        if (ndim == 3) {
            x = new_shell->get_cart(1)(new_pos) - xc_new;
            y = new_shell->get_cart(2)(new_pos);
            z = new_shell->get_cart(3)(new_pos);
        } else {
            x = new_shell->get_cart(1)(new_pos) - xc_new;
            y = 0;  // phi symmetry
            z = new_shell->get_cart(2)(new_pos);
        }
        double rsq = x * x + y * y + z * z;
        double r = std::sqrt(rsq);

        x /= r / rinner;
        y /= r / rinner;
        z /= r / rinner;

        new_mapping.set(new_pos) = interp_val(x, y, z);

    } while (new_pos.inc());

    new_mapping.std_base();
    new_shell->set_mapping(new_mapping);
}

/**
 * bco_utils::get_center
 * Quickly get the X coordinate of the  cartesian center of a domain\n
 * while using the correct Index and letting it be deleted when we're done.
 *
 * @tparam space_t type of numerical space
 * @param[in]  space: numerical space
 * @param[in]  dom: index of domain of interest
 * @return coordinate center on the X axis since we're always at (X,0,0)
 */
template <typename space_t>
double get_center(const space_t& space, const int dom) {
    Index pos(space.get_domain(dom)->get_nbr_points());
    return space.get_domain(dom)->get_cart(1)(pos);
}

/**
 * bco_utils::get_boundary_val
 * Quickly get the value at a specified boundary of a scalar field in a given domain\n
 * and letting the setup be deleted when we're done.
 *
 * @tparam space_t type of numerical space
 * @param[in]  space: numerical space
 * @param[in]  dom: index of domain of interest
 * @param[in]  field: scalar field of interest
 * @param[in]  bound: bondary of interest
 * @return value at the (0,0,0) collocation point
 */
inline double get_boundary_val(const int dom,
                               const Scalar& field,
                               const int bound = INNER_BC) {
    auto this_domain = field(dom).get_domain();
    auto npts = this_domain->get_nbr_points();
    Index pos(npts);
    auto dim = pos.get_ndim();

    switch (bound) {
        case INNER_BC:
            break;
        case OUTER_BC:
            pos.set(0) = npts(0) - 1;
            pos.set(1) = npts(1) - 1;
            if (dim == 3)
                pos.set(2) = npts(2) - 1;
            break;
        case EQUI:
            pos.set(0) = npts(0) - 1;
            pos.set(1) = npts(1) - 1;
            break;
        case INNER_EQUI:
            pos.set(1) = npts(1) - 1;
            break;
        default:
            std::cout << "Unknown bound sent to get_boundary_val: " << bound
                      << std::endl;
            break;
    }
    return field(dom)(pos);
}

/**
 * bco_utils::set_radius
 * Quickly get the basic outer radius of a given domain to update the corresponding
 * radius in the config file based on the provides indexes
 *
 * @tparam space_t type of numerical space
 * @param[in]  dom: index of domain of interest
 * @param[in]  space: numerical space
 * @param[in,out] bconfig: configuration file
 * @param[in]  idxs: 1 or more indexes related to the config file entry to update
 */
template <typename config_t, typename space_t, typename... idx_t>
void set_radius(const int& dom,
                const space_t& space,
                config_t& bconfig,
                const idx_t... idxs) {
    bconfig.set(idxs...) = get_radius(space.get_domain(dom), OUTER_BC);
}

/**
 * bco_utils::set_NS_bounds
 *
 * Set boundaries for a NS companion based on the config file parameters
 *
 * @tparam space_t type of numerical space
 * @param[in,out] bounds: array of bounds to update
 * @param[in]  bconfig: configuration file
 * @param[in]  bco index: of the NS in the configuration file
 */
template <typename ary_t, typename config_t, typename... idx_t>
void set_NS_bounds(ary_t& bounds, config_t& bconfig, idx_t... bco) {
    //sizes
    const int size = bounds.size();
    const int ninshells =
        (!std::isnan(bconfig.set(FUKA_Config::NINSHELLS, bco...)))
            ? bconfig(FUKA_Config::NINSHELLS, bco...)
            : 0;
    const int nshells = (!std::isnan(bconfig.set(FUKA_Config::NSHELLS, bco...)))
                            ? bconfig(FUKA_Config::NSHELLS, bco...)
                            : 0;

    //indexes
    const int rin = 0;
    const int rout = size - 1;
    const int r = rin + ninshells + 1;

    bounds[rin] = bconfig(FUKA_Config::RIN, bco...);
    bounds[r] = bconfig(FUKA_Config::RMID, bco...);
    bounds[rout] = bconfig(FUKA_Config::ROUT, bco...);

    double lower = bounds[rin] + (bounds[r] - bounds[rin]) * 0.8;
    double delta_r = (bounds[r] - lower) / (ninshells + 1.);

    for (int shell = rin + 1; shell <= ninshells; ++shell) {
        bounds[shell] = delta_r * shell + lower;
    }

    delta_r = (bounds[rout] - bounds[r]) / (nshells + 1.);
    for (int i = 1, shell = r + 1; i <= nshells; ++shell, ++i) {
        bounds[shell] = bounds[r] + delta_r * i;
    }
}

/**
 * bco_utils::set_isolated_BH_bounds
 *
 * Set boundaries for an isolated  BH based on the config file parameters
 *
 * @tparam space_t type of numerical space
 * @param[in,out] bounds: array of bounds to update
 * @param[in]  bconfig: configuration file
 */
template <typename ary_t, typename config_t>
void set_isolated_BH_bounds(ary_t& bounds, config_t& bconfig) {

    // Configurator index of companion compact object
    const int size = bounds.size();

    //indexes
    const int rin = 0;
    const int r = rin + 1;
    int rout = size - 1;

    bounds[rin] = bconfig(FUKA_Config::RIN);
    bounds[r] = bconfig(FUKA_Config::RMID);

    double delrBH = bconfig(FUKA_Config::ROUT) - bconfig(FUKA_Config::RMID);

    const int shells = bconfig(FUKA_Config::NSHELLS);
    double delr = delrBH / (bconfig(FUKA_Config::NSHELLS) + 1);

    for (int i = 0, b = r + 1; i < shells; ++b, ++i)
        bounds[b] = bounds[r] + delr * (i + 1);

    bounds[rout] = bconfig(FUKA_Config::ROUT);
}

/**
 * bco_utils::set_BH_bounds -- deprecated
 *
 * Set boundaries for a BH companion based on the config file parameters
 * and it's companion
 *
 * @tparam space_t type of numerical space
 * @param[in,out] bounds: array of bounds to update
 * @param[in,out] bconfig: configuration file
 * @param[in]  bco: index of the BH in the configuration file
 */
template <typename ary_t, typename config_t>
void set_BH_bounds(ary_t& bounds,
                   config_t& bconfig,
                   const int bco,
                   const bool adapt_shells = false) {

    // Configurator index of companion compact object
    const int bco2 = (bco == FUKA_Config::BCO1) ? FUKA_Config::BCO2
                                                : FUKA_Config::BCO1;
    const int size = bounds.size();

    //indexes
    const int rin = 0;
    const int r = rin + 1;
    int rout = size - 1;

    bounds[rin] = bconfig(FUKA_Config::RIN, bco);
    bounds[r] = bconfig(FUKA_Config::RMID, bco);
    bounds[rout] = bconfig(FUKA_Config::ROUT, bco);

    const int shells = bconfig(FUKA_Config::NSHELLS, bco);
    double sum = 0.;
    ary_t new_ary;
    new_ary.push_back(bounds[rin]);
    new_ary.push_back(bounds[r]);

    // fixme - need to recall how this limit was obtained
    const double limit = bconfig(FUKA_Config::ROUT, bco) * invpsisq;

    // needed to determine proper shall spacing to not have problems in kadath import?
    const double scale_fact = bco_utils::gold_ratio;

    // y_intercept of new_bound == the location of the first shell
    const double y_intercept = 2. * scale_fact * bounds[r];

    // the intercept_fac ensures the y_intercept is just that
    const double intercept_fac = -scale_fact * std::log(y_intercept);

    // relation that provides shell locations
    auto new_bound = [&](int n) {
        return std::exp((n - intercept_fac) / scale_fact);
    };

    // define new shells bounds
    int N = 0;
    double next_bound = new_bound(N);
    while (next_bound < limit && next_bound < bconfig(FUKA_Config::ROUT, bco)) {
        new_ary.push_back(next_bound);
        N++;
        next_bound = new_bound(N);
    }
    // in case NSHELLS are put in by hand - we add additional ones based on a
    // naive even distribution
    if (new_ary.size() - 2 < bconfig(FUKA_Config::NSHELLS, bco)) {
        // determine how many shells have already been defined
        auto current_shells = new_ary.size() - 2;
        // how many shells still need to defined
        auto remaining_shells = shells - current_shells;

        // radius of the last defined shell
        auto last_shell_r = new_ary.back();
        // radial distance between last shell and ROUT
        double delrBH = bconfig(FUKA_Config::ROUT, bco) - last_shell_r;
        // determine the equal spacing between reminaing shells
        double delr = delrBH / (remaining_shells + 1);

        for (int i = 0; i < remaining_shells; ++i)
            new_ary.push_back(last_shell_r + delr * (i + 1));
    }
    // define the bound corresponding to ROUT
    new_ary.push_back(bounds[rout]);
    // update the number of shells in the event shells have been automatically
    // added
    bconfig(FUKA_Config::NSHELLS, bco) = new_ary.size() - 3;
    bounds = std::move(new_ary);
}

/**
 * bco_utils::set_arb_boundsv3
 *
 * Generate bounds for the local shells around compact objects using
 * \partial_r^2(Psi) for binary initial data: RIN, the NINSHELLS shells
 * inside a star (splitting [RIN, RMID] evenly), RMID, the shells found from
 * the field, ROUT.
 *
 * @tparam config_t Configurator type
 * @tparam idx_t index types of the object in the configurator
 * @param[in,out] bconfig: Configurator; RIN, RMID, ROUT, NINSHELLS and
 * MIN_SHELL_DR of the object are read, its NSHELLS (shells outside RMID) is
 * set
 * @param[in]  field: Estimate or true solution of \partial_r^2(Psi)
 * @param[in]  adapted_dom_sol: domain index of the inner adapted boundary
 * @param[in]  BCOidx: index of the object in the configurator (e.g. BCO1)
 * @return bounds: vector of bounds
 */
template <typename config_t, class... idx_t>
std::vector<double> set_arb_boundsv3(config_t& bconfig,
                                     Scalar& field,
                                     const int adapted_dom_sol,
                                     idx_t... BCOidx) {
    auto reldiff = [](auto ref, auto cmp) {
        return 1. - cmp / ref;
    };

    // shells inside a star (NINSHELLS, unset for a black hole) split
    // [RIN, RMID] evenly: with set_NS_bounds' outer 20% of it the surface
    // shell is too thin for the binary's first free-surface stage
    int const ninshells =
        std::isnan(bconfig.set(FUKA_Config::NINSHELLS, BCOidx...))
            ? 0
            : int(bconfig(FUKA_Config::NINSHELLS, BCOidx...));
    std::vector<double> bounds;
    bounds.push_back(bconfig(FUKA_Config::RIN, BCOidx...));
    for (int shell = 1; shell <= ninshells; ++shell)
        bounds.push_back(bconfig(FUKA_Config::RIN, BCOidx...) +
                         (bconfig(FUKA_Config::RMID, BCOidx...) -
                          bconfig(FUKA_Config::RIN, BCOidx...)) /
                             (ninshells + 1.) * shell);
    bounds.push_back(bconfig(FUKA_Config::RMID, BCOidx...));

    auto adapted_dom(field.get_space().get_domain(adapted_dom_sol));

    // Coordinate centered point
    Kadath::Point center_pt(adapted_dom->get_center());
    double xc{center_pt(1)};

    // Initial radii starting at the inner adapted radius on the
    // equitorial plane since this should be the largest radius
    double r_init{get_radius(adapted_dom, INNER_EQUI)};
    double field_init{get_boundary_val(adapted_dom_sol, field)};

    // FIXME need a threashold here to ensure exp doesn't get unbounded
    double scale_fac = 2.0 - std::exp(field_init);

    double min_spacing_fac =
        (std::isnan(
            bconfig.set(FUKA_Config::BCO_PARAMS::MIN_SHELL_DR, BCOidx...)))
            ? 1.855
            : bconfig(FUKA_Config::BCO_PARAMS::MIN_SHELL_DR, BCOidx...);
    double r0 = r_init * scale_fac * min_spacing_fac;

    // We only add shells out to ROUT
    auto Rout{bconfig(FUKA_Config::ROUT, BCOidx...)};
    if (Rout / r0 > min_spacing_fac) {
        bounds.push_back(r0);

        // Setup points relative to coordinate center
        double r1{r0};
        Kadath::Point pt_r1(center_pt);
        pt_r1.set(1) = xc + r1;
        double field_r1 = field.val_point(pt_r1);
        // end point setup

        // some upper bound that should never be hit!
        auto max_shells =
            std::ceil((Rout - r_init) / (bco_utils::gold_ratio * r_init));

        for (auto i = 1; i < max_shells; ++i) {
            r0 = r1;
            double field_r0 = field_r1;

            scale_fac = 2.0 - std::exp(field_r0);
            r1 = r0 * scale_fac * min_spacing_fac;
            pt_r1.set(1) = xc + r1;

            field_r1 = field.val_point(pt_r1);

            // stop looking for shells once \partial_r^2 \Psi
            // is roughly flat
            // Note: this will fail at local extrema!
            if (std::fabs(field_r1) <= 1e-5 ||
                (Rout / r1 < bco_utils::gold_ratio)) {
                break;
            }

            bounds.push_back(r1);

            if (i == max_shells - 1) {
                std::cerr << "Max iterations hit in setting CO bounds. "
                             "Something went "
                             "very wrong!\n";
                std::cerr << "r0: " << r0 << '\n'
                          << "r1: " << r1 << '\n'
                          << "max_shells: " << max_shells << '\n';
            }
        }
    }
    // Add ROUT as the last bound
    bounds.push_back(Rout);
    bconfig(FUKA_Config::NSHELLS, BCOidx...) = int(bounds.size()) - 3 -
                                               ninshells;
    return bounds;
}

/**
 * bco_utils::print_bounds
 *
 * helper function for printing domain boundaries in the readers - requires foreach compatible
 * container
 *
 * @tparam space_t type of numerical space
 * @param[in]  bounds: array of bounds
 * @param[in]  name: string with the name you want associated with the bounds (e.g. NS1)
 */
template <typename ary_t>
void print_bounds(std::string name, const ary_t& bary) {
    std::cout << name << ": ";
    for (auto& e : bary) {
        std::cout << e << " ";
    }
    std::cout << std::endl;
}

/**
 * bco_utils::mirr_from_mch
 *
 * helper function to compute Mirr from MCH
 *
 * @param[in]  chi: dimensionless spin parameter
 * @param[in]  mch: Christodoulou mass of the BH
 */
inline double mirr_from_mch(const double chi, const double mch) {
    return std::sqrt((1 + sqrt(1 - chi * chi)) / 2.) * mch;
}

/**
 * bco_utils::syst_mch
 *
 * helper function to compute MCH from a system of equations
 *
 * @tparam space_t: space type
 * @param[in]  syst: system of equations
 * @param[in]  space: numerical space
 * @param[in]  eq: equation string to lookup for spin equation (e.g. Sint1, Sint2)
 * @param[in]  dom: domain index to evalute the integral (i.e. inner homothetic)
 */
template <typename space_t>
double syst_mch(System_of_eqs& syst,
                const space_t& space,
                const std::string eq,
                const int dom) {
    Val_domain integS(syst.give_val_def(eq.c_str())()(dom));
    double S = space.get_domain(dom)->integ(integS, INNER_BC);

    Val_domain integMsq(syst.give_val_def("intMsq")()(dom));
    double Mirrsq = space.get_domain(dom)->integ(integMsq, INNER_BC);
    double Mirr = std::sqrt(Mirrsq);
    return std::sqrt(Mirrsq + S * S / 4. / Mirrsq);
}

/**
 * bco_utils::com_estimate
 *
 * helper function to compute the Newtonian COM as an initial estimate
 *
 * @param[in]  distance: separation distance
 * @param[in]  M1: mass of bco1
 * @param[in]  M2: mass of bco2
 */
inline double com_estimate(const double distance,
                           const double M1,
                           const double M2) {
    double half_dist = distance / 2.;
    double mass_sum = M1 + M2;
    return half_dist * (M1 - M2) / mass_sum;
}

/**
 * bco_utils::update_config_NS_radii
 *
 * helper function to update NS radii in the config file
 *
 * @tparam space_t: space type
 * @tparam config_t: Configurator type
 * @tparam Idx: parameter pack for Configurator secondary index.
 * @param[in]  space: numerical space
 * @param[in,out] bconfig: Configurator file reference
 * @param[in]  dom: domain to pull min/max radii from
 * @param[in]  idx: Either empty or BCO1/BCO2
 */
template <typename space_t, typename config_t, typename... Idx>
void update_config_NS_radii(space_t& space,
                            config_t& bconfig,
                            const size_t dom,
                            Idx... idx) {

    auto [r_min, r_max] = bco_utils::get_rmin_rmax(space, dom);
    bconfig.set(FUKA_Config::RIN, idx...) = 0.5 * r_min;
    bconfig.set(FUKA_Config::RMID, idx...) = r_max;
    bconfig.set(FUKA_Config::ROUT, idx...) = gold_ratio * r_max;

    if (std::isnan(
            bconfig.set(FUKA_Config::BCO_PARAMS::MIN_SHELL_DR, idx...))) {
        bconfig.set(FUKA_Config::BCO_PARAMS::MIN_SHELL_DR, idx...) = 1.855;
    }
}

/**
 * bco_utils::update_config_BH_radii
 *
 * helper function to update BH radii in the config file
 *
 * @tparam space_t: space type
 * @tparam config_t: Configurator type
 * @tparam Idx: parameter pack for Configurator secondary index.
 * @param[in]  space: numerical space
 * @param[in,out] bconfig: Configurator file reference
 * @param[in]  dom: domain to pull min/max radii from
 * @param[in]  conf: conformal factor scalar field
 * @param[in]  idx: Either empty or BCO1/BCO2
 */
template <typename space_t, typename config_t, typename... Idx>
void update_config_BH_radii(space_t& space,
                            config_t& bconfig,
                            const size_t dom,
                            const Scalar& conf,
                            Idx... idx) {

    auto [rmin, trmax] = bco_utils::get_rmin_rmax(space, dom);

    // estimate how small the inner radius should be based on relation
    // between conformal factor and numerical radius.
    // arXiv:0805.4192 eq. (64)
    double conf_inner = bco_utils::get_boundary_val(dom + 1, conf, INNER_BC);
    double conf_i_sq = conf_inner * conf_inner;
    double est_r_div2 = bconfig(FUKA_Config::MCH, idx...) / conf_i_sq;
    bconfig.set(FUKA_Config::RIN, idx...) = est_r_div2;

    // update config RMID based on AH Surface radius
    bco_utils::set_radius(dom, space, bconfig, FUKA_Config::RMID, idx...);
}

/**
 * bco_utils::set_decay
 *
 * helper function to initialize decay weight when superimposing two
 * BCOs.  Default is set to their separation distance.
 *
 * @tparam config_t: configurator file type
 * @param[in,out] bconfig: binary configurator file
 * @param[in] bco: BCO configurator index
 * @return: returns 1/weight^4
 */
template <typename config_t, typename BCO_idx_t>
double set_decay(config_t& bconfig, const BCO_idx_t bco) {
    if (std::isnan(bconfig.set(FUKA_Config::DECAY, bco)))
        bconfig.set(FUKA_Config::DECAY, bco) = bconfig(FUKA_Config::DIST) / 2.;
    const double weight4 = std::pow(bconfig(FUKA_Config::DECAY, bco), 4.);
    return 1. / weight4;
}

/**
 * bco_utils::compute_kerr_mirr
 *
 * Compute analytical Kerr irreducible mass
 *
 * @tparam config_t: configurator file type
 * @tparam coIdx: optional index of the BH in the binary config file
 * @param[in] bconfig: configurator file
 * @param[in] bco: BCO configurator index
 * @return: returns Mirr
 */
template <typename config_t, typename... coIdx>
double compute_kerr_mirr(config_t& bconfig, coIdx... bco) {
    // S := CHI * MCH^2
    const double MCHsq = bconfig(FUKA_Config::MCH, bco...) *
                         bconfig(FUKA_Config::MCH, bco...);
    const double S = bconfig(FUKA_Config::CHI, bco...) * MCHsq;
    const double Mirrsq = (MCHsq + std::sqrt(MCHsq * MCHsq - S * S)) / 2;
    return std::sqrt(Mirrsq);
}

/**
 * bco_utils::get_bound_filled_field
 *
 * Fills each domain of a scalar field with the value at the respective
 * boundary
 *
 * @param[in] field: input scalar field
 * @param[in] bound: boundary to evaluate (e.g. INNER_BC, OUTER_BC)
 * @return: returns a Scalar field
 */
inline Scalar get_bound_filled_field(Scalar const& field, int const bound) {
    int const ndom = field.get_nbr_domains();
    Scalar out(field, false);
    for (auto d = 0; d < ndom; ++d) {
        auto npts = field(d).get_conf().get_dimensions();
        Index pos(npts);
        Index pos_b(pos);
        switch (bound) {
            case INNER_BC:
                break;
            case OUTER_BC:
                pos_b.set(1) = npts(1) - 1;
                break;
        }
        do {
            pos_b.set(2) = pos(2);
            pos_b.set(3) = pos(3);
            out.set_domain(d).set(pos) = field(d)(pos_b);
        } while (pos.inc());
        out.set_domain(d).set_base() = field(d).get_base();
    }
    return out;
}

/**
 * bco_utils::get_bound_filled_field_from_one_dom
 *
 * Fills all domains of a scalar field with the value at the respective
 * boundary from the specified domain only
 *
 * @param[in] field: input scalar field
 * @param[in] bound: boundary to evaluate (e.g. INNER_BC, OUTER_BC)
 * @param[in] dom: domain to copy to all other domains
 * @return: returns a Scalar field
 */
inline Scalar get_bound_filled_field_from_one_dom(Scalar const& field,
                                                  int const bound,
                                                  int const dom) {
    auto bound_field(get_bound_filled_field(field, bound));
    int const ndom = field.get_nbr_domains();
    Scalar out(bound_field);
    for (auto d = 0; d < ndom; ++d) {
        out.set_domain(d) = bound_field(dom);
        out.set_domain(d).set_base() = bound_field(dom).get_base();
    }
    return out;
}

/**
 * bco_utils::print_bounds_from_space
 *
 * Utility to print boundaries to cout from space
 *
 * @tparam space_t: numerical space type
 * @param[in] space: numerical space
 * @param[in] bound: boundary to evaluate (e.g. INNER_BC, OUTER_BC)
 */
template <class space_t>
void print_bounds_from_space(space_t const& space, int bound = OUTER_BC) {
    for (int i = 0; i < space.get_nbr_domains(); ++i)
        std::cout << bco_utils::get_radius(space.get_domain(i), bound) << " ";
    std::cout << std::endl;
};

/**
 * bco_utils::orders_string
 *
 * Orders of a domain as "(N_r,N_theta,N_phi)".
 *
 * @param[in] orders: the orders (any number of directions)
 * @return the orders in parentheses, separated by commas
 */
inline std::string orders_string(std::vector<int> const& orders) {
    std::stringstream ss;
    ss << "(";
    for (std::size_t i = 0; i < orders.size(); ++i)
        ss << (i > 0 ? "," : "") << orders[i];
    ss << ")";
    return ss.str();
}

/**
 * bco_utils::orders_string
 *
 * Orders of a domain (its number of points per direction) as
 * "(N_r,N_theta,N_phi)".
 *
 * @param[in] np: the number of points per direction
 * @return the orders in parentheses, separated by commas
 */
inline std::string orders_string(Dim_array const& np) {
    std::vector<int> o;
    for (int i = 0; i < np.get_ndim(); ++i)
        o.push_back(np(i));
    return orders_string(o);
}

/**
 * bco_utils::space_resolution
 *
 * Orders of every domain of a space, adjacent domains with the same orders
 * joined: e.g. "d0-3 (9,9,8), d4 (17,9,8), d5-6 (9,9,8)" for (N_r, N_theta,
 * N_phi). Refined solutions have orders per domain, so no single resolution
 * describes them.
 *
 * @tparam space_t: numerical space type
 * @param[in] space: numerical space
 * @return the orders by domain
 */
template <class space_t>
std::string space_resolution(space_t const& space) {
    auto orders_of = [&](int const d) {
        return orders_string(space.get_domain(d)->get_nbr_points());
    };
    int const ndom = space.get_nbr_domains();
    std::stringstream out;
    int first = 0;
    for (int d = 1; d <= ndom; ++d) {
        if (d < ndom && orders_of(d) == orders_of(first))
            continue;
        out << (first > 0 ? ", " : "") << "d" << first;
        if (d - 1 > first)
            out << "-" << d - 1;
        out << " " << orders_of(first);
        first = d;
    }
    return out.str();
}

/**
 * bco_utils::print_space_resolution
 *
 * Print the orders of every domain of a space (space_resolution).
 *
 * @tparam space_t: numerical space type
 * @param[in] space: numerical space
 */
template <class space_t>
void print_space_resolution(space_t const& space) {
    std::cout << space_resolution(space) << "\n";
}

/**
 * bco_utils::domain_kind
 *
 * Short name of a domain's type for printouts: the Kadath class name without
 * its "Domain_" prefix (e.g. "nucleus", "shell_outer_adapted", "compact").
 *
 * @param[in] dom: a domain
 * @return the name
 */
inline std::string domain_kind(Domain const* dom) {
    int status = 0;
    char* name =
        abi::__cxa_demangle(typeid(*dom).name(), nullptr, nullptr, &status);
    std::string kind = status == 0 && name ? name : typeid(*dom).name();
    std::free(name);
    auto const at = kind.rfind("Domain_");
    return at == std::string::npos ? kind : kind.substr(at + 7);
}

/// Approved spectral orders, reasonable to use with FFTW3: each order n is
/// admissible in r and theta and n - 1 in phi (admissible_points).
inline std::vector<int> const& approved_resolutions() {
    static std::vector<int> const ress{9, 11, 13, 17, 21, 25, 33};
    return ress;
}

/// Whether m >= 1 has no prime factor other than 2, 3 and 5.
[[nodiscard]] inline bool fftw_friendly(int m) {
    if (m < 1)
        return false;
    for (int const p : {2, 3, 5})
        while (m % p == 0)
            m /= p;
    return m == 1;
}

/**
 * @brief Whether n collocation points are admissible in one direction:
 * Kadath's spectral bases need an even number of points in a periodic
 * direction and an odd number in the others, and its FFTW3 transforms
 * 2^a 3^b 5^c points in a periodic direction and 2^a 3^b 5^c + 1 in the
 * others.
 *
 * @param n number of points
 * @param periodic phi of spherical domains (nucleus, shells, compactified);
 * false for r, theta and every direction of a bispheric domain (its phi
 * points include both ends of [0, pi])
 * @return true if n is admissible
 */
[[nodiscard]] inline bool admissible_points(int const n, bool const periodic) {
    return periodic ? n % 2 == 0 && fftw_friendly(n)
                    : n % 2 == 1 && fftw_friendly(n - 1);
}

/**
 * bco_utils::next_resolution
 *
 * The one rule for stepping a spectral order: the smallest approved order
 * (approved_resolutions, admissible for FFTW3) above res and at most cap.
 * Resolution sequences, the isotropic NS drivers and the refinement all step
 * with it.
 *
 * @param[in] res: current order
 * @param[in] cap: largest order allowed
 * @return the next approved order, or res itself if no approved order lies
 * in (res, cap]
 */
[[nodiscard]] inline int next_resolution(int const res, int const cap) {
    for (int const n : approved_resolutions())
        if (n > res && n <= cap)
            return n;
    return res;
}

/** @}*/
}  // namespace bco_utils
}  // namespace Kadath
