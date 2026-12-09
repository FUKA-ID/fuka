/**
 * @file NS_XCTS_imp.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief NS_XCTS_base: I/O, sequence steps and diagnostics.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <cmath>
#include <iostream>

#include "FUKA_Solvers/utilities/solver/format_settings.hpp"
#include "FUKA_Solvers/utilities/solver/isolated_solution.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"
#include "bco_utilities.hpp"

namespace Kadath::FUKA_Solvers {

inline NS_XCTS_base::NS_XCTS_base(base_config_t* config_,
                                  ns_sequence const& seq_,
                                  res_t const& res_,
                                  std::string const& outputdir_,
                                  int const rank_)
    : solver_base_t(config_, res_, outputdir_, rank_),
      seq(std::make_unique<ns_sequence const>(seq_)) {}

inline void NS_XCTS_base::initialize_support_containers() {
    basis = std::make_unique<Base_tensor>(shift->get_basis());
    fmet = std::make_unique<Metric_flat>(*space, *basis);
    cfields = std::make_unique<cfgen_t>(*space);
    coord_vectors = std::make_unique<cfary_t>(default_co_vector_ary(*space));
}

inline std::vector<Scalar const*> NS_XCTS_base::matter_fields() const {
    std::vector<Scalar const*> m{logh.get()};
    if (diff_omega)
        m.push_back(diff_omega.get());
    return m;
}

inline void NS_XCTS_base::save_solution_to_file() const {
    bconfig->set_outputdir(outputdir);
    bconfig->set_field(FUKA_Config::BCO_FIELDS::DIFF_OMEGA) = bool(diff_omega);
    save_isolated_solution(*space,
                           *bconfig,
                           *conformal_factor,
                           *lapse,
                           *shift,
                           matter_fields());
}

inline void NS_XCTS_base::reset_all_ptrs() {
    reset_support_containers();

    conformal_factor.reset(nullptr);
    lapse.reset(nullptr);
    shift.reset(nullptr);
    logh.reset(nullptr);
    diff_omega.reset(nullptr);

    space.reset(nullptr);
}

inline void NS_XCTS_base::load_solution_from_file() {
    FILE* ff1 = open_solution_file(bconfig->space_filename(), "NS_XCTS");

    space = std::make_unique<base_space_t>(ff1);
    conformal_factor = std::make_unique<Scalar>(*space, ff1);
    lapse = std::make_unique<Scalar>(*space, ff1);
    shift = std::make_unique<Vector>(*space, ff1);
    logh = std::make_unique<Scalar>(*space, ff1);
    lapse->coef();
    shift->coef();
    logh->coef();

    if (bconfig->field(FUKA_Config::BCO_FIELDS::DIFF_OMEGA)) {
        diff_omega = std::make_unique<Scalar>(*space, ff1);
    } else if (solver_stage == FUKA_Config::STAGES::DIFF_ROT) {
        // a small uniform rotation when the star does not rotate yet
        diff_omega = std::make_unique<Scalar>(*space);
        *diff_omega = ((*bconfig)(FUKA_Config::BCO_PARAMS::OMEGA) == 0.)
                          ? 1e-7
                          : (*bconfig)(FUKA_Config::BCO_PARAMS::OMEGA);
        diff_omega->std_base();
    }
    fclose(ff1);

    ndom = space->get_nbr_domains();
}

inline bool NS_XCTS_base::increment_resolution() {
    return last_stage_idx == solver_stage && step_resolution_to_space();
}

inline bool NS_XCTS_base::increment_seq() {
    if (!seq->is_set() || last_stage_idx != solver_stage)
        return false;

    auto const indices = seq->get_indices();
    auto x = bconfig->set(indices) + seq->step_size();
    x = (std::fabs(1. - x / seq->final()) < 1e-4) ? seq->final() : x;
    if (!seq->loop_condition(x))
        return false;
    bconfig->set(indices) = x;
    return true;
}

inline NS_XCTS_base::Diagnostics NS_XCTS_base::diagnostics() const {
    auto surface_integral = [&](char const* def) {
        Val_domain integrand(syst->give_val_def(def)()(ndom - 1));
        return space->get_domain(ndom - 1)->integ(integrand, OUTER_BC);
    };
    double Mb = 0.;
    for (int d = 0; d <= surface_dom; ++d)
        Mb += syst->give_val_def("intMb")()(d).integ_volume();
    auto const rs = Kadath::bco_utils::get_rmin_rmax(*space, surface_dom);
    return {Mb,
            surface_integral("intMadm"),
            surface_integral("intMadmalt"),
            surface_integral("intMk"),
            rs[0],
            rs[1]};
}

inline double NS_XCTS_base::adm_angular_momentum() const {
    Val_domain integJ(syst->give_val_def("intJ")()(ndom - 1));
    return space->get_domain(ndom - 1)->integ(integJ, OUTER_BC);
}

inline void NS_XCTS_base::print_common_diagnostics(int const ite,
                                                   double const conv,
                                                   Diagnostics const& d) const {
    std::ios_base::fmtflags f(std::cout.flags());
    std::cout << "=======================================" << std::endl
              << FORMAT << "Iter: " << ite << std::endl
              << FORMAT << "Error: " << conv << std::endl
              << FORMAT << "Mb: " << d.Mb << std::endl
              << FORMAT << "Madm: " << d.Madm << std::endl
              << FORMAT << "Madm_ql: " << d.Madm_ql << " ["
              << std::abs(d.Madm - d.Madm_ql) / d.Madm << "]" << std::endl
              << FORMAT << "Mk: " << d.Mk << " ["
              << std::abs(d.Madm - d.Mk) / d.Madm << "]" << std::endl
              << FORMAT << "R: " << d.rmin << " " << d.rmax << std::endl;
    std::cout.flags(f);
}

inline refinement::Constraint_matter NS_XCTS_base::constraint_matter() const {
    refinement::Constraint_matter m;
    m.present = true;
    m.last_domain = surface_dom;
    m.qpig = (*bconfig)(FUKA_Config::BCO_PARAMS::BCO_QPIG);
    bool const rotating = solver_stage != FUKA_Config::STAGES::NOROT_BC;
    m.omega = rotating ? (*bconfig)(FUKA_Config::BCO_PARAMS::OMEGA) : 0.;
    m.omega_field = rotating ? diff_omega.get() : nullptr;
    m.eos = constraint_eos_function();
    return m;
}

}  // namespace Kadath::FUKA_Solvers
