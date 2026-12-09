/**
 * @file ns_isotropic_uniform_rot_solver_imp.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Quasi-isotropic, uniformly rotating NS solver: I/O, names,
 * diagnostics.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#include <cmath>
#include "FUKA_Solvers/NS_isotropic/ns_isotropic_solver_base.hpp"
#include "FUKA_Solvers/utilities/solver/format_settings.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"
#include "bco_utilities.hpp"
#include "mpi.h"

/**
 * \addtogroup NS_isotropic
 * \ingroup FUKA
 * @{*/

namespace Kadath {
namespace FUKA_Solvers {

template <class eos_t, typename config_t, typename space_t>
NS_isotropic_UNIFORM_ROT<eos_t, config_t, space_t>::NS_isotropic_UNIFORM_ROT(
    config_t& config_in,
    space_t& space_in,
    Scalar& nu_in,
    Scalar& lap_Aterm_in,
    Scalar& logh_in,
    Scalar& lap_Bterm_in,
    Scalar& lap_wterm_in)
    : NS_isotropic_base<config_t, space_t>(config_in, space_in),
      nu(nu_in),
      lap_Aterm(lap_Aterm_in),
      logh(logh_in),
      lap_Bterm(lap_Bterm_in),
      lap_wterm(lap_wterm_in) {
    lap_wterm.affect_parameters();
    lap_wterm.set_parameters()->set_m_quant() = 1;
    lap_wterm.std_base();

    keplerian = !std::isnan(bconfig.set(FUKA_Config::BCO_PARAMS::KEPLERIAN));
}

// standardized filename for each converged dataset at the end of each stage.
template <class eos_t, typename config_t, typename space_t>
std::string
NS_isotropic_UNIFORM_ROT<eos_t, config_t, space_t>::converged_filename(
    const std::string stage) const {
    auto res = space.get_domain(0)->get_nbr_points()(0);
    const std::string eosname{extract_eos_name(bconfig)};
    std::stringstream ss;
    ss << "NS_ISO";
    if (stage != "")
        ss << "_" << stage << ".";
    else
        ss << ".";
    ss << eosname << ".";

    // Add mass fixing parameter to filename
    auto default_idx = FUKA_Config::BCO_PARAMS::HC;
    if (seq) {
        update_filename_from_mass_fixing(bconfig, seq, ss);
    } else {
        auto [seq_key, tidx] = FUKA_Config_Utils::get_key_val_pair_from_val(
            FUKA_Config::MBCO_PARAMS,
            default_idx);
        ss << seq_key << "." << bconfig(default_idx) << ".";
    }

    // Add spin fixing parameter to filename
    default_idx = FUKA_Config::BCO_PARAMS::CHI;
    if (seq) {
        update_filename_from_spin_fixing(bconfig, seq, ss);
    } else {
        auto [seq_key, tidx] = FUKA_Config_Utils::get_key_val_pair_from_val(
            FUKA_Config::MBCO_PARAMS,
            default_idx);
        ss << seq_key << "." << bconfig(default_idx) << ".";
    }

    ss << shells_resolution_tag(space.get_nbr_domains() - 4, res);
    return ss.str();
}

template <class eos_t, typename config_t, typename space_t>
void NS_isotropic_UNIFORM_ROT<eos_t, config_t, space_t>::solve() {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    std::array<bool, FUKA_Config::NUM_STAGES>& stage_enabled =
        bconfig.return_stages();

    double const& final_chi =
        (!bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_CHI))
            ? bconfig(FUKA_Config::BCO_PARAMS::CHI)
            : bconfig.seq_setting(FUKA_Config::SEQ_SETTINGS::FINAL_CHI);
    double const initial_chi =
        (!bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_CHI))
            ? bconfig(FUKA_Config::BCO_PARAMS::CHI)
            : std::copysign(0.1, final_chi);

    this->solver_stage = FUKA_Config::STAGES::UNIFORM_ROT;
    if (bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_CHI) || keplerian) {
        bconfig(FUKA_Config::BCO_PARAMS::CHI) = initial_chi;
        uniform_rot_stage();
        bconfig.control(FUKA_Config::CONTROLS::ITERATIVE_CHI) = false;
        stage_enabled[solver_stage] = true;
        bconfig(FUKA_Config::BCO_PARAMS::CHI) = final_chi;
    }

    uniform_rot_stage();

    // Barrier needed in case we need to read from the previous output
    MPI_Barrier(MPI_COMM_WORLD);
}

template <class eos_t, typename config_t, typename space_t>
void NS_isotropic_UNIFORM_ROT<eos_t, config_t, space_t>::solve(
    ns_sequence const* sequence_in) {
    if (sequence_in != nullptr) {
        this->seq = std::make_unique<ns_sequence>(*sequence_in);
    }
    return this->solve();
}

template <class eos_t, typename config_t, typename space_t>
void NS_isotropic_UNIFORM_ROT<eos_t, config_t, space_t>::syst_init(
    System_of_eqs& syst) {
    using namespace ::Kadath::Margherita;

    // define numerical constants
    syst.add_cst("4piG", bconfig(FUKA_Config::BCO_PARAMS::BCO_QPIG));

    // the basic fields, conformal factor, lapse and (log) enthalpy
    syst.add_var("H", logh);
    syst.add_var("nu", nu);
    syst.add_var("lapAterm", lap_Aterm);
    syst.add_var("lapBterm", lap_Bterm);
    syst.add_var("wrsint", lap_wterm);

    // Useful definitions
    syst.add_def("N = exp(nu)");
    syst.add_def("A = exp(lapAterm - nu)");
    syst.add_def("B = (divrsint(lapBterm) + 1) / N");
    syst.add_def("w = divrsint(wrsint)");
    syst.add_def("Brsint = multrsint(B)");
    syst.add_def("psi = log(Brsint)");

    // ADM and Komar masses at infinity; the ADM mass from dr(B) agrees with
    // the Komar mass, unlike arXiv:1003.5015 eq. (4.21), whose deviation
    // grows with differential rotation
    syst.add_def(ndom - 1, "intMadm = - (dr(B)) / 4piG ");
    syst.add_def(ndom - 1, "intMk = dr(N)  / 4piG");
    syst.add_def(ndom - 1, "intJ = -multrsint(multrsint(dr(w))) / 4 / 4piG");

    // enthalpy from the logarithmic enthalpy, the latter is the actual variable
    // in this system
    syst.add_def("h = exp(H)");

    // define the EOS operators
    Param p;
    syst.add_ope("eps", &EOS<eos_t, EPSILON>::action, &p);
    syst.add_ope("press", &EOS<eos_t, PRESSURE>::action, &p);
    syst.add_ope("rho", &EOS<eos_t, DENSITY>::action, &p);

    // define rest-mass density, internal energy and pressure through the
    // enthalpy
    syst.add_def("rho = rho(h)");
    syst.add_def("eps = eps(h)");
    syst.add_def("press = press(h)");

    // definition to rescale the equations
    // delta = p / rho
    syst.add_def("delta = h - eps - 1.");
}

template <class eos_t, typename config_t, typename space_t>
void NS_isotropic_UNIFORM_ROT<eos_t, config_t, space_t>::print_diagnostics(
    const System_of_eqs& syst,
    const int ite,
    const double conv) const {
    // compute the baryonic mass at volume integral from the given integrant
    double baryonic_mass = syst.give_val_def("intMb")()(0).integ_volume() +
                           syst.give_val_def("intMb")()(1).integ_volume();

    // compute the ADM mass as surface integral at infinity
    Val_domain integMadm(syst.give_val_def("intMadm")()(ndom - 1));
    double Madm = space.get_domain(ndom - 1)->integ(integMadm, OUTER_BC);

    // compute the Komar mass as surface integral at infinity
    Val_domain integMk(syst.give_val_def("intMk")()(ndom - 1));
    double Mk = space.get_domain(ndom - 1)->integ(integMk, OUTER_BC);

    // compute the ADM Angular Momentum as surface integral at infinity
    Val_domain integJ(syst.give_val_def("intJ")()(ndom - 1));
    double Jadm = space.get_domain(ndom - 1)->integ(integJ, OUTER_BC);

    // get the maximum and minimum coordinate radius along the surface,
    // i.e. the adapted domain boundary
    auto rs = Kadath::bco_utils::get_rmin_rmax(space, 1);

    // output to standard output
    std::ios_base::fmtflags f(std::cout.flags());
    std::cout << "=======================================" << std::endl
              << FORMAT << "Iter: " << ite << std::endl
              << FORMAT << "Error: " << conv << std::endl
              << FORMAT << "Mb: " << baryonic_mass << std::endl
              << FORMAT << "Madm: " << Madm << std::endl
              << FORMAT << "Mk: " << Mk << " [" << std::abs(Madm - Mk) / Madm
              << "]" << std::endl
              << FORMAT << "Jadm: " << Jadm << endl
              << FORMAT << "CHI: " << Jadm / Madm / Madm << endl;
    std::cout << FORMAT << "R: " << rs[0] << " " << rs[1] << "\n\n";
    std::cout.flags(f);
}  // end print diagnostics

/** @}*/
}  // namespace FUKA_Solvers
}  // namespace Kadath