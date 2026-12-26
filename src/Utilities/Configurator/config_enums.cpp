/*
    Copyright 2019 Samuel Tootle

    This file is part of Kadath.

    Kadath is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    Kadath is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with Kadath.  If not, see <http://www.gnu.org/licenses/>.
*/

#include <Configurator/config_enums.hpp>
#include <map>
#include <numeric>
#include <string>

namespace Kadath {
namespace FUKA_Config {

template <class T, std::size_t N>
constexpr std::array<T, N> make_enum_range() {
    std::array<T, N> ary{};
    for (std::size_t i = 0; i < N; ++i)
        ary[i] = static_cast<T>(i);
    return ary;
}

/**
  * \addtogroup Configurator_enums
	* \ingroup Configurator
  * Physically motivated, static enums that allow for flexible reading
  * of boost::ptree while allowing the ability to add/modify/delete params at a
  * later date without having to modify BIN/BCO classes that read in data. This
  * also allows for calling container locations using physically meaningful names
  * @{
  */
const std::map<std::string, BIN_PARAMS> MBIN_PARAMS = {
    {"res", BIN_RES},          // Resolution
    {"distance", DIST},        // Separation distance
    {"d_dist", DDIST},         // Change in separation distance
    {"global_omega", GOMEGA},  // Orbital angular velocity
    {"com", COM},              // Center of mass shift along X axis
    {"comy", COMY},            // COM along y axis
    {"qpig", QPIG},            // units scaling - 4*pi*G
    {"rext", REXT},            // fixed exterior radius (~2*DIST)
    {"q", Q},                  // Mass ratio
    {"adot", ADOT},  // Radial infall velocity (for eccentricity reduction)
    {"ecc_omega", ECC_OMEGA},  // Fixed omega used for eccentricity reduction
    {"outer_shells", OUTER_SHELLS},  // N shells before compactified domain
};

const std::array<BIN_PARAMS, NUM_BPARAMS> BIN_PARAMS_ARY =
    make_enum_range<BIN_PARAMS, NUM_BPARAMS>();

const std::map<std::string, BCO_PARAMS> MBCO_PARAMS = {
    {"res", BCO_RES},      // Resolution
    {"qpig", BCO_QPIG},    // units scaling - 4*pi*G
    {"rin", RIN},          // nucleus fixed radius
    {"rmid", RMID},        // surface radius guess
    {"fixed_r", FIXED_R},  // fixed surface radius
    {"rout", ROUT},        // fixed outer domain radius
    {"nshells", NSHELLS},
    {"omega", OMEGA},              // Angular velocity
    {"chi", CHI},                  // Dimensionless spin
    {"mirr", MIRR},                // Irreducible Mass
    {"mch", MCH},                  // Christodoulou Mass
    {"mb", MB},                    // Baryonic Mass
    {"nc", NC},                    // Central Density
    {"hc", HC},                    // Central Enthalpy
    {"fixed_lapse", FIXED_LAPSE},  // fixed lapse on the BH horizon
    {"madm", MADM},                // MADM of the isolated NS
    {"ql_madm", QLMADM},           // quasi-local MADM from the BNS solver
    {"dim", DIM},
    {"use_tov1d", USE_TOV1D},        // Use 1D TOV estimates for R, NC, and HC
    {"fixed_omega", FIXED_BCOMEGA},  // fixed Angular velocity - chi is ignored
    {"velx", BVELX},                 // Boost along X - Fix Px
    {"vely", BVELY},                 // Boost along Y - Fix Py
    {"decay_limit", DECAY},  // Decay to use when importing BCOs into binary
    {"kerr_chi", KERR_CHI},  // Kerr parameter a=J/M
    {"kerr_mch", KERR_MCH},  // Mass given to the analytical kerr background
    {"n_inner_shells", NINSHELLS},  // Shells inside a NS - binary only
    {"jadm", JADM},
    {"ql_jadm", QLJADM},
    {"keplerian", KEPLERIAN},
};
const std::array<BCO_PARAMS, NUM_BCO_PARAMS> BCO_PARAMS_ARY =
    make_enum_range<BCO_PARAMS, NUM_BCO_PARAMS>();

const std::map<std::string, EOS_PARAMS> MEOS_PARAMS = {
    {"eostype", EOSTYPE},  // Cold_PWPoly, Cold_Table
    {"eosfile", EOSFILE},  // Polytrope or Tabulated EOS file
    {"h_cut", HCUT},       // value to cut the specific enthalpy (0 is default)
    {"interpolation_pts", INTERP_PTS}  // N points for interpolating the table
};
const std::array<EOS_PARAMS, NUM_EOS_PARAMS> EOS_PARAMS_ARY =
    make_enum_range<EOS_PARAMS, NUM_EOS_PARAMS>();

//required independent of binary, BCO, etc
const std::map<std::string, NODES> M_REQ_NODES = {
    {"fields", FIELDS},
    {"stages", CSTAGES},
    {"sequence_controls", SCONTROLS},
    {"sequence_settings", SSETTINGS},
};

const std::map<std::string, NODES> MBCO = {{"bh", BH}, {"ns", NS}};

// Fields used in Configurator
const std::map<std::string, BCO_FIELDS> MBCO_FIELDS = {{"conf", CONF},
                                                       {"lapse", LAPSE},
                                                       {"shift", SHIFT},
                                                       {"enth", ENTH},
                                                       {"logh", LOGH},
                                                       {"ndens", NDENS},
                                                       {"phi", PHI},
                                                       {"nu", NU},
                                                       {"lap_Aterm", LAP_ATERM},
                                                       {"lap_Bterm", LAP_BTERM},
                                                       {"lap_wterm", LAP_WTERM},
                                                       {"diff_omega",
                                                        DIFF_OMEGA},
                                                       {"ks_metric", KS_METRIC},
                                                       {"ks_lapse", KS_LAPSE},
                                                       {"ks_k", KS_K}};

// Subset of fields that are Scalars and are initialized to 0
const std::map<std::string, BCO_FIELDS> MBCO_SFIELDS_0 = {
    {"logh", LOGH},
    {"ndens", NDENS},
};

// Subset of fields that are Scalars and are initialized to 1
const std::map<std::string, BCO_FIELDS> MBCO_SFIELDS_1 = {
    {"conf", CONF},
    {"lapse", LAPSE},
    {"enth", ENTH},
};

// Subset of fields that are Vectors - initialized to 0 always
const std::map<std::string, BCO_FIELDS> MBCO_VFIELDS = {
    {"shift", SHIFT},
    {"phi", PHI},
};

// all reserved stage names
const std::map<std::string, STAGES> MSTAGE = {
    {"preconditioning", PRE},
    {"norot_bc", NOROT_BC},
    {"fixed_omega", FIXED_OMEGA},          // Depricate
    {"corot_equal", COROT_EQUAL},          // Depricate
    {"total", TOTAL},                      // Depricate
    {"total_bc", TOTAL_BC},                // Depricate
    {"total_fixed_com", TOTAL_FIXED_COM},  // Depricate
    {"grav", GRAV},                        // Depricate
    {"quasi_equilibrium", QE},
    {"hydro_rescaling", HYDRO_RESCALE},
    {"uniform_rotation", UNIFORM_ROT},
    {"differential_rotation", DIFF_ROT},
    {"vel_pot_only", VEL_POT_ONLY},  // Depricate
    {"ecc_red", ECC_RED},
    {"binary_boost", BIN_BOOST},
    {"linboost", LINBOOST},
    {"testing", TESTING},
    {"headon", HEADON}};

/**
 * The following stage maps are sub-sets of MSTAGE.
 * This is used to allow only the relevant stage names for a given
 * solver to be shown in the configurator file.  However,
 * for new solvers that are not composed of NSs or BHs and have
 * not been assigned such a subset in config_bin.hpp,
 * the default is the full list of stages.
 */
const std::map<std::string, STAGES> MBNSSTAGE = {
    {"total", TOTAL},
    {"total_bc", TOTAL_BC},
    {"ecc_red", ECC_RED},
};
const std::map<std::string, STAGES> MBBHSTAGE = {
    {"total_bc", TOTAL_BC},
    {"ecc_red", ECC_RED},
};
const std::map<std::string, STAGES> MBHNSSTAGE = {
    {"total_bc", TOTAL_BC},
    {"ecc_red", ECC_RED},
};
const std::map<std::string, STAGES> MBHSTAGE = {
    {"total_bc", TOTAL_BC},
    {"linboost", LINBOOST},
};
const std::map<std::string, STAGES> MNSSTAGE = {
    {"norot_bc", NOROT_BC},
    {"uniform_rotation", UNIFORM_ROT},
};
const std::map<std::string, STAGES> M2DNSSTAGE = {
    {"norot_bc", NOROT_BC},
    {"uniform_rotation", UNIFORM_ROT},
    {"differential_rotation", DIFF_ROT},
};
const std::map<std::string, STAGES> MBINHEADONSTAGE = {
    {"headon", HEADON},
};

const std::map<std::string, CONTROLS> MCONTROLS_READ = {
    {"use_pn", USE_PN},           ///< Replaces ADOT and ECC_OMEGA with PN
    {"sequences", SEQUENCES},     ///< Enable sequence generation - placeholder
    {"checkpoint", CHECKPOINT},   ///< Save intermediate results during solve
    {"corot_binary", COROT_BIN},  ///< Toggle binary is purely corotating
    {"fixed_lapse", USE_FIXED_LAPSE},  ///< Use fixed lapse BC on black holes
    {"resolve", RESOLVE},  ///<Force resolve of ID even if a checkpoint exists
    {"centralized_cos", SAVE_COS},  ///< Save CO solutions to a central location
    {"new_initial_data", NEW_ID},  ///< Import using a new ID format - DEPRECATE
    {"use_iso_solver", USE_ISO_SOLVER},  ///< Use the ISO solver for NSs
    // BNS, BHNS: before the rescaling stages
    {"refine", REFINE},                  ///< Solution-driven refinement
    {"refined_layout", REFINED_LAYOUT},  ///< Layout written by the refinement
};

const std::map<std::string, CONTROLS> MCONTROLS = {
    {"use_pn", USE_PN},           ///< Replaces ADOT and ECC_OMEGA with PN
    {"sequences", SEQUENCES},     ///< Enable sequence generation - placeholder
    {"checkpoint", CHECKPOINT},   ///< Save intermediate results during solve
    {"corot_binary", COROT_BIN},  ///< Toggle binary is purely corotating
    {"fixed_lapse", USE_FIXED_LAPSE},  ///< Use fixed lapse BC on black holes
    {"resolve", RESOLVE},  ///<Force resolve of ID even if a checkpoint exists
    {"centralized_cos", SAVE_COS},  ///< Save CO solutions to a central location
    {"use_iso_solver", USE_ISO_SOLVER},  ///< Use the ISO solver for NSs
    // BNS, BHNS: before the rescaling stages
    {"refine", REFINE},                  ///< Solution-driven refinement
    {"refined_layout", REFINED_LAYOUT},  ///< Layout written by the refinement
};
const std::array<CONTROLS, NUM_CONTROLS> CONTROLS_ARY =
    make_enum_range<CONTROLS, NUM_CONTROLS>();

const std::map<std::string, SEQ_SETTINGS> MSEQ_SETTINGS = {
    {"solver_precision", PREC},  ///< Threshold for a converged solution
    {"solver_max_iterations", MAX_ITER},
    {"initial_resolution", INIT_RES},
    {"max_resolution", MAX_RES},       ///< Largest order of the refinement
    {"refine_tolerance", REFINE_TOL},  ///< Spectral tail tolerance
    {"refine_accept_factor", REFINE_ACCEPT},  ///< Constraint growth limit
    {"refine_max_passes", REFINE_PASSES},     ///< Refinement passes
    {"refine_min_gain", REFINE_MIN_GAIN},     ///< Gain needed for a jump
    {"refine_samples", REFINE_SAMPLES},       ///< Sample points per domain
    {"refine_stall_gain", REFINE_STALL},  ///< Stall factor of the refinement
    {"refine_stall_low",
     REFINE_STALL_LOW},  ///< Lenient stall factor (Gibbs-limited, low orders)
    {"refine_strict_from",
     REFINE_STRICT_FROM},  ///< Order from which the stall rule is strict
    {"refine_q_gibbs",
     REFINE_Q_GIBBS},  ///< Gibbs-limited below this spectral exponent
    {"refine_slow_decay", REFINE_SLOW_DECAY},  ///< Slow-decay threshold
    {"refine_constraint_tol",
     REFINE_CONSTRAINT_TOL},  ///< Relative constraint that asks for refinement
    {"refine_memory_retry",
     REFINE_MEMORY_RETRY},  ///< Retry a pass that does not fit in memory
    {"max_angular_resolution",
     MAX_ANGULAR_RES},  ///< Largest angular order of the refinement
    {"max_shell_resolution",
     MAX_SHELL_RES},  ///< Largest radial order of a splittable shell
    {"refine_min_split_ratio",
     REFINE_MIN_SPLIT_RATIO},  ///< Thinnest half of a split shell (radius ratio)
};
const std::array<SEQ_SETTINGS, NUM_SEQ_SETTINGS> SEQ_SETTINGS_ARY =
    make_enum_range<SEQ_SETTINGS, NUM_SEQ_SETTINGS>();

const std::map<std::string, STAGES> MKSBHSTAGE = {
    {"total_bc", TOTAL_BC},
    {"binary_boost", BIN_BOOST},
};

const std::map<std::string, CONTROLS> MMIN_CONTROLS = {
    {"use_pn", USE_PN},           ///< Replaces ADOT and ECC_OMEGA with PN
    {"checkpoint", CHECKPOINT},   ///< Save intermediate results during solve
    {"corot_binary", COROT_BIN},  ///< Toggle binary is purely corotating
    {"fixed_lapse", USE_FIXED_LAPSE},  ///< Use fixed lapse BC on black holes
    {"centralized_cos", SAVE_COS},  ///< Save CO solutions to a central location
    {"use_iso_solver", USE_ISO_SOLVER},  ///< Use the ISO solver for NSs
    // BNS, BHNS: before the rescaling stages
    {"refine", REFINE},  ///< Solution-driven refinement
};

const std::map<std::string, DIFFROT_PARAMS> MDIFFROT_PARAMS = {
    {"law", DIFF_LAW},          // str differential rotation law
    {"A_ratio", DIFF_ARATIO},   // Ratio of A to equitorial radius
    {"R_ratio", DIFF_RRATIO},   // Ratio of the polar to equitorial radius
    {"q", DIFF_Q},              // Exponent q of the uryu8 law
    {"p", DIFF_P},              // Exponent p of the uryu8 law
    {"lambda1", DIFF_LAMBDA1},  // Omega_max / Omega_c of the uryu8 law
    {"lambda2", DIFF_LAMBDA2},  // Omega_eq / Omega_c of the uryu8 law
    {"MC_gamma", MC_GAMMA},     // Gamma parameter for the MC law
    {"MC_beta", MC_BETA},       // Beta parameter for the MC law
    {"A", DIFF_A},              // Length scale A of the solution (uryu8)
    {"B", DIFF_B},              // Length scale B of the solution (uryu8)
};
const std::map<std::string, META_PARAMS> MMETA_PARAMS = {
    {"fuka_version", FUKA_VERSION},
    {"git_hash", GIT_HASH},
    {"git_describe", GIT_DESCRIBE},
    {"build_date", BUILD_DATE},
};
/** @}*/
}  // namespace FUKA_Config
}  // namespace Kadath