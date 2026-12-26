/**
 * @file test_tov_setup.cpp
 * @brief TOV setup of a new NS (setup_ns_config_from_TOV): a star fixed by
 * its baryon mass, the setup star of a mass near or above the maximum TOV
 * mass, and the odd-resolution check of resolution sequences.
 *
 * usage: mpirun -np 1 test_tov_setup
 */
#include <mpi.h>
#include <cmath>
#include <iostream>
#include <string>

#include "Configurator/config_bco.hpp"
#include "Configurator/configurator_boost.hpp"
#include "EOS/EOS.hh"
#include "FUKA_Solvers/utilities/initializers/setup_ns_config_from_TOV.hpp"
#include "FUKA_Solvers/utilities/sequences/parameter_sequence.hpp"
#include "FUKA_Solvers/utilities/sequences/sequence_utilities.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"

using namespace Kadath;
using namespace Kadath::FUKA_Config;
using namespace Kadath::FUKA_Solvers;

namespace {
using config_t = kadath_config_boost<BCO_NS_INFO>;
using table_eos_t =
    FUKA_EOS::FUKA_EOS_Wrapper<FUKA_EOS::fuka_eos_t, FUKA_EOS::margherita_1d>;
using poly_eos_t =
    FUKA_EOS::FUKA_EOS_Wrapper<FUKA_EOS::fuka_eos_t, FUKA_EOS::margherita_pwp>;

int failures = 0;

void check(bool const ok, std::string const& what) {
    if (!ok)
        ++failures;
    std::cout << (ok ? "PASS " : "FAIL ") << what << std::endl;
}

bool close(double const a, double const b, double const rel) {
    return std::abs(a - b) <= rel * std::abs(b);
}

/// NS config with the given EOS, initialized (initialize_EOS)
config_t ns_config(std::string const& eosfile, std::string const& eostype) {
    config_t bconfig;
    bconfig.set_defaults();
    bconfig.set_eos(EOS_PARAMS::EOSFILE) = eosfile;
    bconfig.set_eos(EOS_PARAMS::EOSTYPE) = eostype;
    initialize_EOS(bconfig);
    return bconfig;
}

/**
 * @brief Setup of a star fixed by mass_idx = value.
 * @return the setup and the config it wrote
 */
template <class eos_t>
std::pair<tov_setup_star_t, config_t> setup(config_t bconfig,
                                            BCO_PARAMS const mass_idx,
                                            double const value) {
    bconfig.set(mass_idx) = value;
    auto const s = setup_ns_config_from_TOV<eos_t>(bconfig, mass_idx);
    return {s.star, bconfig};
}

/// Maximum ADM and baryon mass of the EOS (scan of solve_for_mass)
template <class eos_t>
std::pair<double, double> maximum_masses() {
    using tov_t = Margherita::MargheritaTOV<eos_t>;
    tov_t tov;
    double const madm =
        tov.solve_for_mass(1e3, tov_t::mass_kind_t::ADM).max_mass;
    double const mb =
        tov.solve_for_mass(1e3, tov_t::mass_kind_t::BARYON).max_mass;
    return {madm, mb};
}

/// Precision of the TOV mass root find (MargheritaTOV::solve_for_mass): the
/// setup star lies at 0.99 x the bounds star's mass to within it.
constexpr double tov_eps = 1e-3;

template <class eos_t>
void check_eos(std::string const& name, config_t const& base) {
    auto const [madm_max, mb_max] = maximum_masses<eos_t>();
    std::cout << name << ": maximum TOV masses Madm " << madm_max << ", Mb "
              << mb_max << std::endl;

    // the star of a baryon mass is the star of the matching ADM mass
    auto [adm_star, adm_config] = setup<eos_t>(base, BCO_PARAMS::MADM, 1.4);
    double const mb_14 = adm_config(BCO_PARAMS::MB);
    auto [mb_star, mb_config] = setup<eos_t>(base, BCO_PARAMS::MB, mb_14);
    check(adm_star == tov_setup_star_t::TARGET &&
              mb_star == tov_setup_star_t::TARGET,
          name + ": Madm 1.4 and its Mb set up the target star");
    check(mb_config(BCO_PARAMS::MB) == mb_14 &&
              close(mb_config(BCO_PARAMS::MADM), 1.4, 2e-3) &&
              close(mb_config(BCO_PARAMS::NC),
                    adm_config(BCO_PARAMS::NC),
                    5e-3),
          name + ": Mb " + std::to_string(mb_14) +
              " keeps the requested Mb, Madm and NC of the Madm-1.4 star");

    // near and above the maximum: set up below it, bounds of one star
    auto [near_star, near_config] =
        setup<eos_t>(base, BCO_PARAMS::MADM, 0.995 * madm_max);
    auto [above_star, above_config] =
        setup<eos_t>(base, BCO_PARAMS::MADM, 1.05 * madm_max);
    auto [below_star, below_config] =
        setup<eos_t>(base, BCO_PARAMS::MADM, 0.985 * madm_max);
    check(near_star == tov_setup_star_t::NEAR_MAXIMUM &&
              above_star == tov_setup_star_t::ABOVE_MAXIMUM &&
              below_star == tov_setup_star_t::TARGET,
          name +
              ": Madm 0.995 / 1.05 / 0.985 x maximum: near / above / "
              "target");
    check(near_config(BCO_PARAMS::MADM) < 0.99 * madm_max + tov_eps &&
              near_config(BCO_PARAMS::MADM) == above_config(BCO_PARAMS::MADM) &&
              near_config(BCO_PARAMS::RIN) == above_config(BCO_PARAMS::RIN) &&
              near_config(BCO_PARAMS::ROUT) == above_config(BCO_PARAMS::ROUT),
          name + ": near and above the maximum share the setup star (Madm " +
              std::to_string(near_config(BCO_PARAMS::MADM)) + ") and bounds");

    // the same by baryon mass
    auto [mb_near, mb_near_config] =
        setup<eos_t>(base, BCO_PARAMS::MB, 0.995 * mb_max);
    auto [mb_above, mb_above_config] =
        setup<eos_t>(base, BCO_PARAMS::MB, 1.05 * mb_max);
    check(mb_near == tov_setup_star_t::NEAR_MAXIMUM &&
              mb_above == tov_setup_star_t::ABOVE_MAXIMUM &&
              mb_above_config(BCO_PARAMS::MB) < 0.99 * mb_max + tov_eps &&
              mb_above_config(BCO_PARAMS::RIN) ==
                  mb_near_config(BCO_PARAMS::RIN),
          name + ": Mb 0.995 / 1.05 x maximum: near / above, set up at Mb " +
              std::to_string(mb_above_config(BCO_PARAMS::MB)));
}

bool rejects(int const res) {
    try {
        require_odd_resolution(res, "res");
    } catch (Collective_error const&) {
        return true;
    }
    return false;
}

/**
 * @brief Whether verify_resolution_sequence rejects a new star (SEQUENCES on)
 * with this initial and final resolution.
 * @param init initial resolution (INIT_RES)
 * @param final requested resolution (ns.res)
 */
bool sequence_rejects(int const init, int const final) {
    config_t bconfig;
    bconfig.set_defaults();
    bconfig.control(CONTROLS::SEQUENCES) = true;
    bconfig.seq_setting(SEQ_SETTINGS::INIT_RES) = init;
    Parameter_sequence<BCO_PARAMS> resolution("res", BCO_PARAMS::BCO_RES);
    resolution.set(final, std::nan("1"), std::nan("1"));
    try {
        verify_resolution_sequence(bconfig, resolution);
    } catch (Collective_error const&) {
        return true;
    }
    return false;
}
}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);

    check_eos<table_eos_t>("APR4 table",
                           ns_config("APR4.lorene", "Cold_Table"));
    check_eos<poly_eos_t>("gam2 polytrope",
                          ns_config("gam2.polytrope", "Cold_PWPoly"));

    check(rejects(10) && rejects(12) && rejects(3) && !rejects(9) &&
              !rejects(11) && !rejects(13),
          "require_odd_resolution rejects 10, 12, 3 and accepts 9, 11, 13");
    check(sequence_rejects(9, 10) && sequence_rejects(8, 11) &&
              sequence_rejects(10, 10) && !sequence_rejects(9, 11) &&
              !sequence_rejects(9, 13),
          "verify_resolution_sequence rejects an even initial or final res "
          "(9-10, 8-11, 10-10) and accepts 9-11, 9-13");

    std::cout << (failures == 0 ? "ALL PASS" : "FAILURES") << std::endl;
    MPI_Finalize();
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
