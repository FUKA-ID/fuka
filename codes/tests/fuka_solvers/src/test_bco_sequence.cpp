/**
 * @file test_bco_sequence.cpp
 * @brief Mass and spin fixing values of compact objects (bco_sequence.hpp):
 * the default fixing parameters of a BH and an NS, `<key>_fixed` entries, the
 * errors of a mass or spin fixed twice or not at all, the companions of a
 * binary (find_fixing_values_binary), a sequence carried over from a
 * Parameter_sequence and the printed summary.
 *
 * usage: mpirun -np 1 test_bco_sequence
 */
#include <mpi.h>
#include <boost/property_tree/info_parser.hpp>
#include <iostream>
#include <sstream>
#include <string>

#include "FUKA_Solvers/utilities/sequences/bco_sequence.hpp"

using namespace Kadath;
using namespace Kadath::FUKA_Config;
using namespace Kadath::FUKA_Solvers;

namespace {
int failures = 0;

void check(bool ok, std::string const& what) {
    if (!ok)
        ++failures;
    std::cout << (ok ? "PASS " : "FAIL ") << what << std::endl;
}

/// Config tree of an INFO-format string.
Tree tree_of(std::string const& info) {
    std::stringstream ss(info);
    Tree tree;
    boost::property_tree::read_info(ss, tree);
    return tree;
}

/// Fixing values of an isolated object of kind ("bh" or "ns").
auto isolated(std::string const& kind, std::string const& info) {
    Tree const tree = tree_of(info);
    Tree const branch = FUKA_Config_Utils::read_branch(tree, kind);
    return find_fixing_values(
        branch, MBCO_PARAMS, kind == "bh" ? "mch" : "madm", "chi");
}

/// Whether f throws a Collective_error.
template <class f_t>
bool throws(f_t&& f) {
    try {
        f();
    } catch (Collective_error const&) {
        return true;
    }
    return false;
}
}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);

    {
        auto const s = isolated("ns", "ns { madm 1.4\n chi 0.1 }");
        check(s.is_mass_set() && s.mass_str() == "madm" &&
                  s.get_mass_fixing_val() == 1.4 && s.is_spin_set() &&
                  s.spin_str() == "chi" && s.get_spin_fixing_val() == 0.1,
              "NS: madm and chi fix mass and spin by default");
    }
    {
        auto const s =
            isolated("ns", "ns { madm 1.4\n chi 0.1\n mb_fixed 1.55 }");
        check(s.mass_str() == "mb" && s.get_mass_fixing_val() == 1.55 &&
                  std::get<0>(s.get_mass_fixing_idx()) == BCO_PARAMS::MB,
              "NS: mb_fixed fixes the baryonic mass instead of madm");
    }
    {
        auto const s =
            isolated("ns", "ns { madm 1.4\n chi 0.1\n omega_fixed 0.01 }");
        check(s.spin_str() == "omega" && s.get_spin_fixing_val() == 0.01,
              "NS: omega_fixed fixes the spin instead of chi");
    }
    {
        auto const s =
            isolated("bh", "bh { mch 1.\n chi 0.5\n mirr_fixed 0.9 }");
        check(s.mass_str() == "mirr" && s.get_mass_fixing_val() == 0.9 &&
                  s.spin_str() == "chi" && s.get_spin_fixing_val() == 0.5,
              "BH: mirr_fixed fixes the irreducible mass, chi the spin");
    }
    check(throws([] {
              isolated("ns",
                       "ns { madm 1.4\n chi 0.1\n mb_fixed 1.5\n nc_fixed "
                       "0.002 }");
          }),
          "NS: mass fixed twice throws");
    check(throws([] {
              isolated("ns", "ns { madm 1.4\n chi_fixed 0.1\n jadm_fixed 1. }");
          }),
          "NS: spin fixed twice throws");
    check(throws([] { isolated("ns", "ns { chi 0.1 }"); }),
          "NS: no mass fixing value throws");
    check(throws([] { isolated("bh", "bh { mch 1. }"); }),
          "BH: no spin fixing value throws");

    {
        Tree const tree = tree_of(
            "binary { bh1 { mch 0.5\n chi 0.2 }\n ns2 { madm 1.4\n chi 0.\n "
            "mb_fixed 1.6 } }");
        auto const s1 = find_fixing_values_binary(tree, BCO1);
        auto const s2 = find_fixing_values_binary(tree, BCO2);
        check(s1.mass_str() == "mch" && s1.get_mass_fixing_val() == 0.5 &&
                  std::get<1>(s1.get_mass_fixing_idx()) == BCO1 &&
                  s1.get_spin_fixing_val() == 0.2,
              "binary: bh1 fixed by mch and chi, indexed by BCO1");
        check(s2.mass_str() == "mb" && s2.get_mass_fixing_val() == 1.6 &&
                  std::get<1>(s2.get_mass_fixing_idx()) == BCO2 &&
                  s2.get_spin_fixing_val() == 0.,
              "binary: ns2 fixed by mb_fixed and chi, indexed by BCO2");
    }
    {
        Tree const tree = tree_of("binary { bh1 { mch 0.5\n chi 0.2 } }");
        auto const s2 = find_fixing_values_binary(tree, BCO2);
        check(!s2.is_mass_set() && !s2.is_spin_set(),
              "binary: a missing companion gives no fixing values");
    }
    {
        Tree const tree = tree_of("ns { chi_init 0.1\n chi_final 0.3 }");
        bco_sequence<BCO_PARAMS> const s(
            parse_seq_tree(tree, "ns", "chi", BCO_PARAMS::CHI));
        std::stringstream out;
        out << s;
        check(s.is_set() && s.init() == 0.1 && s.final() == 0.3 &&
                  !s.is_mass_set() &&
                  out.str().find("No Mass fixing parameters set") !=
                      std::string::npos &&
                  out.str().find("chi sequence") != std::string::npos,
              "sequence from a Parameter_sequence keeps its steps and prints");
    }

    std::cout << (failures == 0 ? "ALL PASS" : "FAILURES") << std::endl;
    MPI_Finalize();
    return failures == 0 ? 0 : 1;
}
