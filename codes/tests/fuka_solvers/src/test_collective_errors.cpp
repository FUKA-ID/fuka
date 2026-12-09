/**
 * @file test_collective_errors.cpp
 * @brief Failures every rank detects together end as one Collective_error:
 * a non-finite Newton residual (newton_step), the iteration limit
 * (check_max_iter_exceeded: termination checkpoint written on rank 0 first),
 * a rank-0 failure inside run_on_root and a one-rank failure inside
 * run_on_every_rank.
 *
 * usage: mpirun -np <n> test_collective_errors
 */
#include <mpi.h>
#include <cmath>
#include <iostream>
#include <string>

#include "FUKA_Solvers/BH_XCTS/BH_XCTS_driver.hpp"
#include "FUKA_Solvers/utilities/solver/solver_utilities.hpp"
#include "spheric.hpp"

using namespace Kadath;
using namespace Kadath::FUKA_Config;
using namespace Kadath::FUKA_Solvers;

namespace {
int failures = 0;

/// Whether ok holds on every rank; rank 0 prints the result.
void check(bool ok, std::string const& what, int const rank) {
    int mine = ok ? 1 : 0, all = 0;
    MPI_Allreduce(&mine, &all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    ok = all == 1;
    if (!ok)
        ++failures;
    if (rank == 0)
        std::cout << (ok ? "PASS " : "FAIL ") << what << std::endl;
}

/// Message of the Collective_error thrown by f, or "" if none.
template <class f_t>
std::string collective_message(f_t&& f) {
    try {
        f();
    } catch (Collective_error const& e) {
        return e.what();
    }
    return "";
}

bool contains(std::string const& s, std::string const& part) {
    return s.find(part) != std::string::npos;
}
}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // a residual that is NaN everywhere: f = nan in the nucleus
    {
        Point center(3);
        for (int i = 1; i <= 3; ++i)
            center.set(i) = 0.;
        Dim_array res(3);
        res.set(0) = 5;
        res.set(1) = 5;
        res.set(2) = 4;
        Array<double> bounds(1);
        bounds.set(0) = 1.;
        Space_spheric space(CHEB_TYPE, center, res, bounds);
        Scalar f(space);
        f = 1.;
        f.std_base();
        System_of_eqs syst(space, 0, 0);
        syst.add_var("f", f);
        syst.add_cst("bad", std::nan(""));
        syst.add_eq_full(0, "f = bad");
        double conv = 0.;
        std::string const msg =
            collective_message([&] { newton_step(syst, 1e-8, conv); });
        check(contains(msg, std::string(nonfinite_residual_error)),
              "a non-finite residual ends as Collective_error: " + msg,
              rank);
    }

    // the iteration limit: rank 0 writes the checkpoint, then every rank
    // throws the same error
    {
        BH_XCTS_config_t bconfig;
        bconfig.set_defaults();
        bconfig.seq_setting(MAX_ITER) = 5;
        bconfig.seq_setting(PREC) = 1e-8;
        int written = 0;
        auto const run = [&](int const ite, double const conv) {
            return collective_message([&] {
                check_max_iter_exceeded(
                    bconfig,
                    ite,
                    conv,
                    [] { return std::string("termination_chkpt_test"); },
                    [&] { ++written; });
            });
        };
        check(run(5, 1e-3).empty() && run(9, 1e-9).empty() && written == 0,
              "below the limit or converged: no error, no checkpoint",
              rank);
        std::string const msg = run(6, 5e-8);
        check(contains(msg, "Max iterations exceeded") &&
                  contains(msg, "termination_chkpt_test") &&
                  contains(msg, "higher resolution") &&
                  written == (rank == 0 ? 1 : 0),
              "past the limit: checkpoint on rank 0 only, then on every "
              "rank: " +
                  msg,
              rank);
    }

    // a rank-0 failure inside run_on_root reaches every rank
    {
        std::string const msg = collective_message([] {
            run_on_root("setup", [] { throw std::runtime_error("no TOV"); });
        });
        check(msg == "setup failed: no TOV",
              "run_on_root: rank-0 failure on every rank: " + msg,
              rank);
    }

    // a failure on the last rank alone, inside run_on_every_rank, reaches
    // every rank with that rank's message; no failure: no error
    {
        int nranks = 1;
        MPI_Comm_size(MPI_COMM_WORLD, &nranks);
        std::string const msg = collective_message([&] {
            run_on_every_rank("reading the config", [&] {
                if (rank == nranks - 1)
                    throw std::runtime_error("bad.info(36): unmatched }");
            });
        });
        check(msg == "reading the config failed on rank " +
                          std::to_string(nranks - 1) +
                          ": bad.info(36): unmatched }" &&
                  collective_message([] {
                      run_on_every_rank("nothing", [] {});
                  }).empty(),
              "run_on_every_rank: last-rank failure on every rank: " + msg,
              rank);
    }

    if (rank == 0)
        std::cout << (failures == 0 ? "ALL PASS" : "FAILURES") << std::endl;
    MPI_Finalize();
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
