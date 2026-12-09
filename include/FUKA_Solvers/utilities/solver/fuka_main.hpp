/**
 * @file fuka_main.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Error handling of the FUKA codes' main functions: an exception ends
 * the program with a message and EXIT_FAILURE instead of std::terminate.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <mpi.h>
#include <unistd.h>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include "FUKA_Solvers/utilities/solver/collective_error.hpp"

namespace Kadath::FUKA_Solvers {

/**
 * @brief File descriptor of the process's stderr saved before it was
 * silenced (silence_output), or -1 while stderr is still open.
 */
inline int& saved_stderr_fd() {
    static int fd = -1;
    return fd;
}

/**
 * @brief Send stdout and stderr of this process to /dev/null (ranks > 0 of a
 * solve) and keep a copy of stderr (saved_stderr_fd) for a fatal error
 * (run_fuka_main).
 * @throws std::runtime_error if a stream cannot be redirected
 */
inline void silence_output() {
    std::fflush(stdout);
    std::fflush(stderr);
    if (saved_stderr_fd() < 0)
        saved_stderr_fd() = dup(fileno(stderr));
    if (std::freopen("/dev/null", "w", stdout) == nullptr ||
        std::freopen("/dev/null", "w", stderr) == nullptr)
        throw std::runtime_error(
            "cannot redirect stdout / stderr to /dev/null");
}

/**
 * @brief Print a fatal error message on the process's stderr, the saved copy
 * if silence_output closed it.
 * @param msg the message, one line
 */
inline void print_fatal_error(std::string const& msg) {
    std::string const line = msg + "\n";
    if (saved_stderr_fd() < 0) {
        std::cerr << line << std::flush;
        return;
    }
    for (std::size_t done = 0; done < line.size();) {
        auto const n =
            write(saved_stderr_fd(), line.data() + done, line.size() - done);
        if (n <= 0)
            return;
        done += std::size_t(n);
    }
}

/**
 * @brief Run a code's main body and turn an escaping exception into a
 * message and EXIT_FAILURE.
 *
 * - Collective_error (thrown on every rank): rank 0 prints the message, every
 *   rank finalizes MPI and returns EXIT_FAILURE.
 * - Any other exception may be thrown on some ranks only while the others
 *   wait in a collective call. With more than one rank, the throwing rank
 *   prints the message with its rank (print_fatal_error: also on a rank
 *   whose output silence_output closed) and calls
 *   MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE), which ends every rank (no hang);
 *   with one rank, it finalizes and returns EXIT_FAILURE. A failure that
 *   every rank detects together must be a Collective_error: if every rank
 *   aborts, the first abort may end rank 0 before it prints.
 * - Without MPI (MPI not initialized, e.g. a serial reader) the message is
 *   printed and EXIT_FAILURE returned.
 *
 * @tparam main_t callable int(int, char**), the code's main body; it
 * initializes and finalizes MPI itself on success
 * @param argc, argv the program arguments
 * @param body the main body
 * @return the body's return value, or EXIT_FAILURE after an exception
 */
template <class main_t>
int run_fuka_main(int argc, char** argv, main_t&& body) {
    auto mpi_active = [] {
        int initialized = 0, finalized = 0;
        MPI_Initialized(&initialized);
        MPI_Finalized(&finalized);
        return initialized && !finalized;
    };
    auto rank_and_size = [] {
        int rank = 0, size = 1;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        MPI_Comm_size(MPI_COMM_WORLD, &size);
        return std::pair<int, int>{rank, size};
    };
    try {
        return body(argc, argv);
    } catch (Collective_error const& e) {
        if (!mpi_active()) {
            std::cerr << "Error: " << e.what() << std::endl;
            return EXIT_FAILURE;
        }
        if (rank_and_size().first == 0)
            std::cerr << "Error: " << e.what() << std::endl;
        MPI_Finalize();
        return EXIT_FAILURE;
    } catch (std::exception const& e) {
        if (!mpi_active()) {
            std::cerr << "Error: " << e.what() << std::endl;
            return EXIT_FAILURE;
        }
        auto const [rank, size] = rank_and_size();
        print_fatal_error("Error on rank " + std::to_string(rank) + ": " +
                          e.what());
        if (size > 1)
            MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
        MPI_Finalize();
        return EXIT_FAILURE;
    }
}

}  // namespace Kadath::FUKA_Solvers
