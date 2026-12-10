\page install Installation

To utilize the FUKA initial data codes and utilities, it is first
necessary to compile the FUKA library which is composed both of the components
related to the KADATH spectral library as well as FUKA specific solvers and supporting
utilities along with the initial data exporters which are utilized when importing
FUKA initial data into an evolution framework.

# 1. Dependencies

FUKA initial data solvers require the following dependencies:
1. Compiler for C/C++ code (tested with Intel and GCC)
2. CMake >= 3.16
3. Boost libraries including `ptree`
4. MPI (e.g. OpenMPI, Intel-MPI, MPT)
5. Git
6. ScaLAPACK - Parallel LAPACK package (MKL also works)
7. FFTW3
8. GSL
9. Optional, recommended: MUMPS (sparse Newton solvers, see below)

A library that only exports or reads FUKA solutions (e.g. for an evolution code) needs much less: a C++17
compiler, CMake, Boost headers, FFTW3, GSL and LAPACK/BLAS, see [Exporter-only library](#exporter-only).

For compiling the FUKA PythonTools, the following additional dependencies are needed
1. Python3
2. Boost libraries including `Python`

#### For compiling with `GRHayLEOS` support:
FUKA currently uses an extended version of the `GRHayL` library (pull request pending). To use GRHayL
with FUKA, build using `additional_eos_tools` branch from `S. Tootle's` fork of [GRHayL](https://github.com/samueltootle/GRHayL/)

After installing `GRHayL`, set the environment variable `GRHAYL_ROOT` to
the installation directory in order for FUKA's `cmake` build scripts to
find it.  Finally, `-DGRHAYL_EOS=ON` needs to be given to the `cmake`
command of the library; the solvers take it from the library build.

#### Optional, recommended: MUMPS sparse Newton solvers
MUMPS is optional: without it FUKA builds and runs with the dense ScaLAPACK Newton solve. With
[MUMPS](https://mumps-solver.org) (5.x, built with the same MPI and ScaLAPACK/MKL as FUKA) the
Newton steps use a sparse Jacobian and, by default, Newton-Krylov (GMRES preconditioned by MUMPS
factors) instead of the dense ScaLAPACK solve. Memory then grows with the number of non-zeros
instead of the square of the number of unknowns, and the default binary ID runs need about a fifth
of the nodes.

1. Install MUMPS with METIS and ParMETIS, against the MPI and MKL/ScaLAPACK that FUKA uses, with
   **64-bit indices in METIS, ParMETIS (and Scotch)**. With spack, e.g.

   ```
   spack add 'metis@5.1.0 +int64' 'parmetis@4.0.3 +int64' 'scotch +int64 +mpi +esmumps ~metis'
   spack add 'mumps@5.9.2 +double ~complex ~float +metis +parmetis +ptscotch +openmp ~int64 ^<your mpi> ^<your scalapack/mkl>'
   spack install
   ```

   - The orderings need 64-bit indices for large Jacobians: MUMPS orders the graph of A + A^T, and
     with 32-bit indices it stops with `INFOG(1) = -51` once that graph has more than 2^31 - 1 entries
     (about 1.5e9 Jacobian non-zeros). FUKA then falls back to MUMPS's internal AMF ordering, which works but gives larger
     factors.
   - MUMPS itself keeps its default 32-bit integers (`~int64`): it reads the index width of METIS from
     `IDXTYPEWIDTH` in `metis.h` and that of Scotch from `scotch.h`, and calls them accordingly.
   - Cost: with 64-bit indices the sequential analysis needs more memory on rank 0, about 7.5 bytes more per
     graph entry, and the ordering takes about 35 % longer. Measured on the same 2.0e9-entry graph: rank 0 peaks
     at 10 GB with 32-bit and 25 GB with 64-bit METIS; the other ranks are unchanged. Size the first node
     accordingly.
   - PT-Scotch (`+ptscotch`) is optional. It makes a second parallel ordering available besides ParMETIS.
   - Check: `codes/tests/newton_sparse/bin/Release/test_ordering_int64` prints the index widths MUMPS uses
     and fails if they are not 64-bit (see `codes/tests/newton_sparse/README.md`).

2. Before running `cmake` (or the `compile` scripts) for the library *and* for the solvers, set

   ```
   export MUMPS_ROOT=$(spack location -i mumps)
   export METIS_ROOT=$(spack location -i metis) PARMETIS_ROOT=$(spack location -i parmetis)
   export SCOTCH_ROOT=$(spack location -i scotch)   # only if MUMPS was built with (PT-)Scotch
   ```

   The library's `cmake` lists the MUMPS libraries in its dependency summary when it finds them
   (`-DMUMPS=OFF` builds without MUMPS even if `MUMPS_ROOT` is set). The solvers reuse the library's
   choice, so `MUMPS_ROOT` only matters when building the library.
   - The orderings found under `METIS_ROOT`, `PARMETIS_ROOT` and `SCOTCH_ROOT` (`esmumps`, `scotch`,
     `ptscotch`, ... ) are linked after MUMPS. A shared MUMPS (spack's default) names them itself; a static
     one needs them.
   - A static MUMPS also needs the runtime of the Fortran compiler that built it. `cmake` takes it from CMake's
     Fortran detection (`FC` selects the compiler, e.g. `FC=ifx` for an Intel-built MUMPS), or set it with
     `-DKADATH_FORTRAN_RUNTIME="ifcore;ifport"`. A shared MUMPS carries its runtime and needs nothing.
3. Run with `export OMP_NUM_THREADS=1` (one thread per MPI rank). With MUMPS the build uses MKL's
   `gnu_thread` layer (`-DKADATH_MKL_THREADING`), since a threaded MUMPS pulls it in and MKL forbids mixing
   threading layers.

The Newton linear solver is chosen at run time with `KADATH_LINSOLVE`. Newton-Krylov is the default
with MUMPS; `KADATH_LINSOLVE=mumps` selects the direct sparse solve and `KADATH_LINSOLVE=scalapack` the dense
one:

| `KADATH_LINSOLVE` | Solver |
|---|---|
| `krylov` (default with MUMPS) | Newton-Krylov: GMRES on the matrix-free Jacobian product, preconditioned by MUMPS factors of an earlier Jacobian |
| `mumps` | direct sparse solve: exact Newton step with MUMPS every iteration |
| `scalapack` (default without MUMPS) | dense LU, the original solver |

Each Newton step prints the solver backend it used and the peak memory per rank, per node and in total,
which helps to size runs.

The sparse solvers also read `KADATH_MUMPS_INPUT`, `KADATH_MUMPS_OOC`, `KADATH_MUMPS_OOC_DIR` and
`KADATH_MUMPS_BLOCKS`; none needs to be set. Every variable, its values and defaults are listed in
`include/Linear_solvers/newton_linear_solve.hpp` and `codes/tests/newton_sparse/README.md`. An unknown value stops
the Newton step with `std::invalid_argument` on every rank.

The tests of the sparse solvers are in `codes/tests/newton_sparse` (see its README). How the solvers work, every
setting and the measured costs: `include/Linear_solvers/newton_solvers_theory.md`.

#### FFTW plans
Kadath makes its FFTW plans with `FFTW_ESTIMATE`: the plan depends only on the transform size and the CPU
features FFTW detects, so all ranks of a job compute bit-identical transforms. (`FFTW_MEASURE` times
candidate plans on each process and may pick different ones per rank; the residuals then differ at round-off
level between ranks and the rank consistency check of the Newton solver stops.) A job spread over nodes of
different CPU types can still get different plans per rank: run it on a homogeneous partition.

# 2. Repository sync

One can contain the latest version of FUKA using git using the following:

`git clone https://github.com/FUKA-ID/fuka`

<b>
Note:

1. The latest build is available under the `fuka` branch as opposed to
   master or main.

2. Stable releases are available as tagged versions, e.g. `git checkout
   v2.4.4`.

</b>

# 3. Environment Setup

In order to build the FUKA library, it is mandatory that one sets the
`HOME_KADATH` environment variable.  If one is running linux, is at a
bash command line interface, and is currently in the root directory of
FUKA (e.g. `$HOME/fuka`), one can run

```bash
export HOME_KADATH=`pwd`
```

Furthermore, if one wants to utilize the `compile` build script (see
below), it is necessary to set these additional environment variables:

1. `KAD_CC` - e.g. `export KAD_CC=gcc`
2. `KAD_CXX` - e.g. `export KAD_CXX=g++`
3. `KAD_NUMC` - e.g. `export KAD_NUMC=7` (number of parallel build tasks)
4. `GRHAYL_ROOT` - (optional) the installation path for the `GRHayL` library

Finally, one can ensure these are loaded whenever starting a new terminal
session by setting the same commands in the user's RC file (e.g.
`$HOME/.bashrc`, for bash).

# 4. Cmake Setup

The library build finds every dependency itself (`Cmake/KadathDependencies.cmake`) and prints a summary
of what it found. It searches the default system locations, `CMAKE_PREFIX_PATH`, pkg-config and these
hints, which are only needed when a package sits in a non-default location:

| Dependency | Hints |
|---|---|
| MPI | the MPI compiler wrapper on `PATH`, or `-DMPI_CXX_COMPILER=mpicxx` |
| FFTW3 | `FFTW_ROOT` (or `FFTWDIR`) |
| GSL | `GSL_ROOT_DIR` (or `GSL_ROOT`) |
| Boost | `Boost_ROOT` / `BOOST_ROOT` |
| MKL (ScaLAPACK, BLACS, LAPACK) | `MKLROOT` (set by MKL's `setvars.sh` and most modules) |
| ScaLAPACK + LAPACK/BLAS without MKL | `-DKADATH_LINALG=SCALAPACK`, `CMAKE_PREFIX_PATH`, `-DBLA_VENDOR=OpenBLAS` |
| MUMPS | `MUMPS_ROOT`, `METIS_ROOT`, `PARMETIS_ROOT`, `SCOTCH_ROOT` |
| GRHayL | `GRHAYL_ROOT` with `-DGRHAYL_EOS=ON` |

Further options: `-DKADATH_LINALG=MKL|SCALAPACK` (default: MKL when `MKLROOT` is set and MKL ships its CMake
package), `-DKADATH_MKL_THREADING=sequential|gnu_thread|intel_thread`, `-DKADATH_MKL_MPI=intelmpi|openmpi|mpich`
(detected from `mpi.h`), `-DKADATH_FORTRAN_RUNTIME=...` (static MUMPS, see above),
`-DKADATH_EXPORTER_ONLY=ON` (see [Exporter-only library](#exporter-only)), `-DKADATH_SKIP_FFTW_CHECK=ON` (skips the
check that the FFTW3 transforms work with the final link line).

MKL is found through its CMake package (`MKLConfig.cmake`, shipped with oneMKL 2021.3 and newer; `MKL_DIR`
points at it if needed). With an older MKL, `cmake` uses ScaLAPACK + LAPACK instead, or the MKL link line can be
given by hand as `SCALAPACK_LIBRARIES` in `Cmake/CMakeLocal.cmake` (an example is in
`Cmake/CMakeLocal.cmake.example`).

The link order is fixed in one place, and the configure step checks that the `fftw_*` symbols on the link
line come from FFTW3. MKL ships FFTW3 wrappers of its own that do not implement the transforms Kadath
uses, so linking them before FFTW3 would give NaN results.

The library build writes `$HOME_KADATH/lib/cmake/Kadath`. The solvers and tools load it through
`Cmake/CMakeExec.cmake`, so they link exactly the libraries the library was built with and need none of
the hints above. Your own code can do the same:

```cmake
find_package(Kadath CONFIG REQUIRED PATHS $ENV{HOME_KADATH}/lib/cmake NO_DEFAULT_PATH)
target_link_libraries(my_solver PRIVATE Kadath::kadath)
```

#### Local settings: `Cmake/CMakeLocal.cmake`
If the search cannot work on a machine, copy `Cmake/CMakeLocal.cmake.example` to `Cmake/CMakeLocal.cmake` and
edit the copy. Git ignores `Cmake/CMakeLocal.cmake` (since 3.0.0), so local settings do not conflict with later
updates; the `Cmake/CMakeLocal.cmake.<site>` files are older examples for particular machines. `FFTW_LIBRARIES` (with
`FFTW_INCLUDES`), `GSL_LIBRARIES` (with `GSL_INCLUDE_DIR` or `GSL_INCLUDES`, searched for when not given), `LAPACK_LIBRARIES`,
`SCALAPACK_LIBRARIES` or `BLACS_LIBRARIES` replace the search for that dependency, e.g.

```
set (SCALAPACK_LIBRARIES "/usr/lib/x86_64-linux-gnu/libscalapack-openmpi.so")
set (LAPACK_LIBRARIES "/usr/lib/x86_64-linux-gnu/liblapack.so;/usr/lib/x86_64-linux-gnu/libblas.so")
```

The library build records these settings for the codes; a setting added after the library was built is ignored
(with a warning) until the library is rebuilt, so the library and the codes always link the same libraries.

**Upgrading from 2.x:** version 2.x tracked `Cmake/CMakeLocal.cmake`. Save a locally edited copy before `git pull`
(git refuses to update over it, and removes an unedited one), copy it back afterwards, then rebuild the library
before any code. See the upgrade list in `RELEASE_NOTES.MD`.

<a name="exporter-only"></a>
#### Exporter-only library
Evolution codes that import FUKA solutions (e.g. the Einstein Toolkit's `KadathThorn`) and the PythonTools
readers need only the exporters and readers, not the solvers. Configure the library with
`-DKADATH_EXPORTER_ONLY=ON` (or `set (KADATH_EXPORTER_ONLY ON)` in `Cmake/CMakeLocal.cmake`), e.g.

```
cd $HOME_KADATH/build_release && . compile -DKADATH_EXPORTER_ONLY=ON
```

- The Newton solver (`do_newton.cpp`) and the sparse linear solvers (`src/Linear_solvers`) are not built, so no
  MPI, ScaLAPACK, BLACS, MKL, MUMPS, METIS or Scotch is needed or linked. The library needs a C++17 compiler,
  Boost headers, FFTW3, GSL and LAPACK/BLAS (found by FindLAPACK, `-DBLA_VENDOR=...`, or `LAPACK_LIBRARIES`;
  Kadath's 1D spectral operators call LAPACK). `MUMPS` is switched off, and the FFTW link check is skipped. This is
  the only Kadath library without MPI: the sequential library (`-DPAR_VERSION=OFF`), which had no Newton solver,
  was removed in 3.0.0, and `-DPAR_VERSION=OFF` now stops `cmake` with a pointer to this option.
- `DEFAULT_KAD_MEM` is defined for the library and, through `Kadath::kadath` / `CMakeExec.cmake`, for every code
  built against it: `include/memory.hpp` then uses plain `new` / `delete` instead of its memory pools, so several
  threads can interpolate with copies of an exporter. Do not define it by hand: the library and the codes must
  agree. The pools make the solvers much faster, so build the solvers from a separate, normal library.
- Codes configured against it get `Kadath_EXPORTER_ONLY` set and are built without MPI. A solver cannot be built
  against it: it stops at compile time (the solvers include `mpi.h`, which the exporter-only build does not
  provide), and would not link (no `System_of_eqs::do_newton`).

# 5. Compilation - Script

To compile the FUKA library using the automated script, one can go to
`$HOME_KADATH/build_release` and run the shell script using

`. compile`

<b>
For GRHayL support, run it as `. compile -DGRHAYL_EOS=ON`. The solvers' `compile` scripts
(links to this one) pass no such option and take it from the library build.
</b>

So long as the previous steps have been done properly, compilation should
be successful and the static library will be located in
`$HOME_KADATH/lib/libkadath.a`

Arguments given to the script are passed on to `cmake`, e.g. `. compile -DKADATH_EXPORTER_ONLY=ON`.

# 6. Compilation - Manually

- From `$HOME_KADATH/build_release` or `$HOME_KADATH/build_debug`, create
a build directory where all of the temporary `cmake` and `make` files can
be stored.
- Invoke `cmake (options) ..` where options consist of:
    - `-DCMAKE_BUILD_TYPE = Release/Debug`
        Specifies the build type
    - `-DMPI_CXX_COMPILER=mpicxx`
        Path to the MPI C++ wrapper (when not automatically detected by cmake)
    - `-DGRHAYL_EOS=OFF`
        Set to `ON` to enable `GRHayLEOS` support
    - `-DMUMPS=OFF`
        Build without MUMPS even if `MUMPS_ROOT` is set (dense ScaLAPACK Newton solve only)
    - `-DKADATH_EXPORTER_ONLY=ON`
        Library for exporters and readers only, see [Exporter-only library](#exporter-only)
-  Once cmake has been successfully invoked, use `make -j $KAD_NUMC` or specify
the number of parallel tasks manually to start the compilation.

# 7. Compilation - Initial Data

The latest solvers can be found in the
`$HOME_KADATH/codes/FUKA` base directory. As discussed in the
Organization section of `codes/FUKA/README.md`, all of the initial data solvers have
a similar structure.

To compile an initial data solver once the FUKA library has been
successfully compiled, enter the base directory for the solver, e.g.
`$HOME_KADATH/codes/FUKA/BH` and execute the `compile` script.

Alternatively, one can follow the instructions for manual compilation as
discussed previously. The solvers take `GRHAYL_EOS` and the dependencies from the library
build, so these options need not be repeated (a value that contradicts the library stops `cmake`).

After successful compilation, the binary files can be found in

`<basedir>/bin/Release`

The unit tests in `codes/tests/fuka_solvers` (layouts and solution snapshots of the refinement) and
`codes/tests/newton_sparse` (sparse Newton solvers, see its README) are built the same way, with their
`compile` scripts.

# 8. Compilation - PythonTools

Within `$HOME_KADATH/codes/PythonTools` one can build the Python
libraries that allow for analyzing FUKA initial data solutions within
Python.  Furthermore, a set of Python utilities are available to quickly
enable plotting 1D and 2D plots.

So long as the dependencies are met, compilation is can be done by using
the `compile` script or by manually compilation as discussed previously.

<b>

Note: The handling of Python and Boost libraries utilizes cmake's
built-in find capabilities to find Python and Boost libraries along with
the compiled Boost modules. If you have Boost libraries installed
correctly, but cmake does not find them, you can set the environment
variable `BOOST_ROOT` to the base directory where Boost has been
installed to.

</b>