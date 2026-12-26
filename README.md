\mainpage FUKA Reference
# Frankfurt University/Kadath Initial Data branch
#### Author(s)    : L. Jens Papenfort, Samuel D. Tootle, Philippe Grandclément

## Overview
Included are the Frankfurt initial data solvers and utilities based on the Kadath
  spectral solver library.  The original solvers written by the aforementioned authors
  (hereafter denoted as FUKAv1) were removed after v2.2; they can be found in `codes/FUKAv1_Solvers`
  of the `v2.2` release (`git checkout v2.2`).

  The FUKA solvers can be found in `./codes/FUKA` (BH, NS, NS_DIFFROT, NS_isotropic, BBH, BNS, BNS_headon, BHNS;
  see the [FUKA README](codes/FUKA/README.md)).
	The latest FUKA solvers includes support for polytropic equations of state as well as tabulated EOS
  in the standard LORENE format.  Examples and additional details can be found in the [eos](https://github.com/FUKA-ID/fuka/tree/fuka/eos/) directory.

  As of FUKAv2.3, FUKA now supports *stellar collapse* format equations of state using the `GRHayLEOS` library.
  The `GRHayL` can be found [here](https://github.com/GRHayL/GRHayL) and needs to be installed separately before
  compiling the Kadath library and, after, the FUKA codes.

## FUKA v3.0 Notes:
Release 3.0 is a clean break from v2.4: headers moved, types and functions were renamed and the converged solutions
have new names. Read the upgrade list in the [release notes](RELEASE_NOTES.MD) before updating.
1. Sparse Newton solvers. When FUKA is built with [MUMPS](https://mumps-solver.org) (optional, see
   [installation](installation.md)), every Newton step uses a sparse Jacobian and, by default,
   Newton-Krylov (GMRES preconditioned by MUMPS factors) instead of the dense ScaLAPACK solve.
    * Memory no longer grows with the square of the number of unknowns: the default BBH and BNS
      cases run on 2 nodes instead of 10, 3-6 times faster, with the same solutions.
    * `KADATH_LINSOLVE=krylov|mumps|scalapack` chooses the solver at run time (default `krylov`
      with MUMPS, `scalapack` without); the choice changes nothing else in a run.
    * The Jacobian assembly is faster for all solvers (also with ScaLAPACK), and the peak memory per rank, per node
      and in total is printed after every Newton step, which helps to size runs.
2. Adaptive refinement (`refine on` in `sequence_controls`; every solver except NS_isotropic): the converged
   solution is refined from its own spectral tails and sampled constraints, domain by domain (higher orders,
   split shells, added outer shells), and each pass is kept only if it clearly improves the
   constraints. Binary runs start from their companions' refined grids and print a memory
   estimate before the first binary solve. See the Refinement section of the
   [FUKA README](codes/FUKA/README.md).
3. Every code uses the solvers in `include/FUKA_Solvers`; the legacy solvers in `include/Solvers` are removed.
4. Converged solutions are named `...s<nshells>.r<res>` (isolated objects) and `...q<q>.r<res>` (binaries;
   `...q<q>.o<ecc_omega>.a<adot>.r<res>` after the eccentricity reduction, which is always solved); solutions of v2.x are
   not found by name and are solved again once.
   Without a given `ecc_omega` and `adot`, the eccentricity reduction uses a 3.5PN orbit with spins, matched to the ADM
   angular momentum of the quasi-equilibrium solution.
5. Errors end a code with one `Error: ...` line and `EXIT_FAILURE` on every rank.
6. A star above 0.99 of the maximum TOV mass is set up below that mass and raised to its target in the last stage;
   its final resolution is at least 11.
7. Exporters and readers: build the library with `-DKADATH_EXPORTER_ONLY=ON` (no MPI, ScaLAPACK or MUMPS; defines
   `DEFAULT_KAD_MEM` for every code built against it) instead of defining `DEFAULT_KAD_MEM` by hand. The binary
   exporters put the evolution origin at the centre of mass.
8. `Cmake/CMakeLocal.cmake` is no longer tracked: copy `Cmake/CMakeLocal.cmake.example`. The sequential library
   (`-DPAR_VERSION=OFF`) is removed.
9. Codes built against FUKA can test `FUKA_VERSION_MAJOR`, `FUKA_VERSION_MINOR` and `FUKA_VERSION_PATCH`
   (`#if defined(FUKA_VERSION_MAJOR) && FUKA_VERSION_MAJOR >= 3`).
10. Implementation references: [Newton solvers](include/Linear_solvers/newton_solvers_theory.md),
   [grid layout](include/FUKA_Solvers/utilities/grid_layout_theory.md),
   [adaptive refinement](include/FUKA_Solvers/utilities/refinement_theory.md) and
   [PN orbit of the eccentricity reduction](include/FUKA_Solvers/utilities/pn_orbit_theory.md).

## FUKAv2.4 Notes:
1. The solution INFO file for new solutions now contains a `metadata`
   section which includes
    * build date
    * FUKA version
    * GIT information
2. `metadata` will take the place of the temporary fix, `new_initial_data` control.
    * `fuka_version` is now used to distinguish initial data generations.
      The other parameters are just for information and debugging.
    * `new_initial_data` can still be used to distinguish solutions from \< v2.3.  This currently only effects BNS solutions before and after v2.3, as noted below in FUKAv2.3 notes.
    * Alternatively, one can manually add metadata to their previous solutions, at a minimum:

```
metadata
{
    fuka_version v2.2.0
}
```

## FUKAv2.3 Notes:
### Refactored features
1. Many components of the Kadath library have been refactored to support copy constructor operations
    * Note: This only works with memory pools turned off, e.g. `-DDEFAULT_KAD_MEM` and should only be used
    for exporting ID solutions to an evolution framework (since v3.0: build the library with
    `-DKADATH_EXPORTER_ONLY=ON`; do not define it by hand)
2. The EOS module has been overhauled to enable easier incorporation of EOS backends, see e.g. `include/EOS/FUKA_EOS_Wrapper.hh`
3. The algorithm for computing shells around objects has been revised again enabling more accurate and efficient calculations of
highly asymmetric binaries at very close and very large separations.
4. FUKA Python readers have been refactored to use the new EOS backends.
    * New readers have been added to support new ID solutions
5. The BNS grid has been refactored to allow for external spherical shells. **Support for this new feature breaks support for old ID solutions to a degree**
    * **Old ID solutions are assumed by default**
    * **New solutions are distinguished based on the control `new_initial_data on` in the `sequence_controls` section of the INFO file.**

### New Features
* A new solver that computes solutions of isolated neutron stars in quasi-isotropic coordinates is now available, see [NS_isotropic](./codes/FUKA/NS_isotropic/)
  * This solver supports irrotational, uniform, and differential rotation models.
  * Currently differential rotation models are limited to the
  [KEH law](https://ui.adsabs.harvard.edu/link_gateway/1989MNRAS.239..153K/doi:10.1093/mnras/239.1.153)
* A new solver that computes solutions of differentially rotating neutron stars in XCTS coordinates is now available,
see [NS_DIFFROT](./codes/FUKA/NS_DIFFROT/)
* Support for temperature dependent EOS' in *stellar collapse* format is now available
  * Users must first build and install the [GRHayL](https://github.com/GRHayL/GRHayL) library before building the Kadath library and, after, the FUKA solvers.
  * At compile time for the Kadath library and FUKA solvers, `cmake` searches the environment variables `GRHAYL_ROOT` for `GRHayL` resources, so this must be set manually by users.
  * Also, `cmake` must be ran with `-DGRHAYL_EOS=ON`
* A new suite of exporters are now available for all ID solutions.  These exporters leverage the new copy constructors in Kadath
to allow for multi-threaded import by evolution frameworks.
    * Note: This only works with memory pools turned off, e.g. compiling Kadath and executables with `-DDEFAULT_KAD_MEM`
      (since v3.0: build the library with `-DKADATH_EXPORTER_ONLY=ON`; do not define it by hand)
* A new code for computing head-on initial data for two Neutron stars at rest is now available [BNS_headon](./codes/FUKA/BNS_headon/)

## FUKA Maintainer(s):

Samuel D. Tootle - tootle@itp.uni-frankfurt.de

## KADATH Maintainer:
Philippe Grandclément - philippe.grandclement@obspm.fr

License      : GPLv3+ for all other code

## REQUIRED CITATIONS:

1) L. Jens Papenfort, Samuel D. Tootle, Philippe Grandclément, Elias R. Most, Luciano Rezzolla: https://arxiv.org/abs/2103.09911

2) Philippe Grandclément, http://dx.doi.org/10.1016/j.jcp.2010.01.005

# 1. Purpose

This collection of ID solvers aims at delivering consistent initial data (ID)
solutions to the eXtended Conformal Thin-Sandwich (XCTS) formulation of
Einstein's field equations for a variety of compact object configurations.

As each solver has their own specific nuances and considerations, we have included
a README in each solver directory to provide a basis for getting started with the
respective solver.

Additionally, each initial data has a respective exporter which can be seen
in `src/Utilities/Exporters`.  These exporters allow one to compile an interface code
for an evolution framework along with the Kadath static library located in `$HOME_KADATH/lib`, in
order to export data based on input grid points.

# 2. Modifications from base Kadath

In addition to the solving routines included within `$HOME_KADATH/codes`, we also note the major overall modifications
and additions that differ from base Kadath.
1.  This branch includes memory optimizations that inspired portions of the optimization (now main) branch
2.  Modification/addition of numerical spaces for the BH, BBH, BNS, and BHNS
3.  Addition of an equation of state infrastructure utilizing Margherita standalone to handle
tabulated and polytropic EOS - see [include/EOS](https://github.com/FUKA-ID/fuka/tree/fuka/include/EOS)
4.  Addition of the Configurator framework to enable extensibility of solvers by managing controls,
stages, and key variables - see [include/Configurator](https://github.com/FUKA-ID/fuka/tree/fuka/include/Configurator)
5.  Addition of exporters for all the previously mentioned ID types - see [src/Utilities/Exporters](https://github.com/FUKA-ID/fuka/tree/fuka/src/Utilities/Exporters)

**Note: as of summer 2021, the FUKA solvers are based on the deprecated branch of Kadath.  Given the optimizations and changes made
within the FUKA branch conflict with those implemented in the `master` branch (previously the `optimized` branch), a considerable
level of effort is required to merge FUKA with the new `master` branch as well as test to see which optimizations provide better results.
Currently, there is no timeline for when this will be done.**

# 3. Public Thorns for use with the Einstein Toolkit

The following workspace includes the FUKA ID repository (including versioned branches)
as well as available thorns for use with the Einstein Toolkit in order to import FUKA ID:
https://github.com/FUKA-ID



# 4. Compiling KADATH

## Get the Sources

`git clone https://github.com/FUKA-ID/fuka.git`

## Set the following environment variables based on your setup in your ~/.bashrc file

- HOME_KADATH - e.g., export HOME_KADATH=/home/user/lib/fuka/
- KAD_CC - e.g. gcc
- KAD_CXX - e.g. g++
- KAD_NUMC - number of parallel compiling jobs CMake can run, e.g. 7

## Build Process

1. Go to build_release.
2. Create a build directory and enter it
3. Invoke `cmake (options) ..`
  - where `..` denotes the location where the CMakeList.txt file is
  - The important cmake options are the following (the value in parentheses corresponds to the default settings) :
    - `-DCMAKE_BUILD_TYPE = Release/Debug`
      - Specifies the build type which results in different compiler options being used
    - `-DMPI_CXX_COMPILER = <compiler pile>`
      - Path to the MPI C++ wrapper (when not automatically detected by cmake)
    - (optional) `-DKADATH_EXPORTER_ONLY=ON/OFF (OFF)`
      - Library for exporters and readers only (e.g. for evolution codes): no Newton solver, MPI, ScaLAPACK or
        MUMPS; defines `DEFAULT_KAD_MEM` (no memory pools, so exporters are thread-safe) for the library and every
        code built against it. ***Do not use with ID solvers!*** See [installation](installation.md).
    - (optional) `-DMUMPS=ON/OFF (ON)`
      - MUMPS is optional. Use the MUMPS sparse Newton solvers when the environment variable `MUMPS_ROOT` (and
        `METIS_ROOT`, `PARMETIS_ROOT`, `SCOTCH_ROOT`) points to a MUMPS installation. Newton-Krylov is then the
        default; `KADATH_LINSOLVE=mumps` selects the direct sparse solve and `KADATH_LINSOLVE=scalapack` the dense
        one at run time. See [installation](installation.md).
    - (optional) `-DGRHAYL_EOS=ON`
      - Enable support for stellar collapse tables using the GRHayLEOS library.
      - GRHayL must be installed separately by the user
      - The environment variables `GRHAYL_ROOT` must be set by the user to the directory GRHayL was installed to.

Example using GNU+mpi compilers:
    `cmake -DCMAKE_BUILD_TYPE=Release -DMPI_CXX_COMPILER=mpic++ -DGRHAYL_EOS=OFF ..`

The library is always built with MPI (the sequential `-DPAR_VERSION=OFF` build was removed in 3.0.0); a library for
exporters and readers only is built with `-DKADATH_EXPORTER_ONLY=ON`.

CMake 3.16 or newer is required. `cmake` finds MPI, FFTW3, GSL, Boost, MKL or ScaLAPACK/LAPACK, MUMPS and GRHayL
itself and prints what it found; on HPC systems, loading the modules (which set e.g. `MKLROOT`, `FFTW_ROOT`) is
usually enough. See [installation](installation.md) for the search hints and for fixing a dependency by hand in
`Cmake/CMakeLocal.cmake`, a copy of
[CMakeLocal.cmake.example](https://github.com/FUKA-ID/fuka/tree/fuka/Cmake/CMakeLocal.cmake.example) that git
ignores. The solvers reuse the dependencies recorded by the library build (`$HOME_KADATH/lib/cmake/Kadath`).

Once cmake has been successfully invoked, use make -j $KAD_NUMC to start the compilation.

## Compiling the library with the compile script

A script called [compile](https://github.com/FUKA-ID/fuka/tree/fuka/build_release/compile) is also provided that can be used to facilitate the installation process. So long as the above environment variables are set and the libraries are found, no additional input is necessary.
Run the compile script within the `build_release` directory using

`. compile`

in order to build the library.

## Compiling FUKA solvers
The above mentioned [compile script](https://github.com/FUKA-ID/fuka/tree/fuka/build_release/compile) has been added as a symbolic link to the solver directories in `codes/FUKA` for convenience to compile the individual solvers.

# 5. Dependencies

1. C++ compiler - gcc is recommended
    - Must support c++17 standards
    - Must support `<filesystem>`
2. Cmake
3. git
4. FFTW3
5. GSL
6. scaLAPACK
7. MPI
8. (optional, recommended) [MUMPS](https://mumps-solver.org) 5.x with METIS and ParMETIS built with 64-bit indices, for the sparse Newton solvers (see [installation](installation.md))
9. Boost
10. Boost::python (to compile [PythonTools](https://github.com/FUKA-ID/fuka/tree/fuka/codes/PythonTools/))
11. (optional) [GRHayL](https://github.com/GRHayL/GRHayL)