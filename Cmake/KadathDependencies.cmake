# Finds every dependency of the Kadath library and the FUKA codes once, wraps each one in an imported target and
# collects them in Kadath::deps in the order they must appear on the link line.
#
# Used by the library build (Cmake/KadathLibrary.cmake) and, through lib/cmake/Kadath/KadathConfig.cmake, by every
# code built against the library, so the library and the executables always use the same dependencies and the same
# compile definitions (KADATH_USE_MUMPS, WITH_GRHAYL_EOS, DEFAULT_KAD_MEM).
#
# Options / cache variables
#   MUMPS                  ON   use MUMPS when MUMPS_ROOT points at an installation
#   GRHAYL_EOS             OFF  use the GRHayL EOS library (GRHAYL_ROOT or GRHAYLDIR)
#   KADATH_EXPORTER_ONLY   OFF  library for exporters and readers only (e.g. evolution codes importing FUKA data):
#                               no Newton solver, so no MPI, ScaLAPACK/BLACS, MKL, MUMPS or orderings (the only
#                               library without MPI; the default library is parallel); needs only
#                               Boost headers, GSL, FFTW3 and LAPACK. Defines DEFAULT_KAD_MEM (plain new/delete
#                               instead of the memory pools of include/memory.hpp, so several threads can
#                               interpolate) for the library and every code built against it, and skips the FFTW
#                               link check.
#   KADATH_LINALG          MKL when MKLROOT (or MKL_DIR) is set and MKL's CMake package (MKLConfig.cmake, oneMKL
#                          2021.3 or newer) exists, SCALAPACK otherwise
#   KADATH_MKL_THREADING   gnu_thread with MUMPS (a threaded MUMPS pulls in libmkl_gnu_thread and MKL allows only
#                          one threading layer per process), sequential otherwise
#   KADATH_MKL_MPI         intelmpi / openmpi / mpich, from the MPI library found
#   KADATH_FORTRAN_RUNTIME Fortran runtime libraries linked after a static MUMPS: by default the implicit libraries
#                          of the Fortran compiler (CMake's Fortran detection; FC selects it), gfortran if there is
#                          none; empty for a shared MUMPS, whose libraries carry their runtime
#
# Search hints: MKLROOT, FFTW_ROOT / FFTWDIR, GSL_ROOT_DIR / GSL_ROOT, MUMPS_ROOT, METIS_ROOT, PARMETIS_ROOT,
# SCOTCH_ROOT, GRHAYL_ROOT, BLA_VENDOR (non-MKL BLAS/LAPACK), CMAKE_PREFIX_PATH, pkg-config.
#
# Overrides: a variable FFTW_LIBRARIES, GSL_LIBRARIES, LAPACK_LIBRARIES, SCALAPACK_LIBRARIES or BLACS_LIBRARIES that
# is already set (e.g. in Cmake/CMakeLocal.cmake) replaces the search for that dependency; FFTW_INCLUDES /
# FFTW_INCLUDE_DIR and GSL_INCLUDE_DIR / GSL_INCLUDES give the matching include directories (searched for when not given). The
# library build records them; the codes built against it use the recorded values only.
#
# Link order of Kadath::deps:
#   MUMPS -> orderings (Scotch, ParMETIS, METIS) -> GSL (gsl, gslcblas) -> FFTW -> GRHayL
#   -> ScaLAPACK/BLACS/LAPACK/BLAS (or MKL) -> MPI -> Fortran runtime
# FFTW comes before MKL: MKL exports fftw_* wrappers of its own that return no plan for the r2r transforms Kadath
# uses. A configure-time check runs such a plan through the final link line.

if(TARGET Kadath::deps)
  return()
endif()
cmake_policy(VERSION 3.16...3.31)

find_package(PkgConfig QUIET)

option(MUMPS "Use the MUMPS sparse solver for the Newton step" ON)
option(GRHAYL_EOS "Use GRHaYL EOS library" OFF)
option(KADATH_EXPORTER_ONLY "Library for exporters and readers only (no Newton solver, MPI, ScaLAPACK or MUMPS)" OFF)
if(KADATH_EXPORTER_ONLY)
  # The exporters and readers never call the Newton solver, the only user of MPI, ScaLAPACK and MUMPS. A normal
  # variable only: the cached choice comes back when the same build directory leaves the exporter-only mode.
  set(MUMPS OFF)
endif()

# Variables written to lib/cmake/Kadath/KadathBuild-<type>.cmake so that codes built against the library reproduce
# its choices. KADATH_RECORD_CACHE: cache variables (search results, choices); KADATH_RECORD_NORMAL: plain variables.
# The options GRHAYL_EOS and KADATH_EXPORTER_ONLY are recorded separately (KADATH_BUILT_*) and checked
# by KadathConfig.cmake.
set(KADATH_RECORD_CACHE)
set(KADATH_RECORD_NORMAL)

function(_kadath_target name)
  add_library(Kadath::${name} INTERFACE IMPORTED)
endfunction()

# Overrides given before this module ran (the finders below set some of these names themselves). A code built
# against the library uses only the overrides the library build recorded: one added to CMakeLocal.cmake later would
# give the code other libraries than the library.
foreach(dep FFTW GSL LAPACK SCALAPACK BLACS)
  if(NOT DEFINED KADATH_OVERRIDE_${dep} AND DEFINED ${dep}_LIBRARIES AND NOT "${${dep}_LIBRARIES}" STREQUAL "")
    if(KADATH_FROM_CONFIG)
      message(WARNING "Kadath: ${dep}_LIBRARIES is set but the Kadath library was built without it; it is ignored. "
                      "Rebuild the library ($HOME_KADATH/build_release/compile) to use it.")
    else()
      set(KADATH_OVERRIDE_${dep} "${${dep}_LIBRARIES}")
    endif()
  endif()
  if(DEFINED KADATH_OVERRIDE_${dep})
    message(STATUS "Kadath: ${dep} from ${dep}_LIBRARIES (CMakeLocal.cmake): ${KADATH_OVERRIDE_${dep}}")
    list(APPEND KADATH_RECORD_NORMAL KADATH_OVERRIDE_${dep})
  endif()
endforeach()
if(NOT DEFINED KADATH_OVERRIDE_FFTW_INCLUDE)
  if(DEFINED FFTW_INCLUDES)
    set(KADATH_OVERRIDE_FFTW_INCLUDE "${FFTW_INCLUDES}")
  elseif(DEFINED FFTW_INCLUDE_DIR AND NOT DEFINED CACHE{FFTW_INCLUDE_DIR})
    set(KADATH_OVERRIDE_FFTW_INCLUDE "${FFTW_INCLUDE_DIR}")
  endif()
endif()
if(DEFINED KADATH_OVERRIDE_FFTW_INCLUDE)
  list(APPEND KADATH_RECORD_NORMAL KADATH_OVERRIDE_FFTW_INCLUDE)
endif()

# Kadath headers --------------------------------------------------------------------------------------------------
_kadath_target(headers)
set_target_properties(Kadath::headers PROPERTIES
  INTERFACE_INCLUDE_DIRECTORIES "$ENV{HOME_KADATH}/include;$ENV{HOME_KADATH}/include/Kadath_point_h;$ENV{HOME_KADATH}/src/Array"
  INTERFACE_COMPILE_FEATURES cxx_std_17)
if(KADATH_EXPORTER_ONLY)
  # include/memory.hpp: the library and every code that includes it must agree on the allocator
  set_property(TARGET Kadath::headers PROPERTY INTERFACE_COMPILE_DEFINITIONS DEFAULT_KAD_MEM)
endif()

# MPI -------------------------------------------------------------------------------------------------------------
if(NOT KADATH_EXPORTER_ONLY)
  find_package(MPI REQUIRED COMPONENTS CXX)
  list(APPEND KADATH_RECORD_CACHE MPI_CXX_COMPILER)
endif()

# Boost (property trees of the configurator, header only) ----------------------------------------------------------
find_package(Boost REQUIRED)
if(TARGET Boost::headers)
  set(_boost_target Boost::headers)
else()
  set(_boost_target Boost::boost)
endif()
list(APPEND KADATH_RECORD_CACHE Boost_DIR Boost_INCLUDE_DIR)

# GSL --------------------------------------------------------------------------------------------------------------
_kadath_target(gsl)
if(NOT GSL_ROOT_DIR AND DEFINED ENV{GSL_ROOT})
  set(GSL_ROOT_DIR "$ENV{GSL_ROOT}")
endif()
if(DEFINED KADATH_OVERRIDE_GSL)
  set_property(TARGET Kadath::gsl PROPERTY INTERFACE_LINK_LIBRARIES "${KADATH_OVERRIDE_GSL}")
  # The library sources include gsl/ headers: search for them next to the given libraries and the usual hints.
  # GSL_INCLUDES is accepted as well (older site files, like FFTW_INCLUDES).
  if(NOT GSL_INCLUDE_DIR AND DEFINED GSL_INCLUDES)
    set(GSL_INCLUDE_DIR "${GSL_INCLUDES}")
  endif()
  set(_gsl_hints "${GSL_ROOT_DIR}")
  foreach(_lib IN LISTS KADATH_OVERRIDE_GSL)
    if(IS_ABSOLUTE "${_lib}")
      get_filename_component(_lib_dir "${_lib}" DIRECTORY)
      list(APPEND _gsl_hints "${_lib_dir}/..")
    elseif(_lib MATCHES "^-L(.+)$")
      list(APPEND _gsl_hints "${CMAKE_MATCH_1}/..")
    endif()
  endforeach()
  find_path(GSL_INCLUDE_DIR gsl/gsl_math.h HINTS ${_gsl_hints} PATH_SUFFIXES include)
  if(GSL_INCLUDE_DIR)
    set_property(TARGET Kadath::gsl PROPERTY INTERFACE_INCLUDE_DIRECTORIES "${GSL_INCLUDE_DIR}")
    list(APPEND KADATH_RECORD_CACHE GSL_INCLUDE_DIR)
  else()
    message(WARNING "Kadath: gsl/gsl_math.h not found for GSL_LIBRARIES; set GSL_INCLUDE_DIR in CMakeLocal.cmake "
                    "unless the compiler finds the GSL headers itself")
  endif()
else()
  find_package(GSL REQUIRED)
  # gslcblas stays right after gsl, as on the previous link lines, so GSL keeps its own CBLAS
  set_target_properties(Kadath::gsl PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES "${GSL_INCLUDE_DIRS}"
    INTERFACE_LINK_LIBRARIES "${GSL_LIBRARY};${GSL_CBLAS_LIBRARY}")
  list(APPEND KADATH_RECORD_CACHE GSL_INCLUDE_DIR GSL_LIBRARY GSL_CBLAS_LIBRARY)
endif()

# FFTW (double precision only: Kadath calls fftw_*) ---------------------------------------------------------------
_kadath_target(fftw)
if(DEFINED KADATH_OVERRIDE_FFTW)
  set_property(TARGET Kadath::fftw PROPERTY INTERFACE_LINK_LIBRARIES "${KADATH_OVERRIDE_FFTW}")
  if(DEFINED KADATH_OVERRIDE_FFTW_INCLUDE)
    set_property(TARGET Kadath::fftw PROPERTY INTERFACE_INCLUDE_DIRECTORIES "${KADATH_OVERRIDE_FFTW_INCLUDE}")
  endif()
else()
  set(_fftw_root "")
  foreach(hint FFTW_ROOT FFTWDIR FFTW_DIR)
    if(NOT _fftw_root AND DEFINED ${hint})
      set(_fftw_root "${${hint}}")
    elseif(NOT _fftw_root AND DEFINED ENV{${hint}})
      set(_fftw_root "$ENV{${hint}}")
    endif()
  endforeach()
  if(_fftw_root)
    find_library(FFTW_LIBRARY NAMES fftw3 PATHS "${_fftw_root}" PATH_SUFFIXES lib lib64 NO_DEFAULT_PATH)
    find_path(FFTW_INCLUDE_DIR NAMES fftw3.h PATHS "${_fftw_root}" PATH_SUFFIXES include NO_DEFAULT_PATH)
  else()
    if(PKG_CONFIG_FOUND)
      pkg_check_modules(PC_FFTW3 QUIET fftw3)
    endif()
    find_library(FFTW_LIBRARY NAMES fftw3 HINTS ${PC_FFTW3_LIBRARY_DIRS})
    find_path(FFTW_INCLUDE_DIR NAMES fftw3.h HINTS ${PC_FFTW3_INCLUDE_DIRS})
  endif()
  if(NOT FFTW_LIBRARY OR NOT FFTW_INCLUDE_DIR)
    message(FATAL_ERROR "Kadath: FFTW3 (libfftw3, fftw3.h) not found; set FFTW_ROOT")
  endif()
  set_target_properties(Kadath::fftw PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES "${FFTW_INCLUDE_DIR}"
    INTERFACE_LINK_LIBRARIES "${FFTW_LIBRARY}")
  list(APPEND KADATH_RECORD_CACHE FFTW_LIBRARY FFTW_INCLUDE_DIR)
endif()

# Linear algebra ---------------------------------------------------------------------------------------------------
_kadath_target(linalg)
set(_mkl_hints "$ENV{MKLROOT}/lib/cmake/mkl" "$ENV{MKLROOT}/lib/intel64/cmake/mkl")
if(NOT DEFINED KADATH_LINALG)
  set(_linalg_default SCALAPACK)
  if(MKL_DIR)
    set(_linalg_default MKL)
  elseif(DEFINED ENV{MKLROOT})
    # MKL is found through its CMake package, which older MKL releases (before oneMKL 2021.3) do not ship
    foreach(_dir IN LISTS _mkl_hints)
      if(EXISTS "${_dir}/MKLConfig.cmake")
        set(_linalg_default MKL)
      endif()
    endforeach()
    if(_linalg_default STREQUAL "SCALAPACK" AND NOT KADATH_EXPORTER_ONLY)
      message(STATUS "Kadath: MKLROOT is set but has no MKLConfig.cmake (oneMKL 2021.3 or newer); using "
                     "KADATH_LINALG=SCALAPACK (or set SCALAPACK_LIBRARIES in CMakeLocal.cmake)")
    endif()
  endif()
endif()
set(KADATH_LINALG "${_linalg_default}" CACHE STRING "Linear algebra: MKL or SCALAPACK (with LAPACK/BLAS)")
set_property(CACHE KADATH_LINALG PROPERTY STRINGS MKL SCALAPACK)

set(_mumps_wanted OFF)
if(MUMPS AND (KADATH_FROM_CONFIG OR NOT "$ENV{MUMPS_ROOT}" STREQUAL ""))
  set(_mumps_wanted ON)
endif()

# LAPACK/BLAS from LAPACK_LIBRARIES or FindLAPACK (BLA_VENDOR); the codes reuse exactly this list.
macro(_kadath_append_lapack)
  if(DEFINED KADATH_OVERRIDE_LAPACK)
    list(APPEND _linalg_libs "${KADATH_OVERRIDE_LAPACK}")
  else()
    find_package(LAPACK REQUIRED)
    list(APPEND _linalg_libs ${LAPACK_LIBRARIES})
    set(KADATH_OVERRIDE_LAPACK "${LAPACK_LIBRARIES}")
    list(APPEND KADATH_RECORD_NORMAL KADATH_OVERRIDE_LAPACK)
  endif()
endmacro()

set(_linalg_libs)
if(KADATH_EXPORTER_ONLY)
  # Only Matrice (LU solves and eigenvalues of the 1D spectral operators) calls LAPACK.
  foreach(dep SCALAPACK BLACS)
    if(DEFINED KADATH_OVERRIDE_${dep})
      message(STATUS "Kadath: exporter-only build, ${dep}_LIBRARIES is not used")
    endif()
  endforeach()
  _kadath_append_lapack()
  string(REPLACE ";" " " _linalg_desc "LAPACK ${_linalg_libs}")
elseif(DEFINED KADATH_OVERRIDE_SCALAPACK)
  # Explicit link lines from CMakeLocal.cmake, in the order the old build used them.
  foreach(dep LAPACK SCALAPACK BLACS)
    if(DEFINED KADATH_OVERRIDE_${dep})
      set(_lib "${KADATH_OVERRIDE_${dep}}")
      if(dep STREQUAL "SCALAPACK" AND _mumps_wanted AND _lib MATCHES "mkl_sequential")
        string(REPLACE "-lmkl_sequential" "-lmkl_gnu_thread" _lib "${_lib}")
        message(STATUS "Kadath: MUMPS: switched MKL threading layer to mkl_gnu_thread (run with OMP_NUM_THREADS=1)")
      endif()
      list(APPEND _linalg_libs "${_lib}")
    endif()
  endforeach()
  set(_linalg_desc "CMakeLocal.cmake")
elseif(KADATH_LINALG STREQUAL "MKL")
  if(_mumps_wanted)
    set(_thr_default gnu_thread)
  else()
    set(_thr_default sequential)
  endif()
  set(KADATH_MKL_THREADING "${_thr_default}" CACHE STRING "MKL threading layer (sequential, gnu_thread, intel_thread)")
  if(NOT DEFINED KADATH_MKL_MPI)
    # The MPI flavour from the macros of mpi.h (Intel MPI also defines MPICH_VERSION, so it is tested first).
    include(CheckCXXSymbolExists)
    set(CMAKE_REQUIRED_LIBRARIES MPI::MPI_CXX)
    set(CMAKE_REQUIRED_QUIET ON)
    check_cxx_symbol_exists(I_MPI_VERSION mpi.h KADATH_MPI_IS_INTEL)
    check_cxx_symbol_exists(OMPI_MAJOR_VERSION mpi.h KADATH_MPI_IS_OPENMPI)
    check_cxx_symbol_exists(MPICH_VERSION mpi.h KADATH_MPI_IS_MPICH)
    unset(CMAKE_REQUIRED_LIBRARIES)
    unset(CMAKE_REQUIRED_QUIET)
    if(KADATH_MPI_IS_INTEL)
      set(_mkl_mpi intelmpi)
    elseif(KADATH_MPI_IS_OPENMPI)
      set(_mkl_mpi openmpi)
    elseif(KADATH_MPI_IS_MPICH)
      set(_mkl_mpi mpich)
    else()
      message(WARNING "Kadath: unknown MPI flavour, using the Intel MPI BLACS of MKL (set -DKADATH_MKL_MPI=...)")
      set(_mkl_mpi intelmpi)
    endif()
    set(KADATH_MKL_MPI "${_mkl_mpi}" CACHE STRING "MPI flavour of the MKL BLACS library (intelmpi, openmpi, mpich)")
  endif()
  set(MKL_ARCH intel64)
  set(MKL_LINK dynamic)
  set(MKL_INTERFACE lp64)
  set(MKL_THREADING "${KADATH_MKL_THREADING}")
  set(MKL_MPI "${KADATH_MKL_MPI}")
  set(ENABLE_SCALAPACK ON)
  set(ENABLE_BLACS ON)
  find_package(MKL CONFIG QUIET HINTS ${_mkl_hints})
  if(NOT MKL_FOUND)
    message(FATAL_ERROR "Kadath: KADATH_LINALG=MKL needs MKL's CMake package (MKLConfig.cmake, shipped with oneMKL "
                        "2021.3 or newer; set MKL_DIR to its directory). With an older MKL, use "
                        "-DKADATH_LINALG=SCALAPACK or set SCALAPACK_LIBRARIES in Cmake/CMakeLocal.cmake.")
  endif()
  list(APPEND _linalg_libs MKL::MKL)
  set(_linalg_desc "MKL (${MKL_THREADING}, ${MKL_MPI}) from ${MKL_DIR}")
  list(APPEND KADATH_RECORD_CACHE MKL_DIR KADATH_MKL_THREADING KADATH_MKL_MPI)
else()
  find_package(scalapack CONFIG QUIET)
  if(TARGET scalapack)
    list(APPEND _linalg_libs scalapack)
    list(APPEND KADATH_RECORD_CACHE scalapack_DIR)
  else()
    if(PKG_CONFIG_FOUND)
      pkg_search_module(PC_SCALAPACK QUIET scalapack scalapack-openmpi scalapack-mpich)
    endif()
    find_library(SCALAPACK_LIBRARY NAMES scalapack scalapack-openmpi scalapack-mpich HINTS ${PC_SCALAPACK_LIBRARY_DIRS})
    if(NOT SCALAPACK_LIBRARY)
      message(FATAL_ERROR "Kadath: ScaLAPACK not found; add its prefix to CMAKE_PREFIX_PATH, use MKL "
                          "(-DKADATH_LINALG=MKL with MKLROOT set) or set SCALAPACK_LIBRARIES in CMakeLocal.cmake")
    endif()
    list(APPEND _linalg_libs "${SCALAPACK_LIBRARY}")
    list(APPEND KADATH_RECORD_CACHE SCALAPACK_LIBRARY)
  endif()
  if(DEFINED KADATH_OVERRIDE_BLACS)
    list(APPEND _linalg_libs "${KADATH_OVERRIDE_BLACS}")
  endif()
  _kadath_append_lapack()
  string(REPLACE ";" " " _linalg_desc "${_linalg_libs}")
endif()
set_property(TARGET Kadath::linalg PROPERTY INTERFACE_LINK_LIBRARIES "${_linalg_libs}")
list(APPEND KADATH_RECORD_CACHE KADATH_LINALG BLA_VENDOR)

# MUMPS ------------------------------------------------------------------------------------------------------------
_kadath_target(mumps)
set(KADATH_USE_MUMPS OFF)
if(_mumps_wanted)
  set(_mumps_root "$ENV{MUMPS_ROOT}")
  find_path(MUMPS_INCLUDE_DIR dmumps_c.h PATHS "${_mumps_root}/include" NO_DEFAULT_PATH)
  find_library(DMUMPS_LIBRARY dmumps PATHS "${_mumps_root}/lib" "${_mumps_root}/lib64" NO_DEFAULT_PATH)
  find_library(MUMPS_COMMON_LIBRARY mumps_common PATHS "${_mumps_root}/lib" "${_mumps_root}/lib64" NO_DEFAULT_PATH)
  find_library(MUMPS_PORD_LIBRARY pord PATHS "${_mumps_root}/lib" "${_mumps_root}/lib64" NO_DEFAULT_PATH)
  if(NOT MUMPS_INCLUDE_DIR OR NOT DMUMPS_LIBRARY OR NOT MUMPS_COMMON_LIBRARY)
    message(FATAL_ERROR "MUMPS: MUMPS_ROOT=${_mumps_root} does not contain dmumps_c.h / libdmumps / libmumps_common "
                        "(configure with -DMUMPS=OFF to build without MUMPS)")
  endif()
  set(_mumps_libs "${DMUMPS_LIBRARY}" "${MUMPS_COMMON_LIBRARY}")
  if(MUMPS_PORD_LIBRARY)
    list(APPEND _mumps_libs "${MUMPS_PORD_LIBRARY}")
  endif()
  # Orderings MUMPS may be built with, each optional, in link order. A shared MUMPS names them itself; a static
  # one needs them on the link line.
  set(_orderings SCOTCH:PTESMUMPS:ptesmumps SCOTCH:ESMUMPS:esmumps SCOTCH:PTSCOTCH:ptscotch SCOTCH:SCOTCH:scotch
                 SCOTCH:PTSCOTCHERR:ptscotcherr SCOTCH:SCOTCHERR:scotcherr PARMETIS:PARMETIS:parmetis
                 METIS:METIS:metis)
  foreach(_entry IN LISTS _orderings)
    string(REPLACE ":" ";" _entry "${_entry}")
    list(GET _entry 0 _root)
    list(GET _entry 1 _var)
    list(GET _entry 2 _name)
    if(NOT "$ENV{${_root}_ROOT}" STREQUAL "" AND NOT ${_var}_LIBRARY)
      find_library(${_var}_LIBRARY ${_name}
                   PATHS "$ENV{${_root}_ROOT}/lib" "$ENV{${_root}_ROOT}/lib64" NO_DEFAULT_PATH)
    endif()
    if(${_var}_LIBRARY)
      list(APPEND _mumps_libs "${${_var}_LIBRARY}")
    endif()
    list(APPEND KADATH_RECORD_CACHE ${_var}_LIBRARY)
  endforeach()

  # Fortran runtime (and MPI Fortran bindings) of a static MUMPS, from the Fortran compiler that is assumed to have
  # built it; a shared MUMPS carries them as dependencies of its own.
  if(NOT DEFINED KADATH_FORTRAN_RUNTIME)
    set(_fortran_runtime "")
    if(NOT DMUMPS_LIBRARY MATCHES "${CMAKE_SHARED_LIBRARY_SUFFIX}(\\.[0-9.]+)?$")
      include(CheckLanguage)
      check_language(Fortran)
      if(CMAKE_Fortran_COMPILER)
        enable_language(Fortran)
        find_package(MPI QUIET COMPONENTS Fortran)
        list(APPEND _fortran_runtime ${MPI_Fortran_LIBRARIES})
        foreach(_lib IN LISTS CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES)
          if(NOT _lib IN_LIST CMAKE_CXX_IMPLICIT_LINK_LIBRARIES AND NOT _lib IN_LIST _fortran_runtime)
            find_library(KADATH_FORTRAN_${_lib}_LIBRARY ${_lib}
                         HINTS ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES} NO_DEFAULT_PATH)
            if(KADATH_FORTRAN_${_lib}_LIBRARY)
              list(APPEND _fortran_runtime "${KADATH_FORTRAN_${_lib}_LIBRARY}")
            else()
              list(APPEND _fortran_runtime "${_lib}")
            endif()
          endif()
        endforeach()
      else()
        message(WARNING "Kadath: static MUMPS but no Fortran compiler found (set FC); linking the gfortran runtime. "
                        "Set KADATH_FORTRAN_RUNTIME for a MUMPS built by another Fortran compiler.")
        set(_fortran_runtime gfortran)
      endif()
    endif()
    set(KADATH_FORTRAN_RUNTIME "${_fortran_runtime}" CACHE STRING "Fortran runtime libraries of a static MUMPS")
  endif()
  set_target_properties(Kadath::mumps PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES "${MUMPS_INCLUDE_DIR}"
    INTERFACE_COMPILE_DEFINITIONS KADATH_USE_MUMPS
    INTERFACE_LINK_LIBRARIES "${_mumps_libs}")
  set(KADATH_USE_MUMPS ON)
  list(APPEND KADATH_RECORD_CACHE MUMPS_INCLUDE_DIR DMUMPS_LIBRARY MUMPS_COMMON_LIBRARY MUMPS_PORD_LIBRARY
       KADATH_FORTRAN_RUNTIME)
elseif(MUMPS)
  message(STATUS "MUMPS: MUMPS_ROOT not set, building with the dense ScaLAPACK Newton solver only")
endif()
list(APPEND KADATH_RECORD_NORMAL KADATH_USE_MUMPS)

# GRHayL -----------------------------------------------------------------------------------------------------------
_kadath_target(grhayl)
if(GRHAYL_EOS)
  set(_ghl_root "")
  if(GRHAYL_ROOT)
    set(_ghl_root "${GRHAYL_ROOT}")
  elseif(DEFINED ENV{GRHAYL_ROOT})
    set(_ghl_root "$ENV{GRHAYL_ROOT}")
  elseif(DEFINED ENV{GRHAYLDIR})
    set(_ghl_root "$ENV{GRHAYLDIR}")
  endif()
  find_library(GRHAYL_LIBRARY NAMES ghl HINTS "${_ghl_root}" PATH_SUFFIXES lib lib64)
  find_path(GRHAYL_INCLUDE_DIR NAMES ghl HINTS "${_ghl_root}/include" PATH_SUFFIXES ghl)
  if(NOT GRHAYL_LIBRARY OR NOT GRHAYL_INCLUDE_DIR)
    message(FATAL_ERROR "Kadath: GRHayL (libghl, ghl.h) not found; set GRHAYL_ROOT")
  endif()
  set_target_properties(Kadath::grhayl PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES "${GRHAYL_INCLUDE_DIR}"
    INTERFACE_COMPILE_DEFINITIONS WITH_GRHAYL_EOS
    INTERFACE_LINK_LIBRARIES "${GRHAYL_LIBRARY}")
  list(APPEND KADATH_RECORD_CACHE GRHAYL_LIBRARY GRHAYL_INCLUDE_DIR)
endif()

# Aggregate, in link order -----------------------------------------------------------------------------------------
_kadath_target(deps)
set(_deps Kadath::headers ${_boost_target} Kadath::mumps Kadath::gsl Kadath::fftw Kadath::grhayl Kadath::linalg)
if(NOT KADATH_EXPORTER_ONLY)
  list(APPEND _deps MPI::MPI_CXX)
endif()
if(KADATH_USE_MUMPS)
  list(APPEND _deps ${KADATH_FORTRAN_RUNTIME})
endif()
set_property(TARGET Kadath::deps PROPERTY INTERFACE_LINK_LIBRARIES "${_deps}")

# Check: the fftw_* symbols on this link line implement the r2r transforms Kadath uses ------------------------------
if(NOT CMAKE_CROSSCOMPILING AND NOT KADATH_SKIP_FFTW_CHECK AND NOT KADATH_EXPORTER_ONLY)
  set(_chk_dir "${CMAKE_BINARY_DIR}/kadath_fftw_check")
  file(WRITE "${_chk_dir}/fftw_check.cpp" [=[
#include <fftw3.h>
#include <cstdio>
int main() {
  int const sizes[] = {8, 25};
  fftw_r2r_kind const kinds[] = {FFTW_R2HC, FFTW_HC2R};
  for (int n : sizes)
    for (fftw_r2r_kind k : kinds) {
      double* b = fftw_alloc_real(n);
      fftw_plan p = fftw_plan_r2r_1d(n, b, b, k, FFTW_ESTIMATE);
      if (p == nullptr) {
        std::printf("fftw_plan_r2r_1d(n = %d, kind = %d) returned no plan\n", n, int(k));
        return 1;
      }
      fftw_destroy_plan(p);
      fftw_free(b);
    }
  return 0;
}
]=])
  try_run(_chk_run _chk_compile "${_chk_dir}" "${_chk_dir}/fftw_check.cpp"
          CMAKE_FLAGS "-DCMAKE_CXX_STANDARD=17"
          LINK_LIBRARIES Kadath::deps
          COMPILE_OUTPUT_VARIABLE _chk_compile_out
          RUN_OUTPUT_VARIABLE _chk_run_out)
  if(NOT _chk_compile)
    message(FATAL_ERROR "Kadath: could not build an FFTW test program against the dependencies:\n${_chk_compile_out}")
  endif()
  if(NOT _chk_run EQUAL 0)
    message(FATAL_ERROR "Kadath: ${_chk_run_out}The fftw_* symbols on the link line do not come from FFTW3 (e.g. they "
                        "come from MKL's FFTW3 interface). Point FFTW_ROOT at an FFTW3 installation, or fix "
                        "FFTW_LIBRARIES in Cmake/CMakeLocal.cmake. (-DKADATH_SKIP_FFTW_CHECK=ON skips this check.)")
  endif()
endif()

# Summary ----------------------------------------------------------------------------------------------------------
get_target_property(_s_fftw Kadath::fftw INTERFACE_LINK_LIBRARIES)
get_target_property(_s_gsl Kadath::gsl INTERFACE_LINK_LIBRARIES)
if(KADATH_EXPORTER_ONLY)
  message(STATUS "Kadath dependencies (exporter-only library, DEFAULT_KAD_MEM, no Newton solver):")
else()
  message(STATUS "Kadath dependencies:")
endif()
if(NOT KADATH_EXPORTER_ONLY)
  message(STATUS "  MPI:       ${MPI_CXX_COMPILER} ${MPI_CXX_LIBRARY_VERSION_STRING}")
endif()
message(STATUS "  FFTW:      ${_s_fftw}")
message(STATUS "  GSL:       ${_s_gsl}")
message(STATUS "  Linalg:    ${_linalg_desc}")
if(KADATH_USE_MUMPS)
  message(STATUS "  MUMPS:     ${_mumps_libs}")
  if(KADATH_FORTRAN_RUNTIME)
    message(STATUS "  Fortran:   ${KADATH_FORTRAN_RUNTIME}")
  else()
    message(STATUS "  Fortran:   from the shared MUMPS libraries")
  endif()
else()
  message(STATUS "  MUMPS:     off")
endif()
if(GRHAYL_EOS)
  message(STATUS "  GRHayL:    ${GRHAYL_LIBRARY}")
endif()
