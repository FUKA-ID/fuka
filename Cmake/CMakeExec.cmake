# Included by the CMakeLists.txt of the FUKA solvers and tools after project().
#
# Loads the Kadath package written by the library build (lib/cmake/Kadath): the dependencies, their link order and
# the compile definitions come from the library build, so nothing is searched for twice. Sets the variables the
# existing CMakeLists.txt files use:
#   LIB_KADATH       Kadath::kadath (the static library and every dependency, in link order)
#   FFTW_LIBRARIES   Kadath::deps (the dependencies alone, for CMakeLists that replace LIB_KADATH themselves)
#   GSL_LIBRARIES, LAPACK_LIBRARIES, SCALAPACK_LIBRARIES, BLACS_LIBRARIES, PGPLOT_LIBRARIES, GRHAYL_LIBRARIES: empty
#   HEADERS          the headers of the project (listed in IDEs)
# A new code only needs:  target_link_libraries(my_solver PRIVATE Kadath::kadath)
cmake_policy(VERSION 3.16...3.31)

if(NOT CMAKE_BUILD_TYPE)
  message(STATUS "No build type selected, default to Release")
  set(CMAKE_BUILD_TYPE "Release")
endif()

if("$ENV{HOME_KADATH}" STREQUAL "")
  message(FATAL_ERROR "HOME_KADATH is not set; it must point at the root of the Kadath/FUKA repository")
endif()

# Local settings (Cmake/CMakeLocal.cmake, copied from Cmake/CMakeLocal.cmake.example). Dependency overrides are
# taken from the library build, which recorded them; other local settings (e.g. include directories) apply here.
if(EXISTS $ENV{HOME_KADATH}/Cmake/CMakeLocal.cmake)
  include($ENV{HOME_KADATH}/Cmake/CMakeLocal.cmake)
endif()
include($ENV{HOME_KADATH}/Cmake/CMake_FUKA_meta.cmake)

find_package(Kadath CONFIG REQUIRED PATHS $ENV{HOME_KADATH}/lib/cmake NO_DEFAULT_PATH)

if(Kadath_EXPORTER_ONLY)
  message(STATUS "Exporter-only version")
else()
  message(STATUS "Parallel version")
endif()

set(LIB_KADATH Kadath::kadath)
set(FFTW_LIBRARIES Kadath::deps)
foreach(_var GSL_LIBRARIES LAPACK_LIBRARIES SCALAPACK_LIBRARIES BLACS_LIBRARIES PGPLOT_LIBRARIES GRHAYL_LIBRARIES)
  set(${_var} "")
endforeach()

file(GLOB_RECURSE HEADERS ${CMAKE_SOURCE_DIR}/include/*.hpp)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/bin/${CMAKE_BUILD_TYPE})

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if("$ENV{KAD_ARCH}" STREQUAL "")
  set(CMAKE_CXX_FLAGS_RELEASE "-g -O3")
else()
  set(CMAKE_CXX_FLAGS_RELEASE "-g -O3 -march=$ENV{KAD_ARCH}")
endif()
set(CMAKE_CXX_FLAGS_DEBUG "-g -O0 -DNDEBUG")
message(STATUS "CMAKE_CXX_FLAGS_RELEASE is ${CMAKE_CXX_FLAGS_RELEASE}")
