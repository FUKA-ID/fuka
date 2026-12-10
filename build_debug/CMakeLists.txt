cmake_minimum_required(VERSION 3.16...3.31)
project(Kadath_debug)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Debug")
endif()

# Dependencies, link order and the package file for the codes: Cmake/KadathLibrary.cmake
set(KADATH_LIB_NAME kadath-debug)
set(KADATH_LIB_FLAVOUR debug)
include($ENV{HOME_KADATH}/Cmake/KadathLibrary.cmake)
