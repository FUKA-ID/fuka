cmake_minimum_required(VERSION 3.16...3.31)
project(Kadath_release)

# Dependencies, link order and the package file for the codes: Cmake/KadathLibrary.cmake
set(KADATH_LIB_NAME kadath)
set(KADATH_LIB_FLAVOUR release)
include($ENV{HOME_KADATH}/Cmake/KadathLibrary.cmake)
