cmake_minimum_required(VERSION 3.16...3.31)
project(fuka_solvers_tests)

include ($ENV{HOME_KADATH}/Cmake/CMakeExec.cmake)

# same link line as the solvers in codes/FUKA
foreach(PROG test_solution_snapshot test_refinement_layout test_tov_setup test_collective_errors test_bin_bh_layout test_bin_ns_layout test_bhns_layout test_bco_sequence test_scaled_derivatives test_pn_orbit test_rotation_law)
  add_executable(${PROG} src/${PROG}.cpp ${HEADERS})
  target_link_libraries(${PROG} ${LIB_KADATH} ${PGPLOT_LIBRARIES} ${GSL_LIBRARIES} ${FFTW_LIBRARIES} ${LAPACK_LIBRARIES} ${SCALAPACK_LIBRARIES} ${BLACS_LIBRARIES} ${GRHAYL_LIBRARIES})
endforeach()
