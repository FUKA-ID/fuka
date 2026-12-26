cmake_minimum_required(VERSION 3.16...3.31)
project(newton_sparse_tests)

include ($ENV{HOME_KADATH}/Cmake/CMakeExec.cmake)

# same link line as the solvers in codes/FUKA
foreach(PROG test_sparse_triplets test_mumps_wrapper test_newton_kadath test_gmres test_weighted_matching test_ordering_int64 test_ordering_large test_rank0_memory)
  add_executable(${PROG} src/${PROG}.cpp ${HEADERS})
  target_link_libraries(${PROG} ${LIB_KADATH} ${PGPLOT_LIBRARIES} ${GSL_LIBRARIES} ${FFTW_LIBRARIES} ${LAPACK_LIBRARIES} ${SCALAPACK_LIBRARIES} ${BLACS_LIBRARIES} ${GRHAYL_LIBRARIES})
endforeach()
