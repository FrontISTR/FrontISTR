###############################################################################
# Copyright (c) 2026 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

# The test uses the modules of fistr, which are written to its binary directory.
add_executable(curing_unit test_curing.f90)
# ifx and nvfortran add the C main of a Fortran program only when they link it, and without
# this a C++ library that hecmw links (Trilinos ML) makes CMake link with the C++ compiler.
set_target_properties(curing_unit PROPERTIES LINKER_LANGUAGE "Fortran")
target_link_libraries(curing_unit PRIVATE fistr)
target_include_directories(curing_unit PRIVATE ${fistr_BINARY_DIR})

set(curing_unit_parallels serial)
if(WITH_OPENMP)
  list(APPEND curing_unit_parallels openmp)
endif()
foreach(parallel IN LISTS curing_unit_parallels)
  GetProcThreads(${parallel} np nt)
  set(TEST_NAME "test_${parallel}_unit/curing")
  add_test(NAME ${TEST_NAME} COMMAND curing_unit)
  set_tests_properties(${TEST_NAME} PROPERTIES
    LABELS unit/curing,${parallel}
    ENVIRONMENT OMP_NUM_THREADS=${nt})
endforeach()
