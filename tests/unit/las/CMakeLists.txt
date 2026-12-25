###############################################################################
# Copyright (c) 2026 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

# The test uses the modules of hecmw, which are written to its binary directory.
add_executable(las_unit_matvec test_matvec.F90)
SetFortranMainLinker(las_unit_matvec)
target_link_libraries(las_unit_matvec PRIVATE hecmw)
target_include_directories(las_unit_matvec PRIVATE ${FrontISTR_INCLUDE_DIRS} ${hecmw_BINARY_DIR})
target_compile_definitions(las_unit_matvec PRIVATE ${FrontISTR_DEFINITIONS})

# The test runs on a single process, so it is registered in the modes without MPI.
set(las_unit_parallels serial)
if(WITH_OPENMP)
  list(APPEND las_unit_parallels openmp)
endif()
foreach(parallel IN LISTS las_unit_parallels)
  GetProcThreads(${parallel} np nt)
  set(TEST_NAME "test_${parallel}_unit/las/matvec")
  add_test(NAME ${TEST_NAME} COMMAND las_unit_matvec)
  set_tests_properties(${TEST_NAME} PROPERTIES
    LABELS unit/las,${parallel}
    ENVIRONMENT OMP_NUM_THREADS=${nt})
endforeach()
