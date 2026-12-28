###############################################################################
# Copyright (c) 2026 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

# The tests run on a single process, so they are registered in the modes without MPI.
set(las_unit_parallels serial)
if(WITH_OPENMP)
  list(APPEND las_unit_parallels openmp)
endif()

foreach(test IN ITEMS matvec ordering scaling)
  # The tests use the modules of hecmw, which are written to its binary directory.
  add_executable(las_unit_${test} test_${test}.F90)
  SetFortranMainLinker(las_unit_${test})
  target_link_libraries(las_unit_${test} PRIVATE hecmw)
  target_include_directories(las_unit_${test} PRIVATE ${FrontISTR_INCLUDE_DIRS} ${hecmw_BINARY_DIR})
  target_compile_definitions(las_unit_${test} PRIVATE ${FrontISTR_DEFINITIONS})

  foreach(parallel IN LISTS las_unit_parallels)
    GetProcThreads(${parallel} np nt)
    set(TEST_NAME "test_${parallel}_unit/las/${test}")
    add_test(NAME ${TEST_NAME} COMMAND las_unit_${test})
    set_tests_properties(${TEST_NAME} PROPERTIES
      LABELS unit/las,${parallel}
      ENVIRONMENT OMP_NUM_THREADS=${nt})
  endforeach()
endforeach()
