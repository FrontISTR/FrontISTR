###############################################################################
# Copyright (c) 2026 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

add_executable(result_unit_addfname test_result_addfname.c)
target_link_libraries(result_unit_addfname PRIVATE hecmw)
target_include_directories(result_unit_addfname PRIVATE ${FrontISTR_INCLUDE_DIRS})
target_compile_definitions(result_unit_addfname PRIVATE ${FrontISTR_DEFINITIONS})

# The test writes the result files in its own directory and removes them.
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/addfname)
set(TEST_NAME "test_serial_unit/result/addfname")
add_test(NAME ${TEST_NAME}
  COMMAND result_unit_addfname ${CMAKE_CURRENT_SOURCE_DIR}/hecmw_ctrl_addfname.dat
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/addfname)
set_tests_properties(${TEST_NAME} PROPERTIES LABELS unit/result,serial)
