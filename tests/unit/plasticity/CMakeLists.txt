###############################################################################
# Copyright (c) 2026 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

# The test uses the modules of fistr, which are written to its binary directory.
add_executable(plasticity_unit test_plasticity.f90)
SetFortranMainLinker(plasticity_unit)
target_link_libraries(plasticity_unit PRIVATE fistr)
target_include_directories(plasticity_unit PRIVATE ${fistr_BINARY_DIR})

set(TEST_NAME "test_serial_unit/plasticity")
add_test(NAME ${TEST_NAME} COMMAND plasticity_unit)
# m_ElastoPlastic stops at an error by stop with a text, whose exit status is 0
set_tests_properties(${TEST_NAME} PROPERTIES LABELS unit/plasticity,serial
  PASS_REGULAR_EXPRESSION "test_plasticity: failed 0 of")
