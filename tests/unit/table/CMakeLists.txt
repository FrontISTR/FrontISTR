###############################################################################
# Copyright (c) 2026 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

# The test uses the modules of fistr, which are written to its binary directory.
add_executable(table_unit test_table.f90)
SetFortranMainLinker(table_unit)
target_link_libraries(table_unit PRIVATE fistr)
target_include_directories(table_unit PRIVATE ${fistr_BINARY_DIR})

set(TEST_NAME "test_serial_unit/table")
add_test(NAME ${TEST_NAME} COMMAND table_unit)
set_tests_properties(${TEST_NAME} PROPERTIES LABELS unit/table,serial)
