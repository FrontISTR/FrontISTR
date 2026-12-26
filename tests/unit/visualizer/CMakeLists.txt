###############################################################################
# Copyright (c) 2026 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

add_executable(visualizer_unit_second_order_cells test_second_order_cells.c)
target_link_libraries(visualizer_unit_second_order_cells PRIVATE hecmw)
target_include_directories(visualizer_unit_second_order_cells PRIVATE
  ${FrontISTR_INCLUDE_DIRS} ${FrontISTR_SOURCE_DIR}/hecmw1/src)
target_compile_definitions(visualizer_unit_second_order_cells PRIVATE ${FrontISTR_DEFINITIONS})

# The test writes the visualization files in its own directory.
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/second_order_cells)
set(TEST_NAME "test_serial_unit/visualizer/second_order_cells")
add_test(NAME ${TEST_NAME}
  COMMAND visualizer_unit_second_order_cells
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/second_order_cells)
set_tests_properties(${TEST_NAME} PROPERTIES LABELS unit/visualizer,serial)
