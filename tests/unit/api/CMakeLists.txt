###############################################################################
# Copyright (c) 2026 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

project(FrontISTR_API_Test LANGUAGES C)

enable_testing()
include_directories(../../../fistr1/src ../../../hecmw1/src)

add_executable(hecmw_mesh_api_test hecmw_mesh_api_test.c)
target_link_libraries(hecmw_mesh_api_test PRIVATE hecmw)
add_test(NAME test_serial_unit/api/mesh COMMAND hecmw_mesh_api_test)
set_tests_properties(test_serial_unit/api/mesh
  PROPERTIES
    LABELS unit/api/mesh,serial
    ENVIRONMENT CTEST_TEST_NAME=test_serial_unit/api/mesh
)

add_executable(hecmw_matrix_api_test hecmw_matrix_api_test.c)
target_link_libraries(hecmw_matrix_api_test PRIVATE hecmw)
add_test(NAME test_serial_unit/api/matrix COMMAND hecmw_matrix_api_test)
set_tests_properties(test_serial_unit/api/matrix
  PROPERTIES
    LABELS unit/api/matrix,serial
    ENVIRONMENT CTEST_TEST_NAME=test_serial_unit/api/matrix
)

add_executable(hecmw_result_api_test hecmw_result_api_test.c)
target_link_libraries(hecmw_result_api_test PRIVATE hecmw)
add_test(NAME test_serial_unit/api/result COMMAND hecmw_result_api_test)
set_tests_properties(test_serial_unit/api/result
  PROPERTIES
    LABELS unit/api/result,serial
    ENVIRONMENT CTEST_TEST_NAME=test_serial_unit/api/result
)

add_executable(fstr_param_api_test fstr_param_api_test.c)
target_link_libraries(fstr_param_api_test PRIVATE fistr hecmw)
add_test(NAME test_serial_unit/api/param COMMAND fstr_param_api_test)
set_tests_properties(test_serial_unit/api/param
  PROPERTIES
    LABELS unit/api/param,serial
    ENVIRONMENT CTEST_TEST_NAME=test_serial_unit/api/param
)

add_executable(fstr_solid_api_test fstr_solid_api_test.c)
target_link_libraries(fstr_solid_api_test PRIVATE fistr hecmw)
add_test(NAME test_serial_unit/api/solid COMMAND fstr_solid_api_test)
set_tests_properties(test_serial_unit/api/solid
  PROPERTIES
    LABELS unit/api/solid,serial
    ENVIRONMENT CTEST_TEST_NAME=test_serial_unit/api/solid
)

add_executable(fstr_material_api_test fstr_material_api_test.c)
target_link_libraries(fstr_material_api_test PRIVATE fistr hecmw)
add_test(NAME test_serial_unit/api/material COMMAND fstr_material_api_test)
set_tests_properties(test_serial_unit/api/material
  PROPERTIES
    LABELS unit/api/material,serial
    ENVIRONMENT CTEST_TEST_NAME=test_serial_unit/api/material
)

add_executable(fstr_step_api_test fstr_step_api_test.c)
target_link_libraries(fstr_step_api_test PRIVATE fistr hecmw)
add_test(NAME test_serial_unit/api/step COMMAND fstr_step_api_test)
set_tests_properties(test_serial_unit/api/step
  PROPERTIES
    LABELS unit/api/step,serial
    ENVIRONMENT CTEST_TEST_NAME=test_serial_unit/api/step
)

add_executable(fstr_static_api_test fstr_static_api_test.c)
target_link_libraries(fstr_static_api_test PRIVATE fistr hecmw)
add_test(NAME test_serial_unit/api/static_analysis COMMAND fstr_static_api_test)
set_tests_properties(test_serial_unit/api/static_analysis
  PROPERTIES
    LABELS unit/api/static_analysis,serial
    ENVIRONMENT CTEST_TEST_NAME=test_serial_unit/api/static_analysis
)
