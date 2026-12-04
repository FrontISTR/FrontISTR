###############################################################################
# Copyright (c) 2026 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

foreach(case data_line solver_twice parameters unknown_card static_frequency frequency_static
    frequency_matrixstorage frequency_no_data frequency_zero node_fifth_value nset_undefined_set
    elset_undefined_set offset_nonzero)
  add_test(NAME test_serial_unit/input/${case}
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:fistr1>
      -DINPUT=${FrontISTR_SOURCE_DIR}/tests/analysis/inp/standalone_static/standalone_static.inp
      -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/${case}
      -DCASE=${case}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/check_inp_input.cmake)
  set_tests_properties(test_serial_unit/input/${case} PROPERTIES
    LABELS unit/input,serial)
endforeach()

foreach(case heat_conductivity_only)
  add_test(NAME test_serial_unit/input/${case}
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:fistr1>
      -DINPUT=${FrontISTR_SOURCE_DIR}/tests/analysis/inp/heat_material/heat_material.inp
      -DCNT=${FrontISTR_SOURCE_DIR}/tests/analysis/inp/heat_material/heat_material.cnt
      -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/${case}
      -DCASE=${case}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/check_inp_input.cmake)
  set_tests_properties(test_serial_unit/input/${case} PROPERTIES
    LABELS unit/input,serial)
endforeach()
