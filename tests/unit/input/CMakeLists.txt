###############################################################################
# Copyright (c) 2026 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

foreach(case data_line solver_twice parameters unknown_card static_frequency frequency_static
    frequency_matrixstorage frequency_no_data frequency_zero step_warnings nonlinear_solver step_amplitude time_delay
    nlgeom_later static_missing op_new_later frequency_nlgeom frequency_steps
    frequency_later temperature_steps temperature_later node_fifth_value nset_undefined_set
    elset_undefined_set equation_continued equation_short_keyword equation_short_equation
    equation_short_eof equation_fifth_term dload_label dload_element dload_time_delay dload_amplitude_steps
    dload_overlap dload_grav_overlap dload_centrif_absolute dload_plane_thickness dload_centrif_plane_steps dsload_label
    surface_face surface_node_name elastic_orthotropic elastic_ortho elastic_descending elastic_initial_only
    elastic_frequency density_temperature expansion_ortho expansion_dependencies expansion_no_data
    expansion_zero)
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

foreach(nthick 1 16)
  set(case shell_j2_integpoints_${nthick})
  add_test(NAME test_serial_unit/input/${case}
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:fistr1>
      -DMODEL=${FrontISTR_SOURCE_DIR}/tests/lib/static_lib_shell_mitc4/K741J2BEND
      -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/${case}
      -DNTHICK=${nthick}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/check_shell_j2_integpoints.cmake)
  set_tests_properties(test_serial_unit/input/${case} PROPERTIES LABELS unit/input,serial)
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
