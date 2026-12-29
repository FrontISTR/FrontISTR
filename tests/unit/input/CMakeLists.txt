###############################################################################
# Copyright (c) 2026 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

foreach(case auto_group_cnt auto_group_boundary auto_group_cload auto_group_dload auto_group_nset auto_group_node
    auto_group_elset auto_group_element)
  add_test(NAME test_serial_unit/input/${case}
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:fistr1>
      -DINPUT=${FrontISTR_SOURCE_DIR}/tests/feature/analysis/inp/standalone_static/standalone_static.inp
      -DCNT=${CMAKE_CURRENT_SOURCE_DIR}/auto_group.cnt
      -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/${case}
      -DCASE=${case}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/check_inp_input.cmake)
  set_tests_properties(test_serial_unit/input/${case} PROPERTIES
    LABELS unit/input,serial)
endforeach()

foreach(case data_line solver_twice parameters unknown_card static_frequency frequency_static
    skipped_cards restart_read input_file_boundary input_file_cload input_file_dload input_file_dsload
    nset_instance contact_equation initial_condition_cnt card_names card_name_short card_name_space
    elastic_ortho_cnt elastic_ortho_cnt_material beam_ortho_cnt beam_ortho_cnt_material
    frequency_matrixstorage frequency_no_data frequency_zero step_warnings nonlinear_solver step_amplitude time_delay
    nlgeom_later static_missing op_new_later op_new_first_step frequency_nlgeom frequency_steps
    frequency_later temperature_steps temperature_later node_fifth_value nset_undefined_set
    auto_group_before auto_group_after auto_group_undefined auto_group_surface
    elset_undefined_set equation_continued equation_short_keyword equation_short_equation
    equation_short_eof equation_fifth_term dload_label dload_element dload_time_delay dload_amplitude_steps
    dload_overlap dload_grav_overlap dload_centrif_absolute dload_plane_thickness dload_centrif_plane_steps dsload_label
    surface_face surface_node_name elastic_lamina elastic_ortho elastic_descending elastic_initial_only
    elastic_frequency density_temperature expansion_aniso expansion_dependencies expansion_no_data
    expansion_zero dynamic_warnings dynamic_alpha dynamic_relative dynamic_time static_dynamic
    dynamic_steps dynamic_later damping_twice damping_before_material damping_material_twice damping_structural
    damping_explicit static_dynamic_cards velocity_static boundary_type velocity_op_new op_new_after_velocity
    boundary_user boundary_submodel
    velocity_input velocity_dof temperature_dynamic dynamic_no_step dynamic_after_end_step
    displacement_dynamic displacement_dynamic_model displacement_dynamic_amplitude displacement_dynamic_read
    displacement_dynamic_replaced displacement_explicit absolute_zero
    contact_adjust contact_type contact_overclosure contact_mixed contact_mixed_linear
    contact_linear contact_linear_slagrange contact_tied contact_frequency contact_dynamic_mortar
    contact_dynamic_linear contact_dynamic_linear_friction contact_dynamic_linear_hard contact_dynamic_linear_tie
    contact_dynamic_alagrange contact_explicit_tie
    contact_explicit_linear contact_interaction contact_interaction_later contact_behavior
    contact_param contact_node_slave contact_surface contact_plane contact_second_order contact_second_order_slave
    contact_second_order_node_to_surface contact_second_order_nodes contact_second_order_some_nodes
    contact_second_order_tie contact_second_order_tied contact_second_order_mortar contact_second_order_mortar_master
    contact_warnings
    tie_cyclic tie_warnings friction_outside
    beam_offset beam_box_walls beam_pipe_thickness beam_nodal_thickness beam_orientation
    beam_circ_one_dimension beam_no_elastic beam_plastic beam_ortho beam_parallel_axis beam_box_hollow
    beam_no_elset beam_no_material beam_no_section beam_cnt_skipped
    hyperelastic_nlgeom_no hyperelastic_d_zero hyperelastic_table hyperelastic_ogden hyperelastic_order
    hyperelastic_elastic elastic_hyperelastic hyperelastic_dynamic hyperelastic_frequency contact_hyperelastic_first
    hyperelastic_nlgeom_later hyperelastic_unused_nlgeom_no hyperelastic_unused_nlgeom_later
    hyperelastic_unused_no_step hyperelastic_used_unused thermal_material thermal_material_one thermal_elemcheck
    plastic_no_elastic plastic_no_nlgeom plastic_elastic_after plastic_user plastic_table_strains plastic_first_strain
    plastic_kinematic_points plastic_combined_alone cyclic_hardening_alone cyclic_hardening_yield plastic_dynamic
    plastic_frequency creep_no_nlgeom creep_no_elastic creep_plastic creep_plastic_after creep_law_strain
    creep_law_user creep_law_omitted visco_cload visco_cload_before visco_dload visco_dsload_before visco_cload_new
    visco_dload_new visco_temperature visco_cetol material_cnt_defined material_cnt_undefined
    orientation_after orientation_cylindrical orientation_offset orientation_parameter
    orientation_axis orientation_line orientation_twice orientation_undefined section_orientation
    elastic_not_definite elastic_engineering_not_definite elastic_engineering_definite elastic_one_line ortho_up
    ortho_hyperelastic ortho_plastic
    spring_parameter spring_value spring_table spring_dof_missing spring_dof_range spring_ground_dof
    spring_ground_negative spring_orientation spring_ground_orientation spring_no_elset spring_undefined_set
    spring_solid_set spring_dashpot_set spring_two_types spring_two_cards spring_no_card spring_ground_same_node
    spring_ground_node spring_shell spring_in_step spring_gravity spring_ground_explicit spring_set_name
    spring_cnt_skipped spring_cnt_element dashpot_static dashpot_explicit dashpot_ground
    steady_state_warnings steady_state_no_load steady_state_element steady_state_undamped
    steady_state_harmonic steady_state_interval steady_state_scale steady_state_ranges steady_state_bounds
    steady_state_fifth_value steady_state_no_frequency steady_state_boundary steady_state_third_step
    steady_state_static steady_state_damping_twice steady_state_damping_modes steady_state_damping_type
    steady_state_load_case steady_state_load_dof steady_state_unconverged steady_state_names
    steady_state_mode_range steady_state_mode_range_all steady_state_free steady_state_load_parameter
    steady_state_plastic steady_state_unused steady_state_boundary_velocity steady_state_boundary_acceleration
    steady_state_boundary_value steady_state_damping_part steady_state_points
    eigen_step_perturbation eigen_step_nlgeom eigen_step_temperature eigen_step_contact eigen_step_boundary
    eigen_step_later eigen_step_missing eigen_step_static_perturbation eigen_step_friction
    eigen_step_plastic eigen_step_penalty eigen_step_multiplier
    model_change_outside model_change_type model_change_both model_change_add_value model_change_parameter
    model_change_no_data model_change_strain_free model_change_with_strain model_change_dynamic
    model_change_pair_undefined model_change_pair_line model_change_pair_tied
    model_change_dload model_change_dsload model_change_dload_added model_change_dload_nlgeom model_change_dload_other
    transform_type transform_parameter transform_step transform_lines transform_axes transform_equation
    viscoelastic_time viscoelastic_frequency viscoelastic_bulk viscoelastic_sum viscoelastic_time_zero
    viscoelastic_time_twice viscoelastic_no_elastic viscoelastic_creep viscoelastic_eigen_step viscoelastic_plastic
    viscoelastic_elastic_after viscoelastic_moduli viscoelastic_no_nlgeom viscoelastic_static_after
    viscoelastic_model_change viscoelastic_static
    time_points_order time_points_no_name time_points_time time_points_generate time_points_line time_points_undefined
    time_points_auto time_points_second time_points_fixed output_interval_frequency output_interval_shortest
    output_interval_all output_interval_output output_interval_steps
    element_type_dc3d8 element_type_t3d2 element_type_b32 element_type_s8r element_type_ds8
    unsupported_cload_user unsupported_dload_user unsupported_dsload_user unsupported_cload_submodel
    unsupported_cload_sector
    frequency_conditions op_new_before_step amplitude_displacement_later amplitude_displacement_start
    amplitude_displacement_absolute amplitude_cload_part amplitude_dload_part temperature_op_new
    temperature_op_new_second temperature_steps_plane temperature_steps_frequency
    temperature_steps_hyperelastic density_same small_sliding)
  add_test(NAME test_serial_unit/input/${case}
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:fistr1>
      -DINPUT=${FrontISTR_SOURCE_DIR}/tests/feature/analysis/inp/standalone_static/standalone_static.inp
      -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/${case}
      -DCASE=${case}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/check_inp_input.cmake)
  set_tests_properties(test_serial_unit/input/${case} PROPERTIES
    LABELS unit/input,serial)
endforeach()

foreach(case shell_plastic shell_cnt_no_elastic shell_thickness shell_thickness_comma shell_no_points shell_formulation
    shell_ortho_cnt shell_eigen_step shell_model_change)
  add_test(NAME test_serial_unit/input/${case}
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:fistr1>
      -DINPUT=${FrontISTR_SOURCE_DIR}/tests/feature/analysis/inp/shell_static/shell_static.inp
      -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/${case}
      -DCASE=${case}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/check_inp_input.cmake)
  set_tests_properties(test_serial_unit/input/${case} PROPERTIES
    LABELS unit/input,serial)
endforeach()

foreach(case ortho_plane plane_formulation axisym_formulation plane_viscoelastic)
  add_test(NAME test_serial_unit/input/${case}
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:fistr1>
      -DINPUT=${FrontISTR_SOURCE_DIR}/tests/feature/analysis/inp/plane_stress_strain/plane_stress_strain.inp
      -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/${case}
      -DCASE=${case}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/check_inp_input.cmake)
  set_tests_properties(test_serial_unit/input/${case} PROPERTIES
    LABELS unit/input,serial)
endforeach()

foreach(case heat_conductivity_only heat_transfer_cnt heat_transfer_cnt_material)
  add_test(NAME test_serial_unit/input/${case}
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:fistr1>
      -DINPUT=${FrontISTR_SOURCE_DIR}/tests/feature/analysis/inp/heat_material/heat_material.inp
      -DCNT=${FrontISTR_SOURCE_DIR}/tests/feature/analysis/inp/heat_material/heat_material.cnt
      -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/${case}
      -DCASE=${case}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/check_inp_input.cmake)
  set_tests_properties(test_serial_unit/input/${case} PROPERTIES
    LABELS unit/input,serial)
endforeach()

foreach(case heat_transfer_warnings heat_transfer_no_conductivity heat_transfer_no_density
    heat_transfer_conductivity_ortho heat_transfer_shell_solid heat_transfer_wedge_flux heat_transfer_face_films
    heat_transfer_face_amplitudes heat_transfer_frequency heat_transfer_step_ramp heat_transfer_max_increment
    heat_transfer_outside heat_transfer_static heat_transfer_later_condition heat_transfer_steady_amplitude
    heat_transfer_later_steady_amplitude heat_transfer_boundary_dof heat_transfer_boundary_new
    heat_transfer_cflux_dof heat_transfer_undefined_set heat_transfer_film_label heat_transfer_no_stefan_boltzmann
    heat_transfer_op_new heat_transfer_no_face heat_transfer_transform heat_transfer_time_points
    heat_transfer_radiation_amplitude heat_transfer_line heat_transfer_axisymmetric heat_transfer_equation
    heat_transfer_equation_temperature heat_transfer_names heat_transfer_cflux_amplitudes heat_transfer_parameter
    heat_transfer_boundary_parameter heat_transfer_constants_parameter heat_transfer_no_absolute_zero)
  add_test(NAME test_serial_unit/input/${case}
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:fistr1>
      -DINPUT=${FrontISTR_SOURCE_DIR}/tests/feature/analysis/inp/heat_material/heat_material.inp
      -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/${case}
      -DCASE=${case}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/check_inp_input.cmake)
  set_tests_properties(test_serial_unit/input/${case} PROPERTIES
    LABELS unit/input,serial)
endforeach()

foreach(case absolute_zero_cnt)
  add_test(NAME test_serial_unit/input/${case}
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:fistr1>
      -DINPUT=${FrontISTR_SOURCE_DIR}/tests/feature/analysis/inp/heat_material/heat_material.inp
      -DCNT=${FrontISTR_SOURCE_DIR}/tests/feature/analysis/inp/heat_material/heat_material.cnt
      -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/${case}
      -DCASE=${case}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/check_inp_input.cmake)
  set_tests_properties(test_serial_unit/input/${case} PROPERTIES
    LABELS unit/input,serial)
endforeach()
