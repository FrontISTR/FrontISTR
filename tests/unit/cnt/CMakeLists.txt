###############################################################################
# Copyright (c) 2026 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

foreach(case embed_smoothing hyperelastic_cauchy contact_algo_augiter contact_algo_eps_fric_band
    contact_algo_eps_fric_band_range contact_interaction elastic_dependencies plastic_no_data
    elastic_no_data creep_no_data expansion_no_data plastic_swift_no_data plastic_multilinear_one_line
    plastic_multilinear_first_strain plastic_mohr_dependencies plastic_mohr_negative_strain
    hyperelastic_neohooke_d0 elastic_ortho_nonpositive elastic_ortho_not_definite elastic_ortho_definite
    elastic_ortho_not_definite_table
    dynamic_scheme step_no_grpid boundary_grpid write_frequency
    solver_no_precond_log_off solver_iterpremax_negative solver_iterpremax_negative_direct
    contact_second_order_slave contact_pair_node_elem embed_pair_node_surf embed_pair_node_elem friction_after_contact
    contact_on_embed_pair embed_on_contact_pair dload_type dload_type_dynamic dload_type_prefix
    dload_pressure_truss dload_pressure_beam
    contact_dynamic_alagrange contact_dynamic_no_algo contact_explicit_alagrange embed_dynamic_no_algo
    solver_twice solver_method_sym unknown_card unknown_parameter card_after_visual visual_exponent_d
    extra_value unread_data_line unknown_output_item dflux_type film_type radiate_type dynamic_type
    dflux_element dflux_line_surface film_line radiate_line
    modal_damping_negative modal_damping_range modal_damping_overlap modal_damping_not_freq
    cload_dof spring_dof initial_condition_dof fload_dof fload_ambiguous_group equation_canceled_const
    equation_contradiction equation_one_term_conflict explicit_equation_local_axes
    shell_j2_integpoints_1 shell_j2_integpoints_16 explicit_rotation_mass
    explicit_rotation_mass_mix explicit_rotation_mass_dummy explicit_translation_mass
    explicit_step_etime explicit_step_dtime explicit_step_autoinc explicit_step_timepoints
    displacement_dynamic displacement_dynamic_amplitude displacement_dynamic_rot displacement_dynamic_step
    displacement_dynamic_replaced displacement_dynamic_zero displacement_dynamic_resumed displacement_dynamic_relative
    displacement_dynamic_further displacement_dynamic_released displacement_dynamic_step_time displacement_explicit
    dynamic_nonlinear_241 heat_itmax heat_dtmin heat_delmax contact_master_241 eigen_maxiter
    heat_itmax_converged heat_line_112 freq_nonlinear thermal_load_shell uload_no_file visual_font_size
    visual_no_value
    section_kappa_y_euler section_kappa_z_euler section_kappa_y_nonpositive section_kappa_z_nonpositive
    section_nsm_negative section_nsm_solid eigen_beam_mix_total_mass eigen_beam_mix_effective_mass
    step_dalpha_max_no_curing step_dalpha_max_negative weld_line_element
    cure_elastic_cauchy cure_expansion_ortho_total_lagrange cure_expansion_ortho_infinitesimal)
  add_test(NAME test_serial_unit/cnt/${case}
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:fistr1>
      -DTESTS_DIR=${FrontISTR_SOURCE_DIR}/tests/feature
      -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/${case}
      -DCASE=${case}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/check_cnt_input.cmake)
  set_tests_properties(test_serial_unit/cnt/${case} PROPERTIES
    LABELS unit/cnt,serial)
endforeach()
