###############################################################################
# Copyright (c) 2019 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

target_sources(fistr PRIVATE 
  ${CMAKE_CURRENT_LIST_DIR}/hecmw2fstr_connect_conv.c
  ${CMAKE_CURRENT_LIST_DIR}/fstr_sort_index.c
  ${CMAKE_CURRENT_LIST_DIR}/hecmw2fstr_mesh_conv.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_setup_util.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_ctrl_modifier.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_ctrl_common.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_ctrl_material.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_ctrl_static.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_ctrl_heat.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_ctrl_eigen.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_ctrl_dynamic.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_get_prop.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_solid_init.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_solid_append.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_solid_setup.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_heat_setup.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_freq_setup.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_eigen_setup.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_dynamic_setup.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_param_setup.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_setup_check.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_setup_finish.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_setup.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_setup_inp.f90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_rcap_io.F90
  ${CMAKE_CURRENT_LIST_DIR}/fstr_element_activation.f90
)

target_include_directories(fistr PRIVATE
  ${CMAKE_CURRENT_LIST_DIR}
)
