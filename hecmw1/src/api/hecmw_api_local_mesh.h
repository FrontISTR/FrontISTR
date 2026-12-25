/*****************************************************************************
 * Copyright (c) 2026 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/

#ifndef hecmw_api_local_meshH
#define hecmw_api_local_meshH

#include "api/hecmw_api_common.h"

typedef enum {
  SOLID_SECTION = 1,
  SHELL_SECTION = 2,
  BEAM_SECTION = 3,
  INTERFACE_SECTION = 4,
} hecmw_sect_type;

typedef enum {
  PLANE_STRESS = 0,
  PLANE_STRAIN = 1,
  AXIAL_SYMMETRY = 2,
  PLANE_STRESS_REDUCED_INTEGRAL = 10,
  PLANE_STRAIN_REDUCED_INTEGRAL = 11,
  AXIAL_SYMMETRY_REDUCED_INTEGRAL = 12,
} hecmw_sect_opt;

typedef struct hecmw_local_mesh_handle_t* hecmw_local_mesh_handle;

hecmw_local_mesh_handle hecmw_api_mesh_new();
void hecmw_api_mesh_delete(hecmw_local_mesh_handle mesh);

void hecmw_api_mesh_set_node(hecmw_local_mesh_handle mesh,int nnode,const double* node);
int hecmw_api_mesh_n_node(const hecmw_local_mesh_handle mesh);
const double* hecmw_api_mesh_get_node(const hecmw_local_mesh_handle mesh);

void hecmw_api_mesh_set_n_dof(hecmw_local_mesh_handle mesh,int ndof);
int hecmw_api_mesh_get_n_dof(const hecmw_local_mesh_handle mesh);

void hecmw_api_mesh_set_element(hecmw_local_mesh_handle mesh,int nelem,const int* elemtype,const int* element,const int* sectionID);
const int* hecmw_api_mesh_get_elem_type(const hecmw_local_mesh_handle mesh);
const int* hecmw_api_mesh_get_elem_node_item(const hecmw_local_mesh_handle mesh);
const int* hecmw_api_mesh_get_section_id(const hecmw_local_mesh_handle mesh);
int hecmw_api_mesh_n_elem(const hecmw_local_mesh_handle mesh);
int hecmw_api_mesh_n_elem_node_item(const hecmw_local_mesh_handle mesh);

int hecmw_api_mesh_n_sect(const hecmw_local_mesh_handle mesh);
void hecmw_api_mesh_set_section(hecmw_local_mesh_handle mesh,const hecmw_sect_type* sectype,const hecmw_sect_opt* secopt,const int* matid);
hecmw_sect_type hecmw_api_mesh_sect_type(const hecmw_local_mesh_handle mesh,int i);
hecmw_sect_opt hecmw_api_mesh_sect_opt(const hecmw_local_mesh_handle mesh,int i);
int hecmw_api_mesh_sect_mat_ID(const hecmw_local_mesh_handle mesh,int i);

void hecmw_api_mesh_set_solid_section(hecmw_local_mesh_handle mesh,int i,double area);
void hecmw_api_mesh_set_shell_section(hecmw_local_mesh_handle mesh,int i,int num_integ,double thick);
void hecmw_api_mesh_set_beam_section(hecmw_local_mesh_handle mesh,int i,double vx,double vy,double vz,double area,double iyy,double izz,double jx);
void hecmw_api_mesh_set_interface_section(hecmw_local_mesh_handle mesh,int i,double thickness,double gapcon,double gaprad1,double gaprad2);

void hecmw_api_mesh_get_solid_section(const hecmw_local_mesh_handle mesh,int i,double* area);
void hecmw_api_mesh_get_shell_section(const hecmw_local_mesh_handle mesh,int i,int* num_integ,double* thick);
void hecmw_api_mesh_get_beam_section(const hecmw_local_mesh_handle mesh,int i,double* vx,double* vy,double* vz,double* area,double* iyy,double* izz,double* jx);
void hecmw_api_mesh_get_interface_section(const hecmw_local_mesh_handle mesh,int i,double* thickness,double* gapcon,double* gaprad1,double* gaprad2);

int hecmw_api_mesh_n_ngrp(const hecmw_local_mesh_handle mesh);
void hecmw_api_mesh_append_ngrp(hecmw_local_mesh_handle mesh,const char* grp_name,int count,int* list);
void hecmw_api_mesh_get_ngrp_name(const hecmw_local_mesh_handle mesh,int i,char name[HECMW_NAME_LEN_C]);
void hecmw_api_mesh_get_ngrp(const hecmw_local_mesh_handle mesh,int i,int** array,int* count);

int hecmw_api_mesh_n_sgrp(const hecmw_local_mesh_handle mesh);
void hecmw_api_mesh_append_sgrp(hecmw_local_mesh_handle mesh,const char* grp_name,int count,int* list);
void hecmw_api_mesh_get_sgrp_name(const hecmw_local_mesh_handle mesh,int i,char name[HECMW_NAME_LEN_C]);
void hecmw_api_mesh_get_sgrp(const hecmw_local_mesh_handle mesh,int i,int** array,int* count);

int hecmw_api_mesh_n_egrp(const hecmw_local_mesh_handle mesh);
void hecmw_api_mesh_append_egrp(hecmw_local_mesh_handle mesh,const char* grp_name,int count,int* list);
void hecmw_api_mesh_get_egrp_name(const hecmw_local_mesh_handle mesh,int i,char name[HECMW_NAME_LEN_C]);
void hecmw_api_mesh_get_egrp(const hecmw_local_mesh_handle mesh,int i,int** array,int* count);

#endif
