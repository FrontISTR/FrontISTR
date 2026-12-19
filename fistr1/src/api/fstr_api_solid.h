/*****************************************************************************
 * Copyright (c) 2026 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/

#ifndef fstr_api_solidH
#define fstr_api_solidH

#include "api/fstr_api_param.h"
#include "api/hecmw_api_local_mesh.h"
#include "api/hecmw_api_matrix.h"
#include "api/hecmw_api_result_data.h"

typedef enum{
  BC_INITIAL = 1,
  BC_TRANSIT = 2,
} fstr_solid_bc_type;

typedef enum{
  DLOAD_BX   = 1,
  DLOAD_BY   = 2,
  DLOAD_BZ   = 3,
  DLOAD_GRAV = 4,
  DLOAD_CENT = 5,
  DLOAD_PX   = 10,
  DLOAD_PY   = 10,
  DLOAD_PZ   = 10,
  DLOAD_P0   = 10,
  DLOAD_P1   = 10,
  DLOAD_P2   = 20,
  DLOAD_P3   = 30,
  DLOAD_P4   = 40,
  DLOAD_P5   = 50,
  DLOAD_P6   = 60,
  DLOAD_S    = 100,
} fstr_solid_dload_type;

typedef enum{
  READ_BY_STEP = 1,
  READ_BY_TIME = 2,
} fstr_solid_read_result_rule;

typedef struct fstr_solid_handle_t* fstr_solid_handle;
typedef struct fstr_step_handle_t* fstr_step_handle;

fstr_solid_handle fstr_api_solid_new(void);
void fstr_api_solid_delete(fstr_solid_handle solid);
void fstr_api_solid_init(fstr_solid_handle solid,const hecmw_local_mesh_handle mesh,const fstr_param_handle param);

int fstr_api_solid_boundary_ngrp_tot(const fstr_solid_handle solid);
void fstr_api_solid_init_boundary(fstr_solid_handle solid,int ngrp_tot);
void fstr_api_solid_set_boundary(fstr_solid_handle solid,int i,int grpid,int id,int type,int amp,double val);
void fstr_api_solid_get_boundary(const fstr_solid_handle solid,int i,int* grpid,int* id,int* type,int* amp,double* val);

int fstr_api_solid_velocity_ngrp_tot(const fstr_solid_handle solid);
void fstr_api_solid_init_velocity(fstr_solid_handle solid,int ngrp_tot,fstr_solid_bc_type type);
void fstr_api_solid_set_velocity(fstr_solid_handle solid,int i,int grpid,int id,int type,int amp,double val);
void fstr_api_solid_get_velocity(const fstr_solid_handle solid,int i,int* grpid,int* id,int* type,int* amp,double* val);

int fstr_api_solid_acceleration_ngrp_tot(const fstr_solid_handle solid);
void fstr_api_solid_init_acceleration(fstr_solid_handle solid,int ngrp_tot,fstr_solid_bc_type type);
void fstr_api_solid_set_acceleration(fstr_solid_handle solid,int i,int grpid,int id,int type,int amp,double val);
void fstr_api_solid_get_acceleration(const fstr_solid_handle solid,int i,int* grpid,int* id,int* type,int* amp,double* val);

int fstr_api_solid_cload_ngrp_tot(const fstr_solid_handle solid);
void fstr_api_solid_init_cload(fstr_solid_handle solid,int ngrp_tot);
void fstr_api_solid_set_cload(fstr_solid_handle solid,int i,int grpid,int id,int dof,int amp,double val);
void fstr_api_solid_get_cload(const fstr_solid_handle solid,int i,int* grpid,int* id,int* dof,int* amp,double* val);

int fstr_api_solid_dload_ngrp_tot(const fstr_solid_handle solid);
void fstr_api_solid_init_dload(fstr_solid_handle solid,int ngrp_tot,int follow);
void fstr_api_solid_set_dload(fstr_solid_handle solid,int i,int grpid,int id,fstr_solid_dload_type lid,int amp,double* params);
void fstr_api_solid_get_dload(const fstr_solid_handle solid,int i,int* grpid,int* id,fstr_solid_dload_type* lid,int* amp,double* params);

int fstr_api_solid_temp_ngrp_tot(const fstr_solid_handle solid);
void fstr_api_solid_init_temp(fstr_solid_handle solid,int ngrp_tot,int irres,int tstep,int interval,fstr_solid_read_result_rule rtype,double factor);
void fstr_api_solid_set_temp(fstr_solid_handle solid,int i,int grpid,int id,double val);
void fstr_api_solid_get_temp(const fstr_solid_handle solid,int i,int* grpid,int* id,double* val);

int fstr_api_solid_spring_ngrp_tot(const fstr_solid_handle solid);
void fstr_api_solid_init_spring(fstr_solid_handle solid,int ngrp_tot);
void fstr_api_solid_set_spring(fstr_solid_handle solid,int i,int grpid,int id,int dof,int amp,double val,int incremental);
void fstr_api_solid_get_spring(const fstr_solid_handle solid,int i,int* grpid,int* id,int* dof,int* amp,double* val,int* incremental);

double fstr_api_solid_ref_temp(const fstr_solid_handle solid);
void fstr_api_solid_set_ref_temp(fstr_solid_handle solid,double rtemp);

void fstr_api_solid_setup_finish(const hecmw_local_mesh_handle mesh,const fstr_param_handle param,fstr_solid_handle solid);
void fstr_api_solid_set_time_increment(const fstr_param_handle param,fstr_solid_handle solid,const fstr_step_handle step,int istep);
void fstr_api_solid_update_state(const hecmw_local_mesh_handle mesh,fstr_solid_handle solid,double tincr);
void fstr_api_solid_update_factor(const hecmw_local_mesh_handle mesh,fstr_solid_handle solid,int cstep);
void fstr_api_solid_backup_unode(fstr_solid_handle solid);
void fstr_api_solid_newton(
  const hecmw_local_mesh_handle mesh,
  const hecmw_matrix_handle matrix,
  const fstr_param_handle param,
  fstr_solid_handle solid,
  int cstep,int istep,int restart_step);
void fstr_api_solid_make_result(
  const hecmw_local_mesh_handle mesh,
  fstr_solid_handle solid,
  hecmw_result_handle result,
  int istep);

#endif
