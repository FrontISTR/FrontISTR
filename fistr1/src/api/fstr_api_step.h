/*****************************************************************************
 * Copyright (c) 2026 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/

#ifndef fstr_api_stepH
#define fstr_api_stepH

#include <stdbool.h>
#include "api/fstr_api_solid.h"

typedef enum {
  STEP_STATIC = 1,
  STEP_VISCO = 2,
} fstr_step_type;

typedef enum {
  STEP_AMP_RAMP = 1,
  STEP_AMP_STEP = 2,
} fstr_step_amp_type;

typedef enum {
  STEP_FIXED_INC = 1,
  STEP_AUTO_INC  = 2,
} fstr_step_inc_type;

typedef struct fstr_step_handle_t* fstr_step_handle;

int fstr_api_solid_nstep_tot(const fstr_solid_handle solid);
void fstr_api_solid_init_step(fstr_solid_handle solid,int n);

fstr_step_handle fstr_api_solid_step_info(fstr_solid_handle solid,int cstep);

fstr_step_type fstr_api_step_type(const fstr_step_handle step);
void fstr_api_step_set_type(fstr_step_handle step,fstr_step_type type);

fstr_step_amp_type fstr_api_step_amp_default_type(const fstr_step_handle step);
void fstr_api_step_set_amp_default_type(fstr_step_handle step,fstr_step_amp_type atype);

fstr_step_inc_type fstr_api_step_inc_type(const fstr_step_handle step);
void fstr_api_step_set_inc_type(fstr_step_handle step,fstr_step_inc_type inc_type);

int fstr_api_step_substep(const fstr_step_handle step);
void fstr_api_step_set_substep(fstr_step_handle step,int substep);

double fstr_api_step_converg(const fstr_step_handle step);
void fstr_api_step_set_converg(fstr_step_handle step,double converg);

int fstr_api_step_max_iter(const fstr_step_handle step);
void fstr_api_step_set_max_iter(fstr_step_handle step,int maxiter);

double fstr_api_step_elapsed_time(const fstr_step_handle step);
void fstr_api_step_set_elapsed_time(fstr_step_handle step,double elapsed_time);

void fstr_api_step_get_delta_t(const fstr_step_handle step,double* init_dt,double* min_dt,double* max_dt);
void fstr_api_step_set_delta_t(fstr_step_handle step,double init_dt,double min_dt,double max_dt);

void fstr_api_step_set_active_boundary(fstr_step_handle step,int n_boundary,int* boundary_id);
void fstr_api_step_set_active_load(fstr_step_handle step,int n_load,int* load_id);
void fstr_api_step_set_active_contact(fstr_step_handle step,int n_contact,int* contact_id);
void fstr_api_step_set_active_elemact(fstr_step_handle step,int n_elemact,int *elemact_id);

void fstr_api_step_get_active_boundary(const fstr_step_handle step,int** buf,int* len);
void fstr_api_step_get_active_load(const fstr_step_handle step,int** buf,int* len);
void fstr_api_step_get_active_contact(const fstr_step_handle step,int** buf,int* len);
void fstr_api_step_get_active_elemact(const fstr_step_handle step,int** buf,int* len);

bool fstr_api_step_is_finished(fstr_step_handle step);

#endif
