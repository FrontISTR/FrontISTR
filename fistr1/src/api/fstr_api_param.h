/*****************************************************************************
 * Copyright (c) 2026 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/

#ifndef fstr_api_paramH
#define fstr_api_paramH

#include <stdbool.h>

typedef enum {
  kstPRECHECK    = 0,
  kstSTATIC      = 1,
  kstEIGEN       = 2,
  kstHEAT        = 3,
  kstDYNAMIC     = 4,
  kstSTATICEIGEN = 6,
  kstNZPROF      = 7,
} fstr_solution_type;

typedef enum {
  ksmCG       = 1,
  ksmBiCGSTAB = 2,
  ksmGMRES    = 3,
  ksmGPBiCG   = 4,
  ksmGMRESR   = 5,
  ksmGMRESREN = 6,
  ksmPipeCG   = 8,
  ksmGroppCG  = 9,
  ksmDIRECT   = 101,
} fstr_solver_method;

typedef enum {
  knsmNEWTON      = 1,
  knsmQUASINEWTON = 2,
} fstr_nlsolver_method;

typedef enum{
  kcaSLagrange = 1,
  kcaALagrange = 2,
} fstr_contact_algorithm;

typedef struct fstr_param_handle_t* fstr_param_handle;

fstr_param_handle fstr_api_param_new();
void fstr_api_param_delete(fstr_param_handle param);
void fstr_api_param_init(fstr_param_handle param,void* mesh);

fstr_solution_type fstr_api_param_solution_type(const fstr_param_handle param);
void fstr_api_param_set_solution_type(fstr_param_handle param,fstr_solution_type stype);

fstr_solver_method fstr_api_param_solver_method(const fstr_param_handle param);
void fstr_api_param_set_solver_method(fstr_param_handle param,fstr_solver_method smethod);

bool fstr_api_param_nlgeom(const fstr_param_handle param);
void fstr_api_param_set_nlgeom(fstr_param_handle param,bool nlgeom);

fstr_nlsolver_method fstr_api_param_nlsolver_method(const fstr_param_handle param);
void fstr_api_param_set_nlsolver_method(fstr_param_handle param,fstr_nlsolver_method nlmethod);

int fstr_api_param_fg_result(const fstr_param_handle param);
void fstr_api_param_set_fg_result(fstr_param_handle param,int fg_result);

int fstr_api_param_fg_visual(const fstr_param_handle param);
void fstr_api_param_set_fg_visual(fstr_param_handle param,int fg_visual);

fstr_contact_algorithm fstr_api_param_contact_algo(const fstr_param_handle param);
void fstr_api_param_set_contact_algo(fstr_param_handle param,fstr_contact_algorithm calgo);

double fstr_api_param_ref_temp(const fstr_param_handle param);
void fstr_api_param_set_ref_temp(fstr_param_handle param,double rtemp);

#endif
