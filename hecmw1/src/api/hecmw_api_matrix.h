/*****************************************************************************
 * Copyright (c) 2026 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/
#ifndef hecmw_api_matrixH
#define hecmw_api_matrixH

#include "api/hecmw_api_local_mesh.h"

typedef enum{
  ksmCG        = 1,
  ksmBiCGSTAB  = 2,
  ksmGMRES     = 3,
  ksmGPBiCG    = 4,
  ksmGMRESR    = 5,
  ksmGMRESREN  = 6,
  ksmCR        = 7,
  ksmPipeCG    = 8,
  ksmGroppCG   = 9,
  ksmDIRECT    = 101,
  ksmDIRECTmkl = 102,
  ksmMUMPS     = 104,
  ksmDIRECTmf  = 106,
} hecmw_solver_method;

typedef enum{
  kpSSOR = 1,
  kpDiagonalScaling = 3,
  kpMLAMG = 5,
  kpBlockILU0 = 10,
  kpBlockILU1 = 11,
  kpBlockILU2 = 12,
  kpSAINV = 20,
  kpRIF = 21,
  kpSAAMG = 22,
} hecmw_solver_precond;

typedef struct hecmw_matrix_handle_t* hecmw_matrix_handle;

hecmw_matrix_handle hecmw_api_matrix_new(void);
void hecmw_api_matrix_delete(hecmw_matrix_handle matrix);
void hecmw_api_matrix_set_solver(hecmw_matrix_handle matrix,hecmw_solver_method method,hecmw_solver_precond precond,int niter,double residue);
void hecmw_api_matrix_get_solver(const hecmw_matrix_handle matrix,hecmw_solver_method* method,hecmw_solver_precond* precond,int* niter,double* residue);

void hecmw_api_matrix_init_solver(hecmw_matrix_handle matrix);
void hecmw_api_matrix_construct(const hecmw_local_mesh_handle mesh,hecmw_matrix_handle matrix);
void hecmw_api_matrix_init(hecmw_matrix_handle matrix,int ndof);

int hecmw_api_matrix_ndof(const hecmw_matrix_handle matrix);

#endif
