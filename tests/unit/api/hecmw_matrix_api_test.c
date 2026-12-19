/*****************************************************************************
 * Copyright (c) 2026 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/

#undef NDEBUG
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include "fstr_api_test_common.h"
#include "api/hecmw_api_matrix.h"
#include "api/hecmw_api_local_mesh.h"

int main(void)
{
    printf("FrontISTR API Test : hecmwST_matrix\n");
    hecmw_local_mesh_handle mesh1 = create_mesh_361();
    hecmw_local_mesh_handle mesh2 = create_mesh_361();
    hecmw_matrix_handle matrix1 = hecmw_api_matrix_new();
    hecmw_matrix_handle matrix2 = hecmw_api_matrix_new();

    hecmw_api_matrix_construct(mesh1,matrix1);
    hecmw_api_matrix_construct(mesh2,matrix2);
    hecmw_api_matrix_init_solver(matrix1);
    hecmw_api_matrix_init_solver(matrix2);

    hecmw_solver_method method;
    hecmw_solver_precond precond;
    int niter;
    double residue;
    hecmw_api_matrix_set_solver(matrix1,ksmGMRES,kpSAAMG,123456,7.89e-8);
    hecmw_api_matrix_get_solver(matrix1,&method,&precond,&niter,&residue);
    assert(method==ksmGMRES);
    assert(precond==kpSAAMG);
    assert(niter==123456);
    assert(residue==7.89e-8);
    hecmw_api_matrix_get_solver(matrix2,&method,&precond,&niter,&residue);
    assert(method==ksmCG);
    assert(precond==kpSSOR);
    assert(niter==100);
    assert(fabs(residue-1.0e-8)<1.0e-16);

    hecmw_api_matrix_init(matrix1,3);
    hecmw_api_matrix_init(matrix2,1);

    // check that solver parameters remain unchanged
    hecmw_api_matrix_get_solver(matrix1,&method,&precond,&niter,&residue);
    assert(method==ksmGMRES);
    assert(precond==kpSAAMG);
    assert(niter==123456);
    assert(residue==7.89e-8);

    assert(hecmw_api_matrix_ndof(matrix1)==3);
    assert(hecmw_api_matrix_ndof(matrix2)==1);

    hecmw_api_matrix_delete(matrix1);
    hecmw_api_matrix_delete(matrix2);

    hecmw_api_mesh_delete(mesh1);
    hecmw_api_mesh_delete(mesh2);

    return 0;
}
