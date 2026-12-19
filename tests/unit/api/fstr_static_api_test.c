/*****************************************************************************
 * Copyright (c) 2026 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/

#include <stdio.h>
#include "mpi.h"
#include "api/hecmw_api_local_mesh.h"
#include "api/hecmw_api_matrix.h"
#include "api/fstr_api_param.h"
#include "api/fstr_api_solid.h"
#include "api/fstr_api_material.h"
#include "api/fstr_api_step.h"

#undef NDEBUG

extern void hecmw_init_nocontrol();
extern void hecmw_ctrl_finalize_if();

 int main(int argc, char *argv[])
 {
    printf("FrontISTR API Test : static analysis\n");
    MPI_Init(&argc, &argv);
    hecmw_init_nocontrol();

    hecmw_local_mesh_handle mesh = hecmw_api_mesh_new();
    double node[] = {
        0.0,0.0,0.0,
        1.0,0.0,0.0,
        0.0,1.0,0.0,
        1.0,1.0,0.0,
        0.0,0.0,1.0,
        1.0,0.0,1.0,
        0.0,1.0,1.0,
        1.0,1.0,1.0,
    };
    hecmw_api_mesh_set_node(mesh,8,node);
    int elemtype[] = {
        361,
    };
    int elem[] = {
        1,2,4,3,5,6,8,7
    };
    int sectID[] = {
        1,
    };
    hecmw_api_mesh_set_element(mesh,1,elemtype,elem,sectID);
    hecmw_api_mesh_set_n_dof(mesh,3);
    hecmw_sect_type sectype[] = {
        SOLID_SECTION,
    };
    hecmw_sect_opt secopt[] = {
        PLANE_STRESS,
    };
    int material[] = {
        1,
    };
    hecmw_api_mesh_set_section(mesh,sectype,secopt,material);
    hecmw_api_mesh_set_solid_section(mesh,1,1.0);
    int ngrp1[] = {
        1,2,3,4,
    };
    hecmw_api_mesh_append_ngrp(mesh,"BOTTOM",4,ngrp1);
    int ngrp2[] = {
        5,6,7,8
    };
    hecmw_api_mesh_append_ngrp(mesh,"TOP",4,ngrp2);

    hecmw_matrix_handle matrix = hecmw_api_matrix_new();
    hecmw_api_matrix_construct(mesh,matrix);
    hecmw_api_matrix_init(matrix,3);
    hecmw_api_matrix_set_solver(matrix,ksmCG,kpDiagonalScaling,10000,1.0e-8);

    fstr_param_handle param = fstr_api_param_new();
    fstr_api_param_init(param,mesh);
    fstr_api_param_set_solution_type(param,kstSTATIC);
    fstr_solid_handle solid = fstr_api_solid_new();
    fstr_api_solid_init(solid,mesh,param);

    fstr_api_solid_init_material(solid,1);
    fstr_material_handle mat = fstr_api_solid_material(solid,1);
    fstr_api_material_set_name(mat,"MAT");
    fstr_api_material_set_elastic(mat,1000.0,0.3);

    fstr_api_solid_init_boundary(solid,2);
    fstr_api_solid_set_boundary(solid,1,1,1,13,0,0.0);
    fstr_api_solid_set_boundary(solid,2,1,2,33,0,0.01);

    fstr_api_solid_init_step(solid,1);
    fstr_step_handle step = fstr_api_solid_step_info(solid,1);
    fstr_api_step_set_type(step,STEP_STATIC);
    fstr_api_step_set_substep(step,1);
    fstr_api_step_set_converg(step,1.0e-3);
    fstr_api_step_set_max_iter(step,50);

    int boundary_id[]={1};
    fstr_api_step_set_active_boundary(step,1,boundary_id);

    fstr_api_param_setup_finish(param);
    fstr_api_solid_setup_finish(mesh,param,solid);

    int step_count=0;
    int n_step = fstr_api_solid_nstep_tot(solid);
    for(int cstep=0;cstep<n_step;cstep++){
        fstr_api_solid_update_state(mesh,solid,0.0);
        fstr_api_solid_backup_unode(solid);
        fstr_step_handle step = fstr_api_solid_step_info(solid,cstep+1);
        int n_substep = fstr_api_step_substep(step);
        printf("n_substep %d\n", n_substep);
        int istep=0;
        while(true){
            fstr_api_solid_set_time_increment(param,solid,step,istep+1);
            fstr_api_solid_update_factor(mesh,solid,cstep+1);
            fstr_api_solid_newton(mesh,matrix,param,solid,cstep+1,istep+1,1);
            istep++;
            step_count++;
            fstr_api_proceed_time();
            if( fstr_api_step_is_finished(step) ){
                break;
            }
            if( istep == n_substep ){
                printf("not converge\n");
                break;
            }
        }
    }
    hecmw_result_handle result = hecmw_api_result_new();
    fstr_api_solid_make_result(mesh,solid,result,step_count);

    int n_node = hecmw_api_mesh_n_node(mesh);
    int nn_comp = hecmw_api_result_nn_component(result);
    char label[HECMW_NAME_LEN_C];
    double* value;
    int dim,index,dof;
    for(int i=0;i<nn_comp;i++){
        hecmw_api_result_node_val(result,i+1,&dim,&index,&dof,label,&value);
        printf("%s %d %d %d\n",label,dim,index,dof);
        for(int j=0;j<n_node;j++){
            printf("%d ",j);
            for(int k=0;k<dof;k++){
                printf("%g ",value[dim*j+index+k]);
            }
            printf("\n");
        }
    }
    hecmw_api_result_delete(result);
    fstr_api_solid_delete(solid);
    fstr_api_param_delete(param);
    hecmw_api_matrix_delete(matrix);
    hecmw_api_mesh_delete(mesh);

    hecmw_ctrl_finalize_if();
    MPI_Finalize();
    return 0;
 }
