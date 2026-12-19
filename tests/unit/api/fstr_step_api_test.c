/*****************************************************************************
 * Copyright (c) 2026 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/

#undef NDEBUG
#include <stdio.h>
#include <assert.h>
#include "api/hecmw_api_local_mesh.h"
#include "api/fstr_api_param.h"
#include "api/fstr_api_step.h"
#include "api/fstr_api_solid.h"
#include "fstr_api_test_common.h"

int step_test(void)
{
    printf("FrontISTR API Test : step_info\n");
    hecmw_local_mesh_handle mesh = create_mesh_361();
    int sgrp1[] = {
        1,1,
        1,2,
    };
    hecmw_api_mesh_append_sgrp(mesh,"S1",2,sgrp1);
    int ngrp1[] = {
        1,
    };
    hecmw_api_mesh_append_ngrp(mesh,"N1",1,ngrp1);
    int ngrp2[] = {
        5,6,
    };
    hecmw_api_mesh_append_ngrp(mesh,"N2",2,ngrp2);

    fstr_param_handle param = fstr_api_param_new();
    fstr_api_param_init(param,mesh);
    fstr_solid_handle solid = fstr_api_solid_new();
    fstr_api_solid_init(solid,mesh,param);

    fstr_api_solid_init_boundary(solid,2);
    int grpid = 2;
    fstr_api_solid_set_boundary(solid,1,grpid,1,13,0,-0.01);
    grpid = 1;
    fstr_api_solid_set_boundary(solid,2,grpid,2,11,0,0.02);
    int follow=1;
    fstr_api_solid_init_dload(solid,1,follow);
    double s[7] = {
        1.234
    };
    grpid = 2;
    fstr_api_solid_set_dload(solid,1,grpid,1,DLOAD_S,0,s);

    assert(fstr_api_solid_nstep_tot(solid)==0);
    fstr_api_solid_init_step(solid,3);
    assert(fstr_api_solid_nstep_tot(solid)==3);

    fstr_step_handle step1 = fstr_api_solid_step_info(solid,1);
    fstr_api_step_set_type(step1,STEP_VISCO);
    fstr_api_step_set_substep(step1,12345);
    int boundary_id1[]={1,2};
    fstr_api_step_set_active_boundary(step1,2,boundary_id1);

    fstr_step_handle step2 = fstr_api_solid_step_info(solid,2);
    fstr_api_step_set_type(step2,STEP_STATIC);
    fstr_api_step_set_inc_type(step2,STEP_FIXED_INC);
    fstr_api_step_set_max_iter(step2,56789);
    int boundary_id2[]={2};
    fstr_api_step_set_active_boundary(step2,1,boundary_id2);
    int load_id2[]={2};
    fstr_api_step_set_active_load(step2,1,load_id2);

    fstr_step_handle step3 = fstr_api_solid_step_info(solid,3);
    fstr_api_step_set_inc_type(step3,STEP_AUTO_INC);
    fstr_api_step_set_converg(step3,2.5e-4);
    fstr_api_step_set_elapsed_time(step3,432.1);

    assert(fstr_api_step_type(step1)==STEP_VISCO);
    assert(fstr_api_step_type(step2)==STEP_STATIC);
    assert(fstr_api_step_inc_type(step2)==STEP_FIXED_INC);
    assert(fstr_api_step_inc_type(step3)==STEP_AUTO_INC);
    assert(fstr_api_step_substep(step1)==12345);
    assert(fstr_api_step_converg(step3)==2.5e-4);
    assert(fstr_api_step_max_iter(step2)==56789);
    assert(fstr_api_step_elapsed_time(step3)==432.1);

    int* buf;
    int len;
    fstr_api_step_get_active_boundary(step1,&buf,&len);
    assert(len==2);
    assert(buf[0]==1);
    assert(buf[1]==2);
    fstr_api_step_get_active_load(step1,&buf,&len);
    assert(len==0);
    fstr_api_step_get_active_contact(step1,&buf,&len);
    assert(len==0);
    fstr_api_step_get_active_boundary(step2,&buf,&len);
    assert(len==1);
    assert(buf[0]==2);
    fstr_api_step_get_active_load(step2,&buf,&len);
    assert(len==1);
    assert(buf[0]==2);
    fstr_api_step_get_active_contact(step2,&buf,&len);
    assert(len==0);
    fstr_api_step_get_active_boundary(step3,&buf,&len);
    assert(len==0);
    
    fstr_api_solid_delete(solid);
    fstr_api_param_delete(param);
    hecmw_api_mesh_delete(mesh);

    return 0;
}

int main(void)
{
    step_test();
    return 0;
}
