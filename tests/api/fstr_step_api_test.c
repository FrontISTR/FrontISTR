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

int step_test(void)
{
    printf("FrontISTR API Test : step_info\n");
    void* mesh = hecmw_api_mesh_new();
    fstr_param_handle param = fstr_api_param_new();
    fstr_api_param_init(param,mesh);
    fstr_solid_handle solid = fstr_api_solid_new();
    fstr_api_solid_init(solid,mesh,param);
    assert(fstr_api_solid_nstep_tot(solid)==0);
    fstr_api_solid_init_step(solid,3);
    assert(fstr_api_solid_nstep_tot(solid)==3);
    fstr_step_handle step1 = fstr_api_solid_step_info(solid,1);
    fstr_api_step_set_type(step1,STEP_VISCO);
    fstr_api_step_set_substep(step1,12345);
    fstr_step_handle step2 = fstr_api_solid_step_info(solid,2);
    fstr_api_step_set_type(step2,STEP_STATIC);
    fstr_api_step_set_inc_type(step2,STEP_FIXED_INC);
    fstr_api_step_set_max_iter(step2,56789);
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