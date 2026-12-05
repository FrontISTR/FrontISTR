/*****************************************************************************
 * Copyright (c) 2026 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/

#undef NDEBUG
#include <stdio.h>
#include <assert.h>
#include "api/hecmw_api_local_mesh.h"
#include "api/fstr_api_param.h"
#include "api/fstr_api_solid.h"

void* create_mesh_361(){
    void* mesh = hecmw_api_mesh_new();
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
    return mesh;
}

int boundary_test(void)
{
    printf("FrontISTR API Test : boundary\n");
    void* mesh = create_mesh_361();
    int ngrp1[] = {
        1,2,3,4,
    };
    hecmw_api_mesh_append_ngrp(mesh,"N1",4,ngrp1);
    int ngrp2[] = {
        5,6,
    };
    hecmw_api_mesh_append_ngrp(mesh,"N2",2,ngrp2);

    void* param = fstr_api_param_new();
    fstr_api_param_init(param,mesh);
    fstr_solid_handle solid = fstr_api_solid_new();
    fstr_api_solid_init(solid,mesh,param);
    fstr_api_solid_init_boundary(solid,2);
    assert( fstr_api_solid_boundary_ngrp_tot(solid)==2 );
    fstr_api_solid_set_boundary(solid,1,1,1,13,0,-0.01);
    fstr_api_solid_set_boundary(solid,2,1,2,33,0,0.123);
    int grpid, id, type, amp;
    double val;
    fstr_api_solid_get_boundary(solid,1,&grpid,&id,&type,&amp,&val);
    assert(grpid==1);
    assert(id==1);
    assert(type==13);
    assert(val==-0.01);
    fstr_api_solid_get_boundary(solid,2,&grpid,&id,&type,&amp,&val);
    assert(grpid==1);
    assert(id==2);
    assert(type==33);
    assert(val==0.123);
    hecmw_api_mesh_delete(mesh);
    return 0;
}

int load_test(void)
{
    printf("FrontISTR API Test : dload\n");
    void* mesh = create_mesh_361();
    int sgrp1[] = {
        1,1,
        1,2,
    };
    hecmw_api_mesh_append_sgrp(mesh,"S1",2,sgrp1);

    void* param = fstr_api_param_new();
    fstr_api_param_init(param,mesh);

    fstr_solid_handle solid = fstr_api_solid_new();
    fstr_api_solid_init(solid,mesh,param);
    int follow=1;
    fstr_api_solid_init_dload(solid,1,follow);
    assert( fstr_api_solid_dload_ngrp_tot(solid)==1 );
    double params[7] = {
        1.234
    };
    fstr_api_solid_set_dload(solid,1,1,1,100,0,params);
    int grpid, id, type, amp;
    fstr_solid_dload_type lid;
    double p[7];
    fstr_api_solid_get_dload(solid,1,&grpid,&id,&lid,&amp,p);
    assert(grpid==1);
    assert(id==1);
    assert(lid==100);
    assert(p[0]==1.234);
    hecmw_api_mesh_delete(mesh);
    return 0;
}

int main(void)
{
    printf("FrontISTR API Test : fstr_solid\n");
    void* mesh1 = hecmw_api_mesh_new();
    void* mesh2 = hecmw_api_mesh_new();
    void* param1 = fstr_api_param_new();
    void* param2 = fstr_api_param_new();
    fstr_api_param_init(param1,mesh1);
    fstr_api_param_init(param2,mesh2);
    fstr_solid_handle solid1 = fstr_api_solid_new();
    fstr_solid_handle solid2 = fstr_api_solid_new();
    fstr_api_solid_init(solid1,mesh1,param1);
    assert(fstr_api_solid_nmaterial_tot(solid1)==0);
    fstr_api_solid_init(solid2,mesh2,param2);
    fstr_api_solid_delete(solid1);
    fstr_api_solid_delete(solid2);
    fstr_api_param_delete(param1);
    fstr_api_param_delete(param2);
    hecmw_api_mesh_delete(mesh1);
    hecmw_api_mesh_delete(mesh2);
    boundary_test();
    load_test();
    return 0;
}
