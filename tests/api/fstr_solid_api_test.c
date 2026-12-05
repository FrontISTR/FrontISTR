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
    printf("FrontISTR API Test : boundary, velocity, acceleration\n");
    void* mesh = create_mesh_361();
    int ngrp1[] = {
        1,2,3,4,
    };
    hecmw_api_mesh_append_ngrp(mesh,"N1",4,ngrp1);
    int ngrp2[] = {
        5,6,
    };
    hecmw_api_mesh_append_ngrp(mesh,"N2",2,ngrp2);
    int ngrp3[] = {
        7,8,
    };
    hecmw_api_mesh_append_ngrp(mesh,"N3",2,ngrp3);

    void* param = fstr_api_param_new();
    fstr_api_param_init(param,mesh);
    fstr_solid_handle solid = fstr_api_solid_new();
    fstr_api_solid_init(solid,mesh,param);

    int grpid, id, type, amp;
    double val;

    fstr_api_solid_init_boundary(solid,2);
    assert( fstr_api_solid_boundary_ngrp_tot(solid)==2 );
    fstr_api_solid_set_boundary(solid,1,1,1,13,0,-0.01);
    fstr_api_solid_set_boundary(solid,2,1,2,33,1,0.123);
    fstr_api_solid_get_boundary(solid,1,&grpid,&id,&type,&amp,&val);
    assert(grpid==1);
    assert(id==1);
    assert(type==13);
    assert(amp==0);
    assert(val==-0.01);
    fstr_api_solid_get_boundary(solid,2,&grpid,&id,&type,&amp,&val);
    assert(grpid==1);
    assert(id==2);
    assert(type==33);
    assert(amp==1);
    assert(val==0.123);

    fstr_api_solid_init_velocity(solid,1,READ_BY_TIME);
    assert( fstr_api_solid_velocity_ngrp_tot(solid)==1 );
    fstr_api_solid_set_velocity(solid,1,1,3,23,2,0.45);
    fstr_api_solid_get_velocity(solid,1,&grpid,&id,&type,&amp,&val);
    assert(grpid==1);
    assert(id==3);
    assert(type==23);
    assert(amp==2);
    assert(val==0.45);

    fstr_api_solid_init_acceleration(solid,1,READ_BY_STEP);
    assert( fstr_api_solid_acceleration_ngrp_tot(solid)==1 );
    fstr_api_solid_set_acceleration(solid,1,2,1,11,1,0.67);
    fstr_api_solid_get_acceleration(solid,1,&grpid,&id,&type,&amp,&val);
    assert(grpid==2);
    assert(id==1);
    assert(type==11);
    assert(amp==1);
    assert(val==0.67);

    fstr_api_solid_delete(solid);
    fstr_api_param_delete(param);
    hecmw_api_mesh_delete(mesh);
    return 0;
}

int load_test(void)
{
    printf("FrontISTR API Test : cload, dload, temp, spring\n");
    void* mesh = create_mesh_361();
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
        2,3,4,
    };
    hecmw_api_mesh_append_ngrp(mesh,"N2",3,ngrp2);
    int egrp1[] = {
        1,
    };
    hecmw_api_mesh_append_egrp(mesh,"E1",1,egrp1);

    void* param = fstr_api_param_new();
    fstr_api_param_init(param,mesh);

    fstr_solid_handle solid = fstr_api_solid_new();
    fstr_api_solid_init(solid,mesh,param);

    int grpid, id, dof, amp, incremental;
    double val;
    fstr_api_solid_init_cload(solid,1);
    assert( fstr_api_solid_cload_ngrp_tot(solid)==1 );
    fstr_api_solid_set_cload(solid,1,2,2,3,1,0.21);
    fstr_api_solid_get_cload(solid,1,&grpid,&id,&dof,&amp,&val);
    assert(grpid==2);
    assert(id==2);
    assert(dof==3);
    assert(amp==1);
    assert(val==0.21);

    int follow=1;
    fstr_api_solid_init_dload(solid,2,follow);
    assert( fstr_api_solid_dload_ngrp_tot(solid)==2 );
    double s[7] = {
        1.234
    };
    double grav[7] = {
        5.678, 0.7, 0.0, -0.7,
    };
    fstr_api_solid_set_dload(solid,1,1,1,DLOAD_S,1,s);
    fstr_api_solid_set_dload(solid,2,3,1,DLOAD_GRAV,2,grav);
    fstr_solid_dload_type lid;
    double p[7];
    fstr_api_solid_get_dload(solid,1,&grpid,&id,&lid,&amp,p);
    assert(grpid==1);
    assert(id==1);
    assert(lid==DLOAD_S);
    assert(amp==1);
    assert(p[0]==1.234);
    fstr_api_solid_get_dload(solid,2,&grpid,&id,&lid,&amp,p);
    assert(grpid==3);
    assert(id==1);
    assert(lid==DLOAD_GRAV);
    assert(amp==2);
    assert(p[0]==5.678);
    assert(p[1]==0.7);
    assert(p[2]==0.0);
    assert(p[3]==-0.7);

    fstr_api_solid_init_temp(solid,1,0,1,1,READ_BY_STEP,1.0);
    assert(fstr_api_solid_temp_ngrp_tot(solid)==1);
    fstr_api_solid_set_temp(solid,1,2,2,123.4);
    fstr_api_solid_get_temp(solid,1,&grpid,&id,&val);
    assert(grpid==2);
    assert(id==2);
    assert(val==123.4);

    fstr_api_solid_init_spring(solid,1);
    assert(fstr_api_solid_spring_ngrp_tot(solid)==1);
    fstr_api_solid_set_spring(solid,1,3,1,2,2,5.67,1);
    fstr_api_solid_get_spring(solid,1,&grpid,&id,&dof,&amp,&val,&incremental);
    assert(grpid==3);
    assert(id==1);
    assert(dof==2);
    assert(amp==2);
    assert(val==5.67);
    assert(incremental==1);

    fstr_api_solid_delete(solid);
    fstr_api_param_delete(param);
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
