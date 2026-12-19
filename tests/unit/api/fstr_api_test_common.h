/*****************************************************************************
 * Copyright (c) 2026 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/

#ifndef fstr_api_test_commonH
#define fstr_api_test_commonH

#include "api/hecmw_api_local_mesh.h"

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

#endif
