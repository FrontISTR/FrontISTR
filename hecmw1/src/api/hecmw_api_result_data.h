/*****************************************************************************
 * Copyright (c) 2026 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/
#ifndef hecmw_api_result_dataH
#define hecmw_api_result_dataH

#include "api/hecmw_api_common.h"

typedef struct hecmw_result_handle_t* hecmw_result_handle;

hecmw_result_handle hecmw_api_result_new();
void hecmw_api_result_delete(hecmw_result_handle result);

int hecmw_api_result_ng_component(const hecmw_result_handle result);
void hecmw_api_result_global_val(const hecmw_result_handle result,int i,int* dof,char label[HECMW_NAME_LEN_C],double** value);

int hecmw_api_result_nn_component(const hecmw_result_handle result);
void hecmw_api_result_node_val(const hecmw_result_handle result,int i,int* dim,int* index,int* dof,char label[HECMW_NAME_LEN_C],double** value);

int hecmw_api_result_ne_component(const hecmw_result_handle result);
void hecmw_api_result_elem_val(const hecmw_result_handle result,int i,int* dim,int* index,int* dof,char label[HECMW_NAME_LEN_C],double** value);

#endif
