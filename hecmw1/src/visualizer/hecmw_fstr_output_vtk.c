/*****************************************************************************
 * Copyright (c) 2019 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/
#include "hecmw_fstr_output_vtk.h"

#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include "hecmw_malloc.h"
#include "hecmw_etype.h"
#include "hecmw_vis_mem_util.h"
#include "hecmw_vis_comm_util.h"
#include "hecmw_vis_combine.h"
#include "hecmw_fstr_endian.h"
#include "hecmw_bin_io.h"

/* ParaView uses only 3-component arrays as vectors (e.g. in Warp By Vector), so a 2D displacement is padded with 0. */
static int get_node_out_dof (struct hecmwST_result_data *data, int i)
{
	if (strcmp(data->node_label[i], "DISPLACEMENT") == 0 && data->nn_dof[i] == 2) return 3;
	return data->nn_dof[i];
}

/* the nodes of HEC-MW in the order of the VTK cell, or NULL if both orders are the same */
static const int *get_node_order (int etype)
{
	static const int tri2[6] = {0, 1, 2, 5, 3, 4};
	static const int tetra2[10] = {0, 1, 2, 3, 6, 4, 5, 7, 8, 9};
	static const int prism2[15] = {0, 1, 2, 3, 4, 5, 8, 6, 7, 11, 9, 10, 12, 13, 14};

	switch (etype) {
		case 232:
		case 1032: return tri2;
		case 342:  return tetra2;
		case 352:  return prism2;
		default:   return NULL;
	}
}

void vtk_output (struct hecmwST_local_mesh *mesh, struct hecmwST_result_data *data, char *outfile, char *outfile1, HECMW_Comm VIS_COMM)
{
	int i, j, k;
	long long jS, jE;
	int myrank, petot;
	int n_node, n_elem, shift;
	int data_tot_n, data_tot_e, out_dof;
	char file_pvtu[HECMW_FILENAME_LEN], file_vtu[HECMW_FILENAME_LEN], buf[HECMW_FILENAME_LEN];
	char *p;
	FILE *outfp;

	HECMW_Comm_rank (VIS_COMM, &myrank);
	HECMW_Comm_size (VIS_COMM, &petot);
	n_node = mesh->n_node;
	n_elem = mesh->n_elem;
	data_tot_n = 0;
	for(i=0; i<data->nn_component; i++){
		data_tot_n += data->nn_dof[i];
	}
	data_tot_e = 0;
	for(i=0; i<data->ne_component; i++){
		data_tot_e += data->ne_dof[i];
	}

	p = strrchr(outfile, (int)(unsigned char)'/');
	if(NULL != p){
		outfile = p+1;
	}

	snprintf(file_vtu, sizeof(file_vtu), "%s/%s.%d.vtu", outfile1, outfile, myrank);
	if(HECMW_ctrl_make_subdir(file_vtu)) {
		HECMW_vis_print_exit("ERROR: HEC-MW-VIS-E0009: Cannot open output directory");
	}

	if (myrank == 0) {
		/* output pvtu file */
		snprintf(file_pvtu, sizeof(file_pvtu), "%s.pvtu", outfile1);
		outfp = fopen (file_pvtu, "w");
		if (!outfp)
			HECMW_vis_print_exit("ERROR: HEC-MW-VIS-E0009: Cannot open output file");
		fprintf (outfp, "<?xml version=\"1.0\"?>\n");
		fprintf (outfp, "<VTKFile type=\"PUnstructuredGrid\" version=\"1.0\" byte_order=\"%s\">\n", HECMW_endian_str());
		fprintf (outfp, "<PUnstructuredGrid>\n");
		fprintf (outfp, "<FieldData>\n");
		for(i=0; i<data->ng_component; i++){
			shift=0;
			for(j=0; j<i; j++) shift += data->ng_dof[j];
			fprintf (outfp, "<DataArray type=\"Float32\" Name=\"%s\" NumberOfTuples=\"%d\">",
				strcmp(data->global_label[i], "TOTALTIME") == 0 ? "TimeValue" : data->global_label[i],
				data->ng_dof[i]);
			for(k=0; k<data->ng_dof[i]; k++){
				fprintf (outfp, "%e ", (float)data->global_val_item[k+shift]);
			}
			fprintf (outfp, "</DataArray>\n");
		}
		fprintf (outfp, "</FieldData>\n");
		fprintf (outfp, "<PPoints>\n");
		fprintf (outfp, "<PDataArray type=\"Float32\" NumberOfComponents=\"3\"/>\n");
		fprintf (outfp, "</PPoints>\n");
		fprintf (outfp, "<PCells>\n");
		fprintf (outfp, "<PDataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\"/>\n");
		fprintf (outfp, "<PDataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\"/>\n");
		fprintf (outfp, "<PDataArray type=\"UInt8\" Name=\"types\" format=\"ascii\"/>\n");
		fprintf (outfp, "</PCells>\n");
		fprintf (outfp, "<PPointData>\n");
		for(i=0; i<data->nn_component; i++){
			if(
				strcmp(data->node_label[i], "NodalPrincipalSTRAIN") == 0 ||
				strcmp(data->node_label[i], "NodalPrincipalSTRESS") == 0
			) {
				fprintf (outfp, "<PDataArray type=\"Float32\" Name=\"%s\" NumberOfComponents=\"%d\" ComponentName0=\"1st\" ComponentName1=\"2nd\" ComponentName2=\"3rd\" format=\"ascii\"/>\n", data->node_label[i], get_node_out_dof(data, i));
			} else {
				fprintf (outfp, "<PDataArray type=\"Float32\" Name=\"%s\" NumberOfComponents=\"%d\" format=\"ascii\"/>\n", data->node_label[i], get_node_out_dof(data, i));
			}
		}
		fprintf (outfp, "</PPointData>\n");
		fprintf (outfp, "<PCellData>\n");
		fprintf (outfp, "<PDataArray type=\"Int16\" Name=\"Mesh_Type\" NumberOfComponents=\"1\" format=\"ascii\"/>\n");
		for(i=0; i<data->ne_component; i++){
			if(
				strcmp(data->elem_label[i], "ElementalPrincipalSTRAIN") == 0 ||
				strcmp(data->elem_label[i], "ElementalPrincipalSTRESS") == 0
			) {
				fprintf (outfp, "<PDataArray type=\"Float32\" Name=\"%s\" NumberOfComponents=\"%d\" ComponentName0=\"1st\" ComponentName1=\"2nd\" ComponentName2=\"3rd\" format=\"ascii\"/>\n", data->elem_label[i], data->ne_dof[i]);
			} else {
				fprintf (outfp, "<PDataArray type=\"Float32\" Name=\"%s\" NumberOfComponents=\"%d\" format=\"ascii\"/>\n", data->elem_label[i], data->ne_dof[i]);
			}
		}
		fprintf (outfp, "</PCellData>\n");
		for(i=0; i<petot; i++){
			snprintf (buf, sizeof(buf), "./%s/%s.%d.vtu", outfile, outfile, i);
			fprintf (outfp, "<Piece Source=\"%s\"/>\n", buf);
		}
		fprintf (outfp, "</PUnstructuredGrid>\n");
		fprintf (outfp, "</VTKFile>\n");
		fclose (outfp);
	}

	/* output vtu file */
	outfp = fopen (file_vtu, "w");
	if (!outfp)
		HECMW_vis_print_exit("ERROR: HEC-MW-VIS-E0009: Cannot open output file");
	fprintf (outfp, "<?xml version=\"1.0\"?>\n");
	fprintf (outfp, "<VTKFile type=\"UnstructuredGrid\" version=\"1.0\">\n");
	fprintf (outfp, "<UnstructuredGrid>\n");
	fprintf (outfp, "<FieldData>\n");
	for(i=0; i<data->ng_component; i++){
		fprintf (outfp, "<DataArray type=\"Float32\" Name=\"%s\" NumberOfTuples=\"%d\"  >\n",
			strcmp(data->global_label[i], "TOTALTIME") == 0 ? "TimeValue" : data->global_label[i],
			data->ng_dof[i]);
		shift=0;
		for(j=0; j<i; j++){
			shift += data->ng_dof[j];
		}
	for(k=0; k<data->ng_dof[i]; k++){
		fprintf (outfp, "%e ", (float)data->global_val_item[k+shift]);
	}
	fprintf (outfp, "\n");
		fprintf (outfp, "</DataArray>\n");
	}
	fprintf (outfp, "</FieldData>\n");
	fprintf (outfp, "<Piece NumberOfPoints=\"%d\" NumberOfCells=\"%d\">\n", n_node, n_elem);
	fprintf (outfp, "<Points>\n");
	fprintf (outfp, "<DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"ascii\">\n");
	for(i=0; i<n_node; i++){
		fprintf (outfp, "%e %e %e\n", (float)mesh->node[3*i], (float)mesh->node[3*i+1], (float)mesh->node[3*i+2]);
	}
	fprintf (outfp, "</DataArray>\n");
	fprintf (outfp, "</Points>\n");
	fprintf (outfp, "<Cells>\n");
	fprintf (outfp, "<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n");
	for(i=0; i<n_elem; i++){
		jS=mesh->elem_node_index[i];
		jE=mesh->elem_node_index[i+1];
		shift=0;
		if(mesh->elem_type[i]==641) shift=2;
		if(mesh->elem_type[i]==761) shift=3;
		if(mesh->elem_type[i]==781) shift=4;
		{
			long long jj;
			const int *order = get_node_order(mesh->elem_type[i]);
			if(order){
				for(jj=jS; jj<jE-shift; jj++){
					fprintf (outfp, "%d ", mesh->elem_node_item[jS+order[jj-jS]]-1);
				}
			}else{
				for(jj=jS; jj<jE-shift; jj++){
					fprintf (outfp, "%d ", mesh->elem_node_item[jj]-1);
				}
			}
		}
		fprintf (outfp, "\n");
	}
	fprintf (outfp, "</DataArray>\n");
	fprintf (outfp, "<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n");
	shift=0;
	for(i=0; i<n_elem; i++){
		if(mesh->elem_type[i]==641) shift+=2;
		if(mesh->elem_type[i]==761) shift+=3;
		if(mesh->elem_type[i]==781) shift+=4;
		fprintf (outfp, "%lld ", mesh->elem_node_index[i+1]-shift);
	}
	fprintf (outfp, "\n");
	fprintf (outfp, "</DataArray>\n");
	fprintf (outfp, "<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n");
	for(i=0; i<n_elem; i++){
		fprintf (outfp, "%d ", HECMW_get_etype_vtk_shape(mesh->elem_type[i]));
	}
	fprintf (outfp, "\n");
	fprintf (outfp, "</DataArray>\n");
	fprintf (outfp, "</Cells>\n");
	fprintf (outfp, "<PointData>\n");
	for(i=0; i<data->nn_component; i++){
		shift=0;
		for(j=0; j<i; j++){
			shift += data->nn_dof[j];
		}
		out_dof = get_node_out_dof(data, i);
		fprintf (outfp, "<DataArray type=\"Float32\" Name=\"%s\" NumberOfComponents=\"%d\" format=\"ascii\">\n", data->node_label[i], out_dof);
		for(j=0; j<n_node; j++){
			for(k=0; k<out_dof; k++){
				fprintf (outfp, "%e ", k < data->nn_dof[i] ? (float)data->node_val_item[j*data_tot_n+k+shift] : 0.0f);
			}
			fprintf (outfp, "\n");
		}
		fprintf (outfp, "</DataArray>\n");
	}
	fprintf (outfp, "</PointData>\n");
	fprintf (outfp, "<CellData>\n");
	fprintf (outfp, "<DataArray type=\"Int16\" Name=\"Mesh_Type\" NumberOfComponents=\"1\" format=\"ascii\">\n");
	for(i=0; i<n_elem; i++){
		fprintf (outfp, "%d ", mesh->elem_type[i]);
	}
	fprintf (outfp, "\n");
	fprintf (outfp, "</DataArray>\n");
	for(i=0; i<data->ne_component; i++){
		fprintf (outfp, "<DataArray type=\"Float32\" Name=\"%s\" NumberOfComponents=\"%d\" format=\"ascii\">\n", data->elem_label[i], data->ne_dof[i]);
		shift=0;
		for(j=0; j<i; j++){
			shift += data->ne_dof[j];
		}
		for(j=0; j<n_elem; j++){
			for(k=0; k<data->ne_dof[i]; k++){
				fprintf (outfp, "%e ", (float)data->elem_val_item[j*data_tot_e+k+shift]);
			}
			fprintf (outfp, "\n");
		}
		fprintf (outfp, "</DataArray>\n");
	}
	fprintf (outfp, "</CellData>\n");
	fprintf (outfp, "</Piece>\n");
	fprintf (outfp, "</UnstructuredGrid>\n");
	fprintf (outfp, "</VTKFile>\n");
	fclose (outfp);
}

void bin_vtk_output (struct hecmwST_local_mesh *mesh, struct hecmwST_result_data *data, char *outfile, char *outfile1, HECMW_Comm VIS_COMM)
{
	int i, j, k;
	long long jS, jE;
	int myrank, petot;
	int n_node, n_elem, shift;
	int data_tot_n, data_tot_e, in, ioffset, out_dof;
	int *offset;
	uint32_t uint32;
	uint64_t uint64;
	float val;
	char file_pvtu[HECMW_FILENAME_LEN], file_vtu[HECMW_FILENAME_LEN], buf[HECMW_FILENAME_LEN];
	FILE *outfp;

	HECMW_Comm_rank (VIS_COMM, &myrank);
	HECMW_Comm_size (VIS_COMM, &petot);
	n_node = mesh->n_node;
	n_elem = mesh->n_elem;
	data_tot_n = 0;
	for(i=0; i<data->nn_component; i++){
		data_tot_n += data->nn_dof[i];
	}
	data_tot_e = 0;
	for(i=0; i<data->ne_component; i++){
		data_tot_e += data->ne_dof[i];
	}

	snprintf(file_vtu,  sizeof(file_vtu), "%s/%s.%d.vtu", outfile1, outfile, myrank);
	if(HECMW_ctrl_make_subdir(file_vtu)) {
		HECMW_vis_print_exit("ERROR: HEC-MW-VIS-E0009: Cannot open output directory");
	}

	if (myrank == 0) {
		/* output pvtu file */
		snprintf(file_pvtu, sizeof(file_pvtu), "%s.pvtu", outfile1);
		outfp = fopen (file_pvtu, "wb");
		if (!outfp)
			HECMW_vis_print_exit("ERROR: HEC-MW-VIS-E0009: Cannot open output file");
		fprintf (outfp, "<?xml version=\"1.0\"?>\n");
		fprintf (outfp, "<VTKFile type=\"PUnstructuredGrid\" version=\"1.0\" byte_order=\"%s\" header_type=\"UInt32\">\n", HECMW_endian_str());
		fprintf (outfp, "<PUnstructuredGrid>\n");
		fprintf (outfp, "<FieldData>\n");
		for(i=0; i<data->ng_component; i++){
			shift=0;
			for(j=0; j<i; j++) shift += data->ng_dof[j];
			fprintf (outfp, "<DataArray type=\"Float32\" Name=\"%s\" NumberOfTuples=\"%d\">",
				strcmp(data->global_label[i], "TOTALTIME") == 0 ? "TimeValue" : data->global_label[i],
				data->ng_dof[i]);
			for(k=0; k<data->ng_dof[i]; k++){
				fprintf (outfp, "%e ", (float)data->global_val_item[k+shift]);
			}
			fprintf (outfp, "</DataArray>\n");
		}
		fprintf (outfp, "</FieldData>\n");
		fprintf (outfp, "<PPoints>\n");
		fprintf (outfp, "<PDataArray type=\"Float32\" NumberOfComponents=\"3\"/>\n");
		fprintf (outfp, "</PPoints>\n");
		fprintf (outfp, "<PCells>\n");
		fprintf (outfp, "<PDataArray type=\"Int32\" Name=\"connectivity\" format=\"appended\"/>\n");
		fprintf (outfp, "<PDataArray type=\"Int32\" Name=\"offsets\" format=\"appended\"/>\n");
		fprintf (outfp, "<PDataArray type=\"Int32\" Name=\"types\" format=\"appended\"/>\n");
		fprintf (outfp, "</PCells>\n");
		fprintf (outfp, "<PPointData>\n");
		for(i=0; i<data->nn_component; i++){
			if(
				strcmp(data->node_label[i], "NodalPrincipalSTRAIN") == 0 ||
				strcmp(data->node_label[i], "NodalPrincipalSTRESS") == 0
			) {
				fprintf (outfp, "<PDataArray type=\"Float32\" Name=\"%s\" NumberOfComponents=\"%d\" ComponentName0=\"1st\" ComponentName1=\"2nd\" ComponentName2=\"3rd\" format=\"appended\"/>\n", data->node_label[i], get_node_out_dof(data, i));
			} else {
				fprintf (outfp, "<PDataArray type=\"Float32\" Name=\"%s\" NumberOfComponents=\"%d\" format=\"appended\"/>\n", data->node_label[i], get_node_out_dof(data, i));
			}
		}
		fprintf (outfp, "</PPointData>\n");
		fprintf (outfp, "<PCellData>\n");
		for(i=0; i<data->ne_component; i++){
			if(
				strcmp(data->elem_label[i], "ElementalPrincipalSTRAIN") == 0 ||
				strcmp(data->elem_label[i], "ElementalPrincipalSTRESS") == 0
			) {
				fprintf (outfp, "<PDataArray type=\"Float32\" Name=\"%s\" NumberOfComponents=\"%d\" ComponentName0=\"1st\" ComponentName1=\"2nd\" ComponentName2=\"3rd\" format=\"appended\"/>\n", data->elem_label[i], data->ne_dof[i]);
			} else {
				fprintf (outfp, "<PDataArray type=\"Float32\" Name=\"%s\" NumberOfComponents=\"%d\" format=\"appended\"/>\n", data->elem_label[i], data->ne_dof[i]);
			}
		}
		fprintf (outfp, "<PDataArray type=\"Int32\" Name=\"Mesh_Type\" NumberOfComponents=\"1\" format=\"appended\"/>\n");
		fprintf (outfp, "</PCellData>\n");
		for(i=0; i<petot; i++){
			snprintf (buf, sizeof(buf), "./%s/%s.%d.vtu", outfile, outfile, i);
			fprintf (outfp, "<Piece Source=\"%s\"/>\n", buf);
		}
		fprintf (outfp, "</PUnstructuredGrid>\n");
		fprintf (outfp, "</VTKFile>\n");
		fclose (outfp);
	}

	/* output vtu file */
	ioffset = 5 + data->nn_component + data->ne_component;
	offset = HECMW_malloc(sizeof(int)*ioffset);

	uint64 = 0;
	for(i=0; i<n_elem; i++){
		jS=mesh->elem_node_index[i];
		jE=mesh->elem_node_index[i+1];
		shift=0;
		if(mesh->elem_type[i]==641) shift=2;
		if(mesh->elem_type[i]==761) shift=3;
		if(mesh->elem_type[i]==781) shift=4;
		uint64 += jE-shift-jS;
	}

	offset[0] = 0;
	offset[1] = offset[0] + sizeof(int) + 3*n_node   *sizeof(float);
	offset[2] = offset[1] + sizeof(int) + (int)uint64*sizeof(int);
	offset[3] = offset[2] + sizeof(int) + n_elem     *sizeof(int);
	offset[4] = offset[3] + sizeof(int) + n_elem     *sizeof(int);
	for(i=0; i<data->nn_component; i++){
		offset[5+i] = offset[4+i] + sizeof(int) + get_node_out_dof(data, i)*n_node*sizeof(int);
	}
	for(i=0; i<data->ne_component; i++){
		offset[5+data->nn_component+i] = offset[4+data->nn_component+i] + sizeof(int) + data->ne_dof[i]*n_elem*sizeof(int);
	}

	outfp = fopen (file_vtu, "wb");
	if (!outfp)
		HECMW_vis_print_exit("ERROR: HEC-MW-VIS-E0009: Cannot open output file");
	fprintf (outfp, "<?xml version=\"1.0\"?>\n");
	fprintf (outfp, "<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"%s\" header_type=\"UInt32\">\n", HECMW_endian_str());
	fprintf (outfp, "<UnstructuredGrid>\n");
	fprintf (outfp, "<FieldData>\n");
	for(i=0; i<data->ng_component; i++){
		fprintf (outfp, "<DataArray type=\"Float32\" Name=\"%s\" NumberOfTuples=\"%d\"  >\n",
			strcmp(data->global_label[i], "TOTALTIME") == 0 ? "TimeValue" : data->global_label[i],
			data->ng_dof[i]);
		shift=0;
		for(j=0; j<i; j++){
			shift += data->ng_dof[j];
		}
	for(k=0; k<data->ng_dof[i]; k++){
		fprintf (outfp, "%e ", (float)data->global_val_item[k+shift]);
	}
	fprintf (outfp, "\n");
		fprintf (outfp, "</DataArray>\n");
	}
	fprintf (outfp, "</FieldData>\n");
	fprintf (outfp, "<Piece NumberOfPoints=\"%d\" NumberOfCells=\"%d\">\n", n_node, n_elem);
	fprintf (outfp, "<Points>\n");
	fprintf (outfp, "<DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"appended\" offset=\"%d\">\n", offset[0]);
	fprintf (outfp, "</DataArray>\n");
	fprintf (outfp, "</Points>\n");
	fprintf (outfp, "<Cells>\n");
	fprintf (outfp, "<DataArray type=\"Int32\" Name=\"connectivity\" format=\"appended\" offset=\"%d\">\n", offset[1]);
	fprintf (outfp, "</DataArray>\n");
	fprintf (outfp, "<DataArray type=\"Int32\" Name=\"offsets\" format=\"appended\" offset=\"%d\">\n", offset[2]);
	fprintf (outfp, "</DataArray>\n");
	fprintf (outfp, "<DataArray type=\"Int32\" Name=\"types\" format=\"appended\" offset=\"%d\">\n", offset[3]);
	fprintf (outfp, "</DataArray>\n");
	fprintf (outfp, "</Cells>\n");
	fprintf (outfp, "<PointData>\n");

	for(i=0; i<data->nn_component; i++){
		fprintf (outfp, "<DataArray type=\"Float32\" Name=\"%s\" NumberOfComponents=\"%d\" format=\"appended\" offset=\"%d\">\n", data->node_label[i], get_node_out_dof(data, i), offset[4+i]);
		fprintf (outfp, "</DataArray>\n");
	}

	fprintf (outfp, "</PointData>\n");
	fprintf (outfp, "<CellData>\n");
	for(i=0; i<data->ne_component; i++){
		fprintf (outfp, "<DataArray type=\"Float32\" Name=\"%s\" NumberOfComponents=\"%d\" format=\"appended\" offset=\"%d\">\n", data->elem_label[i], data->ne_dof[i], offset[4+data->nn_component+i]);
		fprintf (outfp, "</DataArray>\n");
	}

	fprintf (outfp, "<DataArray type=\"Int32\" Name=\"Mesh_Type\" NumberOfComponents=\"1\" format=\"appended\" offset=\"%d\">\n", offset[ioffset-1]);
	fprintf (outfp, "</DataArray>\n");
	fprintf (outfp, "</CellData>\n");
	fprintf (outfp, "</Piece>\n");
	fprintf (outfp, "</UnstructuredGrid>\n");
	fprintf (outfp, "<AppendedData encoding=\"raw\">\n");

	fprintf (outfp, " _");
	uint32 = (uint32_t)(3*n_node*sizeof(float));
	bfwrite (&uint32, sizeof(uint32), 1, outfp);
	for(i=0; i<n_node; i++){
		val = (float)mesh->node[3*i];
		bfwrite (&val, sizeof(float), 1, outfp);
		val = (float)mesh->node[3*i+1];
		bfwrite (&val, sizeof(float), 1, outfp);
		val = (float)mesh->node[3*i+2];
		bfwrite (&val, sizeof(float), 1, outfp);
	}

	uint32 = (uint32_t)(uint64*sizeof(int));
	bfwrite (&uint32, sizeof(uint32), 1, outfp);
	for(i=0; i<n_elem; i++){
		jS=mesh->elem_node_index[i];
		jE=mesh->elem_node_index[i+1];
		shift=0;
		if(mesh->elem_type[i]==641) shift=2;
		if(mesh->elem_type[i]==761) shift=3;
		if(mesh->elem_type[i]==781) shift=4;
		{
			long long jj;
			const int *order = get_node_order(mesh->elem_type[i]);
			if(order){
				for(jj=jS; jj<jE-shift; jj++){
					in = (int)mesh->elem_node_item[jS+order[jj-jS]]-1;
					bfwrite (&in, sizeof(int), 1, outfp);
				}
			}else{
				for(jj=jS; jj<jE-shift; jj++){
					in = (int)mesh->elem_node_item[jj]-1;
					bfwrite (&in, sizeof(int), 1, outfp);
				}
			}
		}
	}

	uint32 = (uint32_t)(n_elem*sizeof(int));
	bfwrite (&uint32, sizeof(uint32), 1, outfp);
	shift=0;
	for(i=0; i<n_elem; i++){
		if(mesh->elem_type[i]==641) shift+=2;
		if(mesh->elem_type[i]==761) shift+=3;
		if(mesh->elem_type[i]==781) shift+=4;
		in = (int)mesh->elem_node_index[i+1]-shift;
		bfwrite (&in, sizeof(int), 1, outfp);
	}

	uint32 = (uint32_t)(n_elem*sizeof(int));
	bfwrite (&uint32, sizeof(uint32), 1, outfp);
	for(i=0; i<n_elem; i++){
		in = (int)HECMW_get_etype_vtk_shape(mesh->elem_type[i]);
		bfwrite (&in, sizeof(int), 1, outfp);
	}

	for(i=0; i<data->nn_component; i++){
		out_dof = get_node_out_dof(data, i);
		uint32 = (uint32_t)(out_dof*n_node*sizeof(int));
		bfwrite (&uint32, sizeof(uint32), 1, outfp);

		shift=0;
		for(j=0; j<i; j++){
			shift += data->nn_dof[j];
		}
		for(j=0; j<n_node; j++){
			for(k=0; k<out_dof; k++){
				val = k < data->nn_dof[i] ? (float)data->node_val_item[j*data_tot_n+k+shift] : 0.0f;
				bfwrite (&val, sizeof(float), 1, outfp);
			}
		}
	}

	for(i=0; i<data->ne_component; i++){
		uint32 = (uint32_t)(data->ne_dof[i]*n_elem*sizeof(int));
		bfwrite (&uint32, sizeof(uint32), 1, outfp);

		shift=0;
		for(j=0; j<i; j++){
			shift += data->ne_dof[j];
		}
		for(j=0; j<n_elem; j++){
			for(k=0; k<data->ne_dof[i]; k++){
				val = (float)data->elem_val_item[j*data_tot_e+k+shift];
				bfwrite (&val, sizeof(float), 1, outfp);
			}
		}
	}

	uint32 = (uint32_t)(n_elem*sizeof(int));
	bfwrite (&uint32, sizeof(uint32), 1, outfp);
	for(i=0; i<n_elem; i++){
		in = (int)mesh->elem_type[i];
		bfwrite (&in, sizeof(int), 1, outfp);
	}
	bfwrite_flush (outfp);

	fprintf (outfp, "</AppendedData>\n");
	fprintf (outfp, "</VTKFile>\n");
	fclose (outfp);
}

void HECMW_vtk_output (struct hecmwST_local_mesh *mesh, struct hecmwST_result_data *data, char *outfile, char *outfile1, HECMW_Comm VIS_COMM)
{
	vtk_output (mesh, data, outfile, outfile1, VIS_COMM);
}

void HECMW_bin_vtk_output (struct hecmwST_local_mesh *mesh, struct hecmwST_result_data *data, char *outfile, char *outfile1, HECMW_Comm VIS_COMM)
{
	bin_vtk_output (mesh, data, outfile, outfile1, VIS_COMM);
}
