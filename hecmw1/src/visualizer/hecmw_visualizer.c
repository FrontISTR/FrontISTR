/*****************************************************************************
 * Copyright (c) 2019 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/

#include "hecmw_visualizer.h"

#include <stdio.h>
#include <stdlib.h>
#include "hecmw_vis_mem_util.h"
#include "hecmw_vis_read_control.h"
#include "hecmw_vis_surface_main.h"
#include "hecmw_vis_pvr_main.h"
#include "hecmw_malloc.h"

PSF_link *psf;
PVR_link *pvr;

/* local IDs, starting from 1, of the nodes and elements of the output group;
 * the whole mesh is visualized when n_node_grp is negative */
static int n_node_grp = -1;
static int *node_grp;
static int n_elem_grp;
static int *elem_grp;

void HECMW_visualize_set_group(int n_node, int *node_item, int n_elem,
                               int *elem_item) {
  n_node_grp = n_node;
  node_grp   = node_item;
  n_elem_grp = n_elem;
  elem_grp   = elem_item;
}

/* output types that write the whole mesh as it is */
static int is_whole_mesh_output(int output_type) {
  return (output_type == 5) || (output_type == 6) || (output_type == 8) ||
         (output_type == 9) || (output_type == 10) || (output_type == 15) ||
         (output_type == 16) || (output_type == 18) || (output_type == 19);
}

/* Set node_ID of gmesh to the local IDs among the nodes of the output group in
 * the owner process. The external nodes receive them from the owners. */
static void set_group_node_ID(struct hecmwST_local_mesh *mesh,
                              struct hecmwST_local_mesh *gmesh,
                              HECMW_Comm VIS_COMM) {
  int i, k, js, je, inode, n_export, n_import;
  int *lid, *sendbuf, *recvbuf;
  HECMW_Request *requests;
  HECMW_Status *statuses;

  n_export = (mesh->n_neighbor_pe > 0) ? mesh->export_index[mesh->n_neighbor_pe] : 0;
  n_import = (mesh->n_neighbor_pe > 0) ? mesh->import_index[mesh->n_neighbor_pe] : 0;
  lid      = (int *)HECMW_calloc(mesh->n_node + 1, sizeof(int));
  sendbuf  = (int *)HECMW_malloc(sizeof(int) * (n_export + 1));
  recvbuf  = (int *)HECMW_malloc(sizeof(int) * (n_import + 1));
  requests = (HECMW_Request *)HECMW_malloc(sizeof(HECMW_Request) * (mesh->n_neighbor_pe + 1));
  statuses = (HECMW_Status *)HECMW_malloc(sizeof(HECMW_Status) * (mesh->n_neighbor_pe + 1));
  if ((lid == NULL) || (sendbuf == NULL) || (recvbuf == NULL) ||
      (requests == NULL) || (statuses == NULL))
    HECMW_vis_memory_exit("group mesh: node_ID");

  for (k = 0; k < gmesh->nn_internal; k++) lid[node_grp[k] - 1] = k + 1;

  for (i = 0; i < mesh->n_neighbor_pe; i++) {
    js = mesh->export_index[i];
    je = mesh->export_index[i + 1];
    for (k = js; k < je; k++) sendbuf[k] = lid[mesh->export_item[k] - 1];
    HECMW_Isend(sendbuf + js, je - js, HECMW_INT, mesh->neighbor_pe[i], 0,
                VIS_COMM, requests + i);
  }
  for (i = 0; i < mesh->n_neighbor_pe; i++) {
    js = mesh->import_index[i];
    je = mesh->import_index[i + 1];
    HECMW_Recv(recvbuf + js, je - js, HECMW_INT, mesh->neighbor_pe[i], 0,
               VIS_COMM, statuses + i);
    for (k = js; k < je; k++) lid[mesh->import_item[k] - 1] = recvbuf[k];
  }
  HECMW_Waitall(mesh->n_neighbor_pe, requests, statuses);

  for (k = 0; k < gmesh->n_node; k++) {
    inode                 = node_grp[k] - 1;
    gmesh->node_ID[2 * k] = lid[inode];
  }

  HECMW_free(lid);
  HECMW_free(sendbuf);
  HECMW_free(recvbuf);
  HECMW_free(requests);
  HECMW_free(statuses);
}

/* Copy of mesh and data restricted to the nodes and elements of the output
 * group. The elements of the group have all their nodes in the group, and the
 * members not set here are shared with mesh. */
static void make_group_mesh(struct hecmwST_local_mesh *mesh,
                            struct hecmwST_result_data *data,
                            struct hecmwST_local_mesh *gmesh,
                            struct hecmwST_result_data *gdata,
                            HECMW_Comm VIS_COMM) {
  int i, j, k, inode, icel, nn_comp, ne_comp;
  int *new_node, *is_internal;
  long long jS, jE, count;

  *gmesh = *mesh;
  *gdata = *data;
  nn_comp = 0;
  for (i = 0; i < data->nn_component; i++) nn_comp += data->nn_dof[i];
  ne_comp = 0;
  for (i = 0; i < data->ne_component; i++) ne_comp += data->ne_dof[i];

  new_node    = (int *)HECMW_malloc(sizeof(int) * (mesh->n_node + 1));
  is_internal = (int *)HECMW_calloc(mesh->n_elem + 1, sizeof(int));
  gmesh->node           = (double *)HECMW_malloc(sizeof(double) * 3 * (n_node_grp + 1));
  gmesh->node_ID        = (int *)HECMW_malloc(sizeof(int) * 2 * (n_node_grp + 1));
  gmesh->global_node_ID = (int *)HECMW_malloc(sizeof(int) * (n_node_grp + 1));
  gdata->node_val_item  = (double *)HECMW_malloc(sizeof(double) * nn_comp * (n_node_grp + 1));
  if ((new_node == NULL) || (is_internal == NULL) || (gmesh->node == NULL) ||
      (gmesh->node_ID == NULL) || (gmesh->global_node_ID == NULL) ||
      (gdata->node_val_item == NULL))
    HECMW_vis_memory_exit("group mesh: node");

  gmesh->n_node      = n_node_grp;
  gmesh->nn_internal = 0;
  for (k = 0; k < n_node_grp; k++) {
    inode           = node_grp[k] - 1;
    new_node[inode] = k;
    if (inode < mesh->nn_internal) gmesh->nn_internal++;
    for (j = 0; j < 3; j++) gmesh->node[3 * k + j] = mesh->node[3 * inode + j];
    for (j = 0; j < 2; j++) gmesh->node_ID[2 * k + j] = mesh->node_ID[2 * inode + j];
    gmesh->global_node_ID[k] = mesh->global_node_ID[inode];
    for (j = 0; j < nn_comp; j++)
      gdata->node_val_item[nn_comp * k + j] = data->node_val_item[nn_comp * inode + j];
  }
  set_group_node_ID(mesh, gmesh, VIS_COMM);
  /* the history of refinement counts the nodes of mesh */
  gmesh->n_refine = 0;

  count = 0;
  for (k = 0; k < n_elem_grp; k++) {
    icel = elem_grp[k] - 1;
    count += mesh->elem_node_index[icel + 1] - mesh->elem_node_index[icel];
  }
  gmesh->elem_type          = (int *)HECMW_malloc(sizeof(int) * (n_elem_grp + 1));
  gmesh->elem_ID            = (int *)HECMW_malloc(sizeof(int) * 2 * (n_elem_grp + 1));
  gmesh->global_elem_ID     = (int *)HECMW_malloc(sizeof(int) * (n_elem_grp + 1));
  gmesh->section_ID         = (int *)HECMW_malloc(sizeof(int) * (n_elem_grp + 1));
  gmesh->elem_internal_list = (int *)HECMW_malloc(sizeof(int) * (n_elem_grp + 1));
  gmesh->elem_type_index    = (int *)HECMW_malloc(sizeof(int) * (n_elem_grp + 2));
  gmesh->elem_type_item     = (int *)HECMW_malloc(sizeof(int) * (n_elem_grp + 1));
  gmesh->elem_node_index    = (long long *)HECMW_malloc(sizeof(long long) * (n_elem_grp + 1));
  gmesh->elem_node_item     = (int *)HECMW_malloc(sizeof(int) * (count + 1));
  gdata->elem_val_item      = (double *)HECMW_malloc(sizeof(double) * ne_comp * (n_elem_grp + 1));
  if ((gmesh->elem_type == NULL) || (gmesh->elem_ID == NULL) ||
      (gmesh->global_elem_ID == NULL) || (gmesh->section_ID == NULL) ||
      (gmesh->elem_internal_list == NULL) || (gmesh->elem_type_index == NULL) ||
      (gmesh->elem_type_item == NULL) || (gmesh->elem_node_index == NULL) ||
      (gmesh->elem_node_item == NULL) || (gdata->elem_val_item == NULL))
    HECMW_vis_memory_exit("group mesh: element");

  for (i = 0; i < mesh->ne_internal; i++) is_internal[mesh->elem_internal_list[i] - 1] = 1;
  gmesh->n_elem             = n_elem_grp;
  gmesh->ne_internal        = 0;
  gmesh->n_elem_type        = 0;
  gmesh->elem_type_index[0] = 0;
  gmesh->elem_node_index[0] = 0;
  count = 0;
  for (k = 0; k < n_elem_grp; k++) {
    icel                      = elem_grp[k] - 1;
    gmesh->elem_type[k]       = mesh->elem_type[icel];
    gmesh->elem_ID[2 * k]     = mesh->elem_ID[2 * icel];
    gmesh->elem_ID[2 * k + 1] = mesh->elem_ID[2 * icel + 1];
    gmesh->global_elem_ID[k]  = mesh->global_elem_ID[icel];
    gmesh->section_ID[k]      = mesh->section_ID[icel];
    if (is_internal[icel]) gmesh->elem_internal_list[gmesh->ne_internal++] = k + 1;
    if ((k == 0) || (gmesh->elem_type[k] != gmesh->elem_type[k - 1])) {
      gmesh->elem_type_item[gmesh->n_elem_type] = gmesh->elem_type[k];
      gmesh->n_elem_type++;
    }
    gmesh->elem_type_index[gmesh->n_elem_type] = k + 1;
    jS = mesh->elem_node_index[icel];
    jE = mesh->elem_node_index[icel + 1];
    for (; jS < jE; jS++)
      gmesh->elem_node_item[count++] = new_node[mesh->elem_node_item[jS] - 1] + 1;
    gmesh->elem_node_index[k + 1] = count;
    for (j = 0; j < ne_comp; j++)
      gdata->elem_val_item[ne_comp * k + j] = data->elem_val_item[ne_comp * icel + j];
  }

  HECMW_free(new_node);
  HECMW_free(is_internal);
}

static void free_group_mesh(struct hecmwST_local_mesh *gmesh,
                            struct hecmwST_result_data *gdata) {
  HECMW_free(gmesh->node);
  HECMW_free(gmesh->node_ID);
  HECMW_free(gmesh->global_node_ID);
  HECMW_free(gmesh->elem_type);
  HECMW_free(gmesh->elem_ID);
  HECMW_free(gmesh->global_elem_ID);
  HECMW_free(gmesh->section_ID);
  HECMW_free(gmesh->elem_internal_list);
  HECMW_free(gmesh->elem_type_index);
  HECMW_free(gmesh->elem_type_item);
  HECMW_free(gmesh->elem_node_index);
  HECMW_free(gmesh->elem_node_item);
  HECMW_free(gdata->node_val_item);
  HECMW_free(gdata->elem_val_item);
}

int HECMW_visualize_init(void) {
  return HECMW_visualize_init_by_comm(HECMW_comm_get_comm());
}

int HECMW_visualize_init_by_comm(HECMW_Comm VIS_COMM) {
  FILE *contfp;
  int pesize, mynode;
  char *contfile;

  HECMW_Comm_size(VIS_COMM, &pesize);
  HECMW_Comm_rank(VIS_COMM, &mynode);

  if ((contfp = fopen("hecmw_vis.ini", "r")) == NULL) {
    contfile = HECMW_ctrl_get_control_file("vis_ctrl");
    if ((contfp = fopen(contfile, "r")) == NULL)
      HECMW_vis_print_exit("ERROR: HEC-MW-VIS-E0011: Cannot open control file");
  }

  psf = (PSF_link *)HECMW_malloc(sizeof(PSF_link));
  if (psf == NULL) HECMW_vis_memory_exit("psf");
  psf->next_psf   = NULL;
  psf->num_of_psf = 0;
  pvr             = (PVR_link *)HECMW_malloc(sizeof(PVR_link));
  if (pvr == NULL) HECMW_vis_memory_exit("pvr");
  pvr->next_pvr   = NULL;
  pvr->num_of_pvr = 0;

  HECMW_vis_read_control(contfp, pesize, mynode, psf, pvr);
  fclose(contfp);

  return 0;
}

/* Internal: perform PSF/PVR rendering with given outfile/buf1 base names */
static int visualize_render(struct hecmwST_local_mesh *mesh,
                            struct hecmwST_result_data *data, int timestep,
                            const char *outfile, const char *buf1) {
  int ii;
  char outfile1[HECMW_FILENAME_LEN];
  char body[HECMW_FILENAME_LEN];
  PSF_link *tp1;
  PVR_link *tv1;
  int visual_id, init_flag;
  Parameter_rendering *sr;
  struct surface_module *sf;
  Parameter_vr *vr;
  int stat_para_sf[NUM_CONTROL_PSF], stat_para_vr[NUM_CONTROL_PVR];
  HECMW_Comm VIS_COMM;
  int pesize, mynode;
  struct hecmwST_local_mesh gmesh;
  struct hecmwST_result_data gdata;
  int gmesh_made = 0;
  int n_elem_all;

  HECMW_Comm_dup(mesh->HECMW_COMM, &VIS_COMM);
  HECMW_Comm_size(VIS_COMM, &pesize);
  HECMW_Comm_rank(VIS_COMM, &mynode);

  if (HECMW_ctrl_is_subdir()) {
    if (HECMW_ctrl_make_subdir((char *)outfile)) {
      HECMW_vis_print_exit(
          "ERROR: HEC-MW-VIS-E0009: Cannot open output directory");
    }
  }
  if (psf->num_of_psf > 0) {
    init_flag = 1;
    tp1       = psf->next_psf;
    for (visual_id = 0; visual_id < psf->num_of_psf; visual_id++) {
      if (mynode == 0)
        fprintf(stderr, " Start visualize PSF %d at timestep %d\n",
                visual_id + 1, timestep);
      sf = tp1->sf;
      sr = tp1->sr;
      for (ii            = 0; ii < NUM_CONTROL_PSF; ii++)
        stat_para_sf[ii] = tp1->stat_para[ii];
      tp1                = tp1->next_psf;
      if (psf->num_of_psf > 1) {
        if (timestep >= 1000) {
          snprintf(outfile1, sizeof(outfile1), "%s_psf%d.%d", outfile, visual_id + 1, timestep);
          snprintf(body, sizeof(body), "%s_psf%d.%d", buf1, visual_id + 1, timestep);
        } else if ((timestep >= 100) && (timestep <= 999)) {
          snprintf(outfile1, sizeof(outfile1), "%s_psf%d.0%d", outfile, visual_id + 1, timestep);
          snprintf(body, sizeof(body), "%s_psf%d.0%d", buf1, visual_id + 1, timestep);
        } else if ((timestep >= 10) && (timestep <= 99)) {
          snprintf(outfile1, sizeof(outfile1), "%s_psf%d.00%d", outfile, visual_id + 1, timestep);
          snprintf(body, sizeof(body), "%s_psf%d.00%d", buf1, visual_id + 1, timestep);
        } else if (timestep <= 9) {
          snprintf(outfile1, sizeof(outfile1), "%s_psf%d.000%d", outfile, visual_id + 1, timestep);
          snprintf(body, sizeof(body), "%s_psf%d.000%d", buf1, visual_id + 1, timestep);
        }
      } else {
        if (timestep >= 1000) {
          snprintf(outfile1, sizeof(outfile1), "%s_psf.%d", outfile, timestep);
          snprintf(body, sizeof(body), "%s_psf.%d", buf1, timestep);
        } else if ((timestep >= 100) && (timestep <= 999)) {
          snprintf(outfile1, sizeof(outfile1), "%s_psf.0%d", outfile, timestep);
          snprintf(body, sizeof(body), "%s_psf.0%d", buf1, timestep);
        } else if ((timestep >= 10) && (timestep <= 99)) {
          snprintf(outfile1, sizeof(outfile1), "%s_psf.00%d", outfile, timestep);
          snprintf(body, sizeof(body), "%s_psf.00%d", buf1, timestep);
        } else if (timestep <= 9) {
          snprintf(outfile1, sizeof(outfile1), "%s_psf.000%d", outfile, timestep);
          snprintf(body, sizeof(body), "%s_psf.000%d", buf1, timestep);
        }
      }
      if ((n_node_grp >= 0) && is_whole_mesh_output(sf[1].output_type)) {
        /* NetCDF takes a dimension of length 0 as unlimited, so EXODUS
         * cannot hold a mesh without elements */
        if ((sf[1].output_type == 18) || (sf[1].output_type == 19)) {
          HECMW_Allreduce(&n_elem_grp, &n_elem_all, 1, HECMW_INT, HECMW_SUM,
                          VIS_COMM);
          if (n_elem_all == 0) {
            if (mynode == 0)
              fprintf(stderr,
                      "WARNING: GROUP of !OUTPUT_VIS has no elements; the "
                      "EXODUS output of PSF %d is skipped\n",
                      visual_id + 1);
            init_flag = 0;
            continue;
          }
        }
        if (!gmesh_made) {
          make_group_mesh(mesh, data, &gmesh, &gdata, VIS_COMM);
          gmesh_made = 1;
        }
        HECMW_vis_psf_rendering(&gmesh, &gdata, sf, sr, stat_para_sf,
                                outfile1, sizeof(outfile1), body, VIS_COMM);
      } else {
        if ((n_node_grp >= 0) && (mynode == 0))
          fprintf(stderr,
                  "WARNING: GROUP of !OUTPUT_VIS is not supported by the "
                  "output_type of PSF %d; the whole mesh is output\n",
                  visual_id + 1);
        HECMW_vis_psf_rendering(mesh, data, sf, sr, stat_para_sf,
                                outfile1, sizeof(outfile1), body, VIS_COMM);
      }
      init_flag = 0;
    }
  }
  if (gmesh_made) free_group_mesh(&gmesh, &gdata);
  if (pvr->num_of_pvr > 0) {
    if ((n_node_grp >= 0) && (mynode == 0))
      fprintf(stderr,
              "WARNING: GROUP of !OUTPUT_VIS is not supported by PVR; the "
              "whole mesh is output\n");
    tv1       = pvr->next_pvr;
    init_flag = 1;
    for (visual_id = 0; visual_id < pvr->num_of_pvr; visual_id++) {
      if (mynode == 0)
        fprintf(stderr, " Start visualize PVR %d at timestep %d\n",
                visual_id + 1, timestep);
      vr = tv1->vr;
      for (ii            = 0; ii < NUM_CONTROL_PVR; ii++)
        stat_para_vr[ii] = tv1->stat_para[ii];
      tv1                = tv1->next_pvr;
      if (pvr->num_of_pvr > 1) {
        if (timestep >= 1000)
          snprintf(outfile1, sizeof(outfile1), "%s_pvr%d.%d", outfile, visual_id + 1, timestep);
        else if ((timestep >= 100) && (timestep <= 999))
          snprintf(outfile1, sizeof(outfile1), "%s_pvr%d.0%d", outfile, visual_id + 1, timestep);
        else if ((timestep >= 10) && (timestep <= 99))
          snprintf(outfile1, sizeof(outfile1), "%s_pvr%d.00%d", outfile, visual_id + 1,
                  timestep);
        else if (timestep <= 9)
          snprintf(outfile1, sizeof(outfile1), "%s_pvr%d.000%d", outfile, visual_id + 1,
                  timestep);
      } else {
        if (timestep >= 1000)
          snprintf(outfile1, sizeof(outfile1), "%s_pvr.%d", outfile, timestep);
        else if ((timestep >= 100) && (timestep <= 999))
          snprintf(outfile1, sizeof(outfile1), "%s_pvr.0%d", outfile, timestep);
        else if ((timestep >= 10) && (timestep <= 99))
          snprintf(outfile1, sizeof(outfile1), "%s_pvr.00%d", outfile, timestep);
        else if (timestep <= 9)
          snprintf(outfile1, sizeof(outfile1), "%s_pvr.000%d", outfile, timestep);
      }
      HECMW_vis_pvr_rendering(mesh, data, &timestep, &init_flag,
                              pvr->num_of_pvr, vr, stat_para_vr, outfile1,
                              VIS_COMM);
      init_flag = 0;
    }
  }
  HECMW_Comm_free(&VIS_COMM);

  return 0;
}

int HECMW_visualize(struct hecmwST_local_mesh *mesh,
                    struct hecmwST_result_data *data, int timestep ) {
  char *outfile, *buf1;
  int fg_text, ret;

  outfile = HECMW_ctrl_get_result_fileheader("vis_out", timestep, &fg_text);
  buf1 = HECMW_ctrl_get_result_filebody("vis_out");

  ret = visualize_render(mesh, data, timestep, outfile, buf1);

  HECMW_free(buf1);
  HECMW_free(outfile);

  return ret;
}

int HECMW_visualize_by_addfname(struct hecmwST_local_mesh *mesh,
                                struct hecmwST_result_data *data, int timestep,
                                char *addfname) {
  char *outfile_raw, *buf1_raw;
  char outfile[HECMW_FILENAME_LEN], buf1[HECMW_FILENAME_LEN];
  int fg_text, ret;

  outfile_raw = HECMW_ctrl_get_result_fileheader("vis_out", timestep, &fg_text);
  buf1_raw = HECMW_ctrl_get_result_filebody("vis_out");

  /* Insert addfname suffix */
  snprintf(outfile, sizeof(outfile), "%s%s", outfile_raw, addfname);
  snprintf(buf1, sizeof(buf1), "%s%s", buf1_raw, addfname);
  HECMW_free(outfile_raw);
  HECMW_free(buf1_raw);

  ret = visualize_render(mesh, data, timestep, outfile, buf1);

  return ret;
}

int HECMW_visualize_finalize(void) {
  PSF_link *tp1, *tp2;
  PVR_link *tv1, *tv2;
  int i;

  if (psf->num_of_psf > 0) {
    tp1 = psf->next_psf;
    for (i = 0; i < psf->num_of_psf; i++) {
      tp2 = tp1;
      tp1 = tp1->next_psf;
      HECMW_free(tp2->sf);
      if (tp2->sr->light_point) HECMW_free(tp2->sr->light_point);
      HECMW_free(tp2->sr);
      HECMW_free(tp2);
    }
  }
  HECMW_free(psf);
  if (pvr->num_of_pvr > 0) {
    tv1 = pvr->next_pvr;
    for (i = 0; i < pvr->num_of_pvr; i++) {
      tv2 = tv1;
      tv1 = tv1->next_pvr;
      HECMW_free(tv2->vr);
      HECMW_free(tv2);
    }
  }
  HECMW_free(pvr);

  return 0;
}
