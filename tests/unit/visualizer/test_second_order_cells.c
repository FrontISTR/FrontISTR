/*****************************************************************************
 * Copyright (c) 2026 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/

/* The VTK, BIN_VTK and Exodus output write the second-order elements as second-order cells, with
 * the nodes in the order of each format.
 *
 * The mesh has one element of each type. The cell type is compared with the number that VTK gives
 * to it, and each midside node must be the one that HEC-MW has on the edge where the format has it.
 * The edges are those of the figures of the element library in the manual (HEC-MW), of vtkCellType
 * and the cells of VTK, and of the element types of Exodus II. They are integers, so there is no
 * tolerance. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "hecmw_util.h"
#include "hecmw_struct.h"
#include "hecmw_result.h"
#include "visualizer/hecmw_fstr_output_vtk.h"
#ifdef WITH_NETCDF
#include <netcdf.h>
#include "visualizer/hecmw_fstr_output_exo.h"
#endif

#define N_TYPE 8
#define MAX_NODE 20

/* the two vertices of the edge of each midside node */
typedef const int edges[12][2];

static edges tri_hecmw   = {{2, 3}, {3, 1}, {1, 2}};
static edges tri         = {{1, 2}, {2, 3}, {3, 1}};
static edges quad        = {{1, 2}, {2, 3}, {3, 4}, {4, 1}};
static edges tet_hecmw   = {{2, 3}, {3, 1}, {1, 2}, {1, 4}, {2, 4}, {3, 4}};
static edges tet         = {{1, 2}, {2, 3}, {3, 1}, {1, 4}, {2, 4}, {3, 4}};
static edges prism_hecmw = {{2, 3}, {3, 1}, {1, 2}, {5, 6}, {6, 4}, {4, 5}, {1, 4}, {2, 5}, {3, 6}};
static edges prism_vtk   = {{1, 2}, {2, 3}, {3, 1}, {4, 5}, {5, 6}, {6, 4}, {1, 4}, {2, 5}, {3, 6}};
static edges prism_exo   = {{1, 2}, {2, 3}, {3, 1}, {1, 4}, {2, 5}, {3, 6}, {4, 5}, {5, 6}, {6, 4}};
static edges hexa        = {{1, 2}, {2, 3}, {3, 4}, {4, 1}, {5, 6}, {6, 7}, {7, 8}, {8, 5}, {1, 5}, {2, 6}, {3, 7}, {4, 8}};
static edges hexa_exo    = {{1, 2}, {2, 3}, {3, 4}, {4, 1}, {1, 5}, {2, 6}, {3, 7}, {4, 8}, {5, 6}, {6, 7}, {7, 8}, {8, 5}};

static const struct {
  int etype;
  int n_node;
  int n_vertex;
  int n_edge;
  int vtk_type;
  edges *hecmw;
  edges *vtk;
  edges *exo;
} types[N_TYPE] = {
    {232, 6, 3, 3, 22, &tri_hecmw, &tri, &tri},
    {242, 8, 4, 4, 23, &quad, &quad, &quad},
    {342, 10, 4, 6, 24, &tet_hecmw, &tet, &tet},
    {352, 15, 6, 9, 26, &prism_hecmw, &prism_vtk, &prism_exo},
    {362, 20, 8, 12, 25, &hexa, &hexa, &hexa_exo},
    {743, 9, 4, 4, 28, &quad, &quad, &quad}, /* the last node is at the center */
    {1032, 6, 3, 3, 22, &tri_hecmw, &tri, &tri},
    {1042, 8, 4, 4, 23, &quad, &quad, &quad},
};

/* conn has the nodes of an element that were written, 1 for its first node in HEC-MW */
static int check_nodes(const char *format, int t, const int *conn, edges *expected) {
  int nv = types[t].n_vertex, ne = types[t].n_edge;
  int i, node, errors = 0;

  for (i = 0; i < types[t].n_node; i++) {
    if (i < nv || i >= nv + ne) {
      node = i + 1;
    } else {
      int a = (*expected)[i - nv][0], b = (*expected)[i - nv][1];
      for (node = nv + 1; node <= nv + ne; node++) {
        const int *e = (*types[t].hecmw)[node - nv - 1];
        if ((e[0] == a && e[1] == b) || (e[0] == b && e[1] == a)) break;
      }
    }
    if (conn[i] != node) {
      fprintf(stderr, "%s: %d: node %d is %d, expected %d\n", format, types[t].etype, i + 1, conn[i], node);
      errors++;
    }
  }
  return errors;
}

/* read n integers of a DataArray of a vtu file, whose data are ascii or appended */
static int read_array(const char *file, const char *name, int n, int *val) {
  char *buf, *p, *q, key[64];
  long size;
  int i, ok = 0;
  FILE *fp = fopen(file, "rb");

  if (fp == NULL) return -1;
  fseek(fp, 0, SEEK_END);
  size = ftell(fp);
  rewind(fp);
  buf       = (char *)malloc(size + 1);
  size      = (long)fread(buf, 1, size, fp);
  buf[size] = '\0';
  fclose(fp);

  snprintf(key, sizeof(key), "Name=\"%s\" format=\"", name);
  if ((p = strstr(buf, key)) != NULL) {
    p += strlen(key);
    if (strncmp(p, "ascii\">", 7) == 0) {
      p += 7;
      for (i = 0; i < n; i++, p = q) {
        val[i] = (int)strtol(p, &q, 10);
        if (p == q) break;
      }
      ok = (i == n);
    } else if (sscanf(p, "appended\" offset=\"%d\"", &i) == 1 && (q = strstr(p, "<AppendedData encoding=\"raw\">")) != NULL) {
      /* the number of bytes comes before the data */
      p = strchr(q, '_') + 1 + i;
      if (p + sizeof(int) * (n + 1) <= buf + size) {
        memcpy(&i, p, sizeof(int));
        memcpy(val, p + sizeof(int), sizeof(int) * n);
        ok = (i == (int)sizeof(int) * n);
      }
    }
  }
  free(buf);
  return ok ? 0 : -1;
}

static int check_vtu(const char *format, const char *file, const struct hecmwST_local_mesh *mesh) {
  int *conn, vtk_type[N_TYPE];
  int t, i, first, errors = 0;
  int n = (int)mesh->elem_node_index[N_TYPE];

  conn = (int *)malloc(sizeof(int) * n);
  if (read_array(file, "connectivity", n, conn) || read_array(file, "types", N_TYPE, vtk_type)) {
    fprintf(stderr, "%s: failed to read %s\n", format, file);
    free(conn);
    return 1;
  }
  for (t = 0; t < N_TYPE; t++) {
    if (vtk_type[t] != types[t].vtk_type) {
      fprintf(stderr, "%s: %d: cell type %d, expected %d\n", format, types[t].etype, vtk_type[t], types[t].vtk_type);
      errors++;
    }
    first = (int)mesh->elem_node_index[t];
    for (i = 0; i < types[t].n_node; i++) conn[first + i] -= first - 1; /* 0 is the first node in VTK */
    errors += check_nodes(format, t, conn + first, types[t].vtk);
  }
  free(conn);
  return errors;
}

#ifdef WITH_NETCDF
/* each element type is a block of the file, in the order of the elements */
static int check_exo(const char *format, const char *file, const struct hecmwST_local_mesh *mesh) {
  char name[32];
  int conn[MAX_NODE];
  int t, i, ncid, varid, errors = 0;

  if (nc_open(file, NC_NOWRITE, &ncid) != NC_NOERR) {
    fprintf(stderr, "%s: failed to open %s\n", format, file);
    return 1;
  }
  for (t = 0; t < N_TYPE; t++) {
    snprintf(name, sizeof(name), "connect%d", t + 1);
    if (nc_inq_varid(ncid, name, &varid) != NC_NOERR || nc_get_var_int(ncid, varid, conn) != NC_NOERR) {
      fprintf(stderr, "%s: failed to read %s\n", format, name);
      errors++;
      continue;
    }
    for (i = 0; i < types[t].n_node; i++) conn[i] -= (int)mesh->elem_node_index[t];
    errors += check_nodes(format, t, conn, types[t].exo);
  }
  nc_close(ncid);
  return errors;
}
#endif

int main(int argc, char **argv) {
  struct hecmwST_local_mesh mesh;
  struct hecmwST_result_data data;
  int elem_type[N_TYPE];
  long long elem_node_index[N_TYPE + 1] = {0};
  int elem_node_item[N_TYPE * MAX_NODE];
  double node[3 * N_TYPE * MAX_NODE] = {0.0};
  HECMW_Comm comm;
  int t, i, errors = 0;

  if (HECMW_comm_init(&argc, &argv)) return 1;
  comm = HECMW_comm_get_comm();

  memset(&mesh, 0, sizeof(mesh));
  memset(&data, 0, sizeof(data));
  for (t = 0; t < N_TYPE; t++) {
    elem_type[t]           = types[t].etype;
    elem_node_index[t + 1] = elem_node_index[t] + types[t].n_node;
  }
  mesh.n_elem = N_TYPE;
  mesh.n_node = (int)elem_node_index[N_TYPE];
  for (i = 0; i < mesh.n_node; i++) elem_node_item[i] = i + 1;
  mesh.node            = node;
  mesh.elem_type       = elem_type;
  mesh.elem_node_index = elem_node_index;
  mesh.elem_node_item  = elem_node_item;

  HECMW_vtk_output(&mesh, &data, "vtk", "vtk", comm);
  errors += check_vtu("VTK", "vtk/vtk.0.vtu", &mesh);
  HECMW_bin_vtk_output(&mesh, &data, "bin_vtk", "bin_vtk", comm);
  errors += check_vtu("BIN_VTK", "bin_vtk/bin_vtk.0.vtu", &mesh);
#ifdef WITH_NETCDF
  HECMW_exodus_output(&mesh, &data, "exo", "exo", comm);
  errors += check_exo("EXODUS", "exo_exo/exo.exo", &mesh);
#endif

  HECMW_finalize();
  printf("%d errors\n", errors);
  return errors ? 1 : 0;
}
