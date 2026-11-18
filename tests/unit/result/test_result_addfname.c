/*****************************************************************************
 * Copyright (c) 2026 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/

/* HECMW_result_write_by_addfname inserts addfname before the extension of the
 * file name part of the result file header, and leaves the directory part as is. */

#include <stdio.h>
#include <string.h>
#include "hecmw_util.h"
#include "hecmw_struct.h"
#include "hecmw_result.h"

static int check(char *name_ID, char *expected) {
  FILE *fp;

  if (HECMW_result_write_by_addfname(name_ID, "_dif")) {
    fprintf(stderr, "%s: failed to write %s\n", name_ID, expected);
    return 1;
  }
  if ((fp = fopen(expected, "r")) == NULL) {
    fprintf(stderr, "%s: %s is not written\n", name_ID, expected);
    return 1;
  }
  fclose(fp);
  remove(expected);
  printf("%s: %s\n", name_ID, expected);
  return 0;
}

int main(int argc, char **argv) {
  struct hecmwST_local_mesh mesh;
  int node_ID[1] = {1};
  int errors = 0;

  if (argc < 2) {
    fprintf(stderr, "usage: %s <hecmw_ctrl file>\n", argv[0]);
    return 1;
  }
  if (HECMW_init_ex(&argc, &argv, argv[1])) return 1;
  if (HECMW_ctrl_make_subdir("out.dir/model")) return 1;

  memset(&mesh, 0, sizeof(mesh));
  mesh.n_node         = 1;
  mesh.global_node_ID = node_ID;
  if (HECMW_result_init(&mesh, 0, "*fstrresult", "addfname")) return 1;

  errors += check("plain", "model_dif.0.0");
  errors += check("ext", "model_dif.res.0.0");
  errors += check("curdir", "./model_dif.0.0");
  errors += check("dotdir", "out.dir/model_dif.0.0");
  errors += check("dotdir_ext", "out.dir/model_dif.res.0.0");

  HECMW_result_finalize();
  HECMW_finalize();
  return errors ? 1 : 0;
}
