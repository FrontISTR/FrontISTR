/*****************************************************************************
 * Copyright (c) 2019 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <errno.h>
#include "hecmw_util.h"
#include "hecmw_control.h"
#include "hecmw_inplex.h"
#include "hecmw_io_inp.h"
#include "hecmw_io_mesh.h"
#include "hecmw_io_struct.h"
#include "hecmw_struct.h"
#include "hecmw_config.h"
#include "hecmw_system.h"
#include "hecmw_dist.h"
#include "hecmw_dist_print.h"
#include "hecmw_common.h"
#include "hecmw_path.h"
#include "hecmw_conn_conv.h"
#include "hecmw_map_int.h"
#include "hecmw_varray_int.h"

/*----------------------------------------------------------------------------*/

static char grid_filename[HECMW_FILENAME_LEN + 1]    = "Unknown";
static char include_filename[HECMW_FILENAME_LEN + 1] = "Unknown";
static int is_control_input;

/*----------------------------------------------------------------------------*/

static void do_logging(int loglv, int msgno, int add_location, const char *fmt,
                       va_list ap) {
  char line[HECMW_FILENAME_LEN + 16] = "";
  char msg[HECMW_MSG_LEN + 1];
  char *p;

  HECMW_vsnprintf(msg, sizeof(msg), fmt, ap);
  if (add_location) {
    char *s                = "";
    if (strlen(msg) > 0) s = ": ";
    p = HECMW_inplex_is_including() ? include_filename : grid_filename;
    snprintf(line, sizeof(line), "%s:%d%s", p, HECMW_inplex_get_lineno(), s);
  }
  if (loglv == HECMW_LOG_ERROR) {
    HECMW_set_error(msgno, "%s%s", line, msg);
  } else {
    HECMW_print_msg(loglv, msgno, "%s%s", line, msg);
  }
}

static void set_err_noloc(int msgno, const char *fmt, ...) {
  va_list ap;

  va_start(ap, fmt);
  do_logging(HECMW_LOG_ERROR, msgno, 0, fmt, ap);
  va_end(ap);
}

static void set_err(int msgno, const char *fmt, ...) {
  va_list ap;

  va_start(ap, fmt);
  do_logging(HECMW_LOG_ERROR, msgno, 1, fmt, ap);
  va_end(ap);
}

static void set_err_token(int token, int msgno, const char *fmt, ...) {
  int msg_no;
  va_list ap;

  if (!token) {
    msg_no = HECMW_IO_INP_E0003;
  } else {
    msg_no = msgno;
  }
  va_start(ap, fmt);
  do_logging(HECMW_LOG_ERROR, msg_no, 1, fmt, ap);
  va_end(ap);
}

static void log_warn(int msgno, const char *fmt, ...) {
  va_list ap;

  va_start(ap, fmt);
  do_logging(HECMW_LOG_WARN, msgno, 1, fmt, ap);
  va_end(ap);
}

/*----------------------------------------------------------------------------*/

/* returns 0 at EOF */
static int skip_to_next_keyword(void) {
  int token;
  char *p;

  while ((token = HECMW_inplex_next_token())) {
    p = HECMW_inplex_get_text();
    if (p[0] == '*') break;
  }
  if (token) HECMW_inplex_unput_token(); /* unput *XXXX */
  return token;
}

/* Reads the words of a parameter name up to '=', ',' or NL, joined by a space
 * in upper case, and returns the token after them. A ',' at the end of the
 * keyword line continues it on the next line. */
static int read_param_name(char *name, size_t name_len) {
  int token;
  size_t n = 0;
  char *p;

  name[0] = '\0';
  while ((token = HECMW_inplex_next_token()) == HECMW_INPLEX_NL)
    ;
  while (token && token != '=' && token != ',' && token != HECMW_INPLEX_NL) {
    p = HECMW_inplex_get_text();
    if (n > 0 && n + 1 < name_len) name[n++] = ' ';
    while (*p && n + 1 < name_len) name[n++] = *p++;
    name[n] = '\0';
    token   = HECMW_inplex_next_token();
  }
  HECMW_toupper(name);
  return token;
}

/* Skips the value of a parameter after '=', and returns the token after it */
static int skip_param_value(void) {
  int token;

  while ((token = HECMW_inplex_next_token()) && token != ',' &&
         token != HECMW_INPLEX_NL)
    ;
  return token;
}

/*----------------------------------------------------------------------------*/

typedef struct { int i; } Integer;

static struct hecmw_map_int *elem_type;

/* *SOLID SECTION whose secopt is set after reading all the elements */
static struct solid_sect_data {
  struct hecmw_io_section *sect;
  struct solid_sect_data *next;
} * solidsect;

/* number of the element groups of the sections split from a *SOLID SECTION */
static int n_split_egrp;

static void free_Integer(void *v) {
  Integer *i;
  i = (Integer *)v;
  /* do nothing on members */
  HECMW_free(i);
}

/*----------------------------------------------------------------------------*/

/* The groups made of the numbers of *BOUNDARY, *CLOAD and *DLOAD when the file
 * is only the mesh of a cnt file, which refers to them by these names. They are
 * kept after the file is read, since the files of a mesh share the groups. */
static struct auto_grp_data {
  char name[HECMW_NAME_LEN + 1];
  struct auto_grp_data *next;
} * autongrp, *autoegrp;

static int is_auto_grp(const struct auto_grp_data *grp, const char *name) {
  const struct auto_grp_data *p;

  for (p = grp; p; p = p->next) {
    if (strcmp(p->name, name) == 0) return 1;
  }
  return 0;
}

static int add_auto_grp_data(struct auto_grp_data **grp, const char *name) {
  struct auto_grp_data *p;

  p = HECMW_malloc(sizeof(*p));
  if (p == NULL) {
    set_err(errno, "");
    return -1;
  }
  snprintf(p->name, sizeof(p->name), "%s", name);
  p->next = *grp;
  *grp    = p;
  return 0;
}

static void set_err_auto_ngrp(int msgno, const char *name) {
  set_err(msgno,
          "node set %s has the name of the group made of the node numbers",
          name);
}

static void set_err_auto_egrp(int msgno, const char *name) {
  set_err(msgno,
          "element set %s has the name of the group made of the element numbers",
          name);
}

/* Sets name to that of the group made of the numbers of the id-th card. No cnt
 * file refers to the group when the inp file is read alone, so that its name is
 * a reserved one, which no set of the file has. */
static void make_auto_grp_name(const char *prefix, int id, char *name,
                               size_t name_len) {
  snprintf(name, name_len, "%s%s%d", is_control_input ? "HECMW-" : "", prefix,
           id);
}

static int make_auto_ngrp_name(const char *prefix, int id, int msgno,
                               char *name, size_t name_len) {
  make_auto_grp_name(prefix, id, name, name_len);
  if (is_control_input) return 0;
  if (HECMW_io_get_ngrp(name)) {
    HECMW_inplex_unput_token(); /* unput NL to tell the line of the numbers */
    set_err_auto_ngrp(msgno, name);
    return -1;
  }
  return add_auto_grp_data(&autongrp, name);
}

static int make_auto_egrp_name(const char *prefix, int id, int msgno,
                               char *name, size_t name_len) {
  make_auto_grp_name(prefix, id, name, name_len);
  if (is_control_input) return 0;
  if (HECMW_io_get_egrp(name)) {
    HECMW_inplex_unput_token(); /* unput NL to tell the line of the numbers */
    set_err_auto_egrp(msgno, name);
    return -1;
  }
  return add_auto_grp_data(&autoegrp, name);
}

/*----------------------------------------------------------------------------*/

static struct material_keywords {
  int keyword;
  char *string;
} material_keywords[] = {
    {HECMW_INPLEX_H_CONDUCTIVITY, "*CONDUCTIVITY"},
    {HECMW_INPLEX_H_DENSITY, "*DENSITY"},
    {HECMW_INPLEX_H_ELASTIC, "*ELASTIC"},
    {HECMW_INPLEX_H_SPECIFIC_HEAT, "*SPECIFIC HEAT"},
};

#define N_MAT_KEYS (sizeof(material_keywords) / sizeof(material_keywords[0]))

static int is_material_keyword(int keyword) {
  int i;

  for (i = 0; i < N_MAT_KEYS; i++) {
    if (keyword == material_keywords[i].keyword) return 1;
  }
  return 0;
}

static char *get_material_string(int keyword) {
  int i;

  for (i = 0; i < N_MAT_KEYS; i++) {
    if (keyword == material_keywords[i].keyword) {
      return material_keywords[i].string;
    }
  }
  return NULL;
}

/*----------------------------------------------------------------------------*/

static int flag_material_zone;
/* true: in *MATERIAL to next *MATERIAL or not material keyword */
static char matname[HECMW_NAME_LEN + 1] = "";
static struct material_data {
  int keyword;
  struct hecmw_io_matitem *matitem;
  struct material_data *next;
} * matdata;

/* materials without *ELASTIC, *SPECIFIC HEAT or *CONDUCTIVITY, not registered
 * until all the sections are read */
static struct hecmw_io_material *unregistered_mat;

/* materials of an inp file with the analysis, not registered until all the cards
 * are read, since the items depend on the analysis given after them */
static struct analysis_mat {
  char name[HECMW_NAME_LEN + 1];
  int is_named; /* another material of the name is an error */
  struct material_data *data;
  struct analysis_mat *next;
} * analysis_mat;

/* *HEAT TRANSFER is in an inp file with the analysis */
static int is_heat_transfer;

/* names of the materials of the sections */
static struct mat_name {
  char name[HECMW_NAME_LEN + 1];
  struct mat_name *next;
} * sect_mat;

static int add_mat_name(struct mat_name **list, const char *name) {
  struct mat_name *p, *q;

  for (q = NULL, p = *list; p; p = (q = p)->next) {
    if (strcmp(p->name, name) == 0) return 0;
  }
  p = HECMW_malloc(sizeof(*p));
  if (p == NULL) {
    set_err(errno, "");
    return -1;
  }
  snprintf(p->name, sizeof(p->name), "%s", name);
  p->next = NULL;
  if (q == NULL) {
    *list = p;
  } else {
    q->next = p;
  }
  return 0;
}

static int has_mat_name(struct mat_name *list, const char *name) {
  struct mat_name *p;

  for (p = list; p; p = p->next) {
    if (strcmp(p->name, name) == 0) return 1;
  }
  return 0;
}

static void free_mat_names(struct mat_name **list) {
  struct mat_name *p, *q;

  for (p = *list; p; p = q) {
    q = p->next;
    HECMW_free(p);
  }
  *list = NULL;
}

static int is_material_zone(void) { return flag_material_zone; }

static void set_material_zone(int flag) { flag_material_zone = flag ? 1 : 0; }

static void clear_mat_item(struct hecmw_io_matitem *item) {
  struct hecmw_io_matsubitem *p, *q;

  for (p = item->subitem; p; p = q) {
    q = p->next;
    HECMW_free(p->val);
    HECMW_free(p);
  }
  item->nval    = 0;
  item->subitem = NULL;
}

static void free_mat_item(struct hecmw_io_matitem *item) {
  clear_mat_item(item);
  HECMW_free(item);
}

static int add_mat_data(int keyword, struct hecmw_io_matitem *matitem) {
  int i;
  struct material_data *p, *q, *mdata;

  for (p = matdata; p; p = p->next) {
    if (p->keyword == keyword) break;
  }
  if (p) {
    struct hecmw_io_matitem *item = p->matitem;
    p->matitem                    = matitem; /* update */
    matitem->item                 = item->item;
    free_mat_item(item);
    log_warn(HECMW_IO_INP_W0095, "%s updated for *MATERIAL %s",
             get_material_string(keyword), matname);
    return 0;
  }

  mdata = HECMW_malloc(sizeof(*mdata));
  if (mdata == NULL) {
    set_err(errno, "");
    return -1;
  }

  mdata->keyword = keyword;
  mdata->matitem = matitem;
  mdata->next    = NULL;

  q = NULL;
  for (i = 0, p = matdata; p; p = (q = p)->next, i++)
    ;
  matitem->item = i + 1;
  if (q == NULL) {
    matdata = mdata;
  } else {
    q->next = mdata;
  }

  return 0;
}

static int count_mat_item(void) {
  int n;
  struct material_data *p;

  for (n = 0, p = matdata; p; p = p->next, n++)
    ;
  return n;
}

static int has_mat_data(int keyword) {
  struct material_data *p;

  for (p = matdata; p; p = p->next) {
    if (p->keyword == keyword) return 1;
  }
  return 0;
}

static int has_thermal_mat_data(void) {
  return has_mat_data(HECMW_INPLEX_H_SPECIFIC_HEAT) ||
         has_mat_data(HECMW_INPLEX_H_CONDUCTIVITY);
}

static void remove_mat_data(int keyword) {
  struct material_data *p, *prev;

  for (prev = NULL, p = matdata; p; p = (prev = p)->next) {
    if (p->keyword == keyword) break;
  }
  if (p == NULL) return;
  if (prev) {
    prev->next = p->next;
  } else {
    matdata = p->next;
  }
  free_mat_item(p->matitem);
  HECMW_free(p);
}

/* fstr_get_prop takes item 1 as *ELASTIC and item 2 as *DENSITY */
static void order_structural_mat_data(void) {
  struct material_data *p, *q, *prev;

  for (prev = NULL, p = matdata; p; p = q) {
    q = p->next;
    if (p->keyword == HECMW_INPLEX_H_SPECIFIC_HEAT ||
        p->keyword == HECMW_INPLEX_H_CONDUCTIVITY) {
      HECMW_print_msg(HECMW_LOG_WARN, HECMW_IO_INP_W0099,
                      "%s in *MATERIAL %s with *ELASTIC",
                      get_material_string(p->keyword), matname);
      if (prev) {
        prev->next = q;
      } else {
        matdata = q;
      }
      free_mat_item(p->matitem);
      HECMW_free(p);
    } else if (p->keyword == HECMW_INPLEX_H_ELASTIC && prev) {
      prev->next = q;
      p->next    = matdata;
      matdata    = p;
    } else {
      prev = p;
    }
  }
}

static int set_zero_mat_item(struct hecmw_io_matitem *item) {
  item->subitem = HECMW_calloc(1, sizeof(*item->subitem));
  if (item->subitem) item->subitem->val = HECMW_calloc(1, sizeof(double));
  if (item->subitem == NULL || item->subitem->val == NULL) {
    set_err(errno, "");
    return -1;
  }
  item->nval = 1;
  return 0;
}

/* Without *ELASTIC, items 1, 2 and 3 are *DENSITY, *SPECIFIC HEAT and
 * *CONDUCTIVITY, as heat_init_material takes them, and item 4 is *ELASTIC.
 * An item not given is empty, so that the empty item 4 tells fistr1 that item 1
 * is not *ELASTIC (fstr_mesh_has_elastic). With *HEAT TRANSFER, *DENSITY and
 * *SPECIFIC HEAT not given are 0, since a steady analysis does not need them. */
static int order_nonelastic_mat_data(void) {
  static const int to_head[] = {
      HECMW_INPLEX_H_ELASTIC, HECMW_INPLEX_H_CONDUCTIVITY,
      HECMW_INPLEX_H_SPECIFIC_HEAT, HECMW_INPLEX_H_DENSITY};
  struct material_data *p, *q, *prev;
  struct hecmw_io_matitem *item;
  int i;

  for (i = 0; i < sizeof(to_head) / sizeof(to_head[0]); i++) {
    if (!has_mat_data(to_head[i])) {
      item = HECMW_calloc(1, sizeof(*item));
      if (item == NULL) {
        set_err(errno, "");
        return -1;
      }
      if (is_heat_transfer && (to_head[i] == HECMW_INPLEX_H_DENSITY ||
                               to_head[i] == HECMW_INPLEX_H_SPECIFIC_HEAT)) {
        if (set_zero_mat_item(item)) return -1;
      }
      if (add_mat_data(to_head[i], item)) return -1;
    }
    for (prev = NULL, p = matdata; p; p = q) {
      q = p->next;
      if (p->keyword == to_head[i] && prev) {
        prev->next = q;
        p->next    = matdata;
        matdata    = p;
      } else {
        prev = p;
      }
    }
  }
  return 0;
}

static int regist_material(void) {
  int i, n, has_elastic, has_thermal;
  struct hecmw_io_material *mat = NULL;
  struct hecmw_io_material **last;
  struct material_data *p, *q;

  if (is_heat_transfer) {
    remove_mat_data(HECMW_INPLEX_H_ELASTIC);
    if (!has_mat_data(HECMW_INPLEX_H_CONDUCTIVITY))
      remove_mat_data(HECMW_INPLEX_H_SPECIFIC_HEAT);
  }
  has_elastic = has_mat_data(HECMW_INPLEX_H_ELASTIC);
  has_thermal = has_thermal_mat_data();
  if (has_elastic) {
    order_structural_mat_data();
  } else if (order_nonelastic_mat_data()) {
    return -1;
  }
  n = count_mat_item();

  mat = HECMW_calloc(1, sizeof(*mat) * n);
  if (mat == NULL) {
    set_err(errno, "");
    goto error;
  }

  HECMW_assert(strlen(matname) > 0);

  mat->nitem = n;
  snprintf(mat->name, sizeof(mat->name), "%s", matname);

  mat->item = HECMW_malloc(sizeof(*mat->item) * n);
  if (mat->item == NULL) {
    set_err(errno, "");
    goto error;
  }

  for (i = 0, p = matdata; p; p = q, i++) {
    q                = p->next;
    p->matitem->item = i + 1;
    mat->item[i]     = *p->matitem;
    HECMW_free(p->matitem);
    HECMW_free(p);
  }

  if (has_elastic || has_thermal) {
    if (HECMW_io_add_mat(matname, mat) == NULL) goto error;
  } else {
    for (last = &unregistered_mat; *last; last = &(*last)->next)
      ;
    *last = mat;
  }

  matname[0] = '\0';
  matdata = NULL;

  return 0;
error:
  if (mat) {
    HECMW_free(mat->item);
    HECMW_free(mat);
  }
  return -1;
}

static int keep_analysis_mat(void) {
  struct analysis_mat *p, **last;

  p = HECMW_malloc(sizeof(*p));
  if (p == NULL) {
    set_err(errno, "");
    return -1;
  }
  snprintf(p->name, sizeof(p->name), "%s", matname);
  p->is_named = has_mat_data(HECMW_INPLEX_H_ELASTIC) || has_thermal_mat_data();
  p->data     = matdata;
  p->next     = NULL;
  for (last = &analysis_mat; *last; last = &(*last)->next)
    ;
  *last = p;

  matname[0] = '\0';
  matdata    = NULL;
  return 0;
}

static int is_analysis_mat(const char *name) {
  struct analysis_mat *p;

  for (p = analysis_mat; p; p = p->next) {
    if (p->is_named && strcmp(p->name, name) == 0) return 1;
  }
  return 0;
}

static int regist_analysis_mat(void) {
  struct analysis_mat *p;

  while ((p = analysis_mat)) {
    analysis_mat = p->next;
    snprintf(matname, sizeof(matname), "%s", p->name);
    matdata = p->data;
    HECMW_free(p);
    if (regist_material()) return -1;
  }
  return 0;
}

static int end_material(void) {
  set_material_zone(0);
  return is_control_input ? keep_analysis_mat() : regist_material();
}

static void free_unregistered_mat(struct hecmw_io_material *mat) {
  struct hecmw_io_matsubitem *p, *q;
  int i;

  for (i = 0; i < mat->nitem; i++) {
    for (p = mat->item[i].subitem; p; p = q) {
      q = p->next;
      HECMW_free(p->val);
      HECMW_free(p);
    }
  }
  HECMW_free(mat->item);
  HECMW_free(mat);
}

/* A material without *ELASTIC, *SPECIFIC HEAT or *CONDUCTIVITY, or one without
 * *CONDUCTIVITY with *HEAT TRANSFER, is registered if a section refers to it,
 * and skipped otherwise. */
static int regist_referred_materials(void) {
  struct hecmw_io_material *mat;

  while ((mat = unregistered_mat)) {
    unregistered_mat = mat->next;
    mat->next        = NULL;
    if (has_mat_name(sect_mat, mat->name) && !HECMW_io_get_mat(mat->name)) {
      if (HECMW_io_add_mat(mat->name, mat) == NULL) return -1;
    } else {
      HECMW_print_msg(HECMW_LOG_WARN, HECMW_IO_INP_W0099,
                      "*MATERIAL %s without %s*CONDUCTIVITY", mat->name,
                      is_heat_transfer ? "" : "*ELASTIC, *SPECIFIC HEAT or ");
      free_unregistered_mat(mat);
    }
  }
  return 0;
}

static int read_mat_data_line_common(int nval, int nval_line, double *val,
                                     int errmsgno) {
  int i, token;

  HECMW_assert(nval > 0);
  HECMW_assert(nval_line > 0);
  HECMW_assert(val);

  for (i = 0; i < nval; i++) {
    val[i] = 0.0;
  }
  i = 0;
  while (1) {
    token = HECMW_inplex_next_token();
    if (token != HECMW_INPLEX_DOUBLE && token != HECMW_INPLEX_INT &&
        token != ',' && token != HECMW_INPLEX_NL) {
      set_err_token(token, errmsgno, "VAL or ',' or NL required");
      return -1;
    }
    if (token == HECMW_INPLEX_NL) {
      HECMW_inplex_unput_token();
    } else if (token == ',') {
      i++;
      HECMW_inplex_unput_token();
    } else {
      val[i++] = HECMW_inplex_get_number();
    }

    token = HECMW_inplex_next_token();
    if (token != ',' && token != HECMW_INPLEX_NL) {
      set_err_token(token, errmsgno, "',' or NL required after VAL");
      return -1;
    }

    if (token == HECMW_INPLEX_NL) {
      if (i % nval_line) {
        i += nval_line - (i % nval_line);
      }
    }
    if (i >= nval) {
      if (token == ',') {
        token = HECMW_inplex_next_token();
        if (token != HECMW_INPLEX_NL) {
          set_err_token(token, errmsgno, "NL required");
          return -1;
        }
      }
      break;
    }
  }
  return 0;
}

static int read_mat_data_common(int nval, int nval_line, int temp_col,
                                struct hecmw_io_matitem **matitem, int msgno) {
  int token;
  struct hecmw_io_matitem *item       = NULL;
  struct hecmw_io_matsubitem *subitem = NULL;
  struct hecmw_io_matsubitem *q, *p = NULL;

  item = HECMW_malloc(sizeof(*item));
  if (item == NULL) {
    set_err(errno, "");
    goto error;
  }

  item->item    = -1; /* I don't know */
  item->nval    = temp_col - 1; /* the columns before the temperature */
  item->subitem = NULL;

  while (1) {
    subitem = HECMW_calloc(1, sizeof(*subitem));
    if (subitem == NULL) {
      set_err(errno, "");
      goto error;
    }

    subitem->val = HECMW_malloc(sizeof(*subitem->val) * nval);
    if (subitem->val == NULL) {
      set_err(errno, "");
      goto error;
    }

    if (read_mat_data_line_common(nval, nval_line, subitem->val, msgno))
      goto error;

    subitem->temp = subitem->val[temp_col - 1];
    subitem->next = NULL;

    if (p == NULL) {
      item->subitem = subitem;
    } else {
      p->next = subitem;
    }
    p = subitem;

    token = HECMW_inplex_next_token();
    HECMW_inplex_unput_token();
    if (token != HECMW_INPLEX_DOUBLE && token != HECMW_INPLEX_INT &&
        token != ',') {
      break;
    }
  }
  *matitem = item;

  return 0;
error:
  if (item) {
    for (p = item->subitem; p; p = q) {
      q = p->next;
      HECMW_free(p->val);
      HECMW_free(p);
    }
    HECMW_free(item);
  }
  return -1;
}

/*----------------------------------------------------------------------------*/

static int read_param_dependencies(int *dependencies, int msgno) {
  int token;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, msgno, "'=' required after DEPENDENCIES");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_INT) {
    set_err_token(token, msgno, "Invalid DEPENDENCIES");
    return -1;
  }
  *dependencies = HECMW_inplex_get_number();
  if (*dependencies <= 0) {
    set_err_token(token, msgno, "DEPENDENCIES must be positive integer");
    return -1;
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

static struct etype_conv {
  int inp_etype;
  int hecmw_etype;
  int secopt;
} etype_conv[] = {
    {HECMW_INPLEX_E_B31, 611, 0},
    {HECMW_INPLEX_E_C3D4, 341, 0},    {HECMW_INPLEX_E_C3D6, 351, 0},
    {HECMW_INPLEX_E_C3D8, 361, 23},   {HECMW_INPLEX_E_C3D8I, 361, 21},
    {HECMW_INPLEX_E_C3D8R, 361, 22},  {HECMW_INPLEX_E_C3D20R, 362, 22},
    {HECMW_INPLEX_E_C3D10, 342, 0},   {HECMW_INPLEX_E_C3D15, 352, 0},
    {HECMW_INPLEX_E_C3D20, 362, 20},  {HECMW_INPLEX_E_CAX3, 231, 2},
    {HECMW_INPLEX_E_CAX4, 241, 2},    {HECMW_INPLEX_E_CAX4I, 241, 2},
    {HECMW_INPLEX_E_CAX4R, 241, 12},  {HECMW_INPLEX_E_CAX6, 232, 2},
    {HECMW_INPLEX_E_CAX8, 242, 2},    {HECMW_INPLEX_E_CAX8R, 242, 12},
    {HECMW_INPLEX_E_CPE3, 231, 1},    {HECMW_INPLEX_E_CPE4, 241, 1},
    {HECMW_INPLEX_E_CPE4I, 241, 1},   {HECMW_INPLEX_E_CPE4R, 241, 11},
    {HECMW_INPLEX_E_CPE6, 232, 1},    {HECMW_INPLEX_E_CPE8, 242, 1},
    {HECMW_INPLEX_E_CPE8R, 242, 11},  {HECMW_INPLEX_E_CPS3, 231, 0},
    {HECMW_INPLEX_E_CPS4, 241, 0},    {HECMW_INPLEX_E_CPS4I, 241, 0},
    {HECMW_INPLEX_E_CPS4R, 241, 10},  {HECMW_INPLEX_E_CPS6, 232, 0},
    {HECMW_INPLEX_E_CPS8, 242, 0},    {HECMW_INPLEX_E_CPS8R, 242, 10},
    {HECMW_INPLEX_E_DASHPOT2, 511, 0}, {HECMW_INPLEX_E_DASHPOTA, 511, 0},
    {HECMW_INPLEX_E_DC1D2, 111, 0},   {HECMW_INPLEX_E_DC1D3, 112, 0},
    {HECMW_INPLEX_E_DC2D3, 231, 0},   {HECMW_INPLEX_E_DC2D4, 241, 0},
    {HECMW_INPLEX_E_DC2D6, 232, 0},   {HECMW_INPLEX_E_DC2D8, 242, 0},
    {HECMW_INPLEX_E_DC3D4, 341, 0},   {HECMW_INPLEX_E_DC3D6, 351, 0},
    {HECMW_INPLEX_E_DC3D8, 361, 0},   {HECMW_INPLEX_E_DC3D10, 342, 0},
    {HECMW_INPLEX_E_DC3D15, 352, 0},  {HECMW_INPLEX_E_DC3D20, 362, 0},
    {HECMW_INPLEX_E_DCAX3, 231, 2},   {HECMW_INPLEX_E_DCAX4, 241, 2},
    {HECMW_INPLEX_E_DCAX6, 232, 0},   {HECMW_INPLEX_E_DCAX8, 242, 0},
    {HECMW_INPLEX_E_DINTER4, 541, 0}, {HECMW_INPLEX_E_DINTER8, 542, 0},
    {HECMW_INPLEX_E_DS4, 741, 0},
    {HECMW_INPLEX_E_INTER4, 541, 0},  {HECMW_INPLEX_E_INTER8, 542, 0},
    {HECMW_INPLEX_E_S3R, 731, 0},     {HECMW_INPLEX_E_S4R, 741, 0},
    {HECMW_INPLEX_E_SPRING2, 511, 0},
    {HECMW_INPLEX_E_SPRINGA, 511, 0}, {HECMW_INPLEX_E_T3D2, 111, 0},
    {HECMW_INPLEX_E_T3D3, 112, 0},
};

#define N_ETYPE_CONV (sizeof(etype_conv) / sizeof(etype_conv[0]))

static int get_HECMW_etype(int inp_etype) {
  int i;

  for (i = 0; i < sizeof(etype_conv) / sizeof(etype_conv[0]); i++) {
    if (etype_conv[i].inp_etype == inp_etype) {
      return etype_conv[i].hecmw_etype;
    }
  }
  return -1;
}

static int get_secopt_inp(int inp_etype) {
  int i;

  for (i = 0; i < sizeof(etype_conv) / sizeof(etype_conv[0]); i++) {
    if (etype_conv[i].inp_etype == inp_etype) {
      return etype_conv[i].secopt;
    }
  }
  return -1;
}

/* Returns the secopt of the elements of elset, or -1 if they have different
 * ones. The solid formulations (HECMW_SECT_OPT_SOLID_*) of the elements are
 * put in forms in the order of the element numbers and compared as 0. They are
 * not used if elset has two-dimensional elements. */
static int get_secopt(char *elset, int *forms, int *nform) {
  int i, j, secopt, secopt_prev, has_2d;
  struct hecmw_io_id_array *elem = NULL;

  *nform = 0;

  /* no element in this file */
  if (elem_type == NULL) return 0;

  elem = HECMW_io_get_elem_in_egrp(elset);
  if (elem == NULL) return -1;

  secopt_prev = -1;
  has_2d      = 0;
  for (i = 0; i < elem->n; i++) {
    Integer *type = HECMW_map_int_get(elem_type, elem->id[i]);
    /* skip elements not defined yet; undefined ones are removed from the
     * group with a warning in the post process */
    if (type == NULL) continue;
    if (HECMW_is_etype_surface(get_HECMW_etype(type->i))) has_2d = 1;
    secopt = get_secopt_inp(type->i);
    if (secopt >= HECMW_SECT_OPT_SOLID_FI) {
      for (j = 0; j < *nform && forms[j] != secopt; j++)
        ;
      if (j == *nform) forms[(*nform)++] = secopt;
      secopt = 0;
    }
    if (secopt_prev == -1) {
      secopt_prev = secopt;
    } else {
      if (secopt_prev != secopt) goto error;
    }
  }
  HECMW_free(elem->id);
  HECMW_free(elem);
  if (has_2d) *nform = 0;
  if (*nform > 0) return forms[0];
  return secopt_prev == -1 ? 0 : secopt_prev;
error:
  if (elem) {
    HECMW_free(elem->id);
    HECMW_free(elem);
  }
  return -1;
}

static char *make_split_egrp_name(int id, char *buf, int bufsize) {
  const char *egrpname = "HECMW-SPLIT";

  HECMW_assert(buf);
  HECMW_assert(bufsize > 0);

  snprintf(buf, bufsize, "%s%d", egrpname, id);

  return buf;
}

/* Adds a section for each of the solid formulations forms[1..nform-1] of the
 * elements of sect, which takes over the elements of the formulation from sect
 * by an element group of its own. sect keeps forms[0]. Called after all the
 * sections of the file are added, so that the section numbers of the cards do
 * not change. */
static int split_solid_sect(struct hecmw_io_section *sect, const int *forms,
                            int nform) {
  int i, j, secopt;
  char egrp[HECMW_NAME_LEN + 1];
  struct hecmw_io_id_array *elem = NULL;
  struct hecmw_io_section split;

  elem = HECMW_io_get_elem_in_egrp(sect->egrp);
  if (elem == NULL) return -1;

  for (i = 0; i < elem->n; i++) {
    Integer *type = HECMW_map_int_get(elem_type, elem->id[i]);
    if (type == NULL) continue;
    secopt = get_secopt_inp(type->i);
    for (j = nform - 1; j > 0 && forms[j] != secopt; j--)
      ;
    if (j == 0) continue;
    make_split_egrp_name(n_split_egrp + j, egrp, sizeof(egrp));
    if (HECMW_io_add_egrp(egrp, 1, &elem->id[i]) < 0) goto error;
  }
  HECMW_free(elem->id);
  HECMW_free(elem);

  for (i = 1; i < nform; i++) {
    split = *sect;
    make_split_egrp_name(n_split_egrp + i, split.egrp, sizeof(split.egrp));
    split.secopt     = forms[i];
    split.split_from = sect;
    if (HECMW_io_add_sect(&split) == NULL) return -1;
  }
  n_split_egrp += nform - 1;
  return 0;
error:
  HECMW_free(elem->id);
  HECMW_free(elem);
  return -1;
}

static int add_solid_sect_data(struct hecmw_io_section *sect) {
  struct solid_sect_data *p, *q, *sdata;

  sdata = HECMW_malloc(sizeof(*sdata));
  if (sdata == NULL) {
    set_err(errno, "");
    return -1;
  }

  sdata->sect = sect;
  sdata->next = NULL;

  q = NULL;
  for (p = solidsect; p; p = (q = p)->next)
    ;
  if (q == NULL) {
    solidsect = sdata;
  } else {
    q->next = sdata;
  }

  return 0;
}

/* The elements and the element set of a *SOLID SECTION may be defined after
 * it, so its secopt is set after reading all the elements */
static int set_solid_sect_secopt(void) {
  struct solid_sect_data *p;

  if (elem_type) HECMW_map_int_check_dup(elem_type);

  for (p = solidsect; p; p = p->next) {
    int secopt, nform;
    int forms[N_ETYPE_CONV];
    char *elset = p->sect->egrp;

    if (HECMW_io_get_egrp(elset) == NULL) {
      set_err_noloc(HECMW_IO_E1024, "Element group %s not found", elset);
      return -1;
    }

    secopt = get_secopt(elset, forms, &nform);
    if (secopt < 0) {
      set_err_noloc(HECMW_IO_E1026, "Two or more secopt found in %s", elset);
      return -1;
    }

    p->sect->secopt = secopt;
    if (nform > 1 && split_solid_sect(p->sect, forms, nform)) return -1;
  }

  return 0;
}

static void free_solid_sect_data(void) {
  struct solid_sect_data *p, *q;

  for (p = solidsect; p; p = q) {
    q = p->next;
    HECMW_free(p);
  }
  solidsect = NULL;
}

/*------------------------------------------------------------------------------
  ReadFunc
*/

static int read_input(int msgno_invalid_token) {
  int token;
  char *p;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, msgno_invalid_token, "'=' required after INPUT");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_FILENAME && token != HECMW_INPLEX_NAME) {
    set_err_token(token, msgno_invalid_token, "Invalid filename for INPUT");
    return -1;
  }
  p = HECMW_inplex_get_text();
  if (strlen(p) > HECMW_FILENAME_LEN) {
    set_err(HECMW_IO_E0002, "");
    return -1;
  }
  if (HECMW_is_absolute_path(p)) {
    snprintf(include_filename, sizeof(include_filename), "%s", p);
  } else {
    char separator[10];
    char *dname = HECMW_dirname(grid_filename);
    snprintf(separator, sizeof(separator), "%c", HECMW_get_path_separator());
    if (snprintf(include_filename, sizeof(include_filename), "%s%s%s", dname,
                 separator, p) > HECMW_FILENAME_LEN) {
      set_err(HECMW_IO_E0002, "");
      return -1;
    }
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_amplitude_keyword(void) {
  int token;

  /* *AMPLITUDE */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_AMPLITUDE) {
    set_err_token(token, HECMW_IO_INP_E0100, "*AMPLITUDE required");
    return -1;
  }

  token = HECMW_inplex_next_token();
  if (token != ',') {
    set_err_token(token, HECMW_IO_INP_E0100,
                  "',' required after *AMPLITUDE");
    return -1;
  }
  return 0;
}

static int read_amplitude_param_name(char *name, size_t name_len) {
  int token;
  char *p;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E0100, "'=' required after NAME");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NAME) {
    set_err_token(token, HECMW_IO_INP_E0100,
                  "NAME must begin with a letter");
    return -1;
  }
  p = HECMW_inplex_get_text();
  if (strlen(p) > HECMW_NAME_LEN) {
    set_err(HECMW_IO_E0001, "");
    return -1;
  }
  snprintf(name, name_len, "%s", p);
  HECMW_toupper(name);
  if (HECMW_io_is_reserved_name(name)) {
    set_err(HECMW_IO_E0003, "");
    return -1;
  }
  return 0;
}

static int read_amplitude_param_definition(int *definition) {
  int token;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E0100,
                  "'=' required after DEFINITION");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_K_TABULAR) {
    set_err_token(token, HECMW_IO_INP_E0100, "Invalid DEFINITION");
    return -1;
  }
  *definition = HECMW_AMP_TYPEDEF_TABULAR;
  return 0;
}

static int read_amplitude_param_time(int *time) {
  int token;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E0100, "'=' after TIME required");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_K_STEP_TIME) {
    set_err_token(token, HECMW_IO_INP_E0100, "Invalid TIME");
    return -1;
  }
  *time = HECMW_AMP_TYPETIME_STEP;
  return 0;
}

static int read_amplitude_param_value(int *value) {
  int token;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E0100, "'=' required after VALUE");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token == HECMW_INPLEX_K_RELATIVE) {
    *value = HECMW_AMP_TYPEVAL_RELATIVE;
  } else if (token == HECMW_INPLEX_K_ABSOLUTE) {
    *value = HECMW_AMP_TYPEVAL_ABSOLUTE;
  } else {
    set_err_token(token, HECMW_IO_INP_E0100, "Invalid VALUE");
    return -1;
  }
  return 0;
}

static int read_amplitude_data(char *name, int definition, int time,
                               int value) {
  int i, token;
  enum { NITEM = 4 };

  i = 0;
  while (1) {
    double val, t;

    token = HECMW_inplex_next_token();
    if (i != 0 && token == HECMW_INPLEX_NL) break;
    /* T */
    if (token != HECMW_INPLEX_DOUBLE && token != HECMW_INPLEX_INT &&
        token != ',') {
      set_err_token(token, HECMW_IO_INP_E0100, "T required");
      return -1;
    }
    if (token == ',') {
      t = 0.0;
      HECMW_inplex_unput_token();
    } else {
      t = HECMW_inplex_get_number();
    }

    /* ',' */
    token = HECMW_inplex_next_token();
    if (token != ',') {
      set_err_token(token, HECMW_IO_INP_E0100, "',' required after T");
      return -1;
    }

    /* VAL */
    token = HECMW_inplex_next_token();
    if (token != HECMW_INPLEX_DOUBLE && token != HECMW_INPLEX_INT &&
        token != ',' && token != HECMW_INPLEX_NL) {
      set_err_token(token, HECMW_IO_INP_E0100, "VAL required");
      return -1;
    }
    if (token == ',' || token == HECMW_INPLEX_NL) {
      val = 0.0;
      HECMW_inplex_unput_token();
    } else {
      val = HECMW_inplex_get_number();
    }

    /* add */
    if (HECMW_io_add_amp(name, definition, time, value, val, t) == NULL)
      return -1;

    i++;

    /* ',' or NL */
    token = HECMW_inplex_next_token();
    if (token != ',' && token != HECMW_INPLEX_NL) {
      set_err_token(token, HECMW_IO_INP_E0100, "',' or NL required");
      return -1;
    }
    if (token == ',' && i == NITEM) {
      token = HECMW_inplex_next_token();
      if (token != HECMW_INPLEX_NL) {
        set_err_token(token, HECMW_IO_INP_E0100,
                      "Only %d items allow per line", NITEM);
        return -1;
      }
      break;
    }
    if (token == HECMW_INPLEX_NL) break;
  }

  return 0;
}

static int read_amplitude(void) {
  int token, state;
  int definition                = HECMW_AMP_TYPEDEF_TABULAR;
  int time                      = HECMW_AMP_TYPETIME_STEP;
  int value                     = HECMW_AMP_TYPEVAL_RELATIVE;
  int flag_name                 = 0; /* flag for NAME */
  int flag_input                = 0; /* flag for INPUT */
  char name[HECMW_NAME_LEN + 1] = "";
  enum {
    ST_FINISHED,
    ST_KEYWORD_LINE,
    ST_KEYWORD_LINE_PARAM,
    ST_DATA_INCLUDE,
    ST_DATA_LINE
  };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_amplitude_keyword()) return -1;
      state = ST_KEYWORD_LINE_PARAM;
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_K_NAME) {
        /* must */
        if (read_amplitude_param_name(name, sizeof(name))) return -1;
        flag_name = 1;
      } else if (token == HECMW_INPLEX_K_DEFINITION) {
        /* optional */
        if (read_amplitude_param_definition(&definition)) return -1;
      } else if (token == HECMW_INPLEX_K_TIME) {
        /* optional */
        if (read_amplitude_param_time(&time)) return -1;
      } else if (token == HECMW_INPLEX_K_VALUE) {
        /* optional */
        if (read_amplitude_param_value(&value)) return -1;
      } else if (token == HECMW_INPLEX_K_INPUT) {
        /* optional */
        if (read_input(HECMW_IO_INP_E0100)) return -1;
        flag_input = 1;
      } else {
        set_err_token(token, HECMW_IO_INP_E0100, "Unknown parameter");
        return -1;
      }

      /* check next state */
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_NL) {
        /* check NAME */
        if (!flag_name) {
          set_err(HECMW_IO_INP_E0101, "");
          return -1;
        }
        state = flag_input ? ST_DATA_INCLUDE : ST_DATA_LINE;
      } else if (token == ',') {
        ; /* continue this state */
      } else {
        set_err_token(token, HECMW_IO_INP_E0100, "Unknown parameter");
        return -1;
      }
    } else if (state == ST_DATA_INCLUDE) {
      HECMW_assert(flag_input);
      HECMW_assert(flag_name);
      if (HECMW_inplex_switch_to_include(include_filename)) return -1;
      state = ST_DATA_LINE;
    } else if (state == ST_DATA_LINE) {
      HECMW_assert(flag_name);

      if (read_amplitude_data(name, definition, time, value)) return -1;

      token = HECMW_inplex_next_token();
      if (token != HECMW_INPLEX_DOUBLE && token != HECMW_INPLEX_INT &&
          token != ',') {
        state = ST_FINISHED;
      }
      HECMW_inplex_unput_token();
    } else {
      HECMW_assert(0);
    }
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_elset_keyword(void) {
  int token;

  /* *ELSET */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_ELSET) {
    set_err_token(token, HECMW_IO_INP_E0500, "*ELSET required");
    return -1;
  }

  token = HECMW_inplex_next_token();
  if (token != ',') {
    set_err_token(token, HECMW_IO_INP_E0500, "',' required after *ELSET");
    return -1;
  }
  return 0;
}

static int read_elset_param_elset(char *elset, size_t elset_len, int *isAll) {
  int token;
  char *p;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E0500, "'=' required after ELSET");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NAME) {
    set_err_token(token, HECMW_IO_INP_E0500,
                  "ELSET must begin with a letter");
    return -1;
  }
  p = HECMW_inplex_get_text();
  if (strlen(p) > HECMW_NAME_LEN) {
    set_err(HECMW_IO_E0001, "");
    return -1;
  }
  snprintf(elset, elset_len, "%s", p);
  HECMW_toupper(elset);
  if (HECMW_io_is_reserved_name(elset)) {
    set_err(HECMW_IO_E0003, "");
    return -1;
  }
  if (is_auto_grp(autoegrp, elset)) {
    set_err_auto_egrp(HECMW_IO_INP_E0500, elset);
    return -1;
  }
  if (strcmp(elset, "ALL") == 0) {
    *isAll = 1;
    HECMW_print_msg(HECMW_LOG_WARN, HECMW_IO_W1030, "");
    // return -1;
  }
  return 0;
}

static int read_elset_data(int *nelem, int **elem_array) {
  int token, i, n, *elem;
  char elset[HECMW_NAME_LEN + 1];
  struct hecmw_io_id *head, *prev, *p, *q;
  struct hecmw_io_id_array *ids;

  n    = 0;
  prev = NULL;
  head = NULL;
  elem = NULL;
  ids  = NULL;
  while (1) {
    struct hecmw_io_id *id;

    token = HECMW_inplex_next_token();
    if (n != 0 && token == HECMW_INPLEX_NL) break;

    /* elemX or element set */
    if (token == HECMW_INPLEX_NAME) {
      if (strlen(HECMW_inplex_get_text()) > HECMW_NAME_LEN) {
        set_err(HECMW_IO_E0001, "");
        goto error;
      }
      snprintf(elset, sizeof(elset), "%s", HECMW_inplex_get_text());
      HECMW_toupper(elset);
      ids = HECMW_io_get_elem_in_egrp(elset);
      if (ids == NULL) {
        set_err(HECMW_IO_INP_E0500, "element set %s is not defined", elset);
        goto error;
      }
      for (i = 0; i < ids->n; i++) {
        id = HECMW_malloc(sizeof(*id));
        if (id == NULL) {
          set_err(errno, "");
          goto error;
        }
        id->id   = ids->id[i];
        id->next = NULL;
        if (head == NULL) {
          head = id;
        } else {
          prev->next = id;
        }
        prev = id;
        n++;
      }
      HECMW_free(ids->id);
      HECMW_free(ids);
      ids = NULL;
    } else if (token == HECMW_INPLEX_INT) {
      id = HECMW_malloc(sizeof(*id));
      if (id == NULL) {
        set_err(errno, "");
        goto error;
      }
      id->id   = HECMW_inplex_get_number();
      id->next = NULL;
      if (head == NULL) {
        head = id;
      } else {
        prev->next = id;
      }
      prev = id;
      n++;
    } else {
      set_err_token(token, HECMW_IO_INP_E0500, "Element ID required");
      goto error;
    }

    /* ',' or NL */
    token = HECMW_inplex_next_token();
    if (token != ',' && token != HECMW_INPLEX_NL) {
      set_err_token(token, HECMW_IO_INP_E0500,
                    "',' or NL required after element ID");
      goto error;
    }
    if (token == HECMW_INPLEX_NL) break;
  }
  HECMW_assert(head);
  HECMW_assert(n > 0);

  /* add elem to group */
  elem = HECMW_malloc(sizeof(*elem) * n);
  if (elem == NULL) {
    set_err(errno, "");
    goto error;
  }
  i = 0;
  for (p = head; p; p = q) {
    q         = p->next;
    elem[i++] = p->id;
    HECMW_free(p);
  }
  head = NULL;

  *nelem      = n;
  *elem_array = elem;
  return 0;
error:
  for (p = head; p; p = q) {
    q = p->next;
    HECMW_free(p);
  }
  HECMW_free(elem);
  if (ids) {
    HECMW_free(ids->id);
    HECMW_free(ids);
  }
  return -1;
}

static int read_elset_data_generate(int *nelem, int **elem_array) {
  int token, i, n, id, *elem;
  int elem1, elem2, elem3;

  /* elem1 */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_INT) {
    set_err_token(token, HECMW_IO_INP_E0500, "elem1 required");
    return -1;
  }
  elem1 = HECMW_inplex_get_number();
  if (elem1 <= 0) {
    set_err(HECMW_IO_INP_E0502, "");
    return -1;
  }

  /* ',' */
  token = HECMW_inplex_next_token();
  if (token != ',') {
    set_err_token(token, HECMW_IO_INP_E0500, "',' required after elem1");
    return -1;
  }

  /* elem2 */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_INT) {
    set_err_token(token, HECMW_IO_INP_E0500, "elem2 required");
    return -1;
  }
  elem2 = HECMW_inplex_get_number();
  if (elem2 <= 0) {
    set_err(HECMW_IO_INP_E0502, "");
    return -1;
  }

  /* ',' or NL */
  token = HECMW_inplex_next_token();
  if (token == ',') {
    /* elem3 */
    token = HECMW_inplex_next_token();
    if (token != HECMW_INPLEX_INT) {
      set_err_token(token, HECMW_IO_INP_E0500, "Increment required");
      return -1;
    }
    elem3 = HECMW_inplex_get_number();
    if (elem3 <= 0) {
      set_err(HECMW_IO_INP_E0502, "");
      return -1;
    }

    /* NL */
    token = HECMW_inplex_next_token();
    if (token != HECMW_INPLEX_NL) {
      set_err_token(token, HECMW_IO_INP_E0500,
                    "NL required after increment");
      return -1;
    }
  } else if (token == HECMW_INPLEX_NL) {
    elem3 = 1;
  } else {
    set_err_token(token, HECMW_IO_INP_E0500,
                  "',' or NL required after elem2");
    return -1;
  }
  HECMW_assert(token == HECMW_INPLEX_NL);

  /* make element */
  if (elem1 > elem2) {
    set_err(HECMW_IO_INP_E0503,
            "Cannot generate between %d and %d with an increment of %d", elem1,
            elem2, elem3);
    return -1;
  }
  if ((elem2 - elem1) % elem3) {
    set_err(HECMW_IO_INP_E0503,
            "Cannot generate between %d and %d with an increment of %d", elem1,
            elem2, elem3);
    return -1;
  }

  n    = (elem2 - elem1) / elem3 + 1;
  elem = HECMW_malloc(sizeof(*elem) * n);
  if (elem == NULL) {
    set_err(errno, "");
    return -1;
  }

  i = 0;
  for (id = elem1; id <= elem2; id += elem3) {
    elem[i++] = id;
  }
  HECMW_assert(i == n);

  *nelem      = n;
  *elem_array = elem;
  return 0;
}

static int read_elset(void) {
  int token, state;
  int flag_elset                 = 0; /* flag for ELSET */
  int flag_generate              = 0; /* flag for GENERATE */
  int isAll                      = 0;
  char elset[HECMW_NAME_LEN + 1] = "";
  enum {
    ST_FINISHED,
    ST_KEYWORD_LINE,
    ST_KEYWORD_LINE_PARAM,
    ST_DATA_LINE,
    ST_DATA_LINE_GENERATE
  };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_elset_keyword()) return -1;
      state = ST_KEYWORD_LINE_PARAM;
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_K_ELSET) {
        /* must */
        if (read_elset_param_elset(elset, sizeof(elset), &isAll)) return -1;
        flag_elset = 1;
      } else if (token == HECMW_INPLEX_K_GENERATE) {
        /* optional */
        flag_generate = 1;
      } else {
        set_err_token(token, HECMW_IO_INP_E0500, "Unknown parameter");
        return -1;
      }

      /* check next parameter */
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_NL) {
        /* check */
        if (!flag_elset) {
          set_err(HECMW_IO_INP_E0501, "");
          return -1;
        }
        state = flag_generate ? ST_DATA_LINE_GENERATE : ST_DATA_LINE;
      } else if (token == ',') {
        ; /* continue this state */
      } else {
        set_err_token(token, HECMW_IO_INP_E0500, "Unknown parameter");
        return -1;
      }
    } else if (state == ST_DATA_LINE) {
      int n, *elem;

      HECMW_assert(!flag_generate);
      HECMW_assert(flag_elset);

      if (read_elset_data(&n, &elem)) return -1;

      if (HECMW_io_add_egrp(elset, n, elem) < 0) return -1;
      HECMW_free(elem);

      /* check next state */
      token = HECMW_inplex_next_token();
      if (token != HECMW_INPLEX_INT && token != HECMW_INPLEX_NAME) {
        state = ST_FINISHED;
      } else {
        state = ST_DATA_LINE;
      }
      HECMW_inplex_unput_token();
    } else if (state == ST_DATA_LINE_GENERATE) {
      int n, *elem;

      HECMW_assert(flag_generate);
      HECMW_assert(flag_elset);

      if (read_elset_data_generate(&n, &elem)) return -1;

      if (HECMW_io_add_egrp(elset, n, elem) < 0) return -1;
      HECMW_free(elem);

      /* check next state */
      token = HECMW_inplex_next_token();
      if (token != HECMW_INPLEX_INT) {
        state = ST_FINISHED;
      }
      HECMW_inplex_unput_token();
    } else {
      HECMW_assert(0);
    }
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

/* TYPE of *ELEMENT of the springs and the dashpots, and the card that gives
 * their constant. The types are told by the text, not by tokens of the lexer,
 * so that a set can have the names. SPRING1 is a spring between a node and the
 * ground, which is not an element of the mesh. */
static const struct spring_type {
  const char *name;
  int inp_etype;
  int card;
} spring_type[] = {
    {"SPRING1", HECMW_INPLEX_E_SPRING1, HECMW_INPLEX_H_SPRING},
    {"SPRING2", HECMW_INPLEX_E_SPRING2, HECMW_INPLEX_H_SPRING},
    {"SPRINGA", HECMW_INPLEX_E_SPRINGA, HECMW_INPLEX_H_SPRING},
    {"DASHPOT2", HECMW_INPLEX_E_DASHPOT2, HECMW_INPLEX_H_DASHPOT},
    {"DASHPOTA", HECMW_INPLEX_E_DASHPOTA, HECMW_INPLEX_H_DASHPOT}};

#define N_SPRING_TYPE (sizeof(spring_type) / sizeof(spring_type[0]))

/* *ELEMENT of the springs or the dashpots */
static struct spring_block {
  const struct spring_type *type;
  char loc[HECMW_FILENAME_LEN + 32];
  struct spring_block *next;
} * springblock;

struct spring_elem {
  const struct spring_block *block;
  int node;     /* the node of SPRING1 */
  int is_given; /* a card gives the constant */
};

static struct hecmw_map_int *springelem;

static void free_spring_elem(void *v) { HECMW_free(v); }

/* Sets loc to the line being read and the name of the card in it */
static void make_card_loc(const char *card, char *loc, size_t loc_len) {
  snprintf(loc, loc_len, "%s:%d: %s",
           HECMW_inplex_is_including() ? include_filename : grid_filename,
           HECMW_inplex_get_lineno(), card);
}

/* Sets block to that of the type name, or to NULL for the other types */
static int add_spring_block(const char *name, struct spring_block **block) {
  int i;
  char type[HECMW_NAME_LEN + 1];
  struct spring_block *p;

  *block = NULL;
  snprintf(type, sizeof(type), "%s", name);
  HECMW_toupper(type);
  for (i = 0; i < (int)N_SPRING_TYPE; i++) {
    if (strcmp(type, spring_type[i].name) == 0) break;
  }
  if (i == (int)N_SPRING_TYPE) return 0;

  p = HECMW_malloc(sizeof(*p));
  if (p == NULL) {
    set_err(errno, "");
    return -1;
  }
  p->type = &spring_type[i];
  make_card_loc("*ELEMENT", p->loc, sizeof(p->loc));
  p->next     = springblock;
  springblock = p;
  *block      = p;
  return 0;
}

static int add_spring_elem(const struct spring_block *block, int id, int node) {
  struct spring_elem *p;

  if (springelem == NULL) {
    springelem =
        (struct hecmw_map_int *)HECMW_malloc(sizeof(struct hecmw_map_int));
    if (springelem == NULL) {
      set_err(errno, "");
      return -1;
    }
    if (HECMW_map_int_init(springelem, free_spring_elem)) return -1;
  }
  p = HECMW_malloc(sizeof(*p));
  if (p == NULL) {
    set_err(errno, "");
    return -1;
  }
  p->block    = block;
  p->node     = node;
  p->is_given = 0;
  if (HECMW_map_int_add(springelem, id, p)) return -1;
  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_element_header(void) {
  int token;

  /* *ELEMENT */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_ELEMENT) {
    set_err_token(token, HECMW_IO_INP_E0600, "*ELEMENT required");
    return -1;
  }

  token = HECMW_inplex_next_token();
  if (token != ',') {
    set_err_token(token, HECMW_IO_INP_E0600, "',' required after *ELEMENT");
    return -1;
  }
  return 0;
}

/* The elements solved by a formulation other than that of their names */
static struct other_formulation {
  const char *type;
  const char *solved;
  int warned;
} other_formulation[] = {
    {"CPS4I", "solved as CPS4, without the incompatible modes", 0},
    {"CPE4I", "solved as CPE4, without the incompatible modes", 0},
    {"CAX4I", "solved as CAX4, without the incompatible modes", 0},
    {"S3R", "solved as the MITC3 element, not by the reduced integration", 0},
    {"S4R", "solved as the MITC4 element, not by the reduced integration", 0},
};

#define N_OTHER_FORMULATION \
  (sizeof(other_formulation) / sizeof(other_formulation[0]))

/* Warns once in a file, since a set of elements may be given by many cards */
static void warn_other_formulation(const char *text) {
  char type[HECMW_NAME_LEN + 1];
  size_t i;

  snprintf(type, sizeof(type), "%s", text);
  HECMW_toupper(type);
  for (i = 0; i < N_OTHER_FORMULATION; i++) {
    if (other_formulation[i].warned) continue;
    if (strcmp(other_formulation[i].type, type)) continue;
    log_warn(HECMW_IO_INP_W0097, "*ELEMENT: TYPE=%s is %s", type,
             other_formulation[i].solved);
    other_formulation[i].warned = 1;
  }
}

static int read_element_param_type(int *hecmw_etype, int *inp_etype,
                                   struct spring_block **spring) {
  int token;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E0600, "'=' required after TYPE");
    return -1;
  }
  token         = HECMW_inplex_next_token();
  *inp_etype = token;
  if (token == HECMW_INPLEX_NAME && is_control_input) {
    if (add_spring_block(HECMW_inplex_get_text(), spring)) return -1;
    if (*spring) *inp_etype = (*spring)->type->inp_etype;
  }
  switch (*inp_etype) {
    /* FrontISTR has no stiffness and conductivity of these elements */
    case HECMW_INPLEX_E_B32: /* fall through */
    case HECMW_INPLEX_E_DS8: /* fall through */
    case HECMW_INPLEX_E_S8R:
      set_err(HECMW_IO_INP_E0601, "TYPE=%s is not supported yet",
              HECMW_inplex_get_text());
      return -1;
  }
  *hecmw_etype  = get_HECMW_etype(*inp_etype);
  if (*inp_etype == HECMW_INPLEX_E_SPRING1) return 0;
  if (*hecmw_etype == -1) {
    set_err(HECMW_IO_INP_E0601, "Invalid type: %s", HECMW_inplex_get_text());
    return -1;
  }
  if (HECMW_get_max_node(*hecmw_etype) == -1) {
    set_err(HECMW_IO_INP_E0601, "Invalid type: %s", HECMW_inplex_get_text());
    return -1;
  }
  if (is_control_input) warn_other_formulation(HECMW_inplex_get_text());
  return 0;
}

static int read_element_param_elset(char *elset, size_t elset_len) {
  char *p;
  int token;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E0600, "'=' required after ELSET");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NAME) {
    set_err_token(token, HECMW_IO_INP_E0600,
                  "ELSET must begin with a letter");
    return -1;
  }
  p = HECMW_inplex_get_text();
  if (strlen(p) > HECMW_NAME_LEN) {
    set_err(HECMW_IO_E0001, "");
    return -1;
  }
  snprintf(elset, elset_len, "%s", p);
  HECMW_toupper(elset);
  if (HECMW_io_is_reserved_name(elset)) {
    set_err(HECMW_IO_E0003, "");
    return -1;
  }
  if (is_auto_grp(autoegrp, elset)) {
    set_err_auto_egrp(HECMW_IO_INP_E0600, elset);
    return -1;
  }
  if (strcmp(elset, "ALL") == 0) {
    HECMW_print_msg(HECMW_LOG_WARN, HECMW_IO_W1030, "");
    snprintf(elset, elset_len, "INP_ESET_ALL");
    // return -1;
  }
  return 0;
}

static int read_element_data(int *id, int nnode, int *node) {
  int token, i;

  /* element ID */
  *id   = 0;
  token = HECMW_inplex_next_token();
  if (token == ',') {
    HECMW_inplex_unput_token();
  } else if (token == HECMW_INPLEX_INT) {
    *id = HECMW_inplex_get_number();
  } else {
    set_err_token(token, HECMW_IO_INP_E0600, "");
    return -1;
  }
  if (*id <= 0) {
    set_err_token(token, HECMW_IO_INP_E0603, "");
    return -1;
  }

  /* ',' */
  token = HECMW_inplex_next_token();
  if (token != ',') {
    set_err_token(token, HECMW_IO_INP_E0600, "',' required after element ID");
    return -1;
  }

  /* connectivity */
  i = 0;
  while (1) {
    token = HECMW_inplex_next_token();
    if (i != 0 && token == HECMW_INPLEX_NL) continue;
    node[i] = 0;
    if (token == ',') {
      HECMW_inplex_unput_token();
    } else if (token == HECMW_INPLEX_INT) {
      node[i] = HECMW_inplex_get_number();
    } else {
      set_err(HECMW_IO_INP_E0600, "");
      return -1;
    }
    if (node[i] <= 0) {
      set_err(HECMW_IO_INP_E0604, "");
      return -1;
    }

    if (i == nnode - 1) break;

    /* ',' or NL */
    token = HECMW_inplex_next_token();
    if (token != ',' && token != HECMW_INPLEX_NL) {
      set_err_token(token, HECMW_IO_INP_E0600,
                    "',' or NL required after connectivity");
      return -1;
    }

    i++;
  }

  /* ',' */
  token = HECMW_inplex_next_token();
  if (token != ',') HECMW_inplex_unput_token();
  /* NL */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E0600, "NL required");
    return -1;
  }

  return 0;
}

static int read_element(void) {
  int token, state;
  int id;
  int nnode = 0;
  int node[HECMW_MAX_NODE_MAX];
  int type        = -1; /* INP element type by LEX parameter */
  int hecmw_etype = -1; /* HEC-MW element type */
  int flag_type   = 0;  /* flag for TYPE */
  int flag_elset  = 0;  /* flag for ELSET */
  int flag_input  = 0;  /* flag for INPUT */
  char elset[HECMW_NAME_LEN + 1] = "";
  struct spring_block *spring    = NULL; /* of the springs or the dashpots */
  enum {
    ST_FINISHED,
    ST_KEYWORD_LINE,
    ST_KEYWORD_LINE_PARAM,
    ST_DATA_INCLUDE,
    ST_DATA_LINE,
    ST_DATA_LINE_REGIST
  };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_element_header()) return -1;
      state = ST_KEYWORD_LINE_PARAM;
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_K_TYPE) {
        /* must */
        if (read_element_param_type(&hecmw_etype, &type, &spring)) return -1;
        flag_type = 1;

        /* get # of connectivity */
        nnode = type == HECMW_INPLEX_E_SPRING1
                    ? 1
                    : HECMW_get_max_node(hecmw_etype);
        HECMW_assert(nnode > 0);
        HECMW_assert(nnode <= HECMW_MAX_NODE_MAX);
      } else if (token == HECMW_INPLEX_K_ELSET) {
        /* optional */
        if (read_element_param_elset(elset, sizeof(elset))) return -1;
        flag_elset = 1;
      } else if (token == HECMW_INPLEX_K_INPUT) {
        /* optional */
        if (read_input(HECMW_IO_INP_E0600)) return -1;
        flag_input = 1;
      } else {
        set_err_token(token, HECMW_IO_INP_E0600, "Unknown parameter");
        return -1;
      }

      /* check next state */
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_NL) {
        /* check TYPE */
        if (!flag_type) {
          set_err(HECMW_IO_INP_E0606, "");
          return -1;
        }
        state = flag_input ? ST_DATA_INCLUDE : ST_DATA_LINE;
      } else if (token == ',') {
        ; /* continue this state */
      } else {
        set_err_token(token, HECMW_IO_INP_E0600, "Unknown parameter");
        return -1;
      }
    } else if (state == ST_DATA_INCLUDE) {
      HECMW_assert(flag_input);
      HECMW_assert(flag_type);
      if (HECMW_inplex_switch_to_include(include_filename)) return -1;
      state = ST_DATA_LINE;
    } else if (state == ST_DATA_LINE) {
      HECMW_assert(flag_type);
      if (read_element_data(&id, nnode, node)) return -1;
      state = ST_DATA_LINE_REGIST;
    } else if (state == ST_DATA_LINE_REGIST) {
      Integer *inp_type;

      HECMW_assert(flag_type);

      if (spring && add_spring_elem(spring, id, node[0])) return -1;

      if (type != HECMW_INPLEX_E_SPRING1) {
        /* convert connectivity */
        if (HECMW_convert_connectivity(HECMW_CONNTYPE_INP, hecmw_etype, node))
          return -1;

        /* add element */
        if (HECMW_io_add_elem(id, hecmw_etype, node, 0, NULL) == NULL)
          return -1;

        /* save inp element type for secopt */
        inp_type = HECMW_malloc(sizeof(*inp_type));
        if (inp_type == NULL) {
          set_err(errno, "");
          return -1;
        }
        inp_type->i = type;
        if (elem_type == NULL) {
          elem_type = (struct hecmw_map_int *)HECMW_malloc(
              sizeof(struct hecmw_map_int));
          if (elem_type == NULL) return -1;
          if (HECMW_map_int_init(elem_type, free_Integer)) return -1;
        }
        if (HECMW_map_int_add(elem_type, id, inp_type) < 0) return -1;

        /* add element to egroup */
        if (HECMW_io_add_egrp("ALL", 1, &id) < 0) return -1;
      }

      if (flag_elset) {
        if (HECMW_io_add_egrp(elset, 1, &id) < 0) return -1;
      }

      /* check next state */
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_INT) {
        state = ST_DATA_LINE;
      } else {
        state = ST_FINISHED;
      }
      HECMW_inplex_unput_token();
    } else {
      HECMW_assert(0);
    }
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_equation_keyword(int *token) {
  /* *EQUATION */
  *token = HECMW_inplex_next_token();
  if (*token != HECMW_INPLEX_H_EQUATION) {
    set_err_token(*token, HECMW_IO_INP_E0700, "*EQUATION required");
    return -1;
  }
  *token = HECMW_inplex_next_token();
  if (*token != ',' && *token != HECMW_INPLEX_NL) {
    set_err_token(*token, HECMW_IO_INP_E0700,
                  "',' or NL required after *EQUATION");
    return -1;
  }
  return 0;
}

static int read_equation_data_line1(int *neq) {
  int token;

  /* NEQ */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_INT) {
    set_err_token(token, HECMW_IO_INP_E0700, "required NEQ");
    return -1;
  }
  *neq = HECMW_inplex_get_number();
  if (*neq < 2) {
    set_err(HECMW_IO_INP_E0701, "");
    return -1;
  }

  /* NL */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E0700, "NL required after NEQ");
    return -1;
  }
  return 0;
}

static int read_equation_data_line2(int neq) {
  int i, n, token;
  int is_node = 0;
  int is_ngrp = 0;
  enum { NITEM = 4 };
  struct hecmw_io_mpcitem *mpcitem = NULL;

  mpcitem = HECMW_malloc(sizeof(*mpcitem) * neq);
  if (mpcitem == NULL) {
    set_err(errno, "");
    goto error;
  }

  n = 0; /* items in this line */
  for (i = 0; i < neq; i++) {
    token = HECMW_inplex_next_token();
    if (n != 0 && token == HECMW_INPLEX_NL) {
      n     = 0;
      token = HECMW_inplex_next_token();
    }

    /* nod */
    if (token == HECMW_INPLEX_INT) {
      if (is_ngrp) {
        set_err(HECMW_IO_INP_E0702, "");
        goto error;
      }
      mpcitem[i].node = HECMW_inplex_get_number();
      mpcitem[i].ngrp[0] = '\0';
      is_node = 1;
    } else if (token == HECMW_INPLEX_NAME) {
      char *p = HECMW_inplex_get_text();
      if (is_node) {
        set_err(HECMW_IO_INP_E0702, "");
        goto error;
      }
      if (strlen(p) > HECMW_NAME_LEN) {
        set_err(HECMW_IO_E0001, "");
        goto error;
      }
      snprintf(mpcitem[i].ngrp, sizeof(mpcitem[i].ngrp), "%s", p);
      HECMW_toupper(mpcitem[i].ngrp);
      if (HECMW_io_is_reserved_name(mpcitem[i].ngrp)) {
        set_err(HECMW_IO_E0003, "");
        goto error;
      }
      mpcitem[i].node = -1;
      is_ngrp         = 1;
    } else {
      set_err_token(token, HECMW_IO_INP_E0700, "Node ID or NGRP required");
      goto error;
    }

    /* ',' */
    token = HECMW_inplex_next_token();
    if (token != ',') {
      set_err_token(token, HECMW_IO_INP_E0700, "',' required after node");
      goto error;
    }

    /* DOF */
    token = HECMW_inplex_next_token();
    if (token != HECMW_INPLEX_INT) {
      set_err(HECMW_IO_INP_E0703, "");
      goto error;
    }
    mpcitem[i].dof = HECMW_inplex_get_number();
    if (HECMW_io_check_mpc_dof(mpcitem[i].dof)) {
      set_err(HECMW_IO_INP_E0703, "%s",
              is_control_input && mpcitem[i].dof == 11
                  ? "the temperature, DOF 11, is not supported yet"
                  : "");
      goto error;
    }

    /* ',' */
    token = HECMW_inplex_next_token();
    if (token != ',') {
      set_err_token(token, HECMW_IO_INP_E0700, "',' required after DOF");
      goto error;
    }

    /* A */
    token = HECMW_inplex_next_token();
    if (token != HECMW_INPLEX_DOUBLE && token != HECMW_INPLEX_INT) {
      set_err_token(token, HECMW_IO_INP_E0700, "A(coefficient) required ");
      goto error;
    }
    mpcitem[i].a = HECMW_inplex_get_number();
    n++;

    /* ',' or NL */
    token = HECMW_inplex_next_token();
    if (token != ',' && token != HECMW_INPLEX_NL) {
      set_err_token(token, HECMW_IO_INP_E0700,
                    "',' or NL required after coefficient");
      goto error;
    }
    if (token == ',' && (n == NITEM || i == neq - 1)) {
      token = HECMW_inplex_next_token();
      if (token != HECMW_INPLEX_NL) {
        set_err_token(token, HECMW_IO_INP_E0700, "NL required");
        goto error;
      }
    }
    if (token == HECMW_INPLEX_NL) n = 0;
  }

  /* add */
  if (HECMW_io_add_mpc(neq, mpcitem, 0.0) == NULL) goto error;
  HECMW_free(mpcitem);
  return 0;
error:
  HECMW_free(mpcitem);
  return -1;
}

static int read_equation(void) {
  int token, state;
  int neq        = -1;
  int flag_input = 0; /* flag for INPUT */
  enum {
    ST_FINISHED,
    ST_KEYWORD_LINE,
    ST_KEYWORD_LINE_PARAM,
    ST_DATA_INCLUDE,
    ST_DATA_LINE1,
    ST_DATA_LINE2
  };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_equation_keyword(&token)) return -1;
      if (token == ',') {
        state = ST_KEYWORD_LINE_PARAM;
      } else if (token == HECMW_INPLEX_NL) {
        state = ST_DATA_LINE1;
      } else {
        HECMW_assert(0);
      }
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_K_INPUT) {
        /* optional */
        if (read_input(HECMW_IO_INP_E0700)) return -1;
        flag_input = 1;
      } else {
        set_err_token(token, HECMW_IO_INP_E0700, "Unknown parameter");
        return -1;
      }

      /* check next state */
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_NL) {
        state = flag_input ? ST_DATA_INCLUDE : ST_DATA_LINE1;
      } else {
        set_err_token(token, HECMW_IO_INP_E0700, "NL required");
        return -1;
      }
    } else if (state == ST_DATA_INCLUDE) {
      HECMW_assert(flag_input);
      if (HECMW_inplex_switch_to_include(include_filename)) return -1;
      state = ST_DATA_LINE1;
    } else if (state == ST_DATA_LINE1) {
      if (read_equation_data_line1(&neq)) return -1;
      /* set next state */
      state = ST_DATA_LINE2;
    } else if (state == ST_DATA_LINE2) {
      HECMW_assert(neq != -1);
      if (read_equation_data_line2(neq)) return -1;
      /* check next state */
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_INT) {
        state = ST_DATA_LINE1;
      } else {
        state = ST_FINISHED;
      }
      HECMW_inplex_unput_token();
    } else {
      HECMW_assert(0);
    }
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_heading(void) {
  int token;
  char *p;
  struct hecmw_io_header *header;

  header = HECMW_malloc(sizeof(struct hecmw_io_header));
  if (header == NULL) {
    set_err(errno, "");
    return -1;
  }

  /* *HEADING */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_HEADING) {
    set_err_token(token, HECMW_IO_INP_E0800, "*HEADING required");
    return -1;
  }

  /* get header data */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_HEADER) {
    set_err_token(token, HECMW_IO_INP_E0800,
                  "TITLE required after *HEADING");
    return -1;
    /* set_err_token(token, HECMW_IO_INP_E0800, "TITLE ignored after
    *HEADING");
    header->header[0] = ' ';
    header->header[1] = '\0';*/
  } else {
    p = HECMW_inplex_get_text();
    while (*p && *p == ' ') p++;
    if (p == NULL) p = "";
    snprintf(header->header, sizeof(header->header), "%s", p);
  }

  /* Note: * NL is ignored by LEX until the end of the header data. */

  /* Ignore the rest of the header data */
  while (HECMW_inplex_next_token() == HECMW_INPLEX_HEADER)
    ;
  HECMW_inplex_unput_token();

  /* set */
  HECMW_io_set_header(header);

  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_include(void) {
  int token;

  /* !INCLUDE */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_INCLUDE) {
    set_err_token(token, HECMW_IO_INP_E0900, "*INCLUDE required");
    return -1;
  }

  /* ',' */
  token = HECMW_inplex_next_token();
  if (token != ',') {
    set_err_token(token, HECMW_IO_INP_E0900, "',' required after *INCLUDE");
    return -1;
  }

  /* INPUT */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_K_INPUT) {
    set_err_token(token, HECMW_IO_INP_E0901, "");
    return -1;
  }

  /* =filename */
  if (read_input(HECMW_IO_INP_E0900)) return -1;

  /* NL */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E0900,
                  "NL required after INPUT value");
    return -1;
  }

  /* include */
  if (HECMW_inplex_switch_to_include(include_filename)) return -1;

  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_initial_keyword(void) {
  int token;

  /* *INITIAL CONDITIONS */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_INITIAL) {
    set_err_token(token, HECMW_IO_INP_E1000, "*INITIAL CONDITIONS required");
    return -1;
  }

  token = HECMW_inplex_next_token();
  if (token != ',') {
    set_err_token(token, HECMW_IO_INP_E1001, "");
    return -1;
  }

  return 0;
}

static int read_initial_param_type(int *type) {
  int token;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E1000, "'=' required after TYPE");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_K_TEMPERATURE) {
    if (!is_control_input)
      log_warn(HECMW_IO_INP_W0099, "*INITIAL CONDITIONS, TYPE=%s",
               HECMW_inplex_get_text());
    *type = -1;
    return 0;
  }
  *type = HECMW_INITIAL_TYPE_TEMPERATURE;
  return 0;
}

static int read_initial_data(int type) {
  int node, token;
  char *ngrp;
  double val;

  /* node or ngrp */
  node  = -1;
  ngrp  = NULL;
  token = HECMW_inplex_next_token();
  if (token == ',') {
    set_err(HECMW_IO_INP_E1002, "");
    return -1;
  } else if (token == HECMW_INPLEX_INT) {
    node = HECMW_inplex_get_number();
    if (node <= 0) {
      set_err(HECMW_IO_INP_E1002, "");
      return -1;
    }
  } else if (token == HECMW_INPLEX_NAME) {
    ngrp = HECMW_inplex_get_text();
    if (strlen(ngrp) > HECMW_NAME_LEN) {
      set_err(HECMW_IO_E0001, "");
      return -1;
    }
    HECMW_toupper(ngrp);
    ngrp = HECMW_strdup(ngrp);
    if (ngrp == NULL) {
      set_err(errno, "");
      return -1;
    }
  } else {
    set_err_token(token, HECMW_IO_INP_E1000,
                  "Node ID or NGROUP name required");
    return -1;
  }

  /* ',' */
  token = HECMW_inplex_next_token();
  if (token != ',') {
    set_err_token(token, HECMW_IO_INP_E1000, "',' required after node");
    return -1;
  }

  /* VAL */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_DOUBLE && token != HECMW_INPLEX_INT &&
      token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E1000, "VAL required");
    return -1;
  }
  if (token == HECMW_INPLEX_NL) {
    val = 0.0;
    HECMW_inplex_unput_token();
  } else {
    val = HECMW_inplex_get_number();
  }

  /* skip this line */
  while ((token = HECMW_inplex_next_token()) && token != HECMW_INPLEX_NL)
    ;
  if (token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E1000, "NL required");
    return -1;
  }

  /* add */
  HECMW_assert(type != -1);
  if (HECMW_io_add_initial(type, node, ngrp, val) == NULL) return -1;
  HECMW_free(ngrp);

  return 0;
}

static int read_initial(void) {
  int token, state;
  int type       = -1;
  int flag_type  = 0; /* flag for TYPE */
  int flag_input = 0; /* flag for INPUT */
  enum {
    ST_FINISHED,
    ST_KEYWORD_LINE,
    ST_KEYWORD_LINE_PARAM,
    ST_DATA_INCLUDE,
    ST_DATA_LINE
  };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_initial_keyword()) return -1;
      state = ST_KEYWORD_LINE_PARAM;
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_K_TYPE) {
        /* must */
        if (read_initial_param_type(&type)) return -1;
        if (type == -1) {
          skip_to_next_keyword();
          return 0;
        }
        flag_type = 1;
      } else if (token == HECMW_INPLEX_K_INPUT) {
        /* optional */
        if (read_input(HECMW_IO_INP_E1000)) return -1;
        flag_input = 1;
      } else {
        set_err_token(token, HECMW_IO_INP_E1000, "Unknown parameter");
        return -1;
      }

      /* check next parameter */
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_NL) {
        if (flag_input) {
          state = ST_DATA_INCLUDE;
        } else {
          state = ST_DATA_LINE;
        }
        /* check */
        if (!flag_type) {
          set_err(HECMW_IO_INP_E1001, "");
          return -1;
        }
      } else if (token == ',') {
        ; /* continue this state */
      } else {
        set_err_token(token, HECMW_IO_INP_E1000, "Unknown parameter");
        return -1;
      }
    } else if (state == ST_DATA_INCLUDE) {
      HECMW_assert(flag_input);
      HECMW_assert(flag_type);
      if (HECMW_inplex_switch_to_include(include_filename)) return -1;
      state = ST_DATA_LINE;
    } else if (state == ST_DATA_LINE) {
      HECMW_assert(flag_type);
      if (read_initial_data(type)) return -1;
      /* check next state */
      token = HECMW_inplex_next_token();
      if (token != HECMW_INPLEX_INT && token != HECMW_INPLEX_NAME) {
        state = ST_FINISHED;
      }
      HECMW_inplex_unput_token();
    } else {
      HECMW_assert(0);
    }
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_conductivity_keyword(int *last_token) {
  int token;

  /* *CONDUCTIVITY */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_CONDUCTIVITY) {
    set_err_token(token, HECMW_IO_INP_E2500, "*CONDUCTIVITY required");
    return -1;
  }

  token = HECMW_inplex_next_token();
  if (token != ',' && token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E2500,
                  "',' or NL required after *CONDUCTIVITY");
    return -1;
  }
  *last_token = token;

  return 0;
}

static int read_conductivity_param_dependencies(int *dependencies) {
  return read_param_dependencies(dependencies, HECMW_IO_INP_E2500);
}

static int read_conductivity_param_type(int *type) {
  int token;
  char name[HECMW_NAME_LEN + 1];

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E2500, "'=' required after TYPE");
    return -1;
  }
  token = HECMW_inplex_next_token();
  /* the short names are not keywords of the lexer (read_elastic_param_type),
   * and are still an error in the mesh of a cnt file */
  if (token == HECMW_INPLEX_NAME && is_control_input) {
    snprintf(name, sizeof(name), "%s", HECMW_inplex_get_text());
    HECMW_toupper(name);
    if (strcmp(name, "ISO") == 0) token = HECMW_INPLEX_K_ISOTROPIC;
    if (strcmp(name, "ORTHO") == 0) token = HECMW_INPLEX_K_ORTHOTROPIC;
    if (strcmp(name, "ANISO") == 0) token = HECMW_INPLEX_K_ANISOTROPIC;
  }
  switch (token) {
    case HECMW_INPLEX_K_ISOTROPIC:   /* fall through */
    case HECMW_INPLEX_K_ORTHOTROPIC: /* fall through */
    case HECMW_INPLEX_K_ANISOTROPIC:
      break;
    default:
      set_err_token(token, HECMW_IO_INP_E2500, "Invalid TYPE");
      return -1;
  }
  *type = token;

  return 0;
}

static int read_conductivity_data(int type, int dependencies,
                                  struct hecmw_io_matitem **matitem) {
  int n, temp_col;
  n        = 0;
  temp_col = 0;

  switch (type) {
    case HECMW_INPLEX_K_ISOTROPIC:
      n = temp_col = 2;
      break;
    case HECMW_INPLEX_K_ORTHOTROPIC:
      n = temp_col = 4;
      break;
    case HECMW_INPLEX_K_ANISOTROPIC:
      n = temp_col = 7;
      break;
    default:
      HECMW_assert(0);
  }
  return read_mat_data_common(n + dependencies, 8, temp_col, matitem,
                              HECMW_IO_INP_E2500);
}

static int read_conductivity(void) {
  int token, state;
  int dependencies      = 0;
  int type              = HECMW_INPLEX_K_ISOTROPIC;
  enum { ST_FINISHED, ST_KEYWORD_LINE, ST_KEYWORD_LINE_PARAM, ST_DATA_LINE };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_conductivity_keyword(&token)) return -1;
      if (token == ',') {
        state = ST_KEYWORD_LINE_PARAM;
      } else if (token == HECMW_INPLEX_NL) {
        state = ST_DATA_LINE;
      } else {
        HECMW_assert(0);
      }
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_K_DEPENDENCIES) {
        if (read_conductivity_param_dependencies(&dependencies)) return -1;
      } else if (token == HECMW_INPLEX_K_TYPE) {
        if (read_conductivity_param_type(&type)) return -1;
      } else {
        set_err_token(token, HECMW_IO_INP_E2500, "Unknown parameter");
        return -1;
      }
      token = HECMW_inplex_next_token();
      if (token != ',' && token != HECMW_INPLEX_NL) {
        set_err_token(token, HECMW_IO_INP_E2500, "Unknown parameter");
        return -1;
      }
      if (token == HECMW_INPLEX_NL) {
        state = ST_DATA_LINE;
      }
    } else if (state == ST_DATA_LINE) {
      struct hecmw_io_matitem *item;
      if (read_conductivity_data(type, dependencies, &item)) return -1;
      if (add_mat_data(HECMW_INPLEX_H_CONDUCTIVITY, item)) return -1;
      state = ST_FINISHED;
    } else {
      HECMW_assert(0);
    }
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_density_keyword(int *last_token) {
  int token;

  /* *DENSITY */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_DENSITY) {
    set_err_token(token, HECMW_IO_INP_E2200, "*DENSITY required");
    return -1;
  }

  token = HECMW_inplex_next_token();
  if (token != ',' && token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E2200,
                  "',' or NL required after *DENSITY");
    return -1;
  }
  *last_token = token;

  return 0;
}

static int read_density_param_dependencies(int *dependencies) {
  return read_param_dependencies(dependencies, HECMW_IO_INP_E2200);
}

static int read_density_data(int dependencies,
                             struct hecmw_io_matitem **matitem) {
  return read_mat_data_common(2 + dependencies, 8, 2, matitem,
                              HECMW_IO_INP_E2200);
}

static int read_density(void) {
  int token, state;
  int dependencies      = 0;
  enum { ST_FINISHED, ST_KEYWORD_LINE, ST_KEYWORD_LINE_PARAM, ST_DATA_LINE };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_density_keyword(&token)) return -1;
      if (token == ',') {
        state = ST_KEYWORD_LINE_PARAM;
      } else if (token == HECMW_INPLEX_NL) {
        state = ST_DATA_LINE;
      } else {
        HECMW_assert(0);
      }
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_K_DEPENDENCIES) {
        if (read_density_param_dependencies(&dependencies)) return -1;
      } else {
        set_err_token(token, HECMW_IO_INP_E2200, "Unknown parameter");
        return -1;
      }
      token = HECMW_inplex_next_token();
      if (token != HECMW_INPLEX_NL) {
        set_err_token(token, HECMW_IO_INP_E2200, "NL required");
        return -1;
      }
      state = ST_DATA_LINE;
    } else if (state == ST_DATA_LINE) {
      struct hecmw_io_matitem *item;
      if (read_density_data(dependencies, &item)) return -1;
      if (add_mat_data(HECMW_INPLEX_H_DENSITY, item)) return -1;
      state = ST_FINISHED;
    } else {
      HECMW_assert(0);
    }
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_elastic_keyword(int *last_token) {
  int token;

  /* *ELASTIC */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_ELASTIC) {
    set_err_token(token, HECMW_IO_INP_E2300, "*ELASTIC required");
    return -1;
  }

  token = HECMW_inplex_next_token();
  if (token != ',' && token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E2300,
                  "',' or NL required after *ELASTIC");
    return -1;
  }
  *last_token = token;

  return 0;
}

static int read_elastic_param_dependencies(int *dependencies) {
  return read_param_dependencies(dependencies, HECMW_IO_INP_E2300);
}

static int read_elastic_param_type(int *type) {
  int token;
  char name[HECMW_NAME_LEN + 1];

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E2300, "'=' required after TYPE");
    return -1;
  }
  token = HECMW_inplex_next_token();
  /* ISO is not a keyword of the lexer, so that it is still read as a name
   * elsewhere */
  if (token == HECMW_INPLEX_NAME) {
    snprintf(name, sizeof(name), "%s", HECMW_inplex_get_text());
    HECMW_toupper(name);
    if (strcmp(name, "ISO") == 0) {
      token = HECMW_INPLEX_K_ISOTROPIC;
    }
  }
  switch (token) {
    case HECMW_INPLEX_K_ISOTROPIC:             /* fall through */
    case HECMW_INPLEX_K_ENGINEERING_CONSTANTS: /* fall through */
    case HECMW_INPLEX_K_LAMINA:                /* fall through */
    case HECMW_INPLEX_K_ORTHOTROPIC:           /* fall through */
    case HECMW_INPLEX_K_ANISOTROPIC:
      break;
    default:
      set_err_token(token, HECMW_IO_INP_E2300, "Invalid TYPE");
      return -1;
  }
  *type = token;

  return 0;
}

static int read_elastic_param_moduli(int *moduli) {
  int token;
  char name[HECMW_NAME_LEN + 1];

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E2300, "'=' required after MODULI");
    return -1;
  }
  token = HECMW_inplex_next_token();
  /* LONG TERM, the default, is not a keyword of the lexer, which gives its
   * words as names */
  if (token == HECMW_INPLEX_NAME) {
    snprintf(name, sizeof(name), "%s", HECMW_inplex_get_text());
    HECMW_toupper(name);
    if (strcmp(name, "LONGTERM") == 0) return 0;
    if (strcmp(name, "LONG") == 0) {
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_NAME) {
        snprintf(name, sizeof(name), "%s", HECMW_inplex_get_text());
        HECMW_toupper(name);
        if (strcmp(name, "TERM") == 0) return 0;
      }
    }
  }
  switch (token) {
    case HECMW_INPLEX_K_INSTANTANEOUS:
      break;
    default:
      set_err_token(token, HECMW_IO_INP_E2300,
                    "MODULI must be LONG TERM or INSTANTANEOUS");
      return -1;
  }
  *moduli = token;

  return 0;
}

static int read_elastic_data(int type, int dependencies,
                             struct hecmw_io_matitem **matitem) {
  int n, temp_col;
  n        = 0;
  temp_col = 0;

  switch (type) {
    case HECMW_INPLEX_K_ISOTROPIC:
      n = temp_col = 3;
      break;
    case HECMW_INPLEX_K_ENGINEERING_CONSTANTS: /* fall through */
    case HECMW_INPLEX_K_ORTHOTROPIC:
      n = temp_col = 10;
      break;
    case HECMW_INPLEX_K_LAMINA:
      n = temp_col = 7;
      break;
    case HECMW_INPLEX_K_ANISOTROPIC:
      n = temp_col = 22;
      break;
    default:
      HECMW_assert(0);
  }
  return read_mat_data_common(n + dependencies, 8, temp_col, matitem,
                              HECMW_IO_INP_E2300);
}

static int read_elastic(void) {
  int token, state;
  int dependencies      = 0;
  int type              = HECMW_INPLEX_K_ISOTROPIC;
  int moduli            = 0;
  enum { ST_FINISHED, ST_KEYWORD_LINE, ST_KEYWORD_LINE_PARAM, ST_DATA_LINE };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_elastic_keyword(&token)) return -1;
      if (token == ',') {
        state = ST_KEYWORD_LINE_PARAM;
      } else if (token == HECMW_INPLEX_NL) {
        state = ST_DATA_LINE;
      } else {
        HECMW_assert(0);
      }
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_K_DEPENDENCIES) {
        if (read_elastic_param_dependencies(&dependencies)) return -1;
      } else if (token == HECMW_INPLEX_K_TYPE) {
        if (read_elastic_param_type(&type)) return -1;
      } else if (token == HECMW_INPLEX_K_MODULI) {
        if (read_elastic_param_moduli(&moduli)) return -1;
      } else {
        set_err_token(token, HECMW_IO_INP_E2300, "Unknown parameter");
        return -1;
      }
      token = HECMW_inplex_next_token();
      if (token != ',' && token != HECMW_INPLEX_NL) {
        set_err_token(token, HECMW_IO_INP_E2300, "Unknown parameter");
        return -1;
      }
      if (token == HECMW_INPLEX_NL) {
        state = ST_DATA_LINE;
      }
    } else if (state == ST_DATA_LINE) {
      struct hecmw_io_matitem *item;
      if (read_elastic_data(type, dependencies, &item)) return -1;
      /* fstr_get_prop takes the first two constants as E and nu. The empty
       * item tells fistr1 that they are not (fstr_mesh_is_anisotropic). */
      if (type != HECMW_INPLEX_K_ISOTROPIC) clear_mat_item(item);
      if (add_mat_data(HECMW_INPLEX_H_ELASTIC, item)) return -1;
      state = ST_FINISHED;
    } else {
      HECMW_assert(0);
    }
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_specific_keyword(int *last_token) {
  int token;

  /* *SPECIFIC HEAT */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_SPECIFIC_HEAT) {
    set_err_token(token, HECMW_IO_INP_E2400, "*SPECIFIC HEAT required");
    return -1;
  }

  token = HECMW_inplex_next_token();
  if (token != ',' && token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E2400,
                  "',' or NL required after *SPECIFIC HEAT");
    return -1;
  }
  *last_token = token;

  return 0;
}

static int read_specific_param_dependencies(int *dependencies) {
  return read_param_dependencies(dependencies, HECMW_IO_INP_E2400);
}

static int read_specific_data(int dependencies,
                              struct hecmw_io_matitem **matitem) {
  return read_mat_data_common(2 + dependencies, 8, 2, matitem,
                              HECMW_IO_INP_E2400);
}

static int read_specific_heat(void) {
  int token, state;
  int dependencies      = 0;
  enum { ST_FINISHED, ST_KEYWORD_LINE, ST_KEYWORD_LINE_PARAM, ST_DATA_LINE };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_specific_keyword(&token)) return -1;
      if (token == ',') {
        state = ST_KEYWORD_LINE_PARAM;
      } else if (token == HECMW_INPLEX_NL) {
        state = ST_DATA_LINE;
      } else {
        HECMW_assert(0);
      }
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_K_DEPENDENCIES) {
        if (read_specific_param_dependencies(&dependencies)) return -1;
      } else {
        set_err_token(token, HECMW_IO_INP_E2400, "Unknown parameter");
        return -1;
      }
      token = HECMW_inplex_next_token();
      if (token != HECMW_INPLEX_NL) {
        set_err_token(token, HECMW_IO_INP_E2400, "NL required");
        return -1;
      }
      state = ST_DATA_LINE;
    } else if (state == ST_DATA_LINE) {
      struct hecmw_io_matitem *item;
      if (read_specific_data(dependencies, &item)) return -1;
      if (add_mat_data(HECMW_INPLEX_H_SPECIFIC_HEAT, item)) return -1;
      state = ST_FINISHED;
    } else {
      HECMW_assert(0);
    }
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_material_param_name(char *name, size_t name_len) {
  int token;
  char *p;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E1100, "'=' required after NAME");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NAME) {
    set_err_token(token, HECMW_IO_INP_E1100,
                  "NAME must begin with a letter");
    return -1;
  }
  p = HECMW_inplex_get_text();
  if (strlen(p) > HECMW_NAME_LEN) {
    set_err(HECMW_IO_E0001, "");
    return -1;
  }
  snprintf(name, name_len, "%s", p);
  HECMW_toupper(name);
  if (HECMW_io_is_reserved_name(name)) {
    set_err(HECMW_IO_E0003, "");
    return -1;
  }
  if (HECMW_io_get_mat(name) || is_analysis_mat(name)) {
    set_err(HECMW_IO_INP_E1102, "%s already exists", name);
    return -1;
  }
  return 0;
}

static int read_material(void) {
  int token;
  char name[HECMW_NAME_LEN + 1] = "";

  /* *MATERIAL */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_MATERIAL) {
    set_err_token(token, HECMW_IO_INP_E1100, "*MATERIAL required");
    return -1;
  }

  token = HECMW_inplex_next_token();
  if (token != ',') {
    set_err_token(token, HECMW_IO_INP_E1101, "");
    return -1;
  }

  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_K_NAME) {
    set_err_token(token, HECMW_IO_INP_E1100, "Unknown parameter");
    return -1;
  }

  if (read_material_param_name(name, sizeof(name))) return -1;

  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E1100, "NL required");
    return -1;
  }

  snprintf(matname, sizeof(matname), "%s", name);

  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_nset_keyword(void) {
  int token;

  /* *NSET */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_NSET) {
    set_err_token(token, HECMW_IO_INP_E1500, "*NSET required");
    return -1;
  }

  token = HECMW_inplex_next_token();
  if (token != ',') {
    set_err_token(token, HECMW_IO_INP_E1500, "',' required after *NSET");
    return -1;
  }
  return 0;
}

static int read_nset_param_nset(char *nset, size_t nset_len, int *isAll) {
  int token;
  char *p;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E1500, "'=' required after NSET");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NAME) {
    set_err_token(token, HECMW_IO_INP_E1500,
                  "NSET must begin with a letter");
    return -1;
  }
  p = HECMW_inplex_get_text();
  if (strlen(p) > HECMW_NAME_LEN) {
    set_err(HECMW_IO_E0001, "");
    return -1;
  }
  snprintf(nset, nset_len, "%s", p);
  HECMW_toupper(nset);
  if (HECMW_io_is_reserved_name(nset)) {
    set_err(HECMW_IO_E0003, "");
    return -1;
  }
  if (strcmp(nset, "EQUATION_BLOCK") == 0) {
    set_err(HECMW_IO_E0003, "Reserved name: %s", nset);
    return -1;
  }
  if (is_auto_grp(autongrp, nset)) {
    set_err_auto_ngrp(HECMW_IO_INP_E1500, nset);
    return -1;
  }
  if (strcmp(nset, "ALL") == 0) {
    HECMW_print_msg(HECMW_LOG_WARN, HECMW_IO_W1030, "");
    snprintf(nset, nset_len, "INP_NSET_ALL");
    *isAll = 1;
    // return -1;
  }
  return 0;
}

static int read_nset_param_instance() {
  int token;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E1500, "'=' required after INSTANCE");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NAME) {
    set_err_token(token, HECMW_IO_INP_E1500,
                  "INSTANCE must begin with a letter");
    return -1;
  }
  return 0;
}

static int read_nset_data(int *nnode, int **node_array) {
  int i, n, *node, token;
  char nset[HECMW_NAME_LEN + 1];
  struct hecmw_io_id *head, *prev, *p, *q;
  struct hecmw_io_id_array *ids;

  n    = 0;
  head = NULL;
  node = NULL;
  ids  = NULL;
  while (1) {
    struct hecmw_io_id *id;

    token = HECMW_inplex_next_token();
    if (n != 0 && token == HECMW_INPLEX_NL) break;

    /* nodX or node set */
    if (token == HECMW_INPLEX_NAME) {
      if (strlen(HECMW_inplex_get_text()) > HECMW_NAME_LEN) {
        set_err(HECMW_IO_E0001, "");
        goto error;
      }
      snprintf(nset, sizeof(nset), "%s", HECMW_inplex_get_text());
      HECMW_toupper(nset);
      ids = HECMW_io_get_node_in_ngrp(nset);
      if (ids == NULL) {
        set_err(HECMW_IO_INP_E1500, "node set %s is not defined", nset);
        goto error;
      }
      for (i = 0; i < ids->n; i++) {
        id = HECMW_malloc(sizeof(*id));
        if (id == NULL) {
          set_err(errno, "");
          goto error;
        }
        id->id   = ids->id[i];
        id->next = NULL;
        if (head == NULL) {
          head = id;
        } else {
          prev->next = id;
        }
        prev = id;
        n++;
      }
      HECMW_free(ids->id);
      HECMW_free(ids);
      ids = NULL;
    } else if (token == HECMW_INPLEX_INT || token == ',') {
      id = HECMW_malloc(sizeof(*id));
      if (id == NULL) {
        set_err(errno, "");
        goto error;
      }
      if (token == ',') {
        id->id = 0;
        HECMW_inplex_unput_token();
      } else {
        id->id = HECMW_inplex_get_number();
      }
      id->next = NULL;
      if (head == NULL) {
        head = id;
      } else {
        prev->next = id;
      }
      prev = id;
      n++;
    } else {
      set_err_token(token, HECMW_IO_INP_E1500, "Node ID required");
      goto error;
    }

    /* ',' or NL */
    token = HECMW_inplex_next_token();
    if (token != ',' && token != HECMW_INPLEX_NL) {
      set_err_token(token, HECMW_IO_INP_E1500,
                    "',' or NL required after node ID");
      goto error;
    }
    if (token == HECMW_INPLEX_NL) break;
  }

  HECMW_assert(head);
  HECMW_assert(n > 0);

  node = HECMW_malloc(sizeof(*node) * n);
  if (node == NULL) {
    set_err(errno, "");
    goto error;
  }
  i = 0;
  for (p = head; p; p = q) {
    q         = p->next;
    node[i++] = p->id;
    HECMW_free(p);
  }
  head = NULL;

  *nnode      = n;
  *node_array = node;
  return 0;
error:
  for (p = head; p; p = q) {
    q = p->next;
    HECMW_free(p);
  }
  HECMW_free(node);
  if (ids) {
    HECMW_free(ids->id);
    HECMW_free(ids);
  }
  return -1;
}

static int read_nset_data_generate(int *nnode, int **node_array) {
  int token, i, n, id, *node, nod1, nod2, nod3;

  /* nod1 */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_INT) {
    set_err_token(token, HECMW_IO_INP_E1500, "nod1 required");
    return -1;
  }
  nod1 = HECMW_inplex_get_number();
  if (nod1 <= 0) {
    set_err(HECMW_IO_INP_E1502, "");
    return -1;
  }

  /* ',' */
  token = HECMW_inplex_next_token();
  if (token != ',') {
    set_err_token(token, HECMW_IO_INP_E1500, "',' required after nod1");
    return -1;
  }

  /* nod2 */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_INT) {
    set_err_token(token, HECMW_IO_INP_E1500, "nod2 required");
    return -1;
  }
  nod2 = HECMW_inplex_get_number();
  if (nod2 <= 0) {
    set_err(HECMW_IO_INP_E1502, "");
    return -1;
  }

  /* ',' or NL */
  token = HECMW_inplex_next_token();
  if (token == ',') {
    /* nod3 */
    token = HECMW_inplex_next_token();
    if (token != HECMW_INPLEX_INT) {
      set_err_token(token, HECMW_IO_INP_E1500, "Increment required");
      return -1;
    }
    nod3 = HECMW_inplex_get_number();
    if (nod3 <= 0) {
      set_err(HECMW_IO_INP_E1502, "");
      return -1;
    }

    /* NL */
    token = HECMW_inplex_next_token();
    if (token != HECMW_INPLEX_NL) {
      set_err_token(token, HECMW_IO_INP_E1500,
                    "NL required after increment");
      return -1;
    }
  } else if (token == HECMW_INPLEX_NL) {
    nod3 = 1;
  } else {
    set_err_token(token, HECMW_IO_INP_E1500,
                  "',' or NL required after nod2");
    return -1;
  }
  HECMW_assert(token == HECMW_INPLEX_NL);

  /* make node */
  if (nod1 > nod2) {
    set_err(HECMW_IO_INP_E1503,
            "Cannot generate between %d and %d with an increment of %d", nod1,
            nod2, nod3);
    return -1;
  }
  if ((nod2 - nod1) % nod3) {
    set_err(HECMW_IO_INP_E1503,
            "Cannot generate between %d and %d with an increment of %d", nod1,
            nod2, nod3);
    return -1;
  }

  n    = (nod2 - nod1) / nod3 + 1;
  node = HECMW_malloc(sizeof(int) * n);
  if (node == NULL) {
    set_err(errno, "");
    return -1;
  }

  i = 0;
  for (id = nod1; id <= nod2; id += nod3) {
    node[i++] = id;
  }
  HECMW_assert(i == n);

  *nnode      = n;
  *node_array = node;

  return 0;
}

static int read_nset(void) {
  int token, state;
  int flag_nset                 = 0; /* flag for NSET */
  int flag_generate             = 0; /* flag for GENERATE */
  int isAll                     = 0;
  char nset[HECMW_NAME_LEN + 1] = "";
  enum {
    ST_FINISHED,
    ST_KEYWORD_LINE,
    ST_KEYWORD_LINE_PARAM,
    ST_DATA_LINE,
    ST_DATA_LINE_GENERATE
  };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_nset_keyword()) return -1;
      state = ST_KEYWORD_LINE_PARAM;
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_K_NSET) {
        /* must */
        if (read_nset_param_nset(nset, sizeof(nset), &isAll)) return -1;
        flag_nset = 1;
      } else if (token == HECMW_INPLEX_K_GENERATE) {
        /* optional */
        flag_generate = 1;
      } else if (token == HECMW_INPLEX_K_UNSORTED) {
        /* optional */
        log_warn(HECMW_IO_INP_W0097, "UNSORTED is not supported. Ignored.");
      } else if (token == HECMW_INPLEX_K_INSTANCE) {
        if (read_nset_param_instance()) return -1;
      } else {
        set_err_token(token, HECMW_IO_INP_E1500, "Unknown parameter");
        return -1;
      }

      /* check next parameter */
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_NL) {
        /* check */
        if (!flag_nset) {
          set_err(HECMW_IO_INP_E1501, "");
          return -1;
        }
        if (flag_generate) {
          state = ST_DATA_LINE_GENERATE;
        } else {
          state = ST_DATA_LINE;
        }
      } else if (token == ',') {
        ; /* continue this state */
      } else {
        set_err_token(token, HECMW_IO_INP_E1500, "Unknown parameter");
        return -1;
      }
    } else if (state == ST_DATA_LINE) {
      int n, *node;

      HECMW_assert(flag_nset);
      if (read_nset_data(&n, &node)) return -1;

      /* add node to group */
      if (HECMW_io_add_ngrp(nset, n, node) < 0) return -1;
      HECMW_free(node);

      /* check next state */
      token = HECMW_inplex_next_token();
      if (token != HECMW_INPLEX_INT && token != HECMW_INPLEX_NAME) {
        state = ST_FINISHED;
      } else {
        state = ST_DATA_LINE;
      }
      HECMW_inplex_unput_token();
    } else if (state == ST_DATA_LINE_GENERATE) {
      int n, *node;

      HECMW_assert(flag_generate);
      HECMW_assert(flag_nset);

      if (read_nset_data_generate(&n, &node)) return -1;

      /* add node to group */
      if (HECMW_io_add_ngrp(nset, n, node) < 0) return -1;
      HECMW_free(node);

      /* check next state */
      token = HECMW_inplex_next_token();
      if (token != HECMW_INPLEX_INT) {
        state = ST_FINISHED;
      }
      HECMW_inplex_unput_token();
    } else {
      HECMW_assert(0);
    }
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_node_keyword(int *token) {
  /* *NODE */
  *token = HECMW_inplex_next_token();
  if (*token != HECMW_INPLEX_H_NODE) {
    set_err_token(*token, HECMW_IO_INP_E1600, "*NODE required");
    return -1;
  }

  *token = HECMW_inplex_next_token();
  if (*token != HECMW_INPLEX_NL && *token != ',') {
    set_err_token(*token, HECMW_IO_INP_E1600,
                  "',' or NL required after *NODE");
    return -1;
  }
  return 0;
}

static int read_node_param_system(int *system) {
  int token;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E1600, "'=' required after SYSTEM");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != 'C' && token != 'R') {
    set_err_token(token, HECMW_IO_INP_E1600, "Invalid SYSTEM");
    return -1;
  }
  *system = token;
  return 0;
}

static int read_node_param_nset(char *nset, size_t nset_len, int *isAll) {
  char *p;
  int token;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E1600, "'=' required after NSET");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NAME) {
    set_err_token(token, HECMW_IO_INP_E1600,
                  "NSET must begin with a letter");
    return -1;
  }
  p = HECMW_inplex_get_text();
  if (strlen(p) > HECMW_NAME_LEN) {
    set_err(HECMW_IO_E0001, "");
    return -1;
  }
  snprintf(nset, nset_len, "%s", p);
  HECMW_toupper(nset);
  if (HECMW_io_is_reserved_name(nset)) {
    set_err(HECMW_IO_E0003, "");
    return -1;
  }
  if (is_auto_grp(autongrp, nset)) {
    set_err_auto_ngrp(HECMW_IO_INP_E1600, nset);
    return -1;
  }
  if (strcmp(nset, "ALL") == 0) {
    HECMW_print_msg(HECMW_LOG_WARN, HECMW_IO_W1030, "");
    snprintf(nset, nset_len, "INP_ESET_ALL");
    *isAll = 1;
    // return -1;
  }
  return 0;
}

static int read_node_data(int *id, double *x, double *y, double *z) {
  int token;

  /* node ID */
  *id   = 0;
  token = HECMW_inplex_next_token();
  if (token == ',') {
    HECMW_inplex_unput_token();
  } else if (token == HECMW_INPLEX_INT) {
    *id = HECMW_inplex_get_number();
  } else {
    set_err(HECMW_IO_INP_E1600, "");
    return -1;
  }
  if (*id <= 0) {
    set_err(HECMW_IO_INP_E1601, "");
    return -1;
  }

  *x = *y = *z = 0.0;

  /* ',' or NL */
  token = HECMW_inplex_next_token();
  if (token == HECMW_INPLEX_NL) return 0;
  if (token != ',') {
    set_err_token(token, HECMW_IO_INP_E1600, "',' required after node ID");
    return -1;
  }

  while (1) {
    /* X */
    token = HECMW_inplex_next_token();
    if (token == HECMW_INPLEX_NL) break;
    if (token == ',') {
      HECMW_inplex_unput_token();
    } else if (token == HECMW_INPLEX_DOUBLE || token == HECMW_INPLEX_INT) {
      *x = HECMW_inplex_get_number();
    } else {
      set_err_token(token, HECMW_IO_INP_E1600, "X required");
      return -1;
    }

    /* ',' */
    token = HECMW_inplex_next_token();
    if (token == HECMW_INPLEX_NL) break;
    if (token != ',') {
      set_err_token(token, HECMW_IO_INP_E1600, "',' required after X");
      return -1;
    }

    /* Y */
    token = HECMW_inplex_next_token();
    if (token == HECMW_INPLEX_NL) break;
    if (token == ',') {
      HECMW_inplex_unput_token();
    } else if (token == HECMW_INPLEX_DOUBLE || token == HECMW_INPLEX_INT) {
      *y = HECMW_inplex_get_number();
    } else {
      set_err_token(token, HECMW_IO_INP_E1600, "Y required");
      return -1;
    }

    /* ',' */
    token = HECMW_inplex_next_token();
    if (token == HECMW_INPLEX_NL) break;
    if (token != ',') {
      set_err_token(token, HECMW_IO_INP_E1600, "',' required after Y");
      return -1;
    }

    /* Z */
    token = HECMW_inplex_next_token();
    if (token == HECMW_INPLEX_NL) break;
    if (token == ',') {
      HECMW_inplex_unput_token();
    } else if (token == HECMW_INPLEX_DOUBLE || token == HECMW_INPLEX_INT) {
      *z = HECMW_inplex_get_number();
    } else {
      set_err_token(token, HECMW_IO_INP_E1600, "Z required");
      return -1;
    }

    /* ',' or NL */
    token = HECMW_inplex_next_token();
    if (token == HECMW_INPLEX_NL) break;
    if (token == ',') {
      token = HECMW_inplex_next_token();
      if (token != HECMW_INPLEX_NL) {
        set_err_token(token, HECMW_IO_INP_E1600, "NL required after Z");
        return -1;
      }
    }

    break;
  }
  return 0;
}

static int read_node_data_system(int system, double *x, double *y, double *z) {
  struct hecmw_coord coord, result;

  /* prepare */
  coord.x = *x;
  coord.y = *y;
  coord.z = *z;

  /* reflect parameter SYSTEM */
  if (system == 'C') {
    coord.y = HECMW_degree_to_radian(coord.y);
    if (HECMW_cylindrical_to_cartesian(&coord, &result)) {
      HECMW_assert(0);
    }
    coord = result;
  }

  /* reflect *SYSTEM */
  if (HECMW_system(HECMW_io_get_system(), &coord, &result)) {
    HECMW_assert(0);
  }
  *x = result.x;
  *y = result.y;
  *z = result.z;

  return 0;
}

static int read_node(void) {
  int token, state;
  int system = 'R'; /* C:cylindrical coordinates, R:cartesian coordinates */
  int flag_nset                 = 0; /* flag for NSET */
  int flag_input                = 0; /* flag for INPUT */
  int isAll                     = 0;
  char nset[HECMW_NAME_LEN + 1] = "";
  enum {
    ST_FINISHED,
    ST_KEYWORD_LINE,
    ST_KEYWORD_LINE_PARAM,
    ST_DATA_INCLUDE,
    ST_DATA_LINE
  };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_node_keyword(&token)) return -1;
      if (token == HECMW_INPLEX_NL) {
        state = ST_DATA_LINE;
      } else if (token == ',') {
        state = ST_KEYWORD_LINE_PARAM;
      } else {
        HECMW_assert(0);
      }
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_K_SYSTEM) {
        /* optional */
        if (read_node_param_system(&system)) return -1;
      } else if (token == HECMW_INPLEX_K_NSET) {
        /* optional */
        if (read_node_param_nset(nset, sizeof(nset), &isAll)) return -1;
        if (isAll == 0) {
          flag_nset = 1;
        }
      } else if (token == HECMW_INPLEX_K_INPUT) {
        /* optional */
        if (read_input(HECMW_IO_INP_E1600)) return -1;
        flag_input = 1;
      } else {
        set_err_token(token, HECMW_IO_INP_E1600, "Unknown parameter");
        return -1;
      }

      /* check next parameter */
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_NL) {
        state = flag_input ? ST_DATA_INCLUDE : ST_DATA_LINE;
      } else if (token == ',') {
        ; /* continue this state */
      } else {
        set_err_token(token, HECMW_IO_INP_E1600, "Unknown parameter");
        return -1;
      }
    } else if (state == ST_DATA_INCLUDE) {
      HECMW_assert(flag_input);
      if (HECMW_inplex_switch_to_include(include_filename)) return -1;
      state = ST_DATA_LINE;
    } else if (state == ST_DATA_LINE) {
      int id;
      double x, y, z;

      if (read_node_data(&id, &x, &y, &z)) return -1;

      /* check next state */
      token = HECMW_inplex_next_token();
      if (token != HECMW_INPLEX_INT) {
        state = ST_FINISHED;
      } else {
        state = ST_DATA_LINE;
      }
      HECMW_inplex_unput_token();

      /* reflect SYSTEM, *SYSTEM */
      if (read_node_data_system(system, &x, &y, &z)) return -1;

      /* add node */
      if (HECMW_io_add_node(id, x, y, z) == NULL) return -1;

      /* add node to group */
      if (HECMW_io_add_ngrp("ALL", 1, &id) < 0) return -1;
      if (flag_nset) {
        if (HECMW_io_add_ngrp(nset, 1, &id) < 0) return -1;
      }
    } else {
      HECMW_assert(0);
    }
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_shellsect_keyword(void) {
  int token;

  /* *SHELL SECTION */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_SHELL_SECTION) {
    set_err_token(token, HECMW_IO_INP_E1700, "*SHELL SECTION required");
    return -1;
  }

  token = HECMW_inplex_next_token();
  if (token != ',') {
    set_err_token(token, HECMW_IO_INP_E1700,
                  "',' required after *SHELL SECTION");
    return -1;
  }
  return 0;
}

static int read_shellsect_param_elset(char *elset, size_t elset_len) {
  int token;
  char *p;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E1700, "'=' required after ELSET");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NAME) {
    set_err_token(token, HECMW_IO_INP_E1700,
                  "ELSET must begin with a letter");
    return -1;
  }
  p = HECMW_inplex_get_text();
  if (strlen(p) > HECMW_NAME_LEN) {
    set_err(HECMW_IO_E0001, "");
    return -1;
  }
  snprintf(elset, elset_len, "%s", p);
  HECMW_toupper(elset);
  if (HECMW_io_is_reserved_name(elset)) {
    set_err(HECMW_IO_E0003, "");
    return -1;
  }
  return 0;
}

static int read_shellsect_param_material(char *material, size_t material_len) {
  int token;
  char *p;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E1700, "'=' required after MATERIAL");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NAME) {
    set_err_token(token, HECMW_IO_INP_E1700,
                  "MATERIAL must begin with a letter");
    return -1;
  }
  p = HECMW_inplex_get_text();
  if (strlen(p) > HECMW_NAME_LEN) {
    set_err(HECMW_IO_E0001, "");
    return -1;
  }
  snprintf(material, material_len, "%s", p);
  HECMW_toupper(material);
  if (HECMW_io_is_reserved_name(material)) {
    set_err(HECMW_IO_E0003, "");
    return -1;
  }
  return 0;
}

/* THICKNESS[, INTEGPOINTS]. INTEGPOINTS is 5 if not given, the default of the
 * Simpson's rule in the inp format. */
static int read_shellsect_data(double *thickness, int *integpoints) {
  int token;

  /* THICKNESS */
  *thickness = 0.0;
  token      = HECMW_inplex_next_token();
  if (token == ',') {
    HECMW_inplex_unput_token();
  } else if (token == HECMW_INPLEX_DOUBLE || token == HECMW_INPLEX_INT) {
    *thickness = HECMW_inplex_get_number();
  } else {
    set_err_token(token, HECMW_IO_INP_E1700, "THICKNESS required");
    return -1;
  }
  if (*thickness <= 0.0) {
    set_err(HECMW_IO_INP_E1705, "");
    return -1;
  }

  /* ',' */
  *integpoints = 5;
  token        = HECMW_inplex_next_token();
  if (token == HECMW_INPLEX_NL) return 0;
  if (token != ',') {
    set_err_token(token, HECMW_IO_INP_E1700, "',' required after THICKNESS");
    return -1;
  }

  /* INTEGPOINTS */
  token = HECMW_inplex_next_token();
  if (token == HECMW_INPLEX_NL) return 0;
  if (token != HECMW_INPLEX_INT) {
    set_err_token(token, HECMW_IO_INP_E1700, "INTEGPOINTS required");
    return -1;
  }
  *integpoints = HECMW_inplex_get_number();
  if (*integpoints <= 0) {
    set_err(HECMW_IO_INP_E1706, "");
    return -1;
  }

  /* NL */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E1700,
                  "NL required after INTEGPOINTS");
    return -1;
  }

  return 0;
}

static int read_shell_section(void) {
  int token, state;
  int composite                     = -1;
  int flag_elset                    = 0; /* flag for ELSET */
  int flag_material                 = 0; /* flag for MATERIAL */
  char elset[HECMW_NAME_LEN + 1]    = "";
  char material[HECMW_NAME_LEN + 1] = "ALL";
  enum { ST_FINISHED, ST_KEYWORD_LINE, ST_KEYWORD_LINE_PARAM, ST_DATA_LINE };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_shellsect_keyword()) return -1;
      state = ST_KEYWORD_LINE_PARAM;
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_K_ELSET) {
        /* must */
        if (read_shellsect_param_elset(elset, sizeof(elset))) return -1;
        flag_elset = 1;
      } else if (token == HECMW_INPLEX_K_MATERIAL) {
        /* must */
        if (read_shellsect_param_material(material, sizeof(material))) return -1;
        flag_material = 1;
      } else {
        set_err_token(token, HECMW_IO_INP_E1700, "Unknown parameter");
        return -1;
      }

      /* check next parameter */
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_NL) {
        /* check */
        if (!flag_elset) {
          set_err(HECMW_IO_INP_E1702, "");
          return -1;
        }
        if (!flag_material) {
          set_err(HECMW_IO_INP_E1707, "");
          return -1;
        }
        /* set next state */
        state = ST_DATA_LINE;
      } else if (token == ',') {
        ; /* continue this state */
      } else {
        set_err_token(token, HECMW_IO_INP_E1700, "Unknown parameter");
        return -1;
      }
    } else if (state == ST_DATA_LINE) {
      double thickness;
      int integpoints;
      struct hecmw_io_section sect;
      union hecmw_io_section_item sect_item;

      HECMW_assert(flag_elset);

      if (read_shellsect_data(&thickness, &integpoints)) return -1;

      /* set */
      sect_item.shell.thickness   = thickness;
      sect_item.shell.integpoints = integpoints;
      snprintf(sect.egrp, sizeof(sect.egrp), "%s", elset);
      snprintf(sect.material, sizeof(sect.material), "%s", material);
      sect.composite = composite;
      sect.secopt    = 0;
      sect.type      = HECMW_SECT_TYPE_SHELL;
      sect.sect      = sect_item;
      sect.split_from = NULL;
      sect.next      = NULL;

      /* add */
      if (HECMW_io_add_sect(&sect) == NULL) return -1;
      if (add_mat_name(&sect_mat, material)) return -1;

      /* set next state */
      state = ST_FINISHED;
    } else {
      HECMW_assert(0);
    }
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

static int read_solidsect_keyword(void) {
  int token;

  /* *SOLID SECTION */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_SOLID_SECTION) {
    set_err_token(token, HECMW_IO_INP_E2100, "*SOLID SECTION required");
    return -1;
  }

  token = HECMW_inplex_next_token();
  if (token != ',') {
    set_err_token(token, HECMW_IO_INP_E2100,
                  "',' required after *SOLID SECTION");
    return -1;
  }
  return 0;
}

static int read_solidsect_param_elset(char *elset, size_t elset_len) {
  int token;
  char *p;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E2100, "'=' required after ELSET");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NAME) {
    set_err_token(token, HECMW_IO_INP_E2100,
                  "ELSET must begin with a letter");
    return -1;
  }
  p = HECMW_inplex_get_text();
  if (strlen(p) > HECMW_NAME_LEN) {
    set_err(HECMW_IO_E0001, "");
    return -1;
  }
  snprintf(elset, elset_len, "%s", p);
  HECMW_toupper(elset);
  if (HECMW_io_is_reserved_name(elset)) {
    set_err(HECMW_IO_E0003, "");
    return -1;
  }
  return 0;
}

static int read_solidsect_param_material(char *material, size_t material_len) {
  int token;
  char *p;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E2100, "'=' required after MATERIAL");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NAME) {
    set_err_token(token, HECMW_IO_INP_E2100,
                  "MATERIAL must begin with a letter");
    return -1;
  }
  p = HECMW_inplex_get_text();
  if (strlen(p) > HECMW_NAME_LEN) {
    set_err(HECMW_IO_E0001, "");
    return -1;
  }
  snprintf(material, material_len, "%s", p);
  HECMW_toupper(material);
  if (HECMW_io_is_reserved_name(material)) {
    set_err(HECMW_IO_E0003, "");
    return -1;
  }
  return 0;
}

static int read_solidsect_param_orientation(char *orientation, size_t orientation_len) {
  int token;
  char *p;

  token = HECMW_inplex_next_token();
  if (token != '=') {
    set_err_token(token, HECMW_IO_INP_E2100,
                  "'=' required after ORIENTATION");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NAME) {
    set_err_token(token, HECMW_IO_INP_E2100,
                  "ORIENTATION must begin with a letter");
    return -1;
  }
  p = HECMW_inplex_get_text();
  if (strlen(p) > HECMW_NAME_LEN) {
    set_err(HECMW_IO_E0001, "");
    return -1;
  }
  snprintf(orientation, orientation_len, "%s", p);
  HECMW_toupper(orientation);
  if (HECMW_io_is_reserved_name(orientation)) {
    set_err(HECMW_IO_E0003, "");
    return -1;
  }
  return 0;
}

static int read_solidsect_data(double *thickness) {
  int token;

  /* THICKNESS */
  *thickness = 1.0;
  token      = HECMW_inplex_next_token();
  if (token == HECMW_INPLEX_DOUBLE || token == HECMW_INPLEX_INT) {
    *thickness = HECMW_inplex_get_number();
    /* ',' */
    token = HECMW_inplex_next_token();
    if (token != ',') {
      HECMW_inplex_unput_token();
    }
    /* NL */
    token = HECMW_inplex_next_token();
    if (token != HECMW_INPLEX_NL) {
      set_err_token(token, HECMW_IO_INP_E2100, "NL required");
      return -1;
    }
  } else {
    HECMW_inplex_unput_token();
  }

  if (*thickness <= 0.0) {
    set_err(HECMW_IO_INP_E2105, "");
    return -1;
  }

  return 0;
}

static int read_solid_section(void) {
  int token, state;
  int composite                        = -1;
  int flag_elset                       = 0; /* flag for ELSET */
  int flag_material                    = 0; /* flag for MATERIAL */
  char elset[HECMW_NAME_LEN + 1]       = "";
  char material[HECMW_NAME_LEN + 1]    = "ALL";
  char orientation[HECMW_NAME_LEN + 1] = "";
  enum { ST_FINISHED, ST_KEYWORD_LINE, ST_KEYWORD_LINE_PARAM, ST_DATA_LINE };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_solidsect_keyword()) return -1;
      state = ST_KEYWORD_LINE_PARAM;
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_K_ELSET) {
        /* must */
        if (read_solidsect_param_elset(elset, sizeof(elset))) return -1;
        flag_elset = 1;
      } else if (token == HECMW_INPLEX_K_MATERIAL) {
        /* must */
        if (read_solidsect_param_material(material, sizeof(material))) return -1;
        flag_material = 1;
      } else if (token == HECMW_INPLEX_K_ORIENTATION) {
        if (read_solidsect_param_orientation(orientation, sizeof(orientation))) return -1;
      } else {
        set_err_token(token, HECMW_IO_INP_E2100, "Unknown parameter");
        return -1;
      }

      /* check next parameter */
      token = HECMW_inplex_next_token();
      if (token == HECMW_INPLEX_NL) {
        /* check */
        if (!flag_elset) {
          set_err(HECMW_IO_INP_E2102, "");
          return -1;
        }
        if (!flag_material) {
          set_err(HECMW_IO_INP_E2108, "");
          return -1;
        }
        /* set next state */
        state = ST_DATA_LINE;
      } else if (token == ',') {
        ; /* continue this state */
      } else {
        set_err_token(token, HECMW_IO_INP_E2100, "Unknown parameter");
        return -1;
      }
    } else if (state == ST_DATA_LINE) {
      double thickness;
      struct hecmw_io_section sect, *added;
      union hecmw_io_section_item sect_item;

      HECMW_assert(flag_elset);

      if (read_solidsect_data(&thickness)) return -1;

      /* set */
      sect_item.solid.thickness = thickness;
      snprintf(sect.egrp, sizeof(sect.egrp), "%s", elset);
      snprintf(sect.material, sizeof(sect.material), "%s", material);
      sect.composite = composite;
      sect.secopt    = 0; /* set in post_inp */
      sect.type      = HECMW_SECT_TYPE_SOLID;
      sect.sect      = sect_item;
      sect.split_from = NULL;
      sect.next      = NULL;

      /* add */
      added = HECMW_io_add_sect(&sect);
      if (added == NULL) return -1;
      if (add_solid_sect_data(added)) return -1;
      if (add_mat_name(&sect_mat, material)) return -1;

      /* set next state */
      state = ST_FINISHED;
    } else {
      HECMW_assert(0);
    }
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

/* SECTION= of *BEAM SECTION, told by the first four letters as in the inp
 * format, its shape in a section of FrontISTR, and the numbers of its
 * dimensions */
static const struct {
  const char *name;
  int shape;
  int ndim_min, ndim_max;
} beamsect_kind[] = {{"RECT", HECMW_SECT_BEAM_RECT, 1, 2},
                     {"CIRC", HECMW_SECT_BEAM_CIRC, 1, 2},
                     {"PIPE", HECMW_SECT_BEAM_PIPE, 2, 2},
                     {"BOX", HECMW_SECT_BEAM_BOX, 6, 6}};

#define N_BEAMSECT_KIND (sizeof(beamsect_kind) / sizeof(beamsect_kind[0]))

/* Reads a data line of at most max numbers into val. Returns the number of
 * them, 0 at the next keyword or the end of the file, and -1 at an error,
 * with msg. The NL at its end is left unread, so that an error found in the
 * numbers is told at their line. */
static int read_beamsect_data(double *val, int max, char *msg,
                              size_t msg_len) {
  int token, n = 0;

  do {
    token = HECMW_inplex_next_token();
  } while (token == HECMW_INPLEX_NL);
  if (token == 0) return 0;
  if (HECMW_inplex_get_text()[0] == '*') {
    HECMW_inplex_unput_token();
    return 0;
  }
  while (1) {
    if (token != HECMW_INPLEX_DOUBLE && token != HECMW_INPLEX_INT) {
      snprintf(msg, msg_len, "A number required");
      return -1;
    }
    if (n == max) {
      snprintf(msg, msg_len, "At most %d numbers allowed in a data line", max);
      return -1;
    }
    val[n++] = HECMW_inplex_get_number();
    token    = HECMW_inplex_next_token();
    if (token == HECMW_INPLEX_NL || token == 0) break;
    if (token != ',') {
      snprintf(msg, msg_len, "',' or NL required after a number");
      return -1;
    }
    token = HECMW_inplex_next_token();
    if (token == HECMW_INPLEX_NL || token == 0) break;
  }
  if (token == HECMW_INPLEX_NL) HECMW_inplex_unput_token();
  return n;
}

/* The first data line is the dimensions, kept with the shape for fistr1 to
 * compute the constants of the section, and the second one the 1-direction,
 * which is (0, 0, -1) if it is omitted. The 1-direction is the reference axis,
 * along which the first dimension of RECT, CIRC and BOX is, and a dimension of
 * RECT and CIRC given alone is that of both directions. CIRC is an ellipse, and
 * its dimensions are the diameters, not the radii. One dimension alone is told
 * with a warning, since it may be meant as a radius, as the first one of PIPE
 * is. A card that cannot be made into the section of FrontISTR stops the
 * reading of an inp file alone, and is skipped with a warning when the file is
 * only the mesh of a cnt file, as every *BEAM SECTION was skipped before. */
static int read_beam_section(void) {
  int token, i, n, is_offset, has_orientation = 0, kind = -1;
  int msgno = HECMW_IO_INP_E3200;
  double dim[6], v[3] = {0.0, 0.0, -1.0};
  char pname[HECMW_NAME_LEN + 1], name[HECMW_NAME_LEN + 1], key[5];
  char elset[HECMW_NAME_LEN + 1]    = "";
  char material[HECMW_NAME_LEN + 1] = "";
  char msg[HECMW_MSG_LEN + 1];
  char *p;
  struct hecmw_io_section sect;

  /* *BEAM SECTION */
  token = HECMW_inplex_next_token();
  HECMW_assert(token == HECMW_INPLEX_H_BEAM_SECTION);
  token = HECMW_inplex_next_token();
  while (token == ',') {
    token = read_param_name(pname, sizeof(pname));
    if (strcmp(pname, "ORIENTATION") == 0) {
      has_orientation = 1;
      if (token == '=') token = skip_param_value();
      continue;
    }
    if (strcmp(pname, "NODAL THICKNESS") == 0) {
      msgno = HECMW_IO_INP_E3202;
      snprintf(msg, sizeof(msg), "NODAL THICKNESS is not supported");
      goto header_problem;
    }
    is_offset = strcmp(pname, "OFFSET1") == 0 || strcmp(pname, "OFFSET2") == 0;
    if (!is_offset && strcmp(pname, "ELSET") != 0 &&
        strcmp(pname, "MATERIAL") != 0 && strcmp(pname, "SECTION") != 0) {
      snprintf(msg, sizeof(msg), "Unknown parameter %s", pname);
      goto header_problem;
    }
    if (token != '=') {
      snprintf(msg, sizeof(msg), "'=' required after %s", pname);
      goto header_problem;
    }
    token = HECMW_inplex_next_token();
    if (is_offset) {
      if (token != HECMW_INPLEX_DOUBLE && token != HECMW_INPLEX_INT) {
        snprintf(msg, sizeof(msg), "A number required after %s=", pname);
        goto header_problem;
      }
      /* the line of the nodes is the centroid of the section */
      if (HECMW_inplex_get_number() != 0.0) {
        msgno = HECMW_IO_INP_E3202;
        snprintf(msg, sizeof(msg), "%s other than 0 is not supported", pname);
        goto header_problem;
      }
      token = HECMW_inplex_next_token();
      continue;
    }
    if (token == 0 || token == ',' || token == HECMW_INPLEX_NL) {
      snprintf(msg, sizeof(msg), "A name required after %s=", pname);
      goto header_problem;
    }
    p = HECMW_inplex_get_text();
    if (strlen(p) > HECMW_NAME_LEN) {
      snprintf(msg, sizeof(msg), "%s is too long: %s", pname, p);
      goto header_problem;
    }
    snprintf(name, sizeof(name), "%s", p);
    HECMW_toupper(name);
    if (strcmp(pname, "SECTION") == 0) {
      snprintf(key, sizeof(key), "%.4s", name);
      for (kind = 0; kind < (int)N_BEAMSECT_KIND; kind++) {
        if (strcmp(key, beamsect_kind[kind].name) == 0) break;
      }
      if (kind == (int)N_BEAMSECT_KIND) {
        msgno = HECMW_IO_INP_E3202;
        snprintf(msg, sizeof(msg), "SECTION=%s is not supported", name);
        goto header_problem;
      }
    } else if (HECMW_io_is_reserved_name(name)) {
      snprintf(msg, sizeof(msg), "Reserved name: %s", name);
      goto header_problem;
    } else if (strcmp(pname, "ELSET") == 0) {
      snprintf(elset, sizeof(elset), "%s", name);
    } else {
      snprintf(material, sizeof(material), "%s", name);
    }
    token = HECMW_inplex_next_token();
  }
  if (token != HECMW_INPLEX_NL) {
    snprintf(msg, sizeof(msg), "',' or NL required");
    goto problem;
  }
  HECMW_inplex_unput_token();
  if (has_orientation)
    log_warn(HECMW_IO_INP_W0097,
             "*BEAM SECTION: ORIENTATION is skipped, since the material of a "
             "beam is isotropic");
  if (elset[0] == '\0' || material[0] == '\0' || kind < 0) {
    msgno = HECMW_IO_INP_E3201;
    snprintf(msg, sizeof(msg), "%s required",
             elset[0] == '\0' ? "ELSET" : material[0] == '\0' ? "MATERIAL"
                                                              : "SECTION");
    goto problem;
  }

  /* data lines */
  n = read_beamsect_data(dim, 6, msg, sizeof(msg));
  if (n < 0) goto problem;
  if (n < beamsect_kind[kind].ndim_min || n > beamsect_kind[kind].ndim_max) {
    if (beamsect_kind[kind].ndim_min == beamsect_kind[kind].ndim_max) {
      snprintf(msg, sizeof(msg), "SECTION=%s needs %d dimensions",
               beamsect_kind[kind].name, beamsect_kind[kind].ndim_min);
    } else {
      snprintf(msg, sizeof(msg), "SECTION=%s needs %d or %d dimensions",
               beamsect_kind[kind].name, beamsect_kind[kind].ndim_min,
               beamsect_kind[kind].ndim_max);
    }
    goto problem;
  }
  for (i = 0; i < n; i++) {
    if (dim[i] <= 0.0) {
      msgno = HECMW_IO_INP_E3202;
      snprintf(msg, sizeof(msg), "the dimensions must be positive");
      goto problem;
    }
  }
  if (beamsect_kind[kind].shape == HECMW_SECT_BEAM_PIPE && dim[1] > dim[0]) {
    msgno = HECMW_IO_INP_E3202;
    snprintf(msg, sizeof(msg),
             "the thickness of PIPE must not exceed the outer radius");
    goto problem;
  }
  if (beamsect_kind[kind].shape == HECMW_SECT_BEAM_BOX) {
    /* the centroid must be on the line of the nodes */
    if (dim[4] != dim[2] || dim[5] != dim[3]) {
      msgno = HECMW_IO_INP_E3202;
      snprintf(msg, sizeof(msg),
               "a wall of BOX of a thickness other than that of the opposite "
               "wall is not supported");
      goto problem;
    }
    if (dim[0] - 2.0 * dim[2] <= 0.0 || dim[1] - 2.0 * dim[3] <= 0.0) {
      msgno = HECMW_IO_INP_E3202;
      snprintf(msg, sizeof(msg), "the walls of BOX must leave a hollow");
      goto problem;
    }
  }
  if (beamsect_kind[kind].shape == HECMW_SECT_BEAM_CIRC && n == 1)
    log_warn(HECMW_IO_INP_W3203,
             "SECTION=CIRC takes the diameters, not the radius; %g is the "
             "diameter in both directions",
             dim[0]);
  sect.sect.beam.shape = beamsect_kind[kind].shape;
  sect.sect.beam.ndim  = beamsect_kind[kind].ndim_max;
  for (i = 0; i < sect.sect.beam.ndim; i++)
    sect.sect.beam.dim[i] = i < n ? dim[i] : dim[0];
  n = read_beamsect_data(v, 3, msg, sizeof(msg));
  if (n < 0) goto problem;
  if (n > 0) {
    if (n < 3) {
      snprintf(msg, sizeof(msg), "The 1-direction needs 3 numbers");
      goto problem;
    }
    if (v[0] == 0.0 && v[1] == 0.0 && v[2] == 0.0) {
      msgno = HECMW_IO_INP_E3202;
      snprintf(msg, sizeof(msg), "the 1-direction must not be zero");
      goto problem;
    }
    if (read_beamsect_data(dim, 6, msg, sizeof(msg)) != 0) {
      snprintf(msg, sizeof(msg), "At most two data lines allowed");
      goto problem;
    }
  }

  for (i = 0; i < 3; i++) sect.sect.beam.vxyz[i] = v[i];
  snprintf(sect.egrp, sizeof(sect.egrp), "%s", elset);
  snprintf(sect.material, sizeof(sect.material), "%s", material);
  sect.composite  = -1;
  sect.secopt     = 0;
  sect.type       = HECMW_SECT_TYPE_BEAM;
  sect.split_from = NULL;
  sect.next       = NULL;
  if (HECMW_io_add_sect(&sect) == NULL) return -1;
  if (add_mat_name(&sect_mat, material)) return -1;
  return 0;

header_problem:
  /* tell the error at the keyword line when the NL after it is read */
  if (token == HECMW_INPLEX_NL) HECMW_inplex_unput_token();
problem:
  if (is_control_input) {
    set_err(msgno, "%s", msg);
    return -1;
  }
  log_warn(HECMW_IO_INP_W0099, "*BEAM SECTION: %s", msg);
  skip_to_next_keyword();
  return 0;
}

/*----------------------------------------------------------------------------*/

/* *SPRING and *DASHPOT, which give the constants to the elements of ELSET in
 * post_inp, so that the elements and the set defined after them are found too */
static struct spring_card {
  int card; /* HECMW_INPLEX_H_SPRING or HECMW_INPLEX_H_DASHPOT */
  int id;   /* the number in the cards of the same keyword */
  char elset[HECMW_NAME_LEN + 1];
  char loc[HECMW_FILENAME_LEN + 32];
  struct spring_card *next;
} * springcard, *springcard_last;

/* Only ELSET is read here. fistr1 reads the card again, checks the other
 * parameters and stores the constant in the material, or gives it to the node
 * group, that is made for the card in post_inp. */
static int read_spring(void) {
  int token;
  char pname[HECMW_NAME_LEN + 1];
  char *text;
  struct spring_card *card, *p;

  card = HECMW_calloc(1, sizeof(*card));
  if (card == NULL) {
    set_err(errno, "");
    return -1;
  }

  /* *SPRING or *DASHPOT */
  card->card = HECMW_inplex_next_token();
  HECMW_assert(card->card == HECMW_INPLEX_H_SPRING ||
               card->card == HECMW_INPLEX_H_DASHPOT);
  make_card_loc(card->card == HECMW_INPLEX_H_SPRING ? "*SPRING" : "*DASHPOT",
                card->loc, sizeof(card->loc));
  token = HECMW_inplex_next_token();
  while (token == ',') {
    token = read_param_name(pname, sizeof(pname));
    if (strcmp(pname, "ELSET") != 0) {
      if (token == '=') token = skip_param_value();
      continue;
    }
    if (token == '=') token = HECMW_inplex_next_token();
    text = token ? HECMW_inplex_get_text() : "";
    if (token == 0 || token == ',' || token == HECMW_INPLEX_NL) {
      set_err_noloc(HECMW_IO_INP_E3300, "%s: '=' and a name required after ELSET",
                    card->loc);
      goto error;
    }
    if (strlen(text) > HECMW_NAME_LEN) {
      set_err_noloc(HECMW_IO_INP_E3300, "%s: ELSET is too long: %s", card->loc,
                    text);
      goto error;
    }
    snprintf(card->elset, sizeof(card->elset), "%s", text);
    HECMW_toupper(card->elset);
    token = HECMW_inplex_next_token();
  }
  if (token != HECMW_INPLEX_NL) {
    set_err_noloc(HECMW_IO_INP_E3300, "%s: ',' or NL required", card->loc);
    goto error;
  }
  if (card->elset[0] == '\0') {
    set_err_noloc(HECMW_IO_INP_E3301, "%s", card->loc);
    goto error;
  }

  card->id = 1;
  for (p = springcard; p; p = p->next) {
    if (p->card == card->card) card->id++;
  }
  if (springcard_last) {
    springcard_last->next = card;
  } else {
    springcard = card;
  }
  springcard_last = card;
  skip_to_next_keyword();
  return 0;
error:
  HECMW_free(card);
  return -1;
}

static int compare_int(const void *a, const void *b) {
  const int i = *(const int *)a;
  const int j = *(const int *)b;

  return (i > j) - (i < j);
}

/* Makes the material and the section of the elements of two nodes, or the node
 * group of the nodes of SPRING1, for a card. Its name is of the type and the
 * number of the card, by which fistr1 finds it also in a partitioned mesh. */
static int set_spring_card(const struct spring_card *card) {
  int i, *node = NULL;
  char name[HECMW_NAME_LEN + 1];
  const struct spring_type *type = NULL;
  struct spring_elem *p;
  struct hecmw_io_id_array *elem;
  struct hecmw_io_section sect;

  elem = HECMW_io_get_elem_in_egrp(card->elset);
  if (elem == NULL) {
    set_err_noloc(HECMW_IO_INP_E3302, "%s: element set %s is not defined",
                  card->loc, card->elset);
    return -1;
  }
  node = HECMW_malloc(sizeof(*node) * elem->n);
  if (node == NULL) {
    set_err(errno, "");
    goto error;
  }
  for (i = 0; i < elem->n; i++) {
    p = springelem ? HECMW_map_int_get(springelem, elem->id[i]) : NULL;
    if (p == NULL || p->block->type->card != card->card) {
      set_err_noloc(HECMW_IO_INP_E3302, "%s: element %d of ELSET=%s is not of %s",
                    card->loc, elem->id[i], card->elset,
                    card->card == HECMW_INPLEX_H_SPRING
                        ? "SPRING1, SPRING2 or SPRINGA"
                        : "DASHPOT2 or DASHPOTA");
      goto error;
    }
    if (type && type != p->block->type) {
      set_err_noloc(HECMW_IO_INP_E3302,
                    "%s: ELSET=%s has the elements of both %s and %s", card->loc,
                    card->elset, type->name, p->block->type->name);
      goto error;
    }
    type = p->block->type;
    if (p->is_given) {
      set_err_noloc(HECMW_IO_INP_E3302,
                    "%s: element %d of ELSET=%s has the constant of another "
                    "card",
                    card->loc, elem->id[i], card->elset);
      goto error;
    }
    p->is_given = 1;
    node[i]     = p->node;
  }

  snprintf(name, sizeof(name), "HECMW-%s-%d", type->name, card->id);
  if (type->inp_etype == HECMW_INPLEX_E_SPRING1) {
    qsort(node, elem->n, sizeof(*node), compare_int);
    for (i = 1; i < elem->n; i++) {
      if (node[i] != node[i - 1]) continue;
      set_err_noloc(HECMW_IO_INP_E3302,
                    "%s: two or more elements of ELSET=%s at node %d are not "
                    "supported yet. Give them by different sets",
                    card->loc, card->elset, node[i]);
      goto error;
    }
    if (HECMW_io_add_ngrp(name, elem->n, node) < 0) goto error;
  } else {
    snprintf(matname, sizeof(matname), "%s", name);
    if (regist_material()) goto error;
    if (add_mat_name(&sect_mat, name)) goto error;
    snprintf(sect.egrp, sizeof(sect.egrp), "%s", card->elset);
    snprintf(sect.material, sizeof(sect.material), "%s", name);
    sect.composite                = -1;
    sect.secopt                   = 0;
    sect.type                     = HECMW_SECT_TYPE_INTERFACE;
    sect.sect.interface.thickness = 1.0;
    sect.sect.interface.gapcon    = 0.0;
    sect.sect.interface.gaprad1   = 0.0;
    sect.sect.interface.gaprad2   = 0.0;
    sect.split_from               = NULL;
    sect.next                     = NULL;
    if (HECMW_io_add_sect(&sect) == NULL) goto error;
  }
  HECMW_free(node);
  HECMW_free(elem->id);
  HECMW_free(elem);
  return 0;
error:
  HECMW_free(node);
  HECMW_free(elem->id);
  HECMW_free(elem);
  return -1;
}

/* An element of two nodes has the three displacements of a solid at its nodes */
static int check_spring_mesh(const struct spring_block *block) {
  int id, etype;
  Integer *type;

  HECMW_map_int_iter_init(elem_type);
  while (HECMW_map_int_iter_next(elem_type, &id, (void **)&type)) {
    etype = get_HECMW_etype(type->i);
    if (!HECMW_is_etype_shell(etype) && !HECMW_is_etype_beam(etype) &&
        !HECMW_is_etype_surface(etype))
      continue;
    set_err_noloc(HECMW_IO_INP_E3303,
                  "%s: TYPE=%s in a model with a shell, a beam or a "
                  "two-dimensional element, element %d, is not supported yet",
                  block->loc, block->type->name, id);
    return -1;
  }
  return 0;
}

/* Gives the constants of the cards to the springs and the dashpots, and takes
 * the elements of SPRING1 out of the element groups. Called after the sections
 * of the other cards are added, so that their section numbers do not change. */
static int set_spring_data(void) {
  int id, n_dup, is_ground, is_checked = 0;
  struct spring_card *card;
  struct spring_elem *p;
  Integer *type;

  if (springelem) {
    n_dup = HECMW_map_int_check_dup(springelem);
    if (n_dup > 0)
      HECMW_print_msg(HECMW_LOG_WARN, HECMW_IO_W1001,
                      "%d element(s) of the springs and the dashpots updated",
                      n_dup);
  }
  for (card = springcard; card; card = card->next) {
    if (set_spring_card(card)) return -1;
  }
  if (springelem == NULL) return 0;

  HECMW_map_int_iter_init(springelem);
  while (HECMW_map_int_iter_next(springelem, &id, (void **)&p)) {
    is_ground = p->block->type->inp_etype == HECMW_INPLEX_E_SPRING1;
    type      = elem_type ? HECMW_map_int_get(elem_type, id) : NULL;
    if (is_ground ? type != NULL : type->i != p->block->type->inp_etype) {
      set_err_noloc(HECMW_IO_INP_E3303,
                    "%s: element %d of TYPE=%s is given also in another TYPE",
                    p->block->loc, id, p->block->type->name);
      return -1;
    }
    if (!p->is_given) {
      set_err_noloc(HECMW_IO_INP_E3303,
                    "%s: element %d of TYPE=%s needs its constant by %s",
                    p->block->loc, id, p->block->type->name,
                    p->block->type->card == HECMW_INPLEX_H_SPRING ? "*SPRING"
                                                                  : "*DASHPOT");
      return -1;
    }
    if (is_ground) {
      HECMW_io_remove_elem_in_egrp(id);
    } else if (!is_checked) {
      if (check_spring_mesh(p->block)) return -1;
      is_checked = 1;
    }
  }
  return 0;
}

static void free_spring_data(void) {
  struct spring_block *b, *b_next;
  struct spring_card *c, *c_next;

  for (b = springblock; b; b = b_next) {
    b_next = b->next;
    HECMW_free(b);
  }
  springblock = NULL;
  for (c = springcard; c; c = c_next) {
    c_next = c->next;
    HECMW_free(c);
  }
  springcard      = NULL;
  springcard_last = NULL;
  if (springelem) {
    HECMW_map_int_finalize(springelem);
    HECMW_free(springelem);
    springelem = NULL;
  }
}

/*----------------------------------------------------------------------------*/

/* *SURFACE of TYPE=NODE, added to the node groups in post_inp, so that a node
 * set of the same name defined after it is found too */
static struct node_surf_data {
  char name[HECMW_NAME_LEN + 1];
  struct hecmw_varray_int node;
  struct node_surf_data *next;
} * nodesurf;

/* The face of a surface group for the face label Sx of an element of the
 * HECMW type etype, or 0 if there is none. The faces of the solid and the
 * two-dimensional elements are numbered as in the inp format. FrontISTR has
 * no face for the labels of the shells and the beams. */
static int get_surface_face(int etype, const char *label) {
  int face;
  char *end;

  if (!HECMW_is_etype_solid(etype) && !HECMW_is_etype_surface(etype)) return 0;
  if (label[0] != 'S' || label[1] == '\0') return 0;
  face = strtol(label + 1, &end, 10);
  if (*end != '\0' || face < 1 || face > HECMW_get_max_surf(etype)) return 0;
  return face;
}

static int add_node_surf_data(const char *name,
                              const struct hecmw_varray_int *node) {
  struct node_surf_data *p;

  for (p = nodesurf; p && strcmp(p->name, name) != 0; p = p->next)
    ;
  if (p == NULL) {
    p = HECMW_malloc(sizeof(*p));
    if (p == NULL) {
      set_err(errno, "");
      return -1;
    }
    snprintf(p->name, sizeof(p->name), "%s", name);
    HECMW_varray_int_init(&p->node);
    p->next  = nodesurf;
    nodesurf = p;
  }
  if (HECMW_varray_int_cat(&p->node, node) != HECMW_SUCCESS) {
    set_err(errno, "");
    return -1;
  }
  return 0;
}

/* A node surface whose name is that of a node set is not added, since the
 * names of the surfaces and the sets are separate in the inp format */
static int set_node_surf_data(void) {
  struct node_surf_data *p;

  for (p = nodesurf; p; p = p->next) {
    if (HECMW_io_get_ngrp(p->name)) {
      if (is_control_input) {
        set_err_noloc(HECMW_IO_INP_E2902,
                      "NAME=%s, a node set has the same name", p->name);
        return -1;
      }
      HECMW_print_msg(HECMW_LOG_WARN, HECMW_IO_INP_W0099,
                      "*SURFACE, NAME=%s: a node set has the same name",
                      p->name);
      continue;
    }
    if (HECMW_varray_int_nval(&p->node) > 0 &&
        HECMW_io_add_ngrp(p->name, (int)HECMW_varray_int_nval(&p->node),
                          HECMW_varray_int_get_v(&p->node)) < 0)
      return -1;
  }
  return 0;
}

static void free_node_surf_data(void) {
  struct node_surf_data *p, *q;

  for (p = nodesurf; p; p = q) {
    q = p->next;
    HECMW_varray_int_finalize(&p->node);
    HECMW_free(p);
  }
  nodesurf = NULL;
}

/* The element surfaces with a face of a two-dimensional element, which cannot
 * be the surfaces of a contact pair, since a contact pair is of the faces of
 * solid elements */
static struct plane_surf_data {
  char name[HECMW_NAME_LEN + 1];
  struct plane_surf_data *next;
} * planesurf;

static int is_plane_surf(const char *name) {
  struct plane_surf_data *p;

  for (p = planesurf; p; p = p->next) {
    if (strcmp(p->name, name) == 0) return 1;
  }
  return 0;
}

static int add_plane_surf_data(const char *name) {
  struct plane_surf_data *p;

  if (is_plane_surf(name)) return 0;
  p = HECMW_malloc(sizeof(*p));
  if (p == NULL) {
    set_err(errno, "");
    return -1;
  }
  snprintf(p->name, sizeof(p->name), "%s", name);
  p->next   = planesurf;
  planesurf = p;
  return 0;
}

static void free_plane_surf_data(void) {
  struct plane_surf_data *p, *q;

  for (p = planesurf; p; p = q) {
    q = p->next;
    HECMW_free(p);
  }
  planesurf = NULL;
}

/* TYPE=ELEMENT makes a surface group of the element faces, and TYPE=NODE a
 * node group. A data line is an element or an element set and the face label,
 * or a node or a node set. A card that cannot be made into a group stops the
 * reading of an inp file alone, and is skipped with a warning when the file is
 * only the mesh of a cnt file, as every *SURFACE was skipped before. */
static int read_surface(void) {
  int token, i, is_node = 0, rtc = -1, msgno = HECMW_IO_INP_E2900;
  int is_plane = 0; /* a face of a two-dimensional element */
  size_t n;
  struct hecmw_varray_int item, surf;
  char name[HECMW_NAME_LEN + 1]  = "";
  char label[HECMW_NAME_LEN + 1] = "";
  char set[HECMW_NAME_LEN + 1];
  char msg[HECMW_MSG_LEN + 1];
  char *p;
  struct hecmw_io_id_array *ids = NULL;

  HECMW_varray_int_init(&item);
  HECMW_varray_int_init(&surf);

  /* *SURFACE */
  token = HECMW_inplex_next_token();
  HECMW_assert(token == HECMW_INPLEX_H_SURFACE);
  token = HECMW_inplex_next_token();
  while (token == ',') {
    token = HECMW_inplex_next_token();
    if (token == HECMW_INPLEX_K_NAME) {
      if (HECMW_inplex_next_token() != '=' ||
          HECMW_inplex_next_token() != HECMW_INPLEX_NAME) {
        snprintf(msg, sizeof(msg),
                 "NAME must be '=' and a name beginning with a letter");
        goto problem;
      }
      p = HECMW_inplex_get_text();
      if (strlen(p) > HECMW_NAME_LEN) {
        snprintf(msg, sizeof(msg), "NAME is too long: %s", p);
        goto problem;
      }
      snprintf(name, sizeof(name), "%s", p);
      HECMW_toupper(name);
      if (HECMW_io_is_reserved_name(name)) {
        snprintf(msg, sizeof(msg), "Reserved name: %s", name);
        goto problem;
      }
    } else if (token == HECMW_INPLEX_K_TYPE) {
      if (HECMW_inplex_next_token() != '=' || !HECMW_inplex_next_token()) {
        snprintf(msg, sizeof(msg), "'=' required after TYPE");
        goto problem;
      }
      snprintf(set, sizeof(set), "%s", HECMW_inplex_get_text());
      HECMW_toupper(set);
      if (strcmp(set, "NODE") == 0) {
        is_node = 1;
      } else if (strcmp(set, "ELEMENT") == 0) {
        is_node = 0;
      } else {
        snprintf(msg, sizeof(msg), "TYPE=%s is not supported", set);
        goto problem;
      }
    } else {
      snprintf(msg, sizeof(msg), "Unknown parameter %s",
               token ? HECMW_inplex_get_text() : "");
      goto problem;
    }
    token = HECMW_inplex_next_token();
  }
  if (token != HECMW_INPLEX_NL) {
    snprintf(msg, sizeof(msg), "',' or NL required");
    goto problem;
  }
  if (name[0] == '\0') {
    msgno = HECMW_IO_INP_E2901;
    msg[0] = '\0';
    goto problem;
  }

  /* data lines */
  while (1) {
    size_t first = HECMW_varray_int_nval(&item);

    do {
      token = HECMW_inplex_next_token();
    } while (token == HECMW_INPLEX_NL);
    if (token == 0) break;
    if (HECMW_inplex_get_text()[0] == '*') {
      HECMW_inplex_unput_token();
      break;
    }

    /* element or node, or its set */
    if (token == HECMW_INPLEX_INT) {
      if (HECMW_varray_int_append(&item, HECMW_inplex_get_number()) !=
          HECMW_SUCCESS)
        goto alloc_error;
    } else if (token == ',') {
      snprintf(msg, sizeof(msg), "%s or its set required",
               is_node ? "Node" : "Element");
      goto problem;
    } else {
      snprintf(set, sizeof(set), "%s", HECMW_inplex_get_text());
      HECMW_toupper(set);
      ids = is_node ? HECMW_io_get_node_in_ngrp(set)
                    : HECMW_io_get_elem_in_egrp(set);
      if (ids == NULL) {
        msgno = HECMW_IO_INP_E2902;
        snprintf(msg, sizeof(msg), "%s set %s is not defined",
                 is_node ? "node" : "element", set);
        goto problem;
      }
      for (i = 0; i < ids->n; i++) {
        if (HECMW_varray_int_append(&item, ids->id[i]) != HECMW_SUCCESS)
          goto alloc_error;
      }
      HECMW_free(ids->id);
      HECMW_free(ids);
      ids = NULL;
    }

    /* face label */
    token = HECMW_inplex_next_token();
    if (!is_node) {
      if (token != ',' || !(token = HECMW_inplex_next_token()) ||
          token == ',' || token == HECMW_INPLEX_NL) {
        snprintf(msg, sizeof(msg), "Face label required after the element");
        goto problem;
      }
      snprintf(label, sizeof(label), "%s", HECMW_inplex_get_text());
      HECMW_toupper(label);
      if (elem_type) HECMW_map_int_check_dup(elem_type);
      for (n = first; n < HECMW_varray_int_nval(&item); n++) {
        int eid       = HECMW_varray_int_get(&item, n);
        Integer *type = elem_type ? HECMW_map_int_get(elem_type, eid) : NULL;
        int face;

        msgno = HECMW_IO_INP_E2902;
        if (type == NULL) {
          snprintf(msg, sizeof(msg),
                   "element %d is not defined before *SURFACE", eid);
          goto problem;
        }
        face = get_surface_face(get_HECMW_etype(type->i), label);
        if (face == 0) {
          snprintf(msg, sizeof(msg),
                   "face %s of element %d (type %d) is not supported", label,
                   eid, get_HECMW_etype(type->i));
          goto problem;
        }
        if (HECMW_is_etype_surface(get_HECMW_etype(type->i))) is_plane = 1;
        if (HECMW_varray_int_append(&surf, face) != HECMW_SUCCESS)
          goto alloc_error;
      }
      msgno = HECMW_IO_INP_E2900;
      token = HECMW_inplex_next_token();
    }
    if (token == ',') token = HECMW_inplex_next_token();
    if (token != HECMW_INPLEX_NL && token != 0) {
      snprintf(msg, sizeof(msg), "NL required after the %s",
               is_node ? "node" : "face label");
      goto problem;
    }
    if (token == 0) break;
  }

  n = HECMW_varray_int_nval(&item);
  if (n == 0) {
    rtc = 0;
  } else if (is_node) {
    if (add_node_surf_data(name, &item) == 0) rtc = 0;
  } else {
    if (HECMW_io_add_sgrp(name, (int)n, HECMW_varray_int_get_v(&item),
                          HECMW_varray_int_get_v(&surf)) >= 0 &&
        (!is_plane || add_plane_surf_data(name) == 0))
      rtc = 0;
  }
  goto finalize;

alloc_error:
  set_err(errno, "");
  goto finalize;
problem:
  if (is_control_input) {
    if (msgno == HECMW_IO_INP_E2902) {
      set_err(msgno, "NAME=%s, %s", name, msg);
    } else {
      set_err(msgno, "%s", msg);
    }
  } else {
    log_warn(HECMW_IO_INP_W0099, "*SURFACE, NAME=%s: %s", name, msg);
    skip_to_next_keyword();
    rtc = 0;
  }
finalize:
  HECMW_varray_int_finalize(&item);
  HECMW_varray_int_finalize(&surf);
  if (ids) {
    HECMW_free(ids->id);
    HECMW_free(ids);
  }
  return rtc;
}

/*----------------------------------------------------------------------------*/

/* The contact pairs of *CONTACT PAIR and *TIE, added in post_inp, so that the
 * surfaces defined after the card are found too. The pairs are made only when
 * the inp file is read alone; the parameters are read by fistr1. */
static struct contact_pair_data {
  char name[HECMW_NAME_LEN + 1];
  char slave[HECMW_NAME_LEN + 1];
  char master[HECMW_NAME_LEN + 1];
  char loc[HECMW_FILENAME_LEN + 16]; /* file and line of the data line */
  int msgno;
  struct contact_pair_data *next;
} *cpair, *cpair_last;

static int n_contact_pair_line; /* data lines of *CONTACT PAIR read so far */

static int add_contact_pair_data(const char *name, const char *slave,
                                 const char *master, const char *loc,
                                 int msgno) {
  struct contact_pair_data *p = HECMW_malloc(sizeof(*p));

  if (p == NULL) {
    set_err(errno, "");
    return -1;
  }
  snprintf(p->name, sizeof(p->name), "%s", name);
  snprintf(p->slave, sizeof(p->slave), "%s", slave);
  snprintf(p->master, sizeof(p->master), "%s", master);
  snprintf(p->loc, sizeof(p->loc), "%s", loc);
  p->msgno = msgno;
  p->next  = NULL;
  if (cpair_last) {
    cpair_last->next = p;
  } else {
    cpair = p;
  }
  cpair_last = p;
  return 0;
}

static int is_node_surf(const char *name) {
  struct node_surf_data *p;

  for (p = nodesurf; p; p = p->next) {
    if (strcmp(p->name, name) == 0) return 1;
  }
  return 0;
}

/* A slave surface of element faces makes a SURF-SURF pair, and one of nodes a
 * NODE-SURF pair. The master surface must be of element faces, and the element
 * faces of the solid elements. Called before free_node_surf_data. */
static int set_contact_pair_data(void) {
  struct contact_pair_data *p, *q;
  int type;

  for (p = cpair; p; p = p->next) {
    if (is_plane_surf(p->slave) || is_plane_surf(p->master)) {
      set_err_noloc(p->msgno,
                    "%s: the surface %s has a face of a two-dimensional "
                    "element, but the contact is solved on the faces of "
                    "solid elements only",
                    p->loc, is_plane_surf(p->slave) ? p->slave : p->master);
      return -1;
    }
    for (q = cpair; q != p; q = q->next) {
      if (strcmp(q->name, p->name) == 0) {
        set_err_noloc(p->msgno,
                      "%s: the contact pair %s is defined twice, where the "
                      "pair of the k-th data line of *CONTACT PAIR is "
                      "CONTACT<k>",
                      p->loc, p->name);
        return -1;
      }
    }
    if (HECMW_io_get_sgrp(p->slave)) {
      type = HECMW_CONTACT_TYPE_SURF_SURF;
    } else if (is_node_surf(p->slave)) {
      type = HECMW_CONTACT_TYPE_NODE_SURF;
    } else {
      set_err_noloc(p->msgno, "%s: the slave surface %s is not defined", p->loc,
                    p->slave);
      return -1;
    }
    if (HECMW_io_get_sgrp(p->master) == NULL) {
      set_err_noloc(p->msgno, "%s: the master surface %s %s", p->loc,
                    p->master,
                    is_node_surf(p->master) ? "is not of element faces"
                                            : "is not defined");
      return -1;
    }
    if (HECMW_io_add_contact(p->name, type, p->slave, p->master) == NULL)
      return -1;
  }
  return 0;
}

static void free_contact_pair_data(void) {
  struct contact_pair_data *p, *q;

  for (p = cpair; p; p = q) {
    q = p->next;
    HECMW_free(p);
  }
  cpair               = NULL;
  cpair_last          = NULL;
  n_contact_pair_line = 0;
}

/* Reads a data line of the slave and the master surfaces. Returns 1 if it is
 * read, 0 at the next keyword or the end of the file, and -1 at an error,
 * with msg. */
static int read_contact_pair_data(char *slave, char *master, char *loc,
                                  size_t loc_len, char *msg, size_t msg_len) {
  int token, i;
  char *p;
  char *name[2] = {slave, master};

  do {
    token = HECMW_inplex_next_token();
  } while (token == HECMW_INPLEX_NL);
  if (token == 0) return 0;
  if (HECMW_inplex_get_text()[0] == '*') {
    HECMW_inplex_unput_token();
    return 0;
  }
  snprintf(loc, loc_len, "%s:%d",
           HECMW_inplex_is_including() ? include_filename : grid_filename,
           HECMW_inplex_get_lineno());
  for (i = 0; i < 2; i++) {
    if (i == 1) token = HECMW_inplex_next_token();
    if (token == 0 || token == ',' || token == HECMW_INPLEX_NL) {
      snprintf(msg, msg_len, "%s surface required",
               i == 0 ? "Slave" : "Master");
      return -1;
    }
    p = HECMW_inplex_get_text();
    if (strlen(p) > HECMW_NAME_LEN) {
      snprintf(msg, msg_len, "Surface name is too long: %s", p);
      return -1;
    }
    snprintf(name[i], HECMW_NAME_LEN + 1, "%s", p);
    HECMW_toupper(name[i]);
    token = HECMW_inplex_next_token();
    if (i == 0 && token != ',') {
      snprintf(msg, msg_len, "',' required after the slave surface");
      return -1;
    }
  }
  if (token == ',') token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_NL && token != 0) {
    snprintf(msg, msg_len, "NL required after the master surface");
    return -1;
  }
  return 1;
}

/* Each data line makes a contact pair named CONTACT<k> for the k-th data line
 * of the cards in the file */
static int read_contact_pair(void) {
  int token, rc;
  char slave[HECMW_NAME_LEN + 1], master[HECMW_NAME_LEN + 1];
  char name[HECMW_NAME_LEN + 1], pname[HECMW_NAME_LEN + 1];
  char loc[HECMW_FILENAME_LEN + 16];
  char msg[HECMW_MSG_LEN + 1];

  /* *CONTACT PAIR */
  token = HECMW_inplex_next_token();
  HECMW_assert(token == HECMW_INPLEX_H_CONTACT_PAIR);
  if (!is_control_input) {
    HECMW_print_msg(HECMW_LOG_WARN, HECMW_IO_INP_W0099, "%s",
                    HECMW_inplex_get_text());
    skip_to_next_keyword();
    return 0;
  }
  token = HECMW_inplex_next_token();
  while (token == ',') {
    token = read_param_name(pname, sizeof(pname));
    if (token == '=') token = skip_param_value();
  }
  if (token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E3000, "',' or NL required");
    return -1;
  }

  /* data lines */
  while ((rc = read_contact_pair_data(slave, master, loc, sizeof(loc), msg,
                                      sizeof(msg))) == 1) {
    n_contact_pair_line++;
    snprintf(name, sizeof(name), "CONTACT%d", n_contact_pair_line);
    if (add_contact_pair_data(name, slave, master, loc, HECMW_IO_INP_E3001))
      return -1;
  }
  if (rc < 0) {
    set_err(HECMW_IO_INP_E3000, "%s", msg);
    return -1;
  }
  return 0;
}

/* The data line makes a contact pair of the name NAME. A tie of CYCLIC
 * SYMMETRY, MULTISTAGE, FLUID PERIODIC or FLUID CYCLIC makes no pair, and
 * fistr1 stops at it. */
static int read_tie(void) {
  int token, rc, is_pair = 1;
  char slave[HECMW_NAME_LEN + 1], master[HECMW_NAME_LEN + 1];
  char name[HECMW_NAME_LEN + 1] = "";
  char pname[HECMW_NAME_LEN + 1];
  char loc[HECMW_FILENAME_LEN + 16];
  char msg[HECMW_MSG_LEN + 1];
  char *p;

  /* *TIE */
  token = HECMW_inplex_next_token();
  HECMW_assert(token == HECMW_INPLEX_H_TIE);
  if (!is_control_input) {
    HECMW_print_msg(HECMW_LOG_WARN, HECMW_IO_INP_W0099, "%s",
                    HECMW_inplex_get_text());
    skip_to_next_keyword();
    return 0;
  }
  token = HECMW_inplex_next_token();
  while (token == ',') {
    token = read_param_name(pname, sizeof(pname));
    if (strcmp(pname, "NAME") == 0) {
      if (token != '=' || !HECMW_inplex_next_token()) {
        set_err(HECMW_IO_INP_E3100, "'=' and a name required after NAME");
        return -1;
      }
      p = HECMW_inplex_get_text();
      if (strlen(p) > HECMW_NAME_LEN) {
        set_err(HECMW_IO_INP_E3100, "NAME is too long: %s", p);
        return -1;
      }
      snprintf(name, sizeof(name), "%s", p);
      HECMW_toupper(name);
      if (HECMW_io_is_reserved_name(name)) {
        set_err(HECMW_IO_INP_E3100, "Reserved name: %s", name);
        return -1;
      }
      token = HECMW_inplex_next_token();
    } else {
      if (strcmp(pname, "CYCLIC SYMMETRY") == 0 ||
          strcmp(pname, "MULTISTAGE") == 0 ||
          strcmp(pname, "FLUID PERIODIC") == 0 ||
          strcmp(pname, "FLUID CYCLIC") == 0)
        is_pair = 0;
      if (token == '=') token = skip_param_value();
    }
  }
  if (token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E3100, "',' or NL required");
    return -1;
  }
  if (name[0] == '\0') {
    set_err(HECMW_IO_INP_E3101, "");
    return -1;
  }

  /* data line */
  rc = read_contact_pair_data(slave, master, loc, sizeof(loc), msg,
                              sizeof(msg));
  if (rc == 0) {
    set_err(HECMW_IO_INP_E3100,
            "NAME=%s, a data line of the slave and the master surfaces "
            "required",
            name);
    return -1;
  }
  if (rc == 1) {
    rc = read_contact_pair_data(slave, master, loc, sizeof(loc), msg,
                                sizeof(msg));
    if (rc == 1) {
      set_err(HECMW_IO_INP_E3100, "NAME=%s, only one data line is allowed",
              name);
      return -1;
    }
  }
  if (rc < 0) {
    set_err(HECMW_IO_INP_E3100, "%s", msg);
    return -1;
  }
  if (is_pair && add_contact_pair_data(name, slave, master, loc,
                                       HECMW_IO_INP_E3102))
    return -1;
  return 0;
}

/*----------------------------------------------------------------------------*/
static int read_boundary_keyword(void) {
  int token;
  /* static int isFirst = 0; */

  /* *BOUNDARY */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_BOUNDARY) {
    set_err_token(token, HECMW_IO_INP_E2600, "*BOUNDARY required");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token == ',') token = HECMW_inplex_skip_line();
  if (token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E2600,
                  "',' or NL required after *BOUNDARY");
    return -1;
  }
  /* if(isFirst == 0) { */
  if (!is_control_input) fprintf(stderr,
          "Auto-generated cards should be added in !BOUNDARY section of *.cnt "
          "file \n");
  /*	isFirst =1; */
  /*} */
  return 0;
}

static int read_boundary_data(int *nnode, int **node_array, int msgno) {
  int i, n, *node, token;
  int isSuggest, isNode;
  struct hecmw_io_id *head, *prev, *p, *q;

  n         = 0;
  isNode    = 0;
  isSuggest = 0;
  head      = NULL;
  node      = NULL;
  while (1) {
    struct hecmw_io_id *id;

    token = HECMW_inplex_next_token();
    if (token == HECMW_INPLEX_NL) break;

    id = HECMW_malloc(sizeof(*id));
    if (id == NULL) {
      set_err(errno, "");
      goto error;
    }

    /* node or NGRP */
    if (token != HECMW_INPLEX_INT && token != HECMW_INPLEX_DOUBLE &&
        token != ',') {
      isNode = 1;
    }

    if (token == HECMW_INPLEX_NAME && !is_control_input) {
      isSuggest = 1;
      char *c   = HECMW_inplex_get_text();
      fprintf(stderr, "%s", c);
    }
    if (token == HECMW_INPLEX_INT && isSuggest == 1) {
      int i = HECMW_inplex_get_number();
      fprintf(stderr, ", %d", i);
    }
    if (token == HECMW_INPLEX_DOUBLE && isSuggest == 1) {
      double a = HECMW_inplex_get_number();
      fprintf(stderr, ", %f", a);
    }

    if (token == ',') {
      id->id = 0;
      HECMW_inplex_unput_token();
    } else if (token == HECMW_INPLEX_INT) {
      id->id = HECMW_inplex_get_number();
    }

    if (isNode == 0) {
      id->next = NULL;
      if (head == NULL) {
        head = id;
      } else {
        prev->next = id;
      }
      prev = id;
      n++;
      isNode = 1;

      HECMW_assert(head);
      HECMW_assert(n > 0);
    }

    /* ',' or NL */
    token = HECMW_inplex_next_token();
    if (token != ',' && token != HECMW_INPLEX_NL) {
      set_err_token(token, msgno, "',' or NL required after node ID");
      goto error;
    }
    if (token == HECMW_INPLEX_NL) break;
  }

  node = HECMW_malloc(sizeof(*node) * n);
  if (node == NULL) {
    set_err(errno, "");
    goto error;
  }
  i = 0;
  for (p = head; p; p = q) {
    q         = p->next;
    node[i++] = p->id;
    HECMW_free(p);
  }
  head   = NULL;
  isNode = 0;

  *nnode      = n;
  *node_array = node;

  if (isSuggest == 1) {
    fprintf(stderr, "\n");
    isSuggest = 0;
  }

  return 0;
error:
  for (p = head; p; p = q) {
    q = p->next;
    HECMW_free(p);
  }
  HECMW_free(node);
  return -1;
}

static int read_boundary(void) {
  int token, state;
  int flag_boundary             = 0; /* flag for BOUNDARY */
  int isNodeInput               = 0;
  static int nbound             = 0;
  char nset[HECMW_NAME_LEN + 1] = "";
  enum { ST_FINISHED, ST_KEYWORD_LINE, ST_KEYWORD_LINE_PARAM, ST_DATA_LINE };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_boundary_keyword()) return -1;
      state         = ST_DATA_LINE;
      flag_boundary = 1;
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      ;
    } else if (state == ST_DATA_LINE) {
      int n = 0;
      int *node;

      HECMW_assert(flag_boundary);
      do {
        token = HECMW_inplex_next_token();
      } while (token == HECMW_INPLEX_NL);
      if (token == 0) break;
      if (HECMW_inplex_get_text()[0] == '*') {
        HECMW_inplex_unput_token();
        break;
      }
      HECMW_inplex_unput_token();
      if (read_boundary_data(&n, &node, HECMW_IO_INP_E2600)) return -1;

      if (n > 0) {
        if (!isNodeInput &&
            make_auto_ngrp_name("BND", nbound, HECMW_IO_INP_E2600, nset,
                                sizeof(nset)))
          return -1;
        isNodeInput = 1;

        /* add node to group */
        if (HECMW_io_add_ngrp(nset, n, node) < 0) return -1;
        HECMW_free(node);
      }

    } else {
      HECMW_assert(0);
    }
  }

  if (isNodeInput == 1) {
    if (!is_control_input) fprintf(stderr, "NGRP=BND%d\n", nbound);
    nbound++;
  }

  return 0;
}

/*----------------------------------------------------------------------------*/
static int read_cload_keyword(void) {
  int token;

  /* *CLOAD */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_CLOAD) {
    set_err_token(token, HECMW_IO_INP_E2700, "*CLOAD required");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token == ',') token = HECMW_inplex_skip_line();
  if (token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E2700,
                  "',' or NL required after *CLOAD");
    return -1;
  }
  if (!is_control_input) fprintf(stderr,
          "Auto-generated cards should be added in !CLOAD section of *.cnt "
          "file \n");
  return 0;
}

static int read_cload(void) {
  int token, state;
  int flag_cload                = 0; /* flag for CLOAD */
  int isCload                   = 0;
  static int ncload             = 0;
  char nset[HECMW_NAME_LEN + 1] = "";
  enum { ST_FINISHED, ST_KEYWORD_LINE, ST_KEYWORD_LINE_PARAM, ST_DATA_LINE };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_cload_keyword()) return -1;
      state      = ST_DATA_LINE;
      flag_cload = 1;
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      ;
    } else if (state == ST_DATA_LINE) {
      int n, *node;

      HECMW_assert(flag_cload);
      do {
        token = HECMW_inplex_next_token();
      } while (token == HECMW_INPLEX_NL);
      if (token == 0) break;
      if (HECMW_inplex_get_text()[0] == '*') {
        HECMW_inplex_unput_token();
        break;
      }
      HECMW_inplex_unput_token();
      if (read_boundary_data(&n, &node, HECMW_IO_INP_E2700)) return -1;

      /* add node to group */
      if (n != 0) {
        if (!isCload &&
            make_auto_ngrp_name("CLOAD", ncload, HECMW_IO_INP_E2700, nset,
                                sizeof(nset)))
          return -1;
        isCload = 1;

        if (HECMW_io_add_ngrp(nset, n, node) < 0) return -1;
        HECMW_free(node);
      }

    } else {
      HECMW_assert(0);
    }
  }

  if (isCload != 0) {
    if (!is_control_input) fprintf(stderr, "NGRP=CLOAD%d\n", ncload);
    ncload++;
  }

  return 0;
}

/*----------------------------------------------------------------------------*/
static int read_dload_keyword(void) {
  int token;

  /* *DLOAD */
  token = HECMW_inplex_next_token();
  if (token != HECMW_INPLEX_H_DLOAD) {
    set_err_token(token, HECMW_IO_INP_E2800, "*DLOAD required");
    return -1;
  }
  token = HECMW_inplex_next_token();
  if (token == ',') token = HECMW_inplex_skip_line();
  if (token != HECMW_INPLEX_NL) {
    set_err_token(token, HECMW_IO_INP_E2800,
                  "',' or NL required after *DLOAD");
    return -1;
  }
  if (!is_control_input) fprintf(stderr,
          "Auto-generated cards should be added in !DLOAD section of *.cnt "
          "file \n");
  return 0;
}

static int read_dload(void) {
  int token, state;
  int flag_dload                 = 0; /* flag for DLOAD */
  int isDload                    = 0;
  static int ndload              = 0;
  char elset[HECMW_NAME_LEN + 1] = "";
  enum { ST_FINISHED, ST_KEYWORD_LINE, ST_KEYWORD_LINE_PARAM, ST_DATA_LINE };

  state = ST_KEYWORD_LINE;
  while (state != ST_FINISHED) {
    if (state == ST_KEYWORD_LINE) {
      if (read_dload_keyword()) return -1;
      state      = ST_DATA_LINE;
      flag_dload = 1;
    } else if (state == ST_KEYWORD_LINE_PARAM) {
      ;
    } else if (state == ST_DATA_LINE) {
      int n, *elem;

      HECMW_assert(flag_dload);
      do {
        token = HECMW_inplex_next_token();
      } while (token == HECMW_INPLEX_NL);
      if (token == 0) break;
      if (HECMW_inplex_get_text()[0] == '*') {
        HECMW_inplex_unput_token();
        break;
      }
      HECMW_inplex_unput_token();
      if (read_boundary_data(&n, &elem, HECMW_IO_INP_E2800)) return -1;

      if (n != 0) {
        if (!isDload &&
            make_auto_egrp_name("DLOAD", ndload, HECMW_IO_INP_E2800, elset,
                                sizeof(elset)))
          return -1;
        isDload = 1;
        /* add node to group */
        if (HECMW_io_add_egrp(elset, n, elem) < 0) return -1;
        HECMW_free(elem);
      }

    } else {
      HECMW_assert(0);
    }
  }

  if (isDload != 0) {
    if (!is_control_input)
      fprintf(stderr, "NGRP=DLOAD%d is automatically generated\n", ndload);
    ndload++;
  }

  return 0;
}

/*------------------------------------------------------------------------------
  ReadFunc table
*/

typedef int (*ReadFunc)(void);

static struct read_func_table {
  int token;
  ReadFunc func;
} read_func_table[] = {
    {HECMW_INPLEX_H_AMPLITUDE, read_amplitude},
    {HECMW_INPLEX_H_BEAM_SECTION, read_beam_section},
    {HECMW_INPLEX_H_BOUNDARY, read_boundary},
    {HECMW_INPLEX_H_CONDUCTIVITY, read_conductivity},
    {HECMW_INPLEX_H_CONTACT_PAIR, read_contact_pair},
    {HECMW_INPLEX_H_CLOAD, read_cload},
    {HECMW_INPLEX_H_DASHPOT, read_spring},
    {HECMW_INPLEX_H_DLOAD, read_dload},
    {HECMW_INPLEX_H_DENSITY, read_density},
    {HECMW_INPLEX_H_ELASTIC, read_elastic},
    {HECMW_INPLEX_H_ELEMENT, read_element},
    {HECMW_INPLEX_H_ELSET, read_elset},
    {HECMW_INPLEX_H_EQUATION, read_equation},
    {HECMW_INPLEX_H_HEADING, read_heading},
    {HECMW_INPLEX_H_INCLUDE, read_include},
    {HECMW_INPLEX_H_INITIAL, read_initial},
    {HECMW_INPLEX_H_MATERIAL, read_material},
    {HECMW_INPLEX_H_NODE, read_node},
    {HECMW_INPLEX_H_NSET, read_nset},
    {HECMW_INPLEX_H_SHELL_SECTION, read_shell_section},
    {HECMW_INPLEX_H_SOLID_SECTION, read_solid_section},
    {HECMW_INPLEX_H_SPECIFIC_HEAT, read_specific_heat},
    {HECMW_INPLEX_H_SPRING, read_spring},
    {HECMW_INPLEX_H_SURFACE, read_surface},
    {HECMW_INPLEX_H_TIE, read_tie},
};

#define N_READ_FUNC (sizeof(read_func_table) / sizeof(read_func_table[0]))

/* static int (* get_read_func(int token))(void) */
static ReadFunc get_read_func(int token) {
  int i;

  for (i = 0; i < N_READ_FUNC; i++) {
    if (token == read_func_table[i].token) {
      return read_func_table[i].func;
    }
  }
  return NULL;
}

static int parse(void) {
  int token, head;
  ReadFunc func;

  while ((token = HECMW_inplex_next_token())) {
    if (token == HECMW_INPLEX_NL) continue;
    head = token;
    func = get_read_func(token);
    /* the springs of an analysis with a cnt file are given in it */
    if (func == read_spring && !is_control_input) func = NULL;
    if (token == HECMW_INPLEX_H_HEAT_TRANSFER && is_control_input)
      is_heat_transfer = 1;
    if (func == NULL) {
      char *p = HECMW_inplex_get_text();
      if (p[0] != '*') {
        set_err(HECMW_IO_INP_E0098, "");
        return -1;
      }
      /* skip unsupported keyword */
      if (p[1] == '\0') {
        token = HECMW_inplex_next_token();
        p     = token ? HECMW_inplex_get_text() : "";
        if (!is_control_input)
          HECMW_print_msg(HECMW_LOG_WARN, HECMW_IO_INP_W0099, "*%s", p);
        if (!token) break;
      } else {
        if (!is_control_input)
          HECMW_print_msg(HECMW_LOG_WARN, HECMW_IO_INP_W0099, "%s", p);
      }
      if (!skip_to_next_keyword()) break;
      continue;
    }
    if (is_material_keyword(token) && !is_material_zone()) {
      set_err(HECMW_IO_INP_E0096, "keyword: %s", HECMW_inplex_get_text());
      return -1;
    }
    if (!is_material_keyword(token) && is_material_zone()) {
      if (end_material()) return -1;
    }
    HECMW_inplex_unput_token(); /* unput *XXXX */
    if ((*func)()) return -1;
    if (head == HECMW_INPLEX_H_MATERIAL) {
      set_material_zone(1);
    }
  }
  if (is_material_zone()) {
    if (end_material()) return -1;
  }
  return 0;
}

/*----------------------------------------------------------------------------*/

static int post_inp(void) {
  int rtc;

  rtc = set_solid_sect_secopt();
  free_solid_sect_data();
  n_split_egrp = 0;
  if (rtc == 0) rtc = set_node_surf_data();
  if (rtc == 0) rtc = set_contact_pair_data();
  free_contact_pair_data();
  free_plane_surf_data();
  free_node_surf_data();
  if (rtc == 0) rtc = regist_analysis_mat();
  if (rtc == 0) rtc = set_spring_data();
  free_spring_data();
  if (rtc == 0) rtc = regist_referred_materials();
  free_mat_names(&sect_mat);

  if (elem_type) {
    HECMW_map_int_finalize(elem_type);
    HECMW_free(elem_type);
    elem_type = NULL;
  }
  return rtc;
}

/* read only. Not make hecmwST_local_mesh */
int HECMW_read_inp_mesh(const char *filename) {
  FILE *fp;
  size_t i;

  is_control_input = 0;
  is_heat_transfer = 0;
  HECMW_log(HECMW_LOG_DEBUG, "Start to read INP mesh");

  if (filename == NULL) {
    set_err_noloc(HECMW_IO_E0001,
                  "Not specified filename for INP mesh input routine");
    return -1;
  }
  HECMW_log(HECMW_LOG_DEBUG, "INP mesh file is '%s'", filename);

  if (strlen(filename) > HECMW_FILENAME_LEN) {
    set_err_noloc(HECMW_IO_E0002, "");
    return -1;
  }

  snprintf(grid_filename, sizeof(grid_filename), "%s", filename);
  is_control_input = HECMW_ctrl_is_control_file(filename);
  for (i = 0; i < N_OTHER_FORMULATION; i++) other_formulation[i].warned = 0;
  HECMW_io_set_gridfile(grid_filename);

  if ((fp = fopen(filename, "r")) == NULL) {
    set_err_noloc(HECMW_IO_INP_E0001, "File: %s, %s", filename,
                  strerror(errno));
    return -1;
  }

  if (HECMW_inplex_set_input(fp)) return -1;

  HECMW_log(HECMW_LOG_DEBUG, "Parsing...");
  if (parse()) {
    return -1;
  }

  if (fclose(fp)) {
    set_err_noloc(HECMW_IO_INP_E0002, "File: %s, %s", filename,
                  strerror(errno));
    return -1;
  }

  if (post_inp()) {
    return -1;
  }

  snprintf(grid_filename, sizeof(grid_filename), "Unknown");

  return 0;
}

struct hecmwST_local_mesh *HECMW_get_inp_mesh(const char *filename) {
  struct hecmwST_local_mesh *local_mesh;

  if (HECMW_io_init()) return NULL;
  if (HECMW_io_pre_process()) return NULL;
  if (HECMW_read_inp_mesh(filename)) return NULL;
  if (HECMW_io_post_process()) return NULL;
  local_mesh = HECMW_io_make_local_mesh();
  if (local_mesh == NULL) return NULL;
  if (HECMW_io_finalize()) return NULL;

  snprintf(grid_filename, sizeof(grid_filename), "Unknown");

  return local_mesh;
}
