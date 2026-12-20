/*****************************************************************************
 * Copyright (c) 2026 FrontISTR Commons
 * This software is released under the MIT License, see LICENSE.txt
 *****************************************************************************/

#include <stdlib.h>
#include "hecmw_malloc.h"
#ifdef HECMW_WITH_METIS
#include "metis.h"
#endif

/*
 * Nested dissection ordering of the graph (1-based xadj, adj0) by METIS_NodeND.
 * Returns 0 on success, otherwise the error code of METIS.
 */
int HECMW_ordering_metis_NodeND(int neqns, const int *xadj, const int *adj0,
                                int *perm, int *invp) {
#ifdef HECMW_WITH_METIS
  idx_t nvtxs = (idx_t)neqns;
  idx_t nadj  = (idx_t)xadj[neqns] - 1;
  idx_t options[METIS_NOPTIONS];
  idx_t *xadj_c, *adj_c, *vwght, *perm_c, *invp_c;
  idx_t i;
  int rcode;

  xadj_c = (idx_t *)HECMW_malloc(sizeof(idx_t) * (nvtxs + 1));
  adj_c  = (idx_t *)HECMW_malloc(sizeof(idx_t) * (nadj + 1));
  vwght  = (idx_t *)HECMW_malloc(sizeof(idx_t) * nvtxs);
  perm_c = (idx_t *)HECMW_malloc(sizeof(idx_t) * nvtxs);
  invp_c = (idx_t *)HECMW_malloc(sizeof(idx_t) * nvtxs);
  if (xadj_c == NULL || adj_c == NULL || vwght == NULL || perm_c == NULL ||
      invp_c == NULL) {
    rcode = METIS_ERROR_MEMORY;
    goto finalize;
  }

  /* the index of METIS_OPTION_NUMBERING differs between METIS 5 releases;
   * pass the graph in the default 0-based numbering */
  for (i = 0; i <= nvtxs; i++) xadj_c[i] = (idx_t)xadj[i] - 1;
  for (i = 0; i < nadj; i++) adj_c[i] = (idx_t)adj0[i] - 1;
  for (i = 0; i < nvtxs; i++) vwght[i] = 1;

  METIS_SetDefaultOptions(options);

  rcode = METIS_NodeND(&nvtxs, xadj_c, adj_c, vwght, options, perm_c, invp_c);
  if (rcode != METIS_OK) goto finalize;

  for (i = 0; i < nvtxs; i++) {
    perm[i] = (int)perm_c[i] + 1;
    invp[i] = (int)invp_c[i] + 1;
  }
  rcode = 0;

finalize:
  HECMW_free(xadj_c);
  HECMW_free(adj_c);
  HECMW_free(vwght);
  HECMW_free(perm_c);
  HECMW_free(invp_c);
  return rcode;
#else
  (void)neqns; (void)xadj; (void)adj0; (void)perm; (void)invp;
  return -1;
#endif
}
