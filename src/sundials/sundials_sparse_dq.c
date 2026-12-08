/* -----------------------------------------------------------------
 * Programmer(s): Daniel R. Reynolds @ UMBC
 * -----------------------------------------------------------------
 * SUNDIALS Copyright Start
 * Copyright (c) 2025-2026, Lawrence Livermore National Security,
 * University of Maryland Baltimore County, and the SUNDIALS contributors.
 * Copyright (c) 2013-2025, Lawrence Livermore National Security
 * and Southern Methodist University.
 * Copyright (c) 2002-2013, Lawrence Livermore National Security.
 * All rights reserved.
 *
 * See the top-level LICENSE and NOTICE files for details.
 *
 * SPDX-License-Identifier: BSD-3-Clause
 * SUNDIALS Copyright End
 * -----------------------------------------------------------------
 * Implementation of the private utilities shared by the package-level
 * sparse difference quotient Jacobian approximations.
 * -----------------------------------------------------------------*/

#include <stdlib.h>

#include <sundials/sundials_math.h>

#include "sundials_sparse_dq.h"

SUNErrCode sunSparseCheckCSCPattern(sunindextype M, sunindextype N,
                                    sunindextype nnz, const sunindextype* colptrs,
                                    const sunindextype* rowvals)
{
  sunindextype j, k;

  if (colptrs == NULL || rowvals == NULL) { return SUN_ERR_ARG_CORRUPT; }
  if (M < 0 || N < 0) { return SUN_ERR_ARG_OUTOFRANGE; }
  if ((colptrs[0] != 0) || (colptrs[N] > nnz))
  {
    return SUN_ERR_ARG_OUTOFRANGE;
  }

  for (j = 0; j < N; j++)
  {
    if (colptrs[j] > colptrs[j + 1]) { return SUN_ERR_ARG_OUTOFRANGE; }
    for (k = colptrs[j]; k < colptrs[j + 1]; k++)
    {
      if (rowvals[k] < 0 || rowvals[k] >= M) { return SUN_ERR_ARG_OUTOFRANGE; }
    }
  }

  return SUN_SUCCESS;
}

SUNErrCode sunSparseDQColumnGroups(sunindextype M, sunindextype N,
                                   const sunindextype* colptrs,
                                   const sunindextype* rowvals,
                                   sunindextype* ngroups, sunindextype** groupptr,
                                   sunindextype** groupcols)
{
  sunbooleantype conflict;
  sunindextype *groups, *rowmarks, *ptr, *cols;
  sunindextype g, groupsize, i, j, k, ng, nnonempty;

  if (ngroups == NULL || groupptr == NULL || groupcols == NULL)
  {
    return SUN_ERR_ARG_CORRUPT;
  }
  *ngroups   = 0;
  *groupptr  = NULL;
  *groupcols = NULL;

  if (colptrs == NULL || rowvals == NULL) { return SUN_ERR_ARG_CORRUPT; }
  if (M < 0 || N < 0) { return SUN_ERR_ARG_OUTOFRANGE; }

  /* Scratch space for the coloring. Allocations are padded to at least one
     entry so that an empty matrix is not misreported as an allocation
     failure (malloc(0) may legitimately return NULL). */
  groups = (sunindextype*)malloc(SUNMAX(N, 1) * sizeof(sunindextype));
  if (groups == NULL) { return SUN_ERR_MALLOC_FAIL; }

  rowmarks = (sunindextype*)malloc(SUNMAX(M, 1) * sizeof(sunindextype));
  if (rowmarks == NULL)
  {
    free(groups);
    return SUN_ERR_MALLOC_FAIL;
  }

  /* Initialize the coloring state:
       groups[j] == -1  column j is nonempty and not yet assigned
       groups[j] == -2  column j is structurally empty; it is never
                        perturbed and never joins a group
       groups[j] >=  0  index of the group that column j belongs to
     rowmarks[i] records the most recent group to claim row i, and starts
     at -1 so that it cannot spuriously match group 0. */
  nnonempty = 0;
  for (j = 0; j < N; j++)
  {
    if (colptrs[j] < colptrs[j + 1])
    {
      groups[j] = -1;
      nnonempty++;
    }
    else { groups[j] = -2; }
  }
  for (i = 0; i < M; i++) { rowmarks[i] = -1; }

  /* Greedily partition the columns into structurally orthogonal groups
     (the Curtis-Powell-Reid algorithm). Each pass builds one group by
     sweeping the columns in their natural order, adding any still-unassigned
     column that does not collide with a column already placed in this group.

     The collision test reuses a single M-length array instead of a fresh
     marker array per group: groups are numbered consecutively from zero
     and rowmarks[i] is only ever overwritten with the current group index,
     so "rowmarks[rowvals[k]] == ng" holds exactly when row rowvals[k] was
     already claimed by a column in THIS group. Marks left behind by earlier
     groups compare unequal and are ignored, so no clearing pass is needed
     between groups.

     Sweeping in natural column order is simple but not optimal; first
     ordering the columns by decreasing nonzero count (the "largest-first"
     ordering) typically yields fewer groups. Note also that each pass
     rescans all N columns, so construction costs O(ngroups*(N + nnz)). */
  ng = 0;
  for (;;)
  {
    groupsize = 0;
    for (j = 0; j < N; j++)
    {
      if (groups[j] != -1) { continue; }

      conflict = SUNFALSE;
      for (k = colptrs[j]; k < colptrs[j + 1]; k++)
      {
        if (rowmarks[rowvals[k]] == ng)
        {
          conflict = SUNTRUE;
          break;
        }
      }
      if (conflict) { continue; }

      groups[j] = ng;
      groupsize++;
      for (k = colptrs[j]; k < colptrs[j + 1]; k++)
      {
        rowmarks[rowvals[k]] = ng;
      }
    }

    /* A pass that places no column means every nonempty column has been
       assigned, so the partition is complete. */
    if (groupsize == 0) { break; }
    ng++;
  }

  /* The row marks are scratch space for the coloring only. */
  free(rowmarks);

  /* Convert the column-to-group map into per-group column lists so that
     callers can visit each group's members directly, rather than scanning
     all N columns once per group. */
  ptr = (sunindextype*)malloc((ng + 1) * sizeof(sunindextype));
  if (ptr == NULL)
  {
    free(groups);
    return SUN_ERR_MALLOC_FAIL;
  }

  cols = (sunindextype*)malloc(SUNMAX(nnonempty, 1) * sizeof(sunindextype));
  if (cols == NULL)
  {
    free(ptr);
    free(groups);
    return SUN_ERR_MALLOC_FAIL;
  }

  /* Counting sort by group: count the members of each group into
     ptr[g + 1], then take a prefix sum so that ptr[g] is the start of
     group g. */
  for (g = 0; g <= ng; g++) { ptr[g] = 0; }
  for (j = 0; j < N; j++)
  {
    if (groups[j] >= 0) { ptr[groups[j] + 1]++; }
  }
  for (g = 0; g < ng; g++) { ptr[g + 1] += ptr[g]; }

  /* Scatter the columns in ascending order, using ptr[g] as the insertion
     cursor for group g. Afterwards each ptr[g] has advanced to the start of
     group g + 1, so shifting the array up by one entry restores the group
     starts. */
  for (j = 0; j < N; j++)
  {
    if (groups[j] >= 0) { cols[ptr[groups[j]]++] = j; }
  }
  for (g = ng; g > 0; g--) { ptr[g] = ptr[g - 1]; }
  ptr[0] = 0;

  free(groups);

  *ngroups   = ng;
  *groupptr  = ptr;
  *groupcols = cols;

  return SUN_SUCCESS;
}

void sunSparseDQFreeColumnGroups(sunindextype** groupptr, sunindextype** groupcols)
{
  if (groupptr != NULL)
  {
    free(*groupptr);
    *groupptr = NULL;
  }
  if (groupcols != NULL)
  {
    free(*groupcols);
    *groupcols = NULL;
  }
}
