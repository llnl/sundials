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
 * Private utilities shared by the package-level sparse difference
 * quotient Jacobian approximations (ARKODE, CVODE(S), IDA(S), and
 * KINSOL). These routines operate only on the sparsity pattern of a
 * compressed-sparse-column (CSC) matrix; forming the difference
 * quotients themselves remains package specific.
 * -----------------------------------------------------------------*/

#ifndef SUNDIALS_SPARSE_DQ_H
#define SUNDIALS_SPARSE_DQ_H

#include <sundials/sundials_errors.h>
#include <sundials/sundials_types.h>

#ifdef __cplusplus /* wrapper to enable C++ usage */
extern "C" {
#endif

/* -----------------------------------------------------------------
 * sunSparseCheckCSCPattern
 *
 * Checks that (colptrs, rowvals) describe a valid CSC sparsity pattern
 * for an M x N matrix with storage for nnz nonzeros: colptrs[0] == 0,
 * colptrs is nondecreasing, colptrs[N] <= nnz, and every row index
 * lies in [0, M).
 *
 * Returns SUN_SUCCESS for a valid pattern, SUN_ERR_ARG_CORRUPT if an
 * array is NULL, and SUN_ERR_ARG_OUTOFRANGE for an invalid pattern.
 * -----------------------------------------------------------------*/
SUNDIALS_EXPORT
SUNErrCode sunSparseCheckCSCPattern(sunindextype M, sunindextype N,
                                    sunindextype nnz, const sunindextype* colptrs,
                                    const sunindextype* rowvals);

/* -----------------------------------------------------------------
 * sunSparseDQColumnGroups
 *
 * Partitions the structurally nonempty columns of an M x N CSC
 * sparsity pattern into "structurally orthogonal" groups using the
 * greedy Curtis-Powell-Reid algorithm: no two columns in a group have
 * a nonzero in the same row, so all columns of a group may be
 * perturbed together in a single function evaluation.
 *
 * The pattern must already be valid (see sunSparseCheckCSCPattern).
 *
 * On success, the partition is returned in a CSR-like layout:
 *   *ngroups     number of groups
 *   *groupptr    array of length (*ngroups + 1); the columns of group g
 *                are (*groupcols)[(*groupptr)[g] .. (*groupptr)[g+1]-1]
 *   *groupcols   column indices, ascending within each group
 * Structurally empty columns belong to no group and do not appear in
 * *groupcols. Both arrays are owned by the caller and must be released
 * with sunSparseDQFreeColumnGroups.
 *
 * Returns SUN_SUCCESS, SUN_ERR_ARG_CORRUPT if a pointer argument is
 * NULL, SUN_ERR_ARG_OUTOFRANGE if M or N is negative, or
 * SUN_ERR_MALLOC_FAIL. On failure, *ngroups is 0 and both output
 * arrays are NULL.
 * -----------------------------------------------------------------*/
SUNDIALS_EXPORT
SUNErrCode sunSparseDQColumnGroups(sunindextype M, sunindextype N,
                                   const sunindextype* colptrs,
                                   const sunindextype* rowvals,
                                   sunindextype* ngroups, sunindextype** groupptr,
                                   sunindextype** groupcols);

/* -----------------------------------------------------------------
 * sunSparseDQFreeColumnGroups
 *
 * Frees the arrays returned by sunSparseDQColumnGroups and sets both
 * pointers to NULL. Either pointer may already be NULL.
 * -----------------------------------------------------------------*/
SUNDIALS_EXPORT
void sunSparseDQFreeColumnGroups(sunindextype** groupptr,
                                 sunindextype** groupcols);

#ifdef __cplusplus
}
#endif

#endif
