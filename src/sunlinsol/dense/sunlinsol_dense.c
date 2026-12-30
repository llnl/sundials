/* -----------------------------------------------------------------
 * Programmer(s): Daniel Reynolds, Ashley Crawford @ UMBC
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
 * This is the implementation file for the dense implementation of
 * the SUNLINSOL package.
 * -----------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>

#include <sundials/priv/sundials_errors_impl.h>
#include <sundials/sundials_errors.h>
#include <sundials/sundials_math.h>
#include <sunlinsol/sunlinsol_dense_deprecated.h>

#include "sundials_logger_impl.h"
#include "sundials_macros.h"

#define ZERO SUN_RCONST(0.0)
#define ONE  SUN_RCONST(1.0)

/* Portable restrict qualifier for disjoint micro-kernel pointers */
#if defined(__STDC_VERSION__) && (__STDC_VERSION__ >= 199901L)
#define SUN_DENSE_RESTRICT restrict
#elif defined(_MSC_VER)
#define SUN_DENSE_RESTRICT __restrict
#else
#define SUN_DENSE_RESTRICT
#endif

/* Blocking parameters for panel-blocked dense LU factorization */
#define SUN_DENSE_BLOCK_THRESHOLD 96
#define SUN_DENSE_NB              32
#define SUN_DENSE_MB              64
#define SUN_DENSE_MR              8

/*
 * -----------------------------------------------------------------
 * Dense solver structure accessibility macros:
 * -----------------------------------------------------------------
 */

#define DENSE_CONTENT(S) ((SUNLinearSolverContent_Dense)(S->content))
#define PIVOTS(S)        (DENSE_CONTENT(S)->pivots)
#define LASTFLAG(S)      (DENSE_CONTENT(S)->last_flag)

/*
 * ----------------------------------------------------------------------------
 * Un-exported implementation specific routines
 * ----------------------------------------------------------------------------
 */

static SUNErrCode sunLinSolFree_Dense(SUNLinearSolver S);

static SUNLinearSolver_ID sunLinSolGetID_Dense(SUNLinearSolver S);

static SUNLinearSolver_Type sunLinSolGetType_Dense(SUNLinearSolver S);

static SUNErrCode sunLinSolInitialize_Dense(SUNLinearSolver S);

static sunindextype sunLinSolLastFlag_Dense(SUNLinearSolver S);

static int sunLinSolSetup_Dense(SUNLinearSolver S, SUNMatrix A);

static int sunLinSolSolve_Dense(SUNLinearSolver S, SUNMatrix A, N_Vector x,
                                N_Vector b, sunrealtype tol);

static void sunDenseUpdateMicro8x4(sunindextype nb,
                                   const sunrealtype* SUN_DENSE_RESTRICT lp,
                                   const sunrealtype* SUN_DENSE_RESTRICT u0,
                                   const sunrealtype* SUN_DENSE_RESTRICT u1,
                                   const sunrealtype* SUN_DENSE_RESTRICT u2,
                                   const sunrealtype* SUN_DENSE_RESTRICT u3,
                                   sunrealtype* SUN_DENSE_RESTRICT c0,
                                   sunrealtype* SUN_DENSE_RESTRICT c1,
                                   sunrealtype* SUN_DENSE_RESTRICT c2,
                                   sunrealtype* SUN_DENSE_RESTRICT c3);

static sunindextype sunDenseBlockedGETRF(sunrealtype** a, sunindextype n,
                                         sunindextype* p);

/* ----------------------------------------------------------------------------
 * Register-blocked 8x4 rank-nb update kernel:
 *   c_col[0..7] -= sum_{k=0}^{nb-1} u_col[k] * lp[k*8 + 0..7]
 * The caller checks that all four columns have nonzero coefficients.
 * Evaluates k in ascending order to match SUNDlsMat_denseGETRF's update order.
 */
static void sunDenseUpdateMicro8x4(sunindextype nb,
                                   const sunrealtype* SUN_DENSE_RESTRICT lp,
                                   const sunrealtype* SUN_DENSE_RESTRICT u0,
                                   const sunrealtype* SUN_DENSE_RESTRICT u1,
                                   const sunrealtype* SUN_DENSE_RESTRICT u2,
                                   const sunrealtype* SUN_DENSE_RESTRICT u3,
                                   sunrealtype* SUN_DENSE_RESTRICT c0,
                                   sunrealtype* SUN_DENSE_RESTRICT c1,
                                   sunrealtype* SUN_DENSE_RESTRICT c2,
                                   sunrealtype* SUN_DENSE_RESTRICT c3)
{
  sunrealtype a0[SUN_DENSE_MR], a1[SUN_DENSE_MR];
  sunrealtype a2[SUN_DENSE_MR], a3[SUN_DENSE_MR];
  sunindextype k;
  int m;

  for (m = 0; m < SUN_DENSE_MR; m++)
  {
    a0[m] = c0[m];
    a1[m] = c1[m];
    a2[m] = c2[m];
    a3[m] = c3[m];
  }

  for (k = 0; k < nb; k++)
  {
    sunrealtype v0 = u0[k];
    sunrealtype v1 = u1[k];
    sunrealtype v2 = u2[k];
    sunrealtype v3 = u3[k];

    for (m = 0; m < SUN_DENSE_MR; m++) { a0[m] -= v0 * lp[m]; }
    for (m = 0; m < SUN_DENSE_MR; m++) { a1[m] -= v1 * lp[m]; }
    for (m = 0; m < SUN_DENSE_MR; m++) { a2[m] -= v2 * lp[m]; }
    for (m = 0; m < SUN_DENSE_MR; m++) { a3[m] -= v3 * lp[m]; }
    lp += SUN_DENSE_MR;
  }

  for (m = 0; m < SUN_DENSE_MR; m++)
  {
    c0[m] = a0[m];
    c1[m] = a1[m];
    c2[m] = a2[m];
    c3[m] = a3[m];
  }
}

/* ----------------------------------------------------------------------------
 * Panel-blocked right-looking LU factorization with partial pivoting for an
 * n-by-n column-major dense matrix stored in column pointers a[0..n-1].
 */
static sunindextype sunDenseBlockedGETRF(sunrealtype** a, sunindextype n,
                                         sunindextype* p)
{
  sunrealtype Lbuf[SUN_DENSE_NB * SUN_DENSE_MB];
  sunindextype jb, nb, k, i, j, l, ib, iend;

  for (jb = 0; jb < n; jb += SUN_DENSE_NB)
  {
    nb = (jb + SUN_DENSE_NB < n) ? SUN_DENSE_NB : (n - jb);

    /* 1. Factor panel columns [jb, jb + nb) with partial pivoting */
    for (k = jb; k < jb + nb; k++)
    {
      sunrealtype* col_k = a[k];
      sunrealtype maxval = SUNRabs(col_k[k]);
      sunrealtype mult;

      l = k;
      for (i = k + 1; i < n; i++)
      {
        sunrealtype val = SUNRabs(col_k[i]);
        if (val > maxval)
        {
          maxval = val;
          l      = i;
        }
      }
      p[k] = l;

      /* check for zero pivot element */
      if (col_k[l] == ZERO) { return (k + 1); }

      /* swap rows k and l within the current panel */
      if (l != k)
      {
        for (j = jb; j < jb + nb; j++)
        {
          sunrealtype temp = a[j][l];
          a[j][l]          = a[j][k];
          a[j][k]          = temp;
        }
      }

      /* scale multipliers below diagonal in column k */
      mult = ONE / col_k[k];
      for (i = k + 1; i < n; i++) { col_k[i] *= mult; }

      /* update remaining columns within the current panel */
      for (j = k + 1; j < jb + nb; j++)
      {
        sunrealtype* col_j = a[j];
        sunrealtype a_kj   = col_j[k];
        if (a_kj != ZERO)
        {
          for (i = k + 1; i < n; i++) { col_j[i] -= a_kj * col_k[i]; }
        }
      }
    }

    /* 2. Apply panel row swaps column-by-column to left columns [0, jb) */
    for (j = 0; j < jb; j++)
    {
      sunrealtype* col_j = a[j];
      for (k = jb; k < jb + nb; k++)
      {
        l = p[k];
        if (l != k)
        {
          sunrealtype temp = col_j[l];
          col_j[l]         = col_j[k];
          col_j[k]         = temp;
        }
      }
    }

    if (jb + nb >= n) { break; }

    /* 3. Apply panel row swaps and solve L11 * U12 = A12 for trailing cols */
    for (j = jb + nb; j < n; j++)
    {
      sunrealtype* col_j = a[j];
      for (k = jb; k < jb + nb; k++)
      {
        l = p[k];
        if (l != k)
        {
          sunrealtype temp = col_j[l];
          col_j[l]         = col_j[k];
          col_j[k]         = temp;
        }
      }
      for (k = jb; k < jb + nb - 1; k++)
      {
        sunrealtype a_kj = col_j[k];
        if (a_kj != ZERO)
        {
          const sunrealtype* col_k = a[k];
          for (i = k + 1; i < jb + nb; i++) { col_j[i] -= a_kj * col_k[i]; }
        }
      }
    }

    /* 4. Update trailing submatrix A22 -= L21 * U12 using packed L tiles */
    for (ib = jb + nb; ib < n; ib += SUN_DENSE_MB)
    {
      sunindextype mlen, mvec, ii, kk;

      iend = (ib + SUN_DENSE_MB < n) ? (ib + SUN_DENSE_MB) : n;
      mlen = iend - ib;
      mvec = mlen & ~((sunindextype)(SUN_DENSE_MR - 1));

      /* Pack L21[ib:ib+mvec, jb:jb+nb] into contiguous MR-row micro-panels */
      for (ii = 0; ii < mvec; ii += SUN_DENSE_MR)
      {
        sunrealtype* dst = Lbuf + ii * nb;
        for (kk = 0; kk < nb; kk++)
        {
          const sunrealtype* src = a[jb + kk] + ib + ii;
          int m;
          for (m = 0; m < SUN_DENSE_MR; m++) { dst[m] = src[m]; }
          dst += SUN_DENSE_MR;
        }
      }

      for (j = jb + nb; j < n; j += 4)
      {
        sunindextype jj, first_row = ib;
        sunindextype jend = (j + 4 < n) ? j + 4 : n;

        if (jend - j == 4 && mvec > 0)
        {
          const sunrealtype* u0 = a[j] + jb;
          const sunrealtype* u1 = a[j + 1] + jb;
          const sunrealtype* u2 = a[j + 2] + jb;
          const sunrealtype* u3 = a[j + 3] + jb;

          /* Check once per tile so the micro-kernel can run without
             branches. A zero times an infinite or NaN multiplier would
             change an entry that SUNDlsMat_denseGETRF leaves alone. */
          for (kk = 0; kk < nb; kk++)
          {
            if (u0[kk] == ZERO || u1[kk] == ZERO || u2[kk] == ZERO ||
                u3[kk] == ZERO)
            {
              break;
            }
          }
          if (kk == nb)
          {
            for (ii = 0; ii < mvec; ii += SUN_DENSE_MR)
            {
              sunDenseUpdateMicro8x4(nb, Lbuf + ii * nb, u0, u1, u2, u3,
                                     a[j] + ib + ii, a[j + 1] + ib + ii,
                                     a[j + 2] + ib + ii, a[j + 3] + ib + ii);
            }
            first_row += mvec;
          }
        }

        /* Handle tiles with zeros, leftover rows and partial column groups. */
        if (first_row == iend) { continue; }
        for (jj = j; jj < jend; jj++)
        {
          sunrealtype* col_j = a[jj];
          for (k = jb; k < jb + nb; k++)
          {
            sunrealtype a_kj = col_j[k];
            if (a_kj != ZERO)
            {
              const sunrealtype* col_k = a[k];
              for (i = first_row; i < iend; i++)
              {
                col_j[i] -= a_kj * col_k[i];
              }
            }
          }
        }
      }
    }
  }

  return 0;
}

/*
 * -----------------------------------------------------------------
 * exported functions
 * -----------------------------------------------------------------
 */

/* ----------------------------------------------------------------------------
 * Function to create a new dense linear solver
 */

SUNLinearSolver SUNLinSol_Dense(SUNDIALS_MAYBE_UNUSED N_Vector y, SUNMatrix A,
                                SUNContext sunctx)
{
  SUNFunctionBegin(sunctx);
  SUNLinearSolver S;
  SUNLinearSolverContent_Dense content;
  sunindextype MatrixRows;

  SUNAssertNull(SUNMatGetID(A) == SUNMATRIX_DENSE, SUN_ERR_ARG_WRONGTYPE);
  SUNAssertNull(SUNDenseMatrix_Rows(A) == SUNDenseMatrix_Columns(A),
                SUN_ERR_ARG_DIMSMISMATCH);
  SUNAssertNull(y->ops->nvgetarraypointer, SUN_ERR_ARG_INCOMPATIBLE);

  MatrixRows = SUNDenseMatrix_Rows(A);
  SUNAssertNull(MatrixRows == N_VGetLength(y), SUN_ERR_ARG_DIMSMISMATCH);

  /* Create an empty linear solver */
  S = NULL;
  S = SUNLinSolNewEmpty(sunctx);
  SUNCheckLastErrNull();

  /* Attach operations */
  S->ops->gettype    = sunLinSolGetType_Dense;
  S->ops->getid      = sunLinSolGetID_Dense;
  S->ops->initialize = sunLinSolInitialize_Dense;
  S->ops->setup      = sunLinSolSetup_Dense;
  S->ops->solve      = sunLinSolSolve_Dense;
  S->ops->lastflag   = sunLinSolLastFlag_Dense;
  S->ops->free       = sunLinSolFree_Dense;

  /* Create content */
  content = NULL;
  content = (SUNLinearSolverContent_Dense)malloc(sizeof *content);
  SUNAssertNull(content, SUN_ERR_MALLOC_FAIL);

  /* Attach content */
  S->content = content;

  /* Fill content */
  content->N         = MatrixRows;
  content->last_flag = 0;
  content->pivots    = NULL;

  /* Allocate content */
  content->pivots = (sunindextype*)malloc(MatrixRows * sizeof(sunindextype));
  SUNAssertNull(content->pivots, SUN_ERR_MALLOC_FAIL);

  return (S);
}

/*
 * -----------------------------------------------------------------
 * implementation of linear solver operations
 * -----------------------------------------------------------------
 */

SUNLinearSolver_Type sunLinSolGetType_Dense(SUNDIALS_MAYBE_UNUSED SUNLinearSolver S)
{
  return (SUNLINEARSOLVER_DIRECT);
}

SUNLinearSolver_ID sunLinSolGetID_Dense(SUNDIALS_MAYBE_UNUSED SUNLinearSolver S)
{
  return (SUNLINEARSOLVER_DENSE);
}

SUNErrCode sunLinSolInitialize_Dense(SUNLinearSolver S)
{
  /* all solver-specific memory has already been allocated */
  LASTFLAG(S) = SUN_SUCCESS;
  return SUN_SUCCESS;
}

int sunLinSolSetup_Dense(SUNLinearSolver S, SUNMatrix A)
{
  SUNFunctionBegin(S->sunctx);
  sunrealtype** A_cols;
  sunindextype* pivots;

  SUNAssert(A, SUN_ERR_ARG_CORRUPT);
  SUNAssert(SUNMatGetID(A) == SUNMATRIX_DENSE, SUN_ERR_ARG_WRONGTYPE);

  /* access data pointers (return with failure on NULL) */
  A_cols = NULL;
  pivots = NULL;
  A_cols = SUNDenseMatrix_Cols(A);
  pivots = PIVOTS(S);
  SUNAssert(pivots, SUN_ERR_ARG_CORRUPT);
  SUNAssert(A_cols, SUN_ERR_ARG_CORRUPT);

  /* perform LU factorization of input matrix */
  {
    sunindextype m = SUNDenseMatrix_Rows(A);
    sunindextype n = SUNDenseMatrix_Columns(A);
    if (m == n && n >= SUN_DENSE_BLOCK_THRESHOLD)
    {
      LASTFLAG(S) = sunDenseBlockedGETRF(A_cols, n, pivots);
    }
    else { LASTFLAG(S) = SUNDlsMat_denseGETRF(A_cols, m, n, pivots); }
  }

  /* store error flag (if nonzero, this row encountered zero-valued pivot) */
  if (LASTFLAG(S) > 0) { return (SUNLS_LUFACT_FAIL); }
  return SUN_SUCCESS;
}

int sunLinSolSolve_Dense(SUNLinearSolver S, SUNMatrix A, N_Vector x, N_Vector b,
                         SUNDIALS_MAYBE_UNUSED sunrealtype tol)
{
  SUNFunctionBegin(S->sunctx);
  sunrealtype **A_cols, *xdata;
  sunindextype* pivots;

  /* copy b into x */
  N_VScale(ONE, b, x);
  SUNCheckLastErr();

  /* access data pointers (return with failure on NULL) */
  A_cols = NULL;
  xdata  = NULL;
  pivots = NULL;
  A_cols = SUNDenseMatrix_Cols(A);
  SUNCheckLastErr();
  xdata = N_VGetArrayPointer(x);
  SUNCheckLastErr();
  pivots = PIVOTS(S);

  SUNAssert(A_cols, SUN_ERR_ARG_CORRUPT);
  SUNAssert(xdata, SUN_ERR_ARG_CORRUPT);
  SUNAssert(pivots, SUN_ERR_ARG_CORRUPT);

  /* solve using LU factors */
  SUNDlsMat_denseGETRS(A_cols, SUNDenseMatrix_Rows(A), pivots, xdata);
  LASTFLAG(S) = SUN_SUCCESS;
  return SUN_SUCCESS;
}

sunindextype sunLinSolLastFlag_Dense(SUNLinearSolver S)
{
  /* return the stored 'last_flag' value */
  return (LASTFLAG(S));
}

SUNErrCode sunLinSolFree_Dense(SUNLinearSolver S)
{
  /* return if S is already free */
  if (S == NULL) { return SUN_SUCCESS; }

  /* delete items from contents, then delete generic structure */
  if (S->content)
  {
    if (PIVOTS(S))
    {
      free(PIVOTS(S));
      PIVOTS(S) = NULL;
    }
    free(S->content);
    S->content = NULL;
  }
  if (S->ops)
  {
    free(S->ops);
    S->ops = NULL;
  }
  free(S);
  S = NULL;
  return SUN_SUCCESS;
}

/* Deprecated concrete operation wrappers */

SUNErrCode SUNLinSolFree_Dense(SUNLinearSolver S)
{
  return sunLinSolFree_Dense(S);
}

SUNLinearSolver_ID SUNLinSolGetID_Dense(SUNLinearSolver S)
{
  return sunLinSolGetID_Dense(S);
}

SUNLinearSolver_Type SUNLinSolGetType_Dense(SUNLinearSolver S)
{
  return sunLinSolGetType_Dense(S);
}

SUNErrCode SUNLinSolInitialize_Dense(SUNLinearSolver S)
{
  return sunLinSolInitialize_Dense(S);
}

sunindextype SUNLinSolLastFlag_Dense(SUNLinearSolver S)
{
  return sunLinSolLastFlag_Dense(S);
}

int SUNLinSolSetup_Dense(SUNLinearSolver S, SUNMatrix A)
{
  return sunLinSolSetup_Dense(S, A);
}

int SUNLinSolSolve_Dense(SUNLinearSolver S, SUNMatrix A, N_Vector x, N_Vector b,
                         sunrealtype tol)
{
  return sunLinSolSolve_Dense(S, A, x, b, tol);
}
