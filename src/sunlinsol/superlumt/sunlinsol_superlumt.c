/* -----------------------------------------------------------------
 * Programmer(s): Daniel Reynolds @ UMBC
 * -----------------------------------------------------------------
 * Based on codes <solver>_superlumt.c, written by
 * Carol S. Woodward @ LLNL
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
 * This is the implementation file for the SuperLUMT implementation
 * of the SUNLINSOL package.
 * -----------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <sundials/priv/sundials_errors_impl.h>
#include <sundials/sundials_errors.h>
#include <sundials/sundials_math.h>
#include <sunlinsol/sunlinsol_superlumt_deprecated.h>

#include "sundials_cli.h"
#include "sundials_macros.h"

#define ZERO SUN_RCONST(0.0)
#define ONE  SUN_RCONST(1.0)

/*
 * -----------------------------------------------------------------
 * SuperLUMT solver structure accessibility macros:
 * -----------------------------------------------------------------
 */

#define SLUMT_CONTENT(S)   ((SUNLinearSolverContent_SuperLUMT)(S->content))
#define LASTFLAG(S)        (SLUMT_CONTENT(S)->last_flag)
#define FIRSTFACTORIZE(S)  (SLUMT_CONTENT(S)->first_factorize)
#define SM_A(S)            (SLUMT_CONTENT(S)->A)
#define SM_AC(S)           (SLUMT_CONTENT(S)->AC)
#define SM_L(S)            (SLUMT_CONTENT(S)->L)
#define SM_U(S)            (SLUMT_CONTENT(S)->U)
#define SM_B(S)            (SLUMT_CONTENT(S)->B)
#define GSTAT(S)           (SLUMT_CONTENT(S)->Gstat)
#define PERMR(S)           (SLUMT_CONTENT(S)->perm_r)
#define PERMC(S)           (SLUMT_CONTENT(S)->perm_c)
#define SIZE(S)            (SLUMT_CONTENT(S)->N)
#define NUMTHREADS(S)      (SLUMT_CONTENT(S)->num_threads)
#define DIAGPIVOTTHRESH(S) (SLUMT_CONTENT(S)->diag_pivot_thresh)
#define ORDERING(S)        (SLUMT_CONTENT(S)->ordering)
#define OPTIONS(S)         (SLUMT_CONTENT(S)->options)

/*
 * ----------------------------------------------------------------------------
 * Un-exported implementation specific routines
 * ----------------------------------------------------------------------------
 */

static SUNErrCode sunLinSolFree_SuperLUMT(SUNLinearSolver S);

static SUNLinearSolver_ID sunLinSolGetID_SuperLUMT(SUNLinearSolver S);

static SUNLinearSolver_Type sunLinSolGetType_SuperLUMT(SUNLinearSolver S);

static SUNErrCode sunLinSolInitialize_SuperLUMT(SUNLinearSolver S);

static sunindextype sunLinSolLastFlag_SuperLUMT(SUNLinearSolver S);

static int sunLinSolSetup_SuperLUMT(SUNLinearSolver S, SUNMatrix A);

static int sunLinSolSolve_SuperLUMT(SUNLinearSolver S, SUNMatrix A, N_Vector x,
                                    N_Vector b, sunrealtype tol);

static SUNErrCode setFromCommandLine_SuperLUMT(SUNLinearSolver S,
                                               const char* LSid, int argc,
                                               char* argv[]);

SUNErrCode SUNLinSolSetOptions_SuperLUMT(SUNLinearSolver S, const char* LSid,
                                         const char* file_name, int argc,
                                         char* argv[]);

/*
 * -----------------------------------------------------------------
 * exported functions
 * -----------------------------------------------------------------
 */

/* ----------------------------------------------------------------------------
 * Function to create a new SuperLUMT linear solver
 */

SUNLinearSolver SUNLinSol_SuperLUMT(N_Vector y, SUNMatrix A, int num_threads,
                                    SUNContext sunctx)
{
  SUNLinearSolver S;
  SUNLinearSolverContent_SuperLUMT content;
  sunindextype MatrixRows;

  /* Check compatibility with supplied SUNMatrix and N_Vector */
  if (SUNMatGetPrecision(A) != SUN_PRECISION_WORKING ||
      N_VGetPrecision(y) != SUN_PRECISION_WORKING)
  {
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__,
                        "matrix and vector must use working format",
                        SUN_ERR_ARG_INCOMPATIBLE, sunctx);
    return NULL;
  }
  if (SUNMatGetID(A) != SUNMATRIX_SPARSE) { return (NULL); }

  if (SUNSparseMatrix_Rows(A) != SUNSparseMatrix_Columns(A)) { return (NULL); }

  if ((N_VGetVectorID(y) != SUNDIALS_NVEC_SERIAL) &&
      (N_VGetVectorID(y) != SUNDIALS_NVEC_OPENMP) &&
      (N_VGetVectorID(y) != SUNDIALS_NVEC_PTHREADS))
  {
    return (NULL);
  }

  MatrixRows = SUNSparseMatrix_Rows(A);
  if (MatrixRows != N_VGetLength(y)) { return (NULL); }

  /* Create an empty linear solver */
  S = NULL;
  S = SUNLinSolNewEmpty(sunctx);
  if (S == NULL) { return (NULL); }

  /* Attach operations */
  S->ops->gettype    = sunLinSolGetType_SuperLUMT;
  S->ops->getid      = sunLinSolGetID_SuperLUMT;
  S->ops->initialize = sunLinSolInitialize_SuperLUMT;
  S->ops->setoptions = SUNLinSolSetOptions_SuperLUMT;
  S->ops->setup      = sunLinSolSetup_SuperLUMT;
  S->ops->solve      = sunLinSolSolve_SuperLUMT;
  S->ops->lastflag   = sunLinSolLastFlag_SuperLUMT;
  S->ops->free       = sunLinSolFree_SuperLUMT;

  /* Create content */
  content = NULL;
  content = (SUNLinearSolverContent_SuperLUMT)malloc(sizeof *content);
  if (content == NULL)
  {
    SUNLinSolFree(S);
    return (NULL);
  }

  /* Attach content */
  S->content = content;

  /* Fill content */
  content->N                 = MatrixRows;
  content->last_flag         = 0;
  content->num_threads       = num_threads;
  content->diag_pivot_thresh = ONE;
  content->ordering          = SUNSLUMT_ORDERING_DEFAULT;
  content->perm_r            = NULL;
  content->perm_c            = NULL;
  content->Gstat             = NULL;
  content->A                 = NULL;
  content->AC                = NULL;
  content->L                 = NULL;
  content->U                 = NULL;
  content->B                 = NULL;
  content->options           = NULL;

  /* Allocate content */
  content->perm_r = (sunindextype*)malloc(MatrixRows * sizeof(sunindextype));
  if (content->perm_r == NULL)
  {
    SUNLinSolFree(S);
    return (NULL);
  }

  content->perm_c = (sunindextype*)malloc(MatrixRows * sizeof(sunindextype));
  if (content->perm_c == NULL)
  {
    SUNLinSolFree(S);
    return (NULL);
  }

  content->Gstat = (Gstat_t*)malloc(sizeof(Gstat_t));
  if (content->Gstat == NULL)
  {
    SUNLinSolFree(S);
    return (NULL);
  }

  content->A = (SuperMatrix*)malloc(sizeof(SuperMatrix));
  if (content->A == NULL)
  {
    SUNLinSolFree(S);
    return (NULL);
  }
  content->A->Store = NULL;

  content->AC = (SuperMatrix*)malloc(sizeof(SuperMatrix));
  if (content->AC == NULL)
  {
    SUNLinSolFree(S);
    return (NULL);
  }
  content->AC->Store = NULL;

  content->L = (SuperMatrix*)malloc(sizeof(SuperMatrix));
  if (content->L == NULL)
  {
    SUNLinSolFree(S);
    return (NULL);
  }
  content->L->Store = NULL;

  content->U = (SuperMatrix*)malloc(sizeof(SuperMatrix));
  if (content->U == NULL)
  {
    SUNLinSolFree(S);
    return (NULL);
  }
  content->U->Store = NULL;

  content->B = (SuperMatrix*)malloc(sizeof(SuperMatrix));
  if (content->B == NULL)
  {
    SUNLinSolFree(S);
    return (NULL);
  }
  content->B->Store = NULL;
  xCreate_Dense_Matrix(content->B, MatrixRows, 1, NULL, MatrixRows, SLU_DN,
                       SLU_D, SLU_GE);

  content->options = (superlumt_options_t*)malloc(sizeof(superlumt_options_t));
  if (content->options == NULL)
  {
    SUNLinSolFree(S);
    return (NULL);
  }
  StatAlloc(MatrixRows, num_threads, sp_ienv(1), sp_ienv(2), content->Gstat);

  return (S);
}

/* ----------------------------------------------------------------------------
 * Function to control set routines via the command line or file
 */

SUNErrCode SUNLinSolSetOptions_SuperLUMT(SUNLinearSolver S, const char* LSid,
                                         SUNDIALS_MAYBE_UNUSED const char* file_name,
                                         int argc, char* argv[])
{
  SUNFunctionBegin(S->sunctx);

  /* File-based option control is currently unimplemented */
  SUNAssert((file_name == NULL || strlen(file_name) == 0),
            SUN_ERR_ARG_INCOMPATIBLE);

  if (argc > 0 && argv != NULL)
  {
    SUNCheckCall(setFromCommandLine_SuperLUMT(S, LSid, argc, argv));
  }

  return SUN_SUCCESS;
}

/* ----------------------------------------------------------------------------
 * Function to control set routines via the command line
 */

static SUNErrCode setFromCommandLine_SuperLUMT(SUNLinearSolver S,
                                               const char* LSid, int argc,
                                               char* argv[])
{
  SUNFunctionBegin(S->sunctx);

  /* Prefix for options to set */
  const char* default_id = "sunlinearsolver";
  size_t offset          = strlen(default_id) + 1;
  if (LSid != NULL && strlen(LSid) > 0) { offset = strlen(LSid) + 1; }
  char* prefix = (char*)malloc(sizeof(char) * (offset + 1));
  if (LSid != NULL && strlen(LSid) > 0) { strcpy(prefix, LSid); }
  else { strcpy(prefix, default_id); }
  strcat(prefix, ".");

  for (int idx = 1; idx < argc; idx++)
  {
    int retval;

    /* skip command-line arguments that do not begin with correct prefix */
    if (strncmp(argv[idx], prefix, strlen(prefix)) != 0) { continue; }

    /* control over SetOrdering function */
    if (strcmp(argv[idx] + offset, "ordering") == 0)
    {
      idx += 1;
      int iarg = atoi(argv[idx]);
      retval   = SUNLinSol_SuperLUMTSetOrdering(S, iarg);
      if (retval != SUN_SUCCESS)
      {
        free(prefix);
        return retval;
      }
      continue;
    }
  }
  free(prefix);
  return SUN_SUCCESS;
}

/* ----------------------------------------------------------------------------
 * Function to set the ordering type for a SuperLUMT linear solver
 */

SUNErrCode SUNLinSol_SuperLUMTSetOrdering(SUNLinearSolver S, int ordering_choice)
{
  /* Check for legal ordering_choice */
  if ((ordering_choice < 0) || (ordering_choice > 3))
  {
    return SUN_ERR_ARG_INCOMPATIBLE;
  }

  /* Check for non-NULL SUNLinearSolver */
  if (S == NULL) { return SUN_ERR_ARG_CORRUPT; }

  /* Set ordering_choice */
  ORDERING(S) = ordering_choice;

  return SUN_SUCCESS;
}

/*
 * -----------------------------------------------------------------
 * implementation of linear solver operations
 * -----------------------------------------------------------------
 */

SUNLinearSolver_Type sunLinSolGetType_SuperLUMT(
  SUNDIALS_MAYBE_UNUSED SUNLinearSolver S)
{
  return SUNLINEARSOLVER_DIRECT;
}

SUNLinearSolver_ID sunLinSolGetID_SuperLUMT(SUNDIALS_MAYBE_UNUSED SUNLinearSolver S)
{
  return SUNLINEARSOLVER_SUPERLUMT;
}

SUNErrCode sunLinSolInitialize_SuperLUMT(SUNLinearSolver S)
{
  /* force a first factorization */
  FIRSTFACTORIZE(S) = 1;

  /* Initialize statistics variables */
  StatInit(SIZE(S), NUMTHREADS(S), GSTAT(S));

  LASTFLAG(S) = SUN_SUCCESS;
  return SUN_SUCCESS;
}

int sunLinSolSetup_SuperLUMT(SUNLinearSolver S, SUNMatrix A)
{
  int_t retval;
  int panel_size, relax, lwork;
  double drop_tol;
  fact_t fact;
  trans_t trans;
  yes_no_t refact, usepr;
  void* work;

  if (SUNMatGetPrecision(A) != SUN_PRECISION_WORKING)
  {
    LASTFLAG(S) = SUN_ERR_ARG_INCOMPATIBLE;
    return SUN_ERR_ARG_INCOMPATIBLE;
  }

  /* Set option values for SuperLU_MT */
  panel_size = sp_ienv(1);
  relax      = sp_ienv(2);
  fact       = EQUILIBRATE;
  trans      = (SUNSparseMatrix_SparseType(A) == SUN_CSC_MAT) ? NOTRANS : TRANS;
  usepr      = NO;
  drop_tol   = ZERO;
  lwork      = 0;
  work       = NULL;

  /* free and reallocate sparse matrix */
  if (SM_A(S)->Store) { SUPERLU_FREE(SM_A(S)->Store); }
  xCreate_CompCol_Matrix(SM_A(S), SUNSparseMatrix_Rows(A),
                         SUNSparseMatrix_Columns(A), SUNSparseMatrix_NNZ(A),
                         SUNSparseMatrix_Data(A),
                         (int_t*)SUNSparseMatrix_IndexValues(A),
                         (int_t*)SUNSparseMatrix_IndexPointers(A), SLU_NC,
                         SLU_D, SLU_GE);

  /* On first decomposition, set up reusable pieces */
  if (FIRSTFACTORIZE(S))
  {
    /* Get column permutation vector perm_c[], according to ordering */
    get_perm_c(ORDERING(S), SM_A(S), (int_t*)PERMC(S));
    refact            = NO;
    FIRSTFACTORIZE(S) = 0;
  }
  else
  {
    /* Re-initialize statistics variables */
    StatInit(SIZE(S), NUMTHREADS(S), GSTAT(S));
    Destroy_CompCol_Permuted(SM_AC(S));
    refact = YES;
  }

  /* Initialize the option structure using the user-input parameters.
     Subsequent calls will re-initialize options.  Apply perm_c to
     columns of original A to form AC */
  pxgstrf_init(NUMTHREADS(S), fact, trans, refact, panel_size, relax,
               DIAGPIVOTTHRESH(S), usepr, drop_tol, (int_t*)PERMC(S),
               (int_t*)PERMR(S), work, lwork, SM_A(S), SM_AC(S), OPTIONS(S),
               GSTAT(S));

  /* Compute the LU factorization of A.
     The following routine will create num_threads threads. */
  pxgstrf(OPTIONS(S), SM_AC(S), (int_t*)PERMR(S), SM_L(S), SM_U(S), GSTAT(S),
          &retval);
  if (retval != 0)
  {
    LASTFLAG(S) = (retval < 0) ? SUN_ERR_EXT_FAIL : SUNLS_PACKAGE_FAIL_REC;
    return (LASTFLAG(S));
  }

  LASTFLAG(S) = SUN_SUCCESS;
  return (LASTFLAG(S));
}

int sunLinSolSolve_SuperLUMT(SUNLinearSolver S, SUNMatrix A, N_Vector x,
                             N_Vector b, SUNDIALS_MAYBE_UNUSED sunrealtype tol)
{
  int_t retval;
  sunrealtype* xdata;
  DNformat* Bstore;
  trans_t trans;

  if (SUNMatGetPrecision(A) != SUN_PRECISION_WORKING ||
      N_VGetPrecision(x) != SUN_PRECISION_WORKING ||
      N_VGetPrecision(b) != SUN_PRECISION_WORKING)
  {
    LASTFLAG(S) = SUN_ERR_ARG_INCOMPATIBLE;
    return SUN_ERR_ARG_INCOMPATIBLE;
  }

  /* copy b into x */
  N_VScale(ONE, b, x);

  /* access x data array */
  xdata = N_VGetArrayPointer(x);
  if (xdata == NULL)
  {
    LASTFLAG(S) = SUN_ERR_MEM_FAIL;
    return (LASTFLAG(S));
  }

  Bstore        = (DNformat*)(SM_B(S)->Store);
  Bstore->nzval = xdata;

  /* Call SuperLUMT to solve the linear system using L and U */
  trans = (SUNSparseMatrix_SparseType(A) == SUN_CSC_MAT) ? NOTRANS : TRANS;
  xgstrs(trans, SM_L(S), SM_U(S), (int_t*)PERMR(S), (int_t*)PERMC(S), SM_B(S),
         GSTAT(S), &retval);
  if (retval != 0)
  {
    LASTFLAG(S) = SUN_ERR_EXT_FAIL;
    return (LASTFLAG(S));
  }

  LASTFLAG(S) = SUN_SUCCESS;
  return (LASTFLAG(S));
}

sunindextype sunLinSolLastFlag_SuperLUMT(SUNLinearSolver S)
{
  return (LASTFLAG(S));
}

SUNErrCode sunLinSolFree_SuperLUMT(SUNLinearSolver S)
{
  /* return with success if already freed */
  if (S == NULL) { return SUN_SUCCESS; }

  /* delete items from the contents structure (if it exists) */
  if (S->content)
  {
    if (OPTIONS(S) && SM_AC(S)) { pxgstrf_finalize(OPTIONS(S), SM_AC(S)); }
    if (PERMR(S))
    {
      free(PERMR(S));
      PERMR(S) = NULL;
    }
    if (PERMC(S))
    {
      free(PERMC(S));
      PERMC(S) = NULL;
    }
    if (OPTIONS(S))
    {
      free(OPTIONS(S));
      OPTIONS(S) = NULL;
    }
    if (SM_L(S))
    {
      Destroy_SuperNode_SCP(SM_L(S));
      free(SM_L(S));
      SM_L(S) = NULL;
    }
    if (SM_U(S))
    {
      Destroy_CompCol_NCP(SM_U(S));
      free(SM_U(S));
      SM_U(S) = NULL;
    }
    if (GSTAT(S))
    {
      StatFree(GSTAT(S));
      free(GSTAT(S));
      GSTAT(S) = NULL;
    }
    if (SM_B(S))
    {
      Destroy_SuperMatrix_Store(SM_B(S));
      free(SM_B(S));
      SM_B(S) = NULL;
    }
    if (SM_A(S))
    {
      if (SM_A(S)->Store)
      {
        SUPERLU_FREE(SM_A(S)->Store);
        SM_A(S)->Store = NULL;
      }
      free(SM_A(S));
      SM_A(S) = NULL;
    }
    if (SM_AC(S))
    {
      free(SM_AC(S));
      SM_AC(S) = NULL;
    }
    free(S->content);
    S->content = NULL;
  }

  /* delete generic structures */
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

SUNErrCode SUNLinSolFree_SuperLUMT(SUNLinearSolver S)
{
  return sunLinSolFree_SuperLUMT(S);
}

SUNLinearSolver_ID SUNLinSolGetID_SuperLUMT(SUNLinearSolver S)
{
  return sunLinSolGetID_SuperLUMT(S);
}

SUNLinearSolver_Type SUNLinSolGetType_SuperLUMT(SUNLinearSolver S)
{
  return sunLinSolGetType_SuperLUMT(S);
}

SUNErrCode SUNLinSolInitialize_SuperLUMT(SUNLinearSolver S)
{
  return sunLinSolInitialize_SuperLUMT(S);
}

sunindextype SUNLinSolLastFlag_SuperLUMT(SUNLinearSolver S)
{
  return sunLinSolLastFlag_SuperLUMT(S);
}

int SUNLinSolSetup_SuperLUMT(SUNLinearSolver S, SUNMatrix A)
{
  return sunLinSolSetup_SuperLUMT(S, A);
}

int SUNLinSolSolve_SuperLUMT(SUNLinearSolver S, SUNMatrix A, N_Vector x,
                             N_Vector b, sunrealtype tol)
{
  return sunLinSolSolve_SuperLUMT(S, A, x, b, tol);
}
