/* -----------------------------------------------------------------
 * Programmer(s): Mustafa Aggul @ SMU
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
 * This is the implementation file for the Arnoldi Iteration
 * implementation of the SUNDomEigEst package.
 * -----------------------------------------------------------------
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <sundomeigest/sundomeigest_arnoldi.h>

#include "sundials_lapack_defs.h"
#include "sundials_logger_impl.h"
#include "sundials_macros.h"
#include "sundials_precision_impl.h"

/* Interfaces to match 'sunscalartype' with the correct LAPACK functions
   and to declare the appropriate sorting function for eigenvalues based
   on the scalar type. */
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
static void sundomeigest_SortEigenvaluesByMagnitude(sunrealtype* wr,
                                                    sunrealtype* wi, int n);
#if defined(SUNDIALS_DOUBLE_PRECISION)
#define xgeev_f77 dgeev_f77
#elif defined(SUNDIALS_SINGLE_PRECISION)
#define xgeev_f77 sgeev_f77
#else
#error Incompatible sunrealtype for LAPACK; disable LAPACK and rebuild
#endif
#elif defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
static void sundomeigest_SortEigenvaluesByMagnitude(sunscalartype* wr, int n);
#if defined(SUNDIALS_DOUBLE_PRECISION)
#define xgeev_f77 zgeev_f77
#elif defined(SUNDIALS_SINGLE_PRECISION)
#define xgeev_f77 cgeev_f77
#else
#error Incompatible sunrealtype for LAPACK; disable LAPACK and rebuild
#endif
#endif

#ifndef MAX_DQITERS
#define MAX_DQITERS 3
#endif

#define ZERO  SUN_CCONST(0.0, 0.0)
#define ONE   SUN_CCONST(1.0, 0.0)
#define RZERO SUN_RCONST(0.0)
#define RONE  SUN_RCONST(1.0)

/* Default estimator parameters */
#define DEE_NUM_OF_WARMUPS_ARNOLDI_DEFAULT 100
#define DEE_TOL_OF_WARMUPS_ARNOLDI_DEFAULT SUN_RCONST(0.005)

/* Default Arnoldi Iteration parameters */
#define DEE_KRYLOV_DIM_DEFAULT 3

/*
 * -----------------------------------------------------------------
 * Arnoldi itetation structure accessibility macros:
 * -----------------------------------------------------------------
 */

#define Arnoldi_CONTENT(DEE) ((SUNDomEigEstimatorContent_Arnoldi)(DEE->content))

/*
 * -----------------------------------------------------------------
 * Arnoldi module private function prototypes
 * -----------------------------------------------------------------
 */

int dee_DQJtimes_Arnoldi(void* voidstarDEE, N_Vector v, N_Vector Jv);

/*
 * -----------------------------------------------------------------
 * exported functions
 * -----------------------------------------------------------------
 */

/* ----------------------------------------------------------------------------
 * Function to create a new Arnoldi estimator
 */

SUNDomEigEstimator SUNDomEigEstimator_Arnoldi(N_Vector q, int kry_dim,
                                              SUNContext sunctx)
{
  SUNFunctionBegin(sunctx);
  SUNDomEigEstimator DEE;
  SUNDomEigEstimatorContent_Arnoldi content;

  /* Check if kry_dim >= 2 */
  if (kry_dim < 3) { kry_dim = DEE_KRYLOV_DIM_DEFAULT; }

  /* Input vector must be non-NULL */
  SUNAssertNull(q, SUN_ERR_ARG_CORRUPT);
  SUNAssertNull(q->ops, SUN_ERR_ARG_CORRUPT);

  /* Check for required vector operations */
  SUNAssertNull(q->ops->nvclone, SUN_ERR_ARG_INCOMPATIBLE);
  SUNAssertNull(q->ops->nvdestroy, SUN_ERR_ARG_INCOMPATIBLE);
  SUNAssertNull(N_VSupportsDotProd(q), SUN_ERR_ARG_INCOMPATIBLE);
  SUNAssertNull(q->ops->nvscale, SUN_ERR_ARG_INCOMPATIBLE);

  /* SUNModifiedGS does not check operand domains, so check the template (the
     Krylov vectors are its clones) here. */
  SUNRequireFormat(N_VSupportsScalar(q), "Incompatible template scalar domain",
                   NULL);

  /* Check if q != 0 vector */
  sunscalartype qdotq;
  SUNCheckCallNull(N_VDotProd(q, q, &qdotq));
  SUNAssertNull(SUN_REAL(qdotq) > SUN_SMALL_REAL, SUN_ERR_ARG_INCOMPATIBLE);

  /* Create dominant eigenvalue estimator */
  DEE = NULL;
  DEE = SUNDomEigEstimator_NewEmpty(sunctx);
  SUNCheckLastErrNull();

  /* Attach operations */
  DEE->ops->setatimes = SUNDomEigEstimator_SetATimes_Arnoldi;
  DEE->ops->setrhs    = SUNDomEigEstimator_SetRhs_Arnoldi;
  DEE->ops->setrhslinearizationpoint =
    SUNDomEigEstimator_SetRhsLinearizationPoint_Arnoldi;
  DEE->ops->setnumpreprocessiters =
    SUNDomEigEstimator_SetNumPreprocessIters_Arnoldi;
  DEE->ops->setreltol         = SUNDomEigEstimator_SetRelTol_Arnoldi;
  DEE->ops->setinitialguess   = SUNDomEigEstimator_SetInitialGuess_Arnoldi;
  DEE->ops->initialize        = SUNDomEigEstimator_Initialize_Arnoldi;
  DEE->ops->estimate          = SUNDomEigEstimator_Estimate_Arnoldi;
  DEE->ops->getnumiters       = SUNDomEigEstimator_GetNumIters_Arnoldi;
  DEE->ops->getnumrhsevals    = SUNDomEigEstimator_GetNumRhsEvals_Arnoldi;
  DEE->ops->getnumatimescalls = SUNDomEigEstimator_GetNumATimesCalls_Arnoldi;
  DEE->ops->write             = SUNDomEigEstimator_Write_Arnoldi;
  DEE->ops->destroy           = SUNDomEigEstimator_Destroy_Arnoldi;

  /* Create content */
  content = NULL;
  content = (SUNDomEigEstimatorContent_Arnoldi)malloc(sizeof *content);
  SUNAssertNull(content, SUN_ERR_MALLOC_FAIL);

  /* Attach content  */
  DEE->content = content;

  /* Fill content */
  content->ATimes        = NULL;
  content->ATdata        = NULL;
  content->V             = NULL;
  content->rhs_linY      = NULL;
  content->rhs_linT      = RZERO;
  content->Fy            = NULL;
  content->work          = NULL;
  content->kry_dim       = kry_dim;
  content->num_warmups   = DEE_NUM_OF_WARMUPS_ARNOLDI_DEFAULT;
  content->num_iters     = 0;
  content->num_ATimes    = 0;
  content->warmup_to_tol = SUNFALSE;
  content->tol_warmup    = DEE_TOL_OF_WARMUPS_ARNOLDI_DEFAULT;
  content->rhsfn         = NULL;
  content->rhs_data      = NULL;
  content->nfevals       = 0;
  content->LAPACK_A      = NULL;
  content->LAPACK_wr     = NULL;
  content->LAPACK_wi     = NULL;
  content->LAPACK_work   = NULL;
  content->LAPACK_lwork  = 0;
  content->LAPACK_rwork  = NULL;
  content->LAPACK_arr    = NULL;
  content->Hes           = NULL;

  content->V = N_VCloneVectorArray(kry_dim + 1, q);
  SUNCheckLastErrNull();

  /* Initialize the vector V[0] */
  sunrealtype normq = SUNRsqrt(SUN_REAL(qdotq));

  N_VScale(ONE / normq, q, content->V[0]);
  SUNCheckLastErrNull();

  return (DEE);
}

/*
 * -----------------------------------------------------------------
 * implementation of dominant eigenvalue estimator operations
 * -----------------------------------------------------------------
 */

SUNErrCode SUNDomEigEstimator_SetATimes_Arnoldi(SUNDomEigEstimator DEE,
                                                void* A_data, SUNATimesFn ATimes)
{
  SUNFunctionBegin(DEE->sunctx);

  SUNAssert(DEE, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE), SUN_ERR_ARG_CORRUPT);

  /* set function pointers to integrator-supplied ATimes routine
     and data, and return with success */
  Arnoldi_CONTENT(DEE)->ATimes = ATimes;
  Arnoldi_CONTENT(DEE)->ATdata = A_data;
  return SUN_SUCCESS;
}

SUNErrCode SUNDomEigEstimator_SetRhs_Arnoldi(SUNDomEigEstimator DEE,
                                             void* rhs_data, SUNRhsFn RHSfn)
{
  SUNFunctionBegin(DEE->sunctx);

  SUNAssert(DEE, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE), SUN_ERR_ARG_CORRUPT);
  SUNAssert(RHSfn, SUN_ERR_ARG_CORRUPT);

  /* set function pointers to integrator-supplied RHS routine
     and data, and return with success */
  Arnoldi_CONTENT(DEE)->rhsfn    = RHSfn;
  Arnoldi_CONTENT(DEE)->rhs_data = rhs_data;

  DEE->ops->setatimes(DEE, (void*)DEE, dee_DQJtimes_Arnoldi);
  SUNCheckLastErr();

  return SUN_SUCCESS;
}

SUNErrCode SUNDomEigEstimator_SetRhsLinearizationPoint_Arnoldi(
  SUNDomEigEstimator DEE, sunrealtype t, N_Vector y)
{
  SUNFunctionBegin(DEE->sunctx);

  SUNAssert(DEE, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE), SUN_ERR_ARG_CORRUPT);
  SUNAssert(y, SUN_ERR_ARG_CORRUPT);

  if (Arnoldi_CONTENT(DEE)->rhs_linY == NULL)
  {
    Arnoldi_CONTENT(DEE)->rhs_linY = N_VClone(y);
    SUNCheckLastErr();
  }

  Arnoldi_CONTENT(DEE)->rhs_linT = t;

  N_VScale(ONE, y, Arnoldi_CONTENT(DEE)->rhs_linY);
  SUNCheckLastErr();

  return SUN_SUCCESS;
}

SUNErrCode SUNDomEigEstimator_Initialize_Arnoldi(SUNDomEigEstimator DEE)
{
  SUNFunctionBegin(DEE->sunctx);

  SUNAssert(DEE, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE), SUN_ERR_ARG_CORRUPT);

  SUNAssert(Arnoldi_CONTENT(DEE)->ATimes, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE)->V, SUN_ERR_ARG_CORRUPT);

  const int kry_dim = Arnoldi_CONTENT(DEE)->kry_dim;

  if (Arnoldi_CONTENT(DEE)->LAPACK_A == NULL)
  {
    Arnoldi_CONTENT(DEE)->LAPACK_A =
      (sunscalartype*)malloc((kry_dim * kry_dim) * sizeof(sunscalartype));
    SUNAssert(Arnoldi_CONTENT(DEE)->LAPACK_A, SUN_ERR_MALLOC_FAIL);
  }
  if (Arnoldi_CONTENT(DEE)->LAPACK_wr == NULL)
  {
    Arnoldi_CONTENT(DEE)->LAPACK_wr = malloc(kry_dim * sizeof(sunscalartype));
    SUNAssert(Arnoldi_CONTENT(DEE)->LAPACK_wr, SUN_ERR_MALLOC_FAIL);
  }
  if (Arnoldi_CONTENT(DEE)->LAPACK_wi == NULL)
  {
    Arnoldi_CONTENT(DEE)->LAPACK_wi = malloc(kry_dim * sizeof(sunscalartype));
    SUNAssert(Arnoldi_CONTENT(DEE)->LAPACK_wi, SUN_ERR_MALLOC_FAIL);
  }

  /* query the workspace size (call with lwork = -1) */
  char jobvl         = 'N';
  char jobvr         = 'N';
  sunindextype N     = kry_dim;
  sunindextype lda   = kry_dim;
  sunindextype ldvl  = 1;
  sunindextype ldvr  = 1;
  sunindextype info  = 0;
  sunindextype lwork = -1;
  sunscalartype work = SUN_CCONST(0.0, 0.0);
  sunscalartype* A   = Arnoldi_CONTENT(DEE)->LAPACK_A;
  sunscalartype* wr  = Arnoldi_CONTENT(DEE)->LAPACK_wr;

#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
  /* the complex LAPACK routines require an additional real workspace */
  Arnoldi_CONTENT(DEE)->LAPACK_rwork =
    (sunrealtype*)malloc(2 * kry_dim * sizeof(sunrealtype));
  SUNAssert(Arnoldi_CONTENT(DEE)->LAPACK_rwork, SUN_ERR_MALLOC_FAIL);

  xgeev_f77(&jobvl, &jobvr, &N, A, &lda, wr, NULL, &ldvl, NULL, &ldvr, &work,
            &lwork, Arnoldi_CONTENT(DEE)->LAPACK_rwork, &info);
#else
  sunscalartype* wi = Arnoldi_CONTENT(DEE)->LAPACK_wi;

  xgeev_f77(&jobvl, &jobvr, &N, A, &lda, wr, wi, NULL, &ldvl, NULL, &ldvr,
            &work, &lwork, &info);
#endif

  if (info != 0) { return SUN_ERR_EXT_FAIL; }

  /* The workspace size is returned as the first entry of the work array */
  lwork                              = (sunindextype)SUN_REAL(work);
  Arnoldi_CONTENT(DEE)->LAPACK_lwork = lwork;

  Arnoldi_CONTENT(DEE)->LAPACK_work =
    (sunscalartype*)malloc(lwork * sizeof(sunscalartype));
  SUNAssert(Arnoldi_CONTENT(DEE)->LAPACK_work, SUN_ERR_MALLOC_FAIL);

  /* LAPACK array */
  Arnoldi_CONTENT(DEE)->LAPACK_arr =
    (sunscalartype**)malloc(kry_dim * sizeof(sunscalartype*));
  SUNAssert(Arnoldi_CONTENT(DEE)->LAPACK_arr, SUN_ERR_MALLOC_FAIL);

  for (int k = 0; k < kry_dim; k++)
  {
    Arnoldi_CONTENT(DEE)->LAPACK_arr[k] =
      (sunscalartype*)malloc(2 * sizeof(sunscalartype));
    SUNAssert(Arnoldi_CONTENT(DEE)->LAPACK_arr[k], SUN_ERR_MALLOC_FAIL);
  }

  /* Hessenberg matrix Hes */
  Arnoldi_CONTENT(DEE)->Hes =
    (sunscalartype**)malloc((kry_dim + 1) * sizeof(sunscalartype*));
  SUNAssert(Arnoldi_CONTENT(DEE)->Hes, SUN_ERR_MALLOC_FAIL);

  for (int k = 0; k <= kry_dim; k++)
  {
    Arnoldi_CONTENT(DEE)->Hes[k] =
      (sunscalartype*)malloc(kry_dim * sizeof(sunscalartype));
    SUNAssert(Arnoldi_CONTENT(DEE)->Hes[k], SUN_ERR_MALLOC_FAIL);
  }

  return SUN_SUCCESS;
}

SUNErrCode SUNDomEigEstimator_SetNumPreprocessIters_Arnoldi(SUNDomEigEstimator DEE,
                                                            int num_iters)
{
  SUNFunctionBegin(DEE->sunctx);

  SUNAssert(DEE, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE), SUN_ERR_ARG_CORRUPT);

  /* Check if num_iters >= 0 */
  if (num_iters < 0) { num_iters = DEE_NUM_OF_WARMUPS_ARNOLDI_DEFAULT; }

  /* set the number of warmups */
  Arnoldi_CONTENT(DEE)->num_warmups = num_iters;

  return SUN_SUCCESS;
}

SUNErrCode SUNDomEigEstimator_SetRelTol_Arnoldi(SUNDomEigEstimator DEE,
                                                sunrealtype tol)
{
  SUNFunctionBegin(DEE->sunctx);

  SUNAssert(DEE, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE), SUN_ERR_ARG_CORRUPT);

  /* set the tolerance for preprocessing iterations */
  if (tol < RZERO)
  {
    Arnoldi_CONTENT(DEE)->warmup_to_tol = SUNFALSE;
    return SUN_SUCCESS;
  }
  else if (tol == RZERO || tol > RONE - SUN_UNIT_ROUNDOFF)
  {
    tol = DEE_TOL_OF_WARMUPS_ARNOLDI_DEFAULT;
  }
  Arnoldi_CONTENT(DEE)->tol_warmup = tol;

  /* set the type of warmup iterations */
  Arnoldi_CONTENT(DEE)->warmup_to_tol = SUNTRUE;

  return SUN_SUCCESS;
}

SUNErrCode SUNDomEigEstimator_SetInitialGuess_Arnoldi(SUNDomEigEstimator DEE,
                                                      N_Vector q)
{
  SUNFunctionBegin(DEE->sunctx);

  SUNAssert(DEE, SUN_ERR_ARG_CORRUPT);
  SUNAssert(q, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE), SUN_ERR_ARG_CORRUPT);
  SUNRequireFormat(N_VSupportsScalar(q),
                   "Incompatible initial guess scalar domain",
                   SUN_ERR_ARG_INCOMPATIBLE);

  sunscalartype qdotq;
  SUNCheckCall(N_VDotProd(q, q, &qdotq));
  sunrealtype normq = SUNRsqrt(SUN_REAL(qdotq));

  /* set the initial guess */
  N_VScale(ONE / normq, q, Arnoldi_CONTENT(DEE)->V[0]);
  SUNCheckLastErr();

  return SUN_SUCCESS;
}

SUNErrCode SUNDomEigEstimator_Estimate_Arnoldi(SUNDomEigEstimator DEE,
                                               sunrealtype* lambdaR,
                                               sunrealtype* lambdaI)
{
  SUNFunctionBegin(DEE->sunctx);

  SUNAssert(DEE, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE), SUN_ERR_ARG_CORRUPT);
  SUNAssert(lambdaR, SUN_ERR_ARG_CORRUPT);
  SUNAssert(lambdaI, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE)->ATimes, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE)->V, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE)->Hes, SUN_ERR_ARG_CORRUPT);

  int retval;
  const int num_warmups = Arnoldi_CONTENT(DEE)->num_warmups;
  const sunindextype n  = Arnoldi_CONTENT(DEE)->kry_dim;
  sunrealtype normAv;
  long int* num_ATimes = &(Arnoldi_CONTENT(DEE)->num_ATimes);
  long int* nfevals    = &(Arnoldi_CONTENT(DEE)->nfevals);
  long int* num_iters  = &(Arnoldi_CONTENT(DEE)->num_iters);
  *num_ATimes          = 0;
  *nfevals             = 0;
  *num_iters           = 0;

  N_Vector* V = Arnoldi_CONTENT(DEE)->V;
  N_Vector Av = V[1];

  sunscalartype** Hes = Arnoldi_CONTENT(DEE)->Hes;

  SUNATimesFn ATimes = Arnoldi_CONTENT(DEE)->ATimes;
  void* ATdata       = Arnoldi_CONTENT(DEE)->ATdata;

  sunscalartype* A  = Arnoldi_CONTENT(DEE)->LAPACK_A;
  sunscalartype* wr = Arnoldi_CONTENT(DEE)->LAPACK_wr;
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  sunscalartype* wi = Arnoldi_CONTENT(DEE)->LAPACK_wi;
#endif

  sunrealtype res;
  sunscalartype AvdotAv;
  sunscalartype new_lambda = ZERO;
  sunscalartype old_lambda = ZERO;

  /* Set the initial q = A^{num_warmups}q/||A^{num_warmups}q|| */
  for (int i = 0; i < num_warmups; i++)
  {
    retval = ATimes(ATdata, V[0], Av);
    (*num_ATimes)++;
    (*num_iters)++;
    if (retval != 0) { return SUN_ERR_USER_FCN_FAIL; }

    if (Arnoldi_CONTENT(DEE)->warmup_to_tol)
    {
      /* Rayleigh quotient */
      SUNCheckCall(N_VDotProd(V[0], Av, &new_lambda));
    }

    SUNCheckCall(N_VDotProd(Av, Av, &AvdotAv));
    normAv = SUNRsqrt(SUN_REAL(AvdotAv));

    N_VScale(ONE / normAv, Av, V[0]);
    SUNCheckLastErr();

    if (Arnoldi_CONTENT(DEE)->warmup_to_tol)
    {
      res        = SUNabs(new_lambda - old_lambda);
      old_lambda = new_lambda;
      if (res <= Arnoldi_CONTENT(DEE)->tol_warmup * SUNabs(new_lambda))
      {
        break;
      }
    }
  }

  for (int i = 0; i < n; i++)
  {
    /* Compute the next Krylov vector */
    retval = ATimes(ATdata, V[i], V[i + 1]);
    (*num_ATimes)++;
    (*num_iters)++;
    if (retval != 0) { return SUN_ERR_USER_FCN_FAIL; }

    sunrealtype new_vk_norm;
    SUNCheckCall(SUNModifiedGS(V, Hes, i + 1, (int)n, &new_vk_norm));
    Hes[i + 1][i] = (sunscalartype)new_vk_norm;

    /* Unitize the computed orthogonal vector */
    N_VScale(ONE / Hes[i + 1][i], V[i + 1], V[i + 1]);
    SUNCheckLastErr();
  }

  /* Pack the Hessenberg matrix in column-major order for LAPACK dgeev_ call */
  int k = 0;
  for (int j = 0; j < n; j++)
  {
    for (int i = 0; i < n; i++)
    {
      A[k] = Hes[i][j];
      k++;
    }
  }

  char jobvl = 'N'; // Do not compute left eigenvectors
  char jobvr = 'N'; // Do not compute right eigenvectors

  /* Call LAPACK's dgeev function
      return info values refer to
    = 0:  successful exit
    < 0:  if info = -i, the i-th argument had an illegal value.
    > 0:  if info = i, the QR algorithm failed to compute all the
          eigenvalues, and no eigenvectors have been computed;
          elements i+1:N of LAPACK_wr and LAPACK_wi contain
          eigenvalues which have converged.
  */
  sunindextype lda  = n;
  sunindextype ldvl = n;
  sunindextype ldvr = n;
  sunindextype info = 0;
  sunindextype lwork = Arnoldi_CONTENT(DEE)->LAPACK_lwork;
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
  xgeev_f77(&jobvl, &jobvr, &n, A, &lda, wr, NULL, &ldvl, NULL, &ldvr,
            Arnoldi_CONTENT(DEE)->LAPACK_work, &lwork,
            Arnoldi_CONTENT(DEE)->LAPACK_rwork, &info);
#else
  xgeev_f77(&jobvl, &jobvr, &n, A, &lda, wr, wi, NULL, &ldvl, NULL, &ldvr,
            Arnoldi_CONTENT(DEE)->LAPACK_work, &lwork, &info);
#endif

  if (info != 0) { return SUN_ERR_EXT_FAIL; }

  /* order the eigenvalues by their magnitude */
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
  sundomeigest_SortEigenvaluesByMagnitude(wr, (int)n);
#else
  sundomeigest_SortEigenvaluesByMagnitude(wr, wi, (int)n);
#endif

  /* Copy the dominant eigenvalue */
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
  *lambdaR = SUN_REAL(wr[0]);
  *lambdaI = SUN_IMAG(wr[0]);
#else
  *lambdaR = wr[0];
  *lambdaI = wi[0];
#endif

  return SUN_SUCCESS;
}

SUNErrCode SUNDomEigEstimator_GetNumIters_Arnoldi(SUNDomEigEstimator DEE,
                                                  long int* num_iters)
{
  SUNFunctionBegin(DEE->sunctx);

  SUNAssert(DEE, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE), SUN_ERR_ARG_CORRUPT);
  SUNAssert(num_iters, SUN_ERR_ARG_CORRUPT);

  *num_iters = Arnoldi_CONTENT(DEE)->num_iters;

  return SUN_SUCCESS;
}

SUNErrCode SUNDomEigEstimator_GetNumRhsEvals_Arnoldi(SUNDomEigEstimator DEE,
                                                     long int* num_rhs_evals)
{
  SUNFunctionBegin(DEE->sunctx);

  SUNAssert(DEE, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE), SUN_ERR_ARG_CORRUPT);
  SUNAssert(num_rhs_evals, SUN_ERR_ARG_CORRUPT);

  *num_rhs_evals = Arnoldi_CONTENT(DEE)->nfevals;

  return SUN_SUCCESS;
}

SUNErrCode SUNDomEigEstimator_GetNumATimesCalls_Arnoldi(SUNDomEigEstimator DEE,
                                                        long int* num_ATimes)
{
  SUNFunctionBegin(DEE->sunctx);

  SUNAssert(DEE, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE), SUN_ERR_ARG_CORRUPT);
  SUNAssert(num_ATimes, SUN_ERR_ARG_CORRUPT);

  *num_ATimes = Arnoldi_CONTENT(DEE)->num_ATimes;

  return SUN_SUCCESS;
}

SUNErrCode SUNDomEigEstimator_Write_Arnoldi(SUNDomEigEstimator DEE, FILE* outfile)
{
  SUNFunctionBegin(DEE->sunctx);

  SUNAssert(DEE, SUN_ERR_ARG_CORRUPT);
  SUNAssert(outfile, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE), SUN_ERR_ARG_CORRUPT);

  fprintf(outfile, "\nArnoldi Iteration SUNDomEigEstimator:\n");
  fprintf(outfile, "Krylov dimension         = %d\n",
          Arnoldi_CONTENT(DEE)->kry_dim);
  fprintf(outfile, "Num. preprocessing iters = %d\n",
          Arnoldi_CONTENT(DEE)->num_warmups);
  fprintf(outfile, "Num. iters               = %ld\n",
          Arnoldi_CONTENT(DEE)->num_iters);
  fprintf(outfile, "Num. ATimes calls        = %ld\n\n",
          Arnoldi_CONTENT(DEE)->num_ATimes);

  return SUN_SUCCESS;
}

SUNErrCode SUNDomEigEstimator_Destroy_Arnoldi(SUNDomEigEstimator* DEEptr)
{
  if ((*DEEptr) == NULL) { return SUN_SUCCESS; }

  SUNDomEigEstimator DEE = *DEEptr;

  if (DEE->content)
  {
    /* delete items from within the content structure */
    if (Arnoldi_CONTENT(DEE)->rhs_linY)
    {
      N_VDestroy(Arnoldi_CONTENT(DEE)->rhs_linY);
      Arnoldi_CONTENT(DEE)->rhs_linY = NULL;
    }
    if (Arnoldi_CONTENT(DEE)->Fy)
    {
      N_VDestroy(Arnoldi_CONTENT(DEE)->Fy);
      Arnoldi_CONTENT(DEE)->Fy = NULL;
    }
    if (Arnoldi_CONTENT(DEE)->work)
    {
      N_VDestroy(Arnoldi_CONTENT(DEE)->work);
      Arnoldi_CONTENT(DEE)->work = NULL;
    }
    if (Arnoldi_CONTENT(DEE)->V)
    {
      N_VDestroyVectorArray(Arnoldi_CONTENT(DEE)->V,
                            Arnoldi_CONTENT(DEE)->kry_dim + 1);
      Arnoldi_CONTENT(DEE)->V = NULL;
    }
    if (Arnoldi_CONTENT(DEE)->LAPACK_A != NULL)
    {
      free(Arnoldi_CONTENT(DEE)->LAPACK_A);
      Arnoldi_CONTENT(DEE)->LAPACK_A = NULL;
    }
    if (Arnoldi_CONTENT(DEE)->LAPACK_wr != NULL)
    {
      free(Arnoldi_CONTENT(DEE)->LAPACK_wr);
      Arnoldi_CONTENT(DEE)->LAPACK_wr = NULL;
    }
    if (Arnoldi_CONTENT(DEE)->LAPACK_wi != NULL)
    {
      free(Arnoldi_CONTENT(DEE)->LAPACK_wi);
      Arnoldi_CONTENT(DEE)->LAPACK_wi = NULL;
    }
    if (Arnoldi_CONTENT(DEE)->LAPACK_work != NULL)
    {
      free(Arnoldi_CONTENT(DEE)->LAPACK_work);
      Arnoldi_CONTENT(DEE)->LAPACK_work = NULL;
    }
    if (Arnoldi_CONTENT(DEE)->LAPACK_rwork != NULL)
    {
      free(Arnoldi_CONTENT(DEE)->LAPACK_rwork);
      Arnoldi_CONTENT(DEE)->LAPACK_rwork = NULL;
    }

    /* free LAPACK_arr */
    if (Arnoldi_CONTENT(DEE)->LAPACK_arr != NULL)
    {
      for (int k = 0; k < Arnoldi_CONTENT(DEE)->kry_dim; k++)
      {
        free(Arnoldi_CONTENT(DEE)->LAPACK_arr[k]);
        Arnoldi_CONTENT(DEE)->LAPACK_arr[k] = NULL;
      }
      free(Arnoldi_CONTENT(DEE)->LAPACK_arr);
      Arnoldi_CONTENT(DEE)->LAPACK_arr = NULL;
    }
    /* free Hes */
    if (Arnoldi_CONTENT(DEE)->Hes != NULL)
    {
      for (int k = 0; k <= Arnoldi_CONTENT(DEE)->kry_dim; k++)
      {
        free(Arnoldi_CONTENT(DEE)->Hes[k]);
        Arnoldi_CONTENT(DEE)->Hes[k] = NULL;
      }
      free(Arnoldi_CONTENT(DEE)->Hes);
      Arnoldi_CONTENT(DEE)->Hes = NULL;
    }

    free(DEE->content);
    DEE->content = NULL;
  }
  if (DEE->ops)
  {
    free(DEE->ops);
    DEE->ops = NULL;
  }
  free(DEE);
  *DEEptr = NULL;
  return SUN_SUCCESS;
}

/* Sort the eigenvalues in descending order of magnitude */
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
static void sundomeigest_SortEigenvaluesByMagnitude(sunscalartype* wr, int n)
#else
static void sundomeigest_SortEigenvaluesByMagnitude(sunrealtype* wr,
                                                    sunrealtype* wi, int n)
#endif
{
  for (int i = 0; i < n - 1; i++)
  {
    int imax = i;

#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    sunrealtype re_max = SUN_REAL(wr[i]);
    sunrealtype im_max = SUN_IMAG(wr[i]);
#else
    sunrealtype re_max = wr[i];
    sunrealtype im_max = wi[i];
#endif

    sunrealtype max_mag = re_max * re_max + im_max * im_max;

    for (int j = i + 1; j < n; j++)
    {
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
      sunrealtype re = SUN_REAL(wr[j]);
      sunrealtype im = SUN_IMAG(wr[j]);
#else
      sunrealtype re = wr[j];
      sunrealtype im = wi[j];
#endif

      sunrealtype mag = re * re + im * im;

      if (mag > max_mag)
      {
        max_mag = mag;
        imax    = j;
      }
    }

    if (imax != i)
    {
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
      sunscalartype tmp = wr[i];
      wr[i]             = wr[imax];
      wr[imax]          = tmp;
#else
      sunrealtype tmp_r = wr[i];
      sunrealtype tmp_i = wi[i];

      wr[i] = wr[imax];
      wi[i] = wi[imax];

      wr[imax] = tmp_r;
      wi[imax] = tmp_i;
#endif
    }
  }
}

/*---------------------------------------------------------------
  dee_DQJtimes_Arnoldi:

  This routine generates a difference quotient approximation to
  the Jacobian-vector product f_y(t,y) * v. The approximation is
  Jv = [f(y + v*sig) - f(y)]/sig, where
      sig = sign(y^T v) * sqrt(unit roundoff)
            * max(|y^T v|, ||v||_1) / (v^T v).
  ---------------------------------------------------------------*/
int dee_DQJtimes_Arnoldi(void* voidstarDEE, N_Vector v, N_Vector Jv)
{
  SUNDomEigEstimator DEE = (SUNDomEigEstimator)voidstarDEE;
  SUNFunctionBegin(DEE->sunctx);

  SUNAssert(DEE, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE), SUN_ERR_ARG_CORRUPT);
  SUNAssert(v, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Jv, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE)->rhsfn, SUN_ERR_ARG_CORRUPT);
  SUNAssert(Arnoldi_CONTENT(DEE)->rhs_linY, SUN_ERR_ARG_CORRUPT);

  sunscalartype vdotv_complex;
  SUNCheckCall(N_VDotProd(v, v, &vdotv_complex));
  sunrealtype vdotv = SUN_REAL(vdotv_complex);
  if (vdotv <= SUN_SMALL_REAL)
  {
    N_VScale(ZERO, v, Jv);
    SUNCheckLastErr();
    return SUN_SUCCESS;
  }

  if (Arnoldi_CONTENT(DEE)->work == NULL)
  {
    Arnoldi_CONTENT(DEE)->work = N_VClone(v);
    SUNCheckLastErr();
  }
  if (Arnoldi_CONTENT(DEE)->Fy == NULL)
  {
    Arnoldi_CONTENT(DEE)->Fy = N_VClone(v);
    SUNCheckLastErr();
  }

  sunrealtype sig, siginv;
  int iter, retval;

  N_Vector y    = Arnoldi_CONTENT(DEE)->rhs_linY;
  N_Vector work = Arnoldi_CONTENT(DEE)->work;
  N_Vector Fy   = Arnoldi_CONTENT(DEE)->Fy;

  SUNRhsFn rhsfn = Arnoldi_CONTENT(DEE)->rhsfn;
  void* rhs_data = Arnoldi_CONTENT(DEE)->rhs_data;

  sunrealtype rhs_linT = Arnoldi_CONTENT(DEE)->rhs_linT;

  long int* nfevals = &(Arnoldi_CONTENT(DEE)->nfevals);

  retval = rhsfn(rhs_linT, y, Fy, rhs_data);
  (*nfevals)++;
  if (retval != 0) { return SUN_ERR_USER_FCN_FAIL; }

  /* Initialize perturbation */
  sunscalartype ydotv;
  SUNCheckCall(N_VDotProd(y, v, &ydotv));
  sunrealtype sq1norm = N_VL1Norm(v);
  sunrealtype sign    = (SUN_REAL(ydotv) >= RZERO) ? RONE : -RONE;
  sunrealtype sqrteps = SUNRsqrt(SUN_UNIT_ROUNDOFF);
  sig = sign * sqrteps * SUNMAX(SUNabs(ydotv), sq1norm) / vdotv;

  for (iter = 0; iter < MAX_DQITERS; iter++)
  {
    /* Set work = y + sig*v */
    N_VLinearSum(sig, v, ONE, y, work);

    /* Set Jv = f(tn, y+sig*v) */
    retval = rhsfn(rhs_linT, work, Jv, rhs_data);
    (*nfevals)++;
    if (retval == 0) { break; }
    if (retval < 0) { return -1; }

    /* If f failed recoverably, shrink sig and retry */
    sig *= SUN_RCONST(0.25);
  }

  /* If retval still isn't 0, return with a recoverable failure */
  if (retval > 0) { return +1; }

  /* Replace Jv by (Jv - fn)/sig */
  siginv = RONE / sig;
  N_VLinearSum(siginv, Jv, -siginv, Fy, Jv);

  return SUN_SUCCESS;
}
