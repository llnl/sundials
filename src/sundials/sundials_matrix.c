/* -----------------------------------------------------------------
 * Programmer(s): Daniel Reynolds @ UMBC
 *                David J. Gardner, Carol S. Woodward, and
 *                Slaven Peles @ LLNL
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
 * This is the implementation file for a generic SUNMATRIX package.
 * It contains the implementation of the SUNMatrix operations listed
 * in sundials_matrix.h
 * -----------------------------------------------------------------*/

#include "sundials/sundials_matrix.h"

#include <stdlib.h>
#include <sundials/priv/sundials_errors_impl.h>
#include <sundials/sundials_core.h>
#include <sundials/sundials_math.h>

#include "sundials/sundials_errors.h"
#include "sundials/sundials_types.h"

#if defined(SUNDIALS_ENABLE_PROFILING) && !defined(SUNDIALS_CALIPER_ENABLED)
static SUNProfiler getSUNProfiler(SUNMatrix A) { return (A->sunctx->profiler); }
#endif

/* -----------------------------------------------------------------
 * Create a new empty SUNMatrix object
 * ----------------------------------------------------------------- */

SUNMatrix SUNMatNewEmpty(SUNContext sunctx)
{
  if (sunctx == NULL) { return NULL; }

  SUNFunctionBegin(sunctx);
  SUNMatrix A;
  SUNMatrix_Ops ops;

  /* create matrix object */
  A = NULL;
  A = (SUNMatrix)malloc(sizeof *A);
  SUNAssertNull(A, SUN_ERR_MALLOC_FAIL);

  /* create matrix ops structure */
  ops = NULL;
  ops = (SUNMatrix_Ops)malloc(sizeof *ops);
  SUNAssertNull(ops, SUN_ERR_MALLOC_FAIL);

  /* initialize operations to NULL */
  ops->getid                    = NULL;
  ops->clone                    = NULL;
  ops->destroy                  = NULL;
  ops->zero                     = NULL;
  ops->copy                     = NULL;
  ops->scaleadd                 = NULL;
  ops->scaleaddi                = NULL;
  ops->matvecsetup              = NULL;
  ops->matvec                   = NULL;
  ops->mathermitiantransposevec = NULL;
  ops->getprecision             = NULL;
  ops->clonewithprecision       = NULL;
  ops->convert                  = NULL;
  ops->getdataraw               = NULL;
  ops->scaleaddcomplex          = NULL;
  ops->scaleaddicomplex         = NULL;

  /* attach ops and initialize content to NULL */
  A->ops     = ops;
  A->content = NULL;
  A->sunctx  = sunctx;

  return (A);
}

/* -----------------------------------------------------------------
 * Free a generic SUNMatrix (assumes content is already empty)
 * ----------------------------------------------------------------- */

void SUNMatFreeEmpty(SUNMatrix A)
{
  if (A == NULL) { return; }

  /* free non-NULL ops structure */
  if (A->ops) { free(A->ops); }
  A->ops = NULL;

  /* free overall SUNMatrix object and return */
  free(A);
  return;
}

/* -----------------------------------------------------------------
 * Copy a matrix 'ops' structure
 * -----------------------------------------------------------------*/

SUNErrCode SUNMatCopyOps(SUNMatrix A, SUNMatrix B)
{
  SUNFunctionBegin(A->sunctx);
  /* Check that ops structures exist */
  SUNAssert(A && A->ops, SUN_ERR_ARG_CORRUPT);
  SUNAssert(B && B->ops, SUN_ERR_ARG_CORRUPT);

  /* Copy ops from A to B */
  *B->ops = *A->ops;
  return (0);
}

/* -----------------------------------------------------------------
 * Functions in the 'ops' structure
 * ----------------------------------------------------------------- */

SUNMatrix_ID SUNMatGetID(SUNMatrix A)
{
  SUNMatrix_ID id;
  id = A->ops->getid(A);
  return (id);
}

SUNMatrix SUNMatClone(SUNMatrix A)
{
  SUNMatrix B = NULL;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(A));
  B = A->ops->clone(A);
  if (B) { B->sunctx = A->sunctx; }
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(A));
  return (B);
}

void SUNMatDestroy(SUNMatrix A)
{
  if (A == NULL) { return; }

  /* if the destroy operation exists use it */
  if (A->ops)
  {
    if (A->ops->destroy)
    {
      A->ops->destroy(A);
      return;
    }
  }

  /* if we reach this point, either ops == NULL or destroy == NULL,
     try to cleanup by freeing the content, ops, and matrix */
  if (A->content)
  {
    free(A->content);
    A->content = NULL;
  }
  if (A->ops)
  {
    free(A->ops);
    A->ops = NULL;
  }
  free(A);
  A = NULL;

  return;
}

SUNErrCode SUNMatZero(SUNMatrix A)
{
  SUNErrCode ier;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(A));
  ier = A->ops->zero(A);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(A));
  return (ier);
}

SUNErrCode SUNMatCopy(SUNMatrix A, SUNMatrix B)
{
  SUNErrCode ier;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(A));
  ier = A->ops->copy(A, B);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(A));
  return (ier);
}

SUNErrCode SUNMatScaleAdd(sunscalartype c, SUNMatrix A, SUNMatrix B)
{
  SUNErrCode ier;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(A));
  ier = A->ops->scaleadd(c, A, B);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(A));
  return (ier);
}

SUNErrCode SUNMatScaleAddI(sunscalartype c, SUNMatrix A)
{
  SUNErrCode ier;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(A));
  ier = A->ops->scaleaddi(c, A);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(A));
  return (ier);
}

#if defined(SUNDIALS_SCALAR_TYPE_REAL)
static sunbooleantype sunMatHasRealPrecision(SUNMatrix A)
{
  const SUNPrecisionDescriptor* desc =
    SUNPrecision_GetDescriptor(A->sunctx, SUNMatGetPrecision(A));
  return desc && desc->domain == SUN_PRECISION_DOMAIN_REAL;
}

static sunrealtype sunMatProjectCoefficient(SUNComplexCoefficient c,
                                            SUNContext sunctx,
                                            const char* function)
{
#if defined(SUNDIALS_ENABLE_ERROR_CHECKS)
  if (SUN_CIMAG(c) != SUN_RCONST(0.0))
  {
    /* Same scope, label and text as the N_Vector projection warning. */
    SUNLogger logger;
    if (SUNContext_GetLogger(sunctx, &logger) == SUN_SUCCESS && logger)
    {
      (void)SUNLogger_QueueMsg(logger, SUN_LOGLEVEL_WARNING, function,
                               "complex-coefficient-projection",
                               "Ignoring nonzero imaginary coefficient parts");
    }
  }
#else
  (void)sunctx;
  (void)function;
#endif
  return SUN_CREAL(c);
}
#endif

SUNErrCode SUNMatScaleAddComplex(SUNComplexCoefficient c, SUNMatrix A, SUNMatrix B)
{
  if (!A || !A->ops || !A->sunctx || !B || !B->ops || !B->sunctx)
  {
    return SUN_ERR_ARG_CORRUPT;
  }
  if (A->ops->scaleaddcomplex) { return A->ops->scaleaddcomplex(c, A, B); }
  if (!A->ops->scaleadd) { return SUN_ERR_NOT_IMPLEMENTED; }
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  if (!sunMatHasRealPrecision(A) || !sunMatHasRealPrecision(B))
  {
    return SUN_ERR_NOT_IMPLEMENTED;
  }
  return SUNMatScaleAdd(sunMatProjectCoefficient(c, A->sunctx, __func__), A, B);
#else
  return SUNMatScaleAdd(c, A, B);
#endif
}

SUNErrCode SUNMatScaleAddIComplex(SUNComplexCoefficient c, SUNMatrix A)
{
  if (!A || !A->ops || !A->sunctx) { return SUN_ERR_ARG_CORRUPT; }
  if (A->ops->scaleaddicomplex) { return A->ops->scaleaddicomplex(c, A); }
  if (!A->ops->scaleaddi) { return SUN_ERR_NOT_IMPLEMENTED; }
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  if (!sunMatHasRealPrecision(A)) { return SUN_ERR_NOT_IMPLEMENTED; }
  return SUNMatScaleAddI(sunMatProjectCoefficient(c, A->sunctx, __func__), A);
#else
  return SUNMatScaleAddI(c, A);
#endif
}

SUNErrCode SUNMatMatvecSetup(SUNMatrix A)
{
  SUNErrCode ier = SUN_SUCCESS;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(A));
  if (A->ops->matvecsetup) { ier = A->ops->matvecsetup(A); }
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(A));
  return (ier);
}

SUNErrCode SUNMatMatvec(SUNMatrix A, N_Vector x, N_Vector y)
{
  SUNErrCode ier;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(A));
  ier = A->ops->matvec(A, x, y);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(A));
  return (ier);
}

SUNErrCode SUNMatHermitianTransposeVec(SUNMatrix A, N_Vector x, N_Vector y)
{
  SUNErrCode ier;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(A));
  if (A->ops->mathermitiantransposevec)
  {
    ier = A->ops->mathermitiantransposevec(A, x, y);
  }
  else { ier = SUN_ERR_NOT_IMPLEMENTED; }
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(A));
  return (ier);
}

SUNPrecision SUNMatGetPrecision(SUNMatrix A)
{
  if (!A || !A->ops || !A->sunctx) { return SUN_PRECISION_NONE; }
  if (A->ops->getprecision) { return A->ops->getprecision(A); }
  return SUN_PRECISION_WORKING;
}

SUNMatrix SUNMatCloneWithPrecision(SUNMatrix A, SUNPrecision precision)
{
  if (!A || !A->sunctx) { return NULL; }
  if (!A->ops)
  {
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, "Invalid matrix operations",
                        SUN_ERR_ARG_CORRUPT, A->sunctx);
    return NULL;
  }

  if (SUNPrecision_GetDescriptor(A->sunctx, precision))
  {
    if (A->ops->clonewithprecision)
    {
      SUNMatrix B = A->ops->clonewithprecision(A, precision);
      if (B) { B->sunctx = A->sunctx; }
      return B;
    }
    if (A->ops->clone && precision == SUNMatGetPrecision(A))
    {
      return SUNMatClone(A);
    }
  }

  SUNHandleErrWithMsg(__LINE__, __func__, __FILE__,
                      "unregistered or unsupported matrix clone precision",
                      SUN_ERR_ARG_INCOMPATIBLE, A->sunctx);
  return NULL;
}

SUNErrCode SUNMatConvert(SUNMatrix source, SUNMatrix destination)
{
  if (!source || !source->ops || !source->sunctx || !destination ||
      !destination->ops || !destination->sunctx)
  {
    return SUN_ERR_ARG_CORRUPT;
  }
  SUNPrecision src_precision = SUNMatGetPrecision(source);
  SUNPrecision dst_precision = SUNMatGetPrecision(destination);
  if (!SUNPrecision_GetDescriptor(source->sunctx, src_precision) ||
      !SUNPrecision_GetDescriptor(destination->sunctx, dst_precision))
  {
    return SUN_ERR_ARG_INCOMPATIBLE;
  }
  if (source == destination) { return SUN_SUCCESS; }
  if (destination->ops->convert)
  {
    return destination->ops->convert(source, destination);
  }
  /* A shared copy function does not guarantee compatible dimensions. */
  return SUN_ERR_ARG_INCOMPATIBLE;
}

void* SUNMatGetDataRaw(SUNMatrix A)
{
  if (!A || !A->ops || !A->ops->getdataraw) { return NULL; }
  return A->ops->getdataraw(A);
}
