/* -----------------------------------------------------------------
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
 * -----------------------------------------------------------------*/

#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <sundials/sundials_logger.h>
#include <sundials/sundials_math.h>
#include <sundials/sundials_nvector.h>

#include "sundials_precision_impl.h"

static SUNErrCode nvCheckCount(int count, size_t size)
{
  return count < 0 || (uintmax_t)count > SIZE_MAX / size ? SUN_ERR_ARG_OUTOFRANGE
                                                         : SUN_SUCCESS;
}

#if defined(SUNDIALS_SCALAR_TYPE_REAL)
/* Same rule as the solver checks: composites answer through
   nvhascomplexdata, so real composites of mixed formats are accepted and
   composites holding complex children are rejected. */
static int nvIsReal(N_Vector v)
{
  return v && !sunVectorHasComplexData(v);
}

static int nvRealArray(int nvec, N_Vector* X)
{
  if (nvec && !X) { return 0; }
  for (int i = 0; i < nvec; i++)
  {
    if (!nvIsReal(X[i])) { return 0; }
  }
  return 1;
}

static int nvRealArray2D(int nvec, int nsum, N_Vector** X)
{
  if (nsum && !X) { return 0; }
  for (int j = 0; j < nsum; j++)
  {
    if (!nvRealArray(nvec, X[j])) { return 0; }
  }
  return 1;
}

#define NV_REQUIRE_REAL(condition)                        \
  do {                                                    \
    if (!(condition)) { return SUN_ERR_NOT_IMPLEMENTED; } \
  }                                                       \
  while (0)

static void nvWarnProjection(N_Vector owner, const char* function)
{
#if defined(SUNDIALS_ENABLE_ERROR_CHECKS)
  SUNLogger logger = NULL;
  if (SUNContext_GetLogger(owner->sunctx, &logger) == SUN_SUCCESS && logger)
  {
    (void)SUNLogger_QueueMsg(logger, SUN_LOGLEVEL_WARNING, function,
                             "complex-coefficient-projection",
                             "Ignoring nonzero imaginary coefficient parts");
  }
#else
  (void)owner;
  (void)function;
#endif
}

static sunscalartype nvCoefficient(SUNComplexCoefficient c, N_Vector owner,
                                   const char* function)
{
  if (SUN_CIMAG(c) != SUN_RCONST(0.0)) { nvWarnProjection(owner, function); }
  return SUN_CREAL(c);
}

static SUNErrCode nvCoefficients(int n, suncomplextype* c, N_Vector owner,
                                 const char* function, sunscalartype** coeffs)
{
  if (!n)
  {
    *coeffs = NULL;
    return SUN_SUCCESS;
  }
  *coeffs = malloc((size_t)n * sizeof(**coeffs));
  if (!*coeffs) { return SUN_ERR_MALLOC_FAIL; }
  int projected = 0;
  for (int i = 0; i < n; i++)
  {
    (*coeffs)[i] = SUN_CREAL(c[i]);
    projected |= SUN_CIMAG(c[i]) != SUN_RCONST(0.0);
  }
  if (projected) { nvWarnProjection(owner, function); }
  return SUN_SUCCESS;
}

/* C complex values have the representation of a two-element real array. */
static void nvStoreRealDot(suncomplextype* result, sunrealtype real)
{
  const sunrealtype parts[2] = {real, SUN_RCONST(0.0)};
  memcpy(result, parts, sizeof(parts));
}

#define NV_FREE_COEFFICIENTS(c) free(c)
#else
#define NV_REQUIRE_REAL(condition)        ((void)0)
#define nvCoefficient(c, owner, function) (c)
#define NV_FREE_COEFFICIENTS(c)           ((void)0)

static SUNErrCode nvCoefficients(int n, suncomplextype* c, N_Vector owner,
                                 const char* function, sunscalartype** coeffs)
{
  (void)n;
  (void)owner;
  (void)function;
  *coeffs = c;
  return SUN_SUCCESS;
}
#endif

SUNErrCode N_VLinearSumComplex(SUNComplexCoefficient a, N_Vector x,
                               SUNComplexCoefficient b, N_Vector y, N_Vector z)
{
  if (z->ops->nvlinearsumcomplex)
  {
    return z->ops->nvlinearsumcomplex(a, x, b, y, z);
  }
  NV_REQUIRE_REAL(nvIsReal(x) && nvIsReal(y) && nvIsReal(z));
  if (!z->ops->nvlinearsum) { return SUN_ERR_NOT_IMPLEMENTED; }
  N_VLinearSum(nvCoefficient(a, z, __func__), x, nvCoefficient(b, z, __func__),
               y, z);
  return SUN_SUCCESS;
}

SUNErrCode N_VScaleComplex(SUNComplexCoefficient c, N_Vector x, N_Vector z)
{
  if (z->ops->nvscalecomplex) { return z->ops->nvscalecomplex(c, x, z); }
  NV_REQUIRE_REAL(nvIsReal(x) && nvIsReal(z));
  if (!z->ops->nvscale) { return SUN_ERR_NOT_IMPLEMENTED; }
  N_VScale(nvCoefficient(c, z, __func__), x, z);
  return SUN_SUCCESS;
}

SUNErrCode N_VConstComplex(SUNComplexCoefficient c, N_Vector z)
{
  if (z->ops->nvconstcomplex) { return z->ops->nvconstcomplex(c, z); }
  NV_REQUIRE_REAL(nvIsReal(z));
  if (!z->ops->nvconst) { return SUN_ERR_NOT_IMPLEMENTED; }
  N_VConst(nvCoefficient(c, z, __func__), z);
  return SUN_SUCCESS;
}

SUNErrCode N_VAddConstComplex(N_Vector x, SUNComplexCoefficient b, N_Vector z)
{
  if (z->ops->nvaddconstcomplex) { return z->ops->nvaddconstcomplex(x, b, z); }
  NV_REQUIRE_REAL(nvIsReal(x) && nvIsReal(z));
  if (!z->ops->nvaddconst) { return SUN_ERR_NOT_IMPLEMENTED; }
  N_VAddConst(x, nvCoefficient(b, z, __func__), z);
  return SUN_SUCCESS;
}

static SUNErrCode nvDotComplex(N_Vector x, N_Vector y, suncomplextype* result,
                               int local)
{
  if (!result) { return SUN_ERR_ARG_CORRUPT; }
  SUNErrCode (*op)(N_Vector, N_Vector, suncomplextype*) =
    local ? y->ops->nvdotprodlocalcomplex : y->ops->nvdotprodcomplex;
  if (op)
  {
    suncomplextype value;
    SUNErrCode err = op(x, y, &value);
    if (err == SUN_SUCCESS) { *result = value; }
    return err;
  }

  NV_REQUIRE_REAL(nvIsReal(x) && nvIsReal(y));
  sunscalartype value;
  SUNErrCode err = local ? N_VDotProdLocal(x, y, &value)
                         : N_VDotProd(x, y, &value);
  if (err == SUN_SUCCESS)
  {
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
    nvStoreRealDot(result, value);
#else
    *result = value;
#endif
  }
  return err;
}

SUNErrCode N_VDotProdComplex(N_Vector x, N_Vector y, suncomplextype* result)
{
  return nvDotComplex(x, y, result, 0);
}

SUNErrCode N_VDotProdLocalComplex(N_Vector x, N_Vector y, suncomplextype* result)
{
  return nvDotComplex(x, y, result, 1);
}

static SUNErrCode nvDotMultiComplex(int nvec, N_Vector x, N_Vector* Y,
                                    suncomplextype* result, int local)
{
  SUNErrCode err = nvCheckCount(nvec, sizeof(*result));
  if (err != SUN_SUCCESS) { return err; }
  if (nvec && (!Y || !result)) { return SUN_ERR_ARG_CORRUPT; }

  SUNErrCode (*op)(int, N_Vector, N_Vector*, suncomplextype*) =
    local ? x->ops->nvdotprodmultilocalcomplex : x->ops->nvdotprodmulticomplex;
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  if (!op)
  {
    NV_REQUIRE_REAL(nvIsReal(x) && nvRealArray(nvec, Y));
    sunscalartype empty;
    sunscalartype* scratch = nvec ? malloc((size_t)nvec * sizeof(*scratch))
                                  : &empty;
    if (!scratch) { return SUN_ERR_MALLOC_FAIL; }
    err = local ? N_VDotProdMultiLocal(nvec, x, Y, scratch)
                : N_VDotProdMulti(nvec, x, Y, scratch);
    if (err == SUN_SUCCESS)
    {
      for (int i = 0; i < nvec; i++) { nvStoreRealDot(&result[i], scratch[i]); }
    }
    if (nvec) { free(scratch); }
    return err;
  }
#else
  if (!op) { op = local ? N_VDotProdMultiLocal : N_VDotProdMulti; }
#endif

  suncomplextype empty;
  suncomplextype* scratch = nvec ? malloc((size_t)nvec * sizeof(*scratch))
                                 : &empty;
  if (!scratch) { return SUN_ERR_MALLOC_FAIL; }
  err = op(nvec, x, Y, scratch);
  if (nvec)
  {
    if (err == SUN_SUCCESS)
    {
      memcpy(result, scratch, (size_t)nvec * sizeof(*result));
    }
    free(scratch);
  }
  return err;
}

SUNErrCode N_VDotProdMultiComplex(int nvec, N_Vector x, N_Vector* Y,
                                  suncomplextype* result)
{
  return nvDotMultiComplex(nvec, x, Y, result, 0);
}

SUNErrCode N_VDotProdMultiLocalComplex(int nvec, N_Vector x, N_Vector* Y,
                                       suncomplextype* result)
{
  return nvDotMultiComplex(nvec, x, Y, result, 1);
}

SUNErrCode N_VDotProdMultiAllReduceComplex(int nvec, N_Vector x,
                                           suncomplextype* sum)
{
  SUNErrCode err = nvCheckCount(nvec, sizeof(*sum));
  if (err != SUN_SUCCESS) { return err; }
  if (nvec && !sum) { return SUN_ERR_ARG_CORRUPT; }

  size_t size = (size_t)nvec * sizeof(*sum);

  SUNErrCode (*op)(int, N_Vector,
                   suncomplextype*) = x->ops->nvdotprodmultiallreducecomplex;
  if (!op)
  {
    NV_REQUIRE_REAL(nvIsReal(x));
    if (!x->ops->nvdotprodmultiallreduce) { return SUN_ERR_NOT_IMPLEMENTED; }
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
    /* Another rank may contribute an imaginary part even if this rank has
       none. All ranks must reduce two real values per complex entry. */
    if (nvec > INT_MAX / 2) { return SUN_ERR_ARG_OUTOFRANGE; }
    sunscalartype empty;
    sunscalartype* scratch = nvec ? malloc(size) : &empty;
    if (!scratch) { return SUN_ERR_MALLOC_FAIL; }
    if (nvec) { memcpy(scratch, sum, size); }
    err = N_VDotProdMultiAllReduce(2 * nvec, x, scratch);
    if (nvec)
    {
      if (err == SUN_SUCCESS) { memcpy(sum, scratch, size); }
      free(scratch);
    }
    return err;
#else
    op = N_VDotProdMultiAllReduce;
#endif
  }

  suncomplextype empty;
  suncomplextype* scratch = nvec ? malloc(size) : &empty;
  if (!scratch) { return SUN_ERR_MALLOC_FAIL; }
  if (nvec) { memcpy(scratch, sum, size); }
  err = op(nvec, x, scratch);
  if (nvec)
  {
    if (err == SUN_SUCCESS) { memcpy(sum, scratch, size); }
    free(scratch);
  }
  return err;
}

SUNErrCode N_VLinearCombinationComplex(int nvec, suncomplextype* c, N_Vector* X,
                                       N_Vector z)
{
  SUNErrCode err = nvCheckCount(nvec, sizeof(*c));
  if (err != SUN_SUCCESS) { return err; }
  if (z->ops->nvlinearcombinationcomplex)
  {
    return z->ops->nvlinearcombinationcomplex(nvec, c, X, z);
  }
  if (!nvec) { return SUN_ERR_ARG_OUTOFRANGE; }
  NV_REQUIRE_REAL(nvIsReal(z) && nvRealArray(nvec, X));
  if (!c || !X) { return SUN_ERR_ARG_CORRUPT; }
  if (!z->ops->nvlinearcombination &&
      (!z->ops->nvscale || (nvec > 1 && !z->ops->nvlinearsum)))
  {
    return SUN_ERR_NOT_IMPLEMENTED;
  }
  sunscalartype* coeffs;
  err = nvCoefficients(nvec, c, z, __func__, &coeffs);
  if (err != SUN_SUCCESS) { return err; }
  err = N_VLinearCombination(nvec, coeffs, X, z);
  NV_FREE_COEFFICIENTS(coeffs);
  return err;
}

SUNErrCode N_VScaleAddMultiComplex(int nvec, suncomplextype* a, N_Vector x,
                                   N_Vector* Y, N_Vector* Z)
{
  SUNErrCode err = nvCheckCount(nvec, sizeof(*a));
  if (err != SUN_SUCCESS) { return err; }
  if (x->ops->nvscaleaddmulticomplex)
  {
    return x->ops->nvscaleaddmulticomplex(nvec, a, x, Y, Z);
  }
  NV_REQUIRE_REAL(nvIsReal(x) && nvRealArray(nvec, Y) && nvRealArray(nvec, Z));
  if (nvec && (!a || !Y || !Z)) { return SUN_ERR_ARG_CORRUPT; }
  if (nvec && !x->ops->nvscaleaddmulti && !x->ops->nvlinearsum)
  {
    return SUN_ERR_NOT_IMPLEMENTED;
  }
  sunscalartype* coeffs;
  err = nvCoefficients(nvec, a, x, __func__, &coeffs);
  if (err != SUN_SUCCESS) { return err; }
  err = N_VScaleAddMulti(nvec, coeffs, x, Y, Z);
  NV_FREE_COEFFICIENTS(coeffs);
  return err;
}

SUNErrCode N_VLinearSumVectorArrayComplex(int nvec, SUNComplexCoefficient a,
                                          N_Vector* X, SUNComplexCoefficient b,
                                          N_Vector* Y, N_Vector* Z)
{
  SUNErrCode err = nvCheckCount(nvec, sizeof(*Z));
  if (err != SUN_SUCCESS || !nvec) { return err; }
  if (!Z || !Z[0]) { return SUN_ERR_ARG_CORRUPT; }
  N_Vector z = Z[0];
  if (z->ops->nvlinearsumvectorarraycomplex)
  {
    return z->ops->nvlinearsumvectorarraycomplex(nvec, a, X, b, Y, Z);
  }
  NV_REQUIRE_REAL(nvRealArray(nvec, X) && nvRealArray(nvec, Y) &&
                  nvRealArray(nvec, Z));
  if (!z->ops->nvlinearsumvectorarray && !z->ops->nvlinearsum)
  {
    return SUN_ERR_NOT_IMPLEMENTED;
  }
  return N_VLinearSumVectorArray(nvec, nvCoefficient(a, z, __func__), X,
                                 nvCoefficient(b, z, __func__), Y, Z);
}

SUNErrCode N_VScaleVectorArrayComplex(int nvec, suncomplextype* c, N_Vector* X,
                                      N_Vector* Z)
{
  SUNErrCode err = nvCheckCount(nvec, sizeof(*c));
  if (err != SUN_SUCCESS || !nvec) { return err; }
  if (!Z || !Z[0]) { return SUN_ERR_ARG_CORRUPT; }
  N_Vector z = Z[0];
  if (z->ops->nvscalevectorarraycomplex)
  {
    return z->ops->nvscalevectorarraycomplex(nvec, c, X, Z);
  }
  NV_REQUIRE_REAL(nvRealArray(nvec, X) && nvRealArray(nvec, Z));
  if (!c || !X) { return SUN_ERR_ARG_CORRUPT; }
  if (!z->ops->nvscalevectorarray && !z->ops->nvscale)
  {
    return SUN_ERR_NOT_IMPLEMENTED;
  }
  sunscalartype* coeffs;
  err = nvCoefficients(nvec, c, z, __func__, &coeffs);
  if (err != SUN_SUCCESS) { return err; }
  err = N_VScaleVectorArray(nvec, coeffs, X, Z);
  NV_FREE_COEFFICIENTS(coeffs);
  return err;
}

SUNErrCode N_VConstVectorArrayComplex(int nvec, SUNComplexCoefficient c,
                                      N_Vector* Z)
{
  SUNErrCode err = nvCheckCount(nvec, sizeof(*Z));
  if (err != SUN_SUCCESS || !nvec) { return err; }
  if (!Z || !Z[0]) { return SUN_ERR_ARG_CORRUPT; }
  N_Vector z = Z[0];
  if (z->ops->nvconstvectorarraycomplex)
  {
    return z->ops->nvconstvectorarraycomplex(nvec, c, Z);
  }
  NV_REQUIRE_REAL(nvRealArray(nvec, Z));
  if (!z->ops->nvconstvectorarray && !z->ops->nvconst)
  {
    return SUN_ERR_NOT_IMPLEMENTED;
  }
  return N_VConstVectorArray(nvec, nvCoefficient(c, z, __func__), Z);
}

SUNErrCode N_VScaleAddMultiVectorArrayComplex(int nvec, int nsum,
                                              suncomplextype* a, N_Vector* X,
                                              N_Vector** Y, N_Vector** Z)
{
  SUNErrCode err = nvCheckCount(nvec, sizeof(*X));
  if (err != SUN_SUCCESS) { return err; }
  err = nvCheckCount(nsum, sizeof(*a));
  if (err != SUN_SUCCESS || !nvec) { return err; }
  if (!X || !X[0]) { return SUN_ERR_ARG_CORRUPT; }
  N_Vector x = X[0];
  if (x->ops->nvscaleaddmultivectorarraycomplex)
  {
    return x->ops->nvscaleaddmultivectorarraycomplex(nvec, nsum, a, X, Y, Z);
  }
  NV_REQUIRE_REAL(nvRealArray(nvec, X) && nvRealArray2D(nvec, nsum, Y) &&
                  nvRealArray2D(nvec, nsum, Z));
  if (!nsum) { return SUN_SUCCESS; }
  if (!a || !Y || !Z) { return SUN_ERR_ARG_CORRUPT; }
  if (!x->ops->nvscaleaddmultivectorarray && !x->ops->nvscaleaddmulti &&
      !x->ops->nvlinearsum)
  {
    return SUN_ERR_NOT_IMPLEMENTED;
  }

  /* The regular wrapper does not check its column scratch allocations. */
  N_Vector* columns = NULL;
  if (!x->ops->nvscaleaddmultivectorarray && x->ops->nvscaleaddmulti)
  {
    err = nvCheckCount(nsum, 2 * sizeof(*columns));
    if (err != SUN_SUCCESS) { return err; }
    columns = malloc((size_t)nsum * 2 * sizeof(*columns));
    if (!columns) { return SUN_ERR_MALLOC_FAIL; }
  }
  sunscalartype* coeffs;
  err = nvCoefficients(nsum, a, x, __func__, &coeffs);
  if (err == SUN_SUCCESS)
  {
    if (columns)
    {
      N_Vector* outputs = columns + nsum;
      for (int i = 0; i < nvec && err == SUN_SUCCESS; i++)
      {
        for (int j = 0; j < nsum; j++)
        {
          columns[j] = Y[j][i];
          outputs[j] = Z[j][i];
        }
        err = x->ops->nvscaleaddmulti(nsum, coeffs, X[i], columns, outputs);
      }
    }
    else { err = N_VScaleAddMultiVectorArray(nvec, nsum, coeffs, X, Y, Z); }
    NV_FREE_COEFFICIENTS(coeffs);
  }
  free(columns);
  return err;
}

SUNErrCode N_VLinearCombinationVectorArrayComplex(int nvec, int nsum,
                                                  suncomplextype* c,
                                                  N_Vector** X, N_Vector* Z)
{
  SUNErrCode err = nvCheckCount(nvec, sizeof(*Z));
  if (err != SUN_SUCCESS) { return err; }
  err = nvCheckCount(nsum, sizeof(*c));
  if (err != SUN_SUCCESS || !nvec) { return err; }
  if (!Z || !Z[0]) { return SUN_ERR_ARG_CORRUPT; }
  N_Vector z = Z[0];
  if (z->ops->nvlinearcombinationvectorarraycomplex)
  {
    return z->ops->nvlinearcombinationvectorarraycomplex(nvec, nsum, c, X, Z);
  }
  if (!nsum) { return SUN_ERR_ARG_OUTOFRANGE; }
  NV_REQUIRE_REAL(nvRealArray2D(nvec, nsum, X) && nvRealArray(nvec, Z));
  if (!c || !X) { return SUN_ERR_ARG_CORRUPT; }
  if (!z->ops->nvlinearcombinationvectorarray && !z->ops->nvlinearcombination &&
      (!z->ops->nvscale || (nsum > 1 && !z->ops->nvlinearsum)))
  {
    return SUN_ERR_NOT_IMPLEMENTED;
  }

  N_Vector* column = NULL;
  if (!z->ops->nvlinearcombinationvectorarray && z->ops->nvlinearcombination)
  {
    err = nvCheckCount(nsum, sizeof(*column));
    if (err != SUN_SUCCESS) { return err; }
    column = malloc((size_t)nsum * sizeof(*column));
    if (!column) { return SUN_ERR_MALLOC_FAIL; }
  }
  sunscalartype* coeffs;
  err = nvCoefficients(nsum, c, z, __func__, &coeffs);
  if (err == SUN_SUCCESS)
  {
    if (column)
    {
      for (int i = 0; i < nvec && err == SUN_SUCCESS; i++)
      {
        for (int j = 0; j < nsum; j++) { column[j] = X[j][i]; }
        err = z->ops->nvlinearcombination(nsum, coeffs, column, Z[i]);
      }
    }
    else { err = N_VLinearCombinationVectorArray(nvec, nsum, coeffs, X, Z); }
    NV_FREE_COEFFICIENTS(coeffs);
  }
  free(column);
  return err;
}
