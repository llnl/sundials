/* -----------------------------------------------------------------
 * SUNDIALS Copyright Start
 * Copyright (c) 2025-2026, Lawrence Livermore National Security,
 * University of Maryland Baltimore County, and the SUNDIALS contributors.
 * All rights reserved.
 *
 * See the top-level LICENSE and NOTICE files for details.
 *
 * SPDX-License-Identifier: BSD-3-Clause
 * SUNDIALS Copyright End
 * ----------------------------------------------------------------- */

#include <stdio.h>
#include <stdlib.h>

#include <nvector/nvector_serial.h>
#include <sundials/sundials_math.h>
#include <sunmatrix/sunmatrix_dense.h>

#define CHECK(condition)                                              \
  do {                                                                \
    if (!(condition))                                                 \
    {                                                                 \
      fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); \
      return 1;                                                       \
    }                                                                 \
  }                                                                   \
  while (0)

int test_complex_api_cpp(N_Vector x, N_Vector y, N_Vector z, SUNMatrix A,
                         SUNMatrix B);

static sunscalartype working(suncomplextype value)
{
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
  return value;
#else
  return SUN_REAL(value);
#endif
}

static int test_arithmetic(N_Vector x, N_Vector y, N_Vector* z, SUNMatrix A,
                           SUNMatrix B)
{
  suncomplextype c[] = {SUN_CCONST(2.0, -1.0), SUN_CCONST(-3.0, 2.0)};
  sunscalartype a = working(c[0]), b = working(c[1]);
  sunscalartype u = working(SUN_CCONST(2.0, 3.0));
  sunscalartype v = working(SUN_CCONST(-1.0, 2.0));
  N_Vector X[] = {x, y}, Y[] = {y, x};
  N_Vector* XX[] = {X, Y};
  N_Vector* YY[] = {Y, X};
  N_Vector* ZZ[] = {z, z + 2};
  sunscalartype* z_data[] = {N_VGetArrayPointer(z[0]), N_VGetArrayPointer(z[1]),
                             N_VGetArrayPointer(z[2]), N_VGetArrayPointer(z[3])};
  N_VGetArrayPointer(x)[0] = u;
  N_VGetArrayPointer(y)[0] = v;

  CHECK(N_VConstComplex(c[0], z[0]) == SUN_SUCCESS);
  CHECK(z_data[0][0] == a);
  CHECK(N_VAddConstComplex(x, c[1], z[0]) == SUN_SUCCESS);
  CHECK(z_data[0][0] == u + b);
  CHECK(N_VScaleComplex(c[0], x, z[0]) == SUN_SUCCESS);
  CHECK(z_data[0][0] == a * u);
  CHECK(N_VLinearSumComplex(c[0], x, c[1], y, z[0]) == SUN_SUCCESS);
  CHECK(z_data[0][0] == a * u + b * v);

  z_data[0][0] = 42;
  CHECK(N_VLinearCombinationComplex(2, c, X, z[0]) == SUN_SUCCESS);
  CHECK(z_data[0][0] == a * u + b * v);
  CHECK(N_VScaleAddMultiComplex(2, c, x, Y, z) == SUN_SUCCESS);
  CHECK(z_data[0][0] == a * u + v && z_data[1][0] == b * u + u);
  CHECK(N_VLinearSumVectorArrayComplex(2, c[0], X, c[1], Y, z) == SUN_SUCCESS);
  CHECK(z_data[0][0] == a * u + b * v && z_data[1][0] == a * v + b * u);
  CHECK(N_VScaleVectorArrayComplex(2, c, X, z) == SUN_SUCCESS);
  CHECK(z_data[0][0] == a * u && z_data[1][0] == b * v);
  CHECK(N_VConstVectorArrayComplex(2, c[1], z) == SUN_SUCCESS);
  CHECK(z_data[0][0] == b && z_data[1][0] == b);

  CHECK(N_VScaleAddMultiVectorArrayComplex(2, 2, c, X, YY, ZZ) == SUN_SUCCESS);
  CHECK(z_data[0][0] == a * u + v && z_data[1][0] == a * v + u);
  CHECK(z_data[2][0] == b * u + u && z_data[3][0] == b * v + v);
  CHECK(N_VLinearCombinationVectorArrayComplex(2, 2, c, XX, z) == SUN_SUCCESS);
  CHECK(z_data[0][0] == a * u + b * v && z_data[1][0] == a * v + b * u);

  SM_ELEMENT_D(A, 0, 0) = u;
  SM_ELEMENT_D(B, 0, 0) = v;
  CHECK(SUNMatScaleAddComplex(c[0], A, B) == SUN_SUCCESS);
  CHECK(SM_ELEMENT_D(A, 0, 0) == a * u + v && SM_ELEMENT_D(B, 0, 0) == v);
  CHECK(SUNMatScaleAddIComplex(c[1], A) == SUN_SUCCESS);
  CHECK(SM_ELEMENT_D(A, 0, 0) == b * (a * u + v) + 1);
  return 0;
}

static int test_dot_products(N_Vector x, N_Vector y)
{
  const sunscalartype u = N_VGetArrayPointer(x)[0], v = N_VGetArrayPointer(y)[0];
  const suncomplextype dot      = SUNCONJ(u) * v;
  const suncomplextype multidot = SUNCONJ(v) * u;
  N_Vector Y[]                  = {y, x};
  const suncomplextype sentinel = SUN_CCONST(70.0, -80.0);
  suncomplextype result         = sentinel;
  suncomplextype results[2]     = {sentinel, sentinel};
  sunrealtype real_result       = -100;

  CHECK(N_VDotProdComplex(x, y, &result) == SUN_SUCCESS && result == dot);
  result = sentinel;
  CHECK(N_VDotProdLocalComplex(x, y, &result) == SUN_SUCCESS && result == dot);
  CHECK(N_VDotProdMultiComplex(2, x, Y, results) == SUN_SUCCESS);
  CHECK(results[0] == multidot && results[1] == SUNCONJ(u) * u);
  results[0] = results[1] = sentinel;
  CHECK(N_VDotProdMultiLocalComplex(2, x, Y, results) == SUN_SUCCESS);
  CHECK(results[0] == multidot && results[1] == SUNCONJ(u) * u);

  CHECK(N_VDotProdReal(x, y, &real_result) == SUN_SUCCESS);
  CHECK(real_result == SUN_REAL(dot));
  real_result = -100;
  CHECK(N_VDotProdLocalReal(x, y, &real_result) == SUN_SUCCESS);
  CHECK(real_result == SUN_REAL(dot));
  return 0;
}

#if defined(SUNDIALS_SCALAR_TYPE_REAL)
static SUNPrecision complex_vector_precision(N_Vector v)
{
  (void)v;
  return SUN_PRECISION_COMPLEX_SINGLE;
}

static SUNPrecision complex_matrix_precision(SUNMatrix A)
{
  (void)A;
  return SUN_PRECISION_COMPLEX_SINGLE;
}

static int test_rejection(N_Vector x, N_Vector y, N_Vector* z, SUNMatrix A,
                          SUNMatrix B)
{
  /* Keep legacy kernels installed so an accidental fallback is observable. */
  N_Vector tagged = N_VClone(x);
  CHECK(tagged);
  /* The generic getter rejects vectors tagged with a non-working format. */
  sunscalartype* tagged_data = N_VGetArrayPointer(tagged);
  CHECK(tagged_data);
  /* Exercise the generic fallback, even when built-in complex slots exist. */
  struct N_Vector_Ops_ xops = *x->ops, zops = *z[0]->ops;
  x->ops->nvdotprodmulticomplex = NULL;
  x->ops->nvdotprodmultilocalcomplex = NULL;
  x->ops->nvscaleaddmultivectorarraycomplex = NULL;
  z[0]->ops->nvscalecomplex = NULL;
  z[0]->ops->nvlinearcombinationvectorarraycomplex = NULL;
  tagged->ops->nvconstcomplex = NULL;
  tagged->ops->nvdotprodcomplex = NULL;
  tagged->ops->nvgetprecision = complex_vector_precision;
  tagged_data[0]              = 5;
  suncomplextype c[]          = {SUN_CCONST(2.0, 3.0), SUN_CCONST(-4.0, 5.0)};
  N_Vector X[] = {x, y}, Y[] = {y, tagged};
  N_Vector* XY[]          = {X, Y};
  N_Vector* ZZ[]          = {z, z + 2};
  suncomplextype result[] = {SUN_CCONST(7.0, 8.0), SUN_CCONST(9.0, 10.0)};
  sunscalartype* z_data[] = {N_VGetArrayPointer(z[0]), N_VGetArrayPointer(z[1]),
                             N_VGetArrayPointer(z[2]), N_VGetArrayPointer(z[3])};
  for (int i = 0; i < 4; ++i) { z_data[i][0] = 40 + i; }

  CHECK(N_VScaleComplex(c[0], tagged, z[0]) == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(z_data[0][0] == 40);
  CHECK(N_VConstComplex(c[0], tagged) == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(tagged_data[0] == 5);
  CHECK(N_VDotProdComplex(x, tagged, result) == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(result[0] == SUN_CCONST(7.0, 8.0));
  CHECK(N_VDotProdMultiComplex(2, x, Y, result) == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(result[0] == SUN_CCONST(7.0, 8.0) && result[1] == SUN_CCONST(9.0, 10.0));
  CHECK(N_VDotProdMultiLocalComplex(2, x, Y, result) == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(result[0] == SUN_CCONST(7.0, 8.0) && result[1] == SUN_CCONST(9.0, 10.0));

  /* The first row and column are valid; neither may be written before the
     last nested operand has been checked. */
  CHECK(N_VScaleAddMultiVectorArrayComplex(2, 2, c, X, XY, ZZ) ==
        SUN_ERR_NOT_IMPLEMENTED);
  for (int i = 0; i < 4; ++i) { CHECK(z_data[i][0] == 40 + i); }
  CHECK(N_VLinearCombinationVectorArrayComplex(2, 2, c, XY, z) ==
        SUN_ERR_NOT_IMPLEMENTED);
  CHECK(z_data[0][0] == 40 && z_data[1][0] == 41);

  N_Vector late_outputs[] = {z[2], tagged};
  N_Vector* XX[]          = {X, X};
  ZZ[1]                   = late_outputs;
  CHECK(N_VScaleAddMultiVectorArrayComplex(2, 2, c, X, XX, ZZ) ==
        SUN_ERR_NOT_IMPLEMENTED);
  for (int i = 0; i < 4; ++i) { CHECK(z_data[i][0] == 40 + i); }
  CHECK(tagged_data[0] == 5);

  sunscalartype original                  = SM_ELEMENT_D(A, 0, 0);
  SUNPrecision (*getprecision)(SUNMatrix) = B->ops->getprecision;
  B->ops->getprecision                    = complex_matrix_precision;
  CHECK(SUNMatScaleAddComplex(c[0], A, B) == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(SM_ELEMENT_D(A, 0, 0) == original);
  original = SM_ELEMENT_D(B, 0, 0);
  CHECK(SUNMatScaleAddIComplex(c[0], B) == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(SM_ELEMENT_D(B, 0, 0) == original);
  B->ops->getprecision = getprecision;
  *x->ops = xops;
  *z[0]->ops = zops;
  N_VDestroy(tagged);
  return 0;
}

/* The generic local complex dot of a REAL build falls back to N_VDotProdLocal,
   which accepts a vector with only the real local slot (same format). With
   neither local slot, it records the error and returns NOT_IMPLEMENTED. */
static int test_local_dot_fallback(SUNContext ctx, N_Vector x, N_Vector y)
{
  N_Vector u = N_VClone(x), v = N_VClone(y);
  CHECK(u && v);
  N_VConst(2, u);
  N_VConst(3, v);
  v->ops->nvdotprodlocalcomplex = NULL;
  v->ops->nvdotprodlocal        = NULL;
  const suncomplextype sentinel = SUN_CCONST(70.0, -80.0);
  suncomplextype result         = sentinel;

  CHECK(N_VDotProdLocalComplex(u, v, &result) == SUN_SUCCESS);
  CHECK(result == SUN_CCONST(6.0, 0.0));

  v->ops->nvdotprodlocalreal = NULL;
  result                     = sentinel;
  (void)SUNContext_GetLastError(ctx);
  CHECK(N_VDotProdLocalComplex(u, v, &result) == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(result == sentinel);

  N_VDestroy(v);
  N_VDestroy(u);
  return 0;
}
#endif

static SUNErrCode custom_scale(SUNComplexCoefficient c, N_Vector x, N_Vector z)
{
  (void)x;
  (void)z;
  return c == SUN_CCONST(2.0, -5.0) ? SUN_ERR_OP_FAIL : SUN_ERR_ARG_CORRUPT;
}

static SUNErrCode custom_scale_add_i(SUNComplexCoefficient c, SUNMatrix A)
{
  (void)A;
  return c == SUN_CCONST(-3.0, 4.0) ? SUN_ERR_OP_FAIL : SUN_ERR_ARG_CORRUPT;
}

static SUNErrCode custom_combination(int n, suncomplextype* c, N_Vector* X,
                                     N_Vector z)
{
  (void)z;
  return n == 2 && X[0] == X[1] && c[0] == SUN_CCONST(3.0, -4.0) &&
             c[1] == SUN_CCONST(-2.0, 5.0)
           ? SUN_ERR_OP_FAIL
           : SUN_ERR_ARG_CORRUPT;
}

static SUNErrCode custom_dot_failure(N_Vector x, N_Vector y, suncomplextype* dot)
{
  (void)x;
  (void)y;
  *dot = SUN_CCONST(1.0, 2.0);
  return SUN_ERR_OP_FAIL;
}

static SUNErrCode custom_allreduce(int n, N_Vector x, suncomplextype* values)
{
  if (n != 2 || values[0] != SUN_CCONST(3.0, -4.0) ||
      values[1] != SUN_CCONST(-2.0, 5.0))
  {
    return SUN_ERR_ARG_CORRUPT;
  }
  values[0] *= 2;
  values[1] *= 2;
  if (x->content) { return SUN_ERR_OP_FAIL; }
  return SUN_SUCCESS;
}

static int test_custom_ops(SUNContext ctx, N_Vector x)
{
  N_Vector v = N_VNewEmpty(ctx), w = N_VNewEmpty(ctx);
  SUNMatrix A = SUNMatNewEmpty(ctx), B = SUNMatNewEmpty(ctx);
  CHECK(v && w && A && B);
  CHECK(!v->ops->nvscalecomplex && !v->ops->nvdotprodcomplex &&
        !v->ops->nvlinearcombinationcomplex &&
        !v->ops->nvdotprodmultiallreducecomplex);
  CHECK(!A->ops->scaleaddicomplex);

  v->ops->nvscalecomplex                 = custom_scale;
  v->ops->nvdotprodcomplex               = custom_dot_failure;
  v->ops->nvlinearcombinationcomplex     = custom_combination;
  v->ops->nvdotprodmultiallreducecomplex = custom_allreduce;
  A->ops->scaleaddicomplex               = custom_scale_add_i;
  CHECK(N_VCopyOps(v, w) == SUN_SUCCESS);
  CHECK(SUNMatCopyOps(A, B) == SUN_SUCCESS);
  CHECK(w->ops->nvscalecomplex == custom_scale);
  CHECK(w->ops->nvdotprodcomplex == custom_dot_failure);
  CHECK(w->ops->nvlinearcombinationcomplex == custom_combination);
  CHECK(w->ops->nvdotprodmultiallreducecomplex == custom_allreduce);
  CHECK(B->ops->scaleaddicomplex == custom_scale_add_i);
  CHECK(N_VScaleComplex(SUN_CCONST(2.0, -5.0), x, w) == SUN_ERR_OP_FAIL);
  CHECK(SUNMatScaleAddIComplex(SUN_CCONST(-3.0, 4.0), B) == SUN_ERR_OP_FAIL);
  suncomplextype values[] = {SUN_CCONST(3.0, -4.0), SUN_CCONST(-2.0, 5.0)};
  N_Vector X[]            = {x, x};
  CHECK(N_VLinearCombinationComplex(2, values, X, w) == SUN_ERR_OP_FAIL);
  CHECK(N_VDotProdComplex(x, w, values) == SUN_ERR_OP_FAIL);
  CHECK(values[0] == SUN_CCONST(3.0, -4.0) && values[1] == SUN_CCONST(-2.0, 5.0));
  w->content = values;
  CHECK(N_VDotProdMultiAllReduceComplex(2, w, values) == SUN_ERR_OP_FAIL);
  CHECK(values[0] == SUN_CCONST(3.0, -4.0) && values[1] == SUN_CCONST(-2.0, 5.0));
  w->content = NULL;
  CHECK(N_VDotProdMultiAllReduceComplex(2, w, values) == SUN_SUCCESS);
  CHECK(values[0] == SUN_CCONST(6.0, -8.0) && values[1] == SUN_CCONST(-4.0, 10.0));

  SUNMatFreeEmpty(B);
  SUNMatFreeEmpty(A);
  N_VFreeEmpty(w);
  N_VFreeEmpty(v);
  return 0;
}

int main(void)
{
  SUNContext ctx;
  CHECK(SUNContext_Create(SUN_COMM_NULL, &ctx) == SUN_SUCCESS);
  N_Vector x = N_VNew_Serial(1, ctx), y = N_VNew_Serial(1, ctx);
  N_Vector z[4];
  for (int i = 0; i < 4; ++i) { z[i] = N_VNew_Serial(1, ctx); }
  SUNMatrix A = SUNDenseMatrix(1, 1, ctx), B = SUNDenseMatrix(1, 1, ctx);
  CHECK(x && y && z[0] && z[1] && z[2] && z[3] && A && B);
  CHECK(test_arithmetic(x, y, z, A, B) == 0);
  CHECK(test_dot_products(x, y) == 0);
  CHECK(N_VEnableScaleAddMulti_Serial(x, SUNTRUE) == SUN_SUCCESS);
  CHECK(N_VEnableLinearCombination_Serial(z[0], SUNTRUE) == SUN_SUCCESS);
  CHECK(test_arithmetic(x, y, z, A, B) == 0);
  CHECK(N_VEnableFusedOps_Serial(x, SUNTRUE) == SUN_SUCCESS);
  CHECK(N_VEnableFusedOps_Serial(z[0], SUNTRUE) == SUN_SUCCESS);
  CHECK(test_arithmetic(x, y, z, A, B) == 0);
  CHECK(test_dot_products(x, y) == 0);
  CHECK(test_custom_ops(ctx, x) == 0);
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  CHECK(test_rejection(x, y, z, A, B) == 0);
  CHECK(test_local_dot_fallback(ctx, x, y) == 0);
#endif
  CHECK(test_complex_api_cpp(x, y, z[0], A, B) == 0);

  SUNMatDestroy(B);
  SUNMatDestroy(A);
  for (int i = 0; i < 4; ++i) { N_VDestroy(z[i]); }
  N_VDestroy(y);
  N_VDestroy(x);
  CHECK(SUNContext_Free(&ctx) == SUN_SUCCESS);
  return EXIT_SUCCESS;
}
