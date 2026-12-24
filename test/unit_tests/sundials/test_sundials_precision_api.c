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
 * -----------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>

#include <nvector/nvector_serial.h>
#include <string.h>

#include "sundials_precision_impl.h"
#include <sundials/sundials_errors.h>
#include <sundials/sundials_math.h>
#include <sundials/sundials_nvector_senswrapper.h>
#include <sunmatrix/sunmatrix_band.h>
#include <sunmatrix/sunmatrix_dense.h>
#include <sunmatrix/sunmatrix_sparse.h>

#define CHECK(condition)                                              \
  do {                                                                \
    if (!(condition))                                                 \
    {                                                                 \
      fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); \
      return 1;                                                       \
    }                                                                 \
  }                                                                   \
  while (0)

int check_precision_api_cpp(N_Vector v, void* host, void* device);

#if defined(SUNDIALS_SINGLE_PRECISION) && defined(SUNDIALS_SCALAR_TYPE_REAL)
typedef double alternate_real;
#define ALTERNATE_PRECISION SUN_PRECISION_DOUBLE
#else
typedef float alternate_real;
#define ALTERNATE_PRECISION SUN_PRECISION_SINGLE
#endif

static int test_legacy(SUNContext ctx)
{
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
  sunscalartype data[] = {SUN_CCONST(2.0, 3.0), SUN_CCONST(-4.0, 1.0)};
#else
  sunscalartype data[] = {2, -4};
#endif
  N_Vector v = N_VMakeWithPrecision_Serial(2, SUN_PRECISION_WORKING, data, ctx);
  SUNMatrix A = SUNDenseMatrix(1, 2, ctx);
  CHECK(v && A);
  CHECK(N_VGetPrecision(v) == SUN_PRECISION_WORKING);
  CHECK(SUNMatGetPrecision(A) == SUN_PRECISION_WORKING);
  /* A working-format vector fits the scalar domain in either build; the
     query checks the domain only, so NULL fits too. */
  CHECK(N_VSupportsScalar(v) && N_VSupportsScalar(NULL));
  CHECK(N_VGetArrayPointerRaw(v) == N_VGetArrayPointer(v));
  CHECK(N_VGetDeviceArrayPointerRaw(v) == NULL);
  CHECK(SUNMatGetDataRaw(A) == SUNDenseMatrix_Data(A));
  CHECK(N_VSetDeviceArrayPointerRaw(data, v) == SUN_ERR_NOT_IMPLEMENTED);

  sunscalartype replacement[2];
  CHECK(N_VSetArrayPointerRaw(replacement, v) == SUN_SUCCESS);
  CHECK(N_VGetArrayPointer(v) == replacement);
  CHECK(N_VSetArrayPointerRaw(data, v) == SUN_SUCCESS);

  N_Vector w  = N_VCloneWithPrecision(v, SUN_PRECISION_WORKING);
  SUNMatrix B = SUNMatCloneWithPrecision(A, SUN_PRECISION_WORKING);
  CHECK(w && w != v && N_VGetLength(w) == 2);
  CHECK(B && B != A && SUNDenseMatrix_Rows(B) == 1 &&
        SUNDenseMatrix_Columns(B) == 2);
  CHECK(N_VGetPrecision(w) == SUN_PRECISION_WORKING);
  CHECK(SUNMatGetPrecision(B) == SUN_PRECISION_WORKING);
  sunscalartype* wdata = N_VGetArrayPointer(w);
  sunscalartype* adata = SUNDenseMatrix_Data(A);
  sunscalartype* bdata = SUNDenseMatrix_Data(B);
  CHECK(wdata && wdata != data && bdata && bdata != adata);
  for (int i = 0; i < 2; ++i)
  {
    adata[i] = data[i];
    wdata[i] = bdata[i] = 0;
  }
  CHECK(N_VConvert(v, w) == SUN_SUCCESS);
  CHECK(SUNMatConvert(A, B) == SUN_SUCCESS);
  /* Mismatched shapes must fail before the destination changes, in both
     directions, even when optional error checks are off. */
  SUNMatrix larger = SUNDenseMatrix(2, 2, ctx);
  CHECK(larger);
  SUNDenseMatrix_Data(larger)[0] = 42;
  CHECK(SUNMatConvert(A, larger) == SUN_ERR_ARG_DIMSMISMATCH);
  CHECK(SUNDenseMatrix_Data(larger)[0] == 42);
  CHECK(SUNMatConvert(larger, B) == SUN_ERR_ARG_DIMSMISMATCH);
  SUNMatDestroy(larger);
  for (int i = 0; i < 2; ++i)
  {
    CHECK(wdata[i] == data[i]);
    CHECK(bdata[i] == data[i]);
  }
  CHECK(N_VCloneWithPrecision(v, SUN_PRECISION_HALF) == NULL);
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(SUNMatCloneWithPrecision(A, SUN_PRECISION_HALF) == NULL);
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(N_VMakeWithPrecision_Serial(2, SUN_PRECISION_HALF, data, ctx) == NULL);
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);

  N_VDestroy(w);
  N_VDestroy(v);
  SUNMatDestroy(B);
  SUNMatDestroy(A);
  return 0;
}

struct vector_content
{
  SUNPrecision precision;
  void* host;
  void* device;
  N_Vector expected_source;
  SUNPrecision requested;
  int real_dot_calls;
};

static SUNPrecision vector_precision(N_Vector v)
{
  return ((struct vector_content*)v->content)->precision;
}

static void* get_host(N_Vector v)
{
  return ((struct vector_content*)v->content)->host;
}

static void* get_device(N_Vector v)
{
  return ((struct vector_content*)v->content)->device;
}

static SUNErrCode set_host(void* data, N_Vector v)
{
  ((struct vector_content*)v->content)->host = data;
  return SUN_SUCCESS;
}

static SUNErrCode set_device(void* data, N_Vector v)
{
  ((struct vector_content*)v->content)->device = data;
  return SUN_SUCCESS;
}

static sunscalartype* get_legacy_host(N_Vector v) { return get_host(v); }

static sunscalartype* get_legacy_device(N_Vector v) { return get_device(v); }

static void set_legacy_host(sunscalartype* data, N_Vector v)
{
  set_host(data, v);
}

static void set_legacy_device(sunscalartype* data, N_Vector v)
{
  set_device(data, v);
}

static N_Vector clone_vector(N_Vector v, SUNPrecision precision)
{
  ((struct vector_content*)v->content)->requested = precision;
  return N_VNewEmpty(v->sunctx);
}

static SUNErrCode convert_vector(N_Vector source, N_Vector destination)
{
  struct vector_content* dst = destination->content;
  if (source != dst->expected_source) { return SUN_ERR_ARG_CORRUPT; }
  *(alternate_real*)dst->host =
    (alternate_real)SUN_REAL(N_VGetArrayPointer(source)[0]);
  return SUN_SUCCESS;
}

static sunindextype vector_length(N_Vector v)
{
  (void)v;
  return 1;
}

static sunrealtype real_dot(N_Vector x, N_Vector y)
{
  (void)x;
  ++((struct vector_content*)y->content)->real_dot_calls;
  return SUN_RCONST(6.25);
}

static int test_dot_fallback(N_Vector v, N_Vector w)
{
  struct vector_content x  = {.precision = ALTERNATE_PRECISION};
  struct vector_content* y = w->content;
  v->content               = &x;
  y->precision             = ALTERNATE_PRECISION;

  /* Real storage can supply the scalar result exactly even in a complex build. */
  sunscalartype dot = 0;
  CHECK(N_VDotProd(v, w, &dot) == SUN_SUCCESS);
  CHECK(SUN_REAL(dot) == SUN_RCONST(6.25) && SUN_IMAG(dot) == 0);
  CHECK(y->real_dot_calls == 1);

  N_Vector operands[]  = {v, w};
  sunscalartype dots[] = {0, 0};
  CHECK(N_VDotProdMultiLocal(2, v, operands, dots) == SUN_SUCCESS);
  for (int i = 0; i < 2; ++i)
  {
    CHECK(SUN_REAL(dots[i]) == SUN_RCONST(6.25) && SUN_IMAG(dots[i]) == 0);
  }
  CHECK(x.real_dot_calls == 1 && y->real_dot_calls == 2);

  y->precision = SUN_PRECISION_COMPLEX_SINGLE;
  dot          = 9;
  dots[0]      = 8;
  dots[1]      = 7;
  CHECK(N_VDotProd(v, w, &dot) == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(dot == 9);
  CHECK(N_VDotProdMultiLocal(2, v, operands, dots) == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(dots[0] == 8 && dots[1] == 7);
  x.precision = y->precision;
  CHECK(N_VDotProd(v, w, &dot) == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(dot == 9);
  CHECK(x.real_dot_calls == 1 && y->real_dot_calls == 2);
  v->content = NULL;
  return 0;
}

static int test_custom_vector(SUNContext ctx)
{
  N_Vector v = N_VNewEmpty(ctx);
  N_Vector w = N_VNewEmpty(ctx);
  CHECK(v && w);
  CHECK(!v->ops->nvgetprecision && !v->ops->nvclonewithprecision &&
        !v->ops->nvconvert && !v->ops->nvgetarraypointerraw &&
        !v->ops->nvgetdevicearraypointerraw && !v->ops->nvsetarraypointerraw &&
        !v->ops->nvsetdevicearraypointerraw);
  CHECK(N_VGetPrecision(v) == SUN_PRECISION_WORKING);
  CHECK(N_VCloneWithPrecision(v, SUN_PRECISION_WORKING) == NULL);
  CHECK(N_VGetArrayPointerRaw(v) == NULL &&
        N_VGetDeviceArrayPointerRaw(v) == NULL);
  CHECK(N_VSetArrayPointerRaw(NULL, v) == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(N_VSetDeviceArrayPointerRaw(NULL, v) == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(N_VConvert(v, w) == SUN_ERR_NOT_IMPLEMENTED);

  v->ops->nvgetprecision             = vector_precision;
  v->ops->nvclonewithprecision       = clone_vector;
  v->ops->nvconvert                  = convert_vector;
  v->ops->nvgetarraypointerraw       = get_host;
  v->ops->nvgetdevicearraypointerraw = get_device;
  v->ops->nvsetarraypointerraw       = set_host;
  v->ops->nvsetdevicearraypointerraw = set_device;
  v->ops->nvgetarraypointer          = get_legacy_host;
  v->ops->nvgetdevicearraypointer    = get_legacy_device;
  v->ops->nvsetarraypointer          = set_legacy_host;
  v->ops->nvsetdevicearraypointer    = set_legacy_device;
  v->ops->nvgetlength                = vector_length;
  v->ops->nvgetlocallength           = vector_length;
  v->ops->nvdotprodreal              = real_dot;
  v->ops->nvdotprodlocalreal         = real_dot;

  struct vector_content content = {.precision = ALTERNATE_PRECISION};
  w->content                    = &content;
  CHECK(N_VCopyOps(v, w) == SUN_SUCCESS);
  CHECK(w->ops->nvconvert == convert_vector);
  N_Vector clone = N_VCloneWithPrecision(w, SUN_PRECISION_HALF);
  CHECK(clone && clone != w && content.requested == SUN_PRECISION_HALF);
  N_VDestroy(clone);

  float single[2];
  double dbl[2];
  suncomplexfloat cs[2];
  suncomplexdouble cd[2];

  const struct
  {
    SUNPrecision precision;
    void* host;
    void* device;
  } formats[] = {{SUN_PRECISION_SINGLE, &single[0], &single[1]},
                 {SUN_PRECISION_DOUBLE, &dbl[0], &dbl[1]},
                 {SUN_PRECISION_COMPLEX_SINGLE, &cs[0], &cs[1]},
                 {SUN_PRECISION_COMPLEX_DOUBLE, &cd[0], &cd[1]}};

  for (size_t i = 0; i < sizeof(formats) / sizeof(formats[0]); ++i)
  {
    content.precision = formats[i].precision;
    CHECK(N_VGetPrecision(w) == content.precision);
    CHECK(N_VSetArrayPointerRaw(formats[i].host, w) == SUN_SUCCESS);
    CHECK(N_VSetDeviceArrayPointerRaw(formats[i].device, w) == SUN_SUCCESS);
    CHECK(N_VGetArrayPointerRaw(w) == formats[i].host);
    CHECK(N_VGetDeviceArrayPointerRaw(w) == formats[i].device);

    void* host[]   = {N_VGetArrayPointerSingle(w), N_VGetArrayPointerDouble(w),
                      N_VGetArrayPointerComplexSingle(w),
                      N_VGetArrayPointerComplexDouble(w)};
    void* device[] = {N_VGetDeviceArrayPointerSingle(w),
                      N_VGetDeviceArrayPointerDouble(w),
                      N_VGetDeviceArrayPointerComplexSingle(w),
                      N_VGetDeviceArrayPointerComplexDouble(w)};
    for (size_t j = 0; j < sizeof(formats) / sizeof(formats[0]); ++j)
    {
      CHECK(host[j] == (i == j ? formats[i].host : NULL));
      CHECK(device[j] == (i == j ? formats[i].device : NULL));
    }

    if (content.precision != SUN_PRECISION_WORKING)
    {
      sunscalartype replacement = 0;
      (void)SUNContext_GetLastError(ctx);
      CHECK(N_VGetArrayPointer(w) == NULL);
      CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
      CHECK(N_VGetDeviceArrayPointer(w) == NULL);
      CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
      N_VSetArrayPointer(&replacement, w);
      CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
      N_VSetDeviceArrayPointer(&replacement, w);
      CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
      CHECK(N_VGetArrayPointerRaw(w) == formats[i].host);
      CHECK(N_VGetDeviceArrayPointerRaw(w) == formats[i].device);
    }
  }
  CHECK(check_precision_api_cpp(w, &cd[0], &cd[1]) == 0);

  CHECK(test_dot_fallback(v, w) == 0);
  (void)SUNContext_GetLastError(ctx);

  sunscalartype data = 3;
  N_Vector serial    = N_VMake_Serial(1, &data, ctx);
  CHECK(serial);
  alternate_real converted = -1;
  content.expected_source  = serial;
  content.precision        = ALTERNATE_PRECISION;
  content.host             = &converted;
  CHECK(N_VConvert(serial, w) == SUN_SUCCESS && converted == 3);
  /* The source conversion hook cannot override the destination's policy. */
  CHECK(N_VConvert(w, serial) == SUN_ERR_ARG_INCOMPATIBLE && data == 3);
  w->ops->nvconvert = NULL;
  converted         = -1;
  CHECK(N_VConvert(serial, w) == SUN_ERR_ARG_INCOMPATIBLE && converted == -1);

  CHECK(N_VCopyOps(serial, w) == SUN_SUCCESS);
  CHECK(w->ops->nvgetprecision == serial->ops->nvgetprecision &&
        w->ops->nvclonewithprecision == serial->ops->nvclonewithprecision &&
        w->ops->nvconvert == serial->ops->nvconvert &&
        w->ops->nvgetarraypointerraw == serial->ops->nvgetarraypointerraw &&
        w->ops->nvgetdevicearraypointerraw ==
          serial->ops->nvgetdevicearraypointerraw &&
        w->ops->nvsetarraypointerraw == serial->ops->nvsetarraypointerraw &&
        w->ops->nvsetdevicearraypointerraw ==
          serial->ops->nvsetdevicearraypointerraw);
  N_VDestroy(serial);
  N_VFreeEmpty(w);
  N_VFreeEmpty(v);
  return 0;
}

struct matrix_content
{
  alternate_real value;
  SUNMatrix expected_source;
  SUNPrecision requested;
};

static SUNPrecision matrix_precision(SUNMatrix A)
{
  (void)A;
  return ALTERNATE_PRECISION;
}

static void* matrix_data(SUNMatrix A)
{
  return &((struct matrix_content*)A->content)->value;
}

static SUNMatrix clone_matrix(SUNMatrix A, SUNPrecision precision)
{
  ((struct matrix_content*)A->content)->requested = precision;
  return SUNMatNewEmpty(A->sunctx);
}

static SUNErrCode convert_matrix(SUNMatrix source, SUNMatrix destination)
{
  struct matrix_content* dst = destination->content;
  if (source != dst->expected_source) { return SUN_ERR_ARG_CORRUPT; }
  dst->value = (alternate_real)SUN_REAL(SUNDenseMatrix_Data(source)[0]);
  return SUN_SUCCESS;
}

static int test_custom_matrix(SUNContext ctx)
{
  SUNMatrix A = SUNMatNewEmpty(ctx);
  SUNMatrix B = SUNMatNewEmpty(ctx);
  SUNMatrix D = SUNDenseMatrix(1, 1, ctx);
  CHECK(A && B && D);
  CHECK(!A->ops->getprecision && !A->ops->clonewithprecision &&
        !A->ops->convert && !A->ops->getdataraw);
  CHECK(SUNMatGetPrecision(A) == SUN_PRECISION_WORKING);
  CHECK(SUNMatGetDataRaw(A) == NULL);
  CHECK(SUNMatCloneWithPrecision(A, SUN_PRECISION_WORKING) == NULL);
  CHECK(SUNMatConvert(A, B) == SUN_ERR_ARG_INCOMPATIBLE);

  A->ops->getprecision          = matrix_precision;
  A->ops->clonewithprecision    = clone_matrix;
  A->ops->convert               = convert_matrix;
  A->ops->getdataraw            = matrix_data;
  struct matrix_content content = {-1, D, SUN_PRECISION_NONE};
  B->content                    = &content;
  CHECK(SUNMatCopyOps(A, B) == SUN_SUCCESS);
  CHECK(SUNMatGetPrecision(B) == ALTERNATE_PRECISION);
  CHECK(SUNMatGetDataRaw(B) == &content.value);
  SUNMatrix C = SUNMatCloneWithPrecision(B, SUN_PRECISION_DOUBLE);
  CHECK(C && C != B && content.requested == SUN_PRECISION_DOUBLE);
  SUNMatDestroy(C);

  SUNDenseMatrix_Data(D)[0] = 3;
  CHECK(SUNMatConvert(D, B) == SUN_SUCCESS && content.value == 3);
  CHECK(SUNMatConvert(B, D) == SUN_ERR_ARG_INCOMPATIBLE &&
        SUNDenseMatrix_Data(D)[0] == 3);
  B->ops->convert = NULL;
  content.value   = -1;
  CHECK(SUNMatConvert(D, B) == SUN_ERR_ARG_INCOMPATIBLE && content.value == -1);

  B->ops->getprecision       = NULL;
  B->ops->clonewithprecision = NULL;
  B->ops->getdataraw         = NULL;
  CHECK(SUNMatCopyOps(B, A) == SUN_SUCCESS);
  CHECK(!A->ops->getprecision && !A->ops->clonewithprecision &&
        !A->ops->convert && !A->ops->getdataraw);
  SUNMatDestroy(D);
  SUNMatFreeEmpty(B);
  SUNMatFreeEmpty(A);
  return 0;
}

/* Release a block filled with a pattern. The volatile writes keep the
   compiler from removing the allocation and the pattern. */
static int release_patterned_block(size_t size)
{
  volatile unsigned char* bytes = malloc(size);
  CHECK(bytes);
  for (size_t i = 0; i < size; i++) { bytes[i] = 0xAB; }
  free((void*)bytes);
  return 0;
}

/* A wrapper clone copies only the operations the wrapper defines. Every other
   slot, including the optional precision slots, must be NULL and not heap
   garbage that a solver guard could call. */
static int test_senswrapper_clone(SUNContext ctx)
{
  N_Vector y = N_VNew_Serial(2, ctx);
  CHECK(y);
  N_Vector w = N_VNew_SensWrapper(2, y);
  CHECK(w);

  /* Release blocks of the sizes the clone allocates. malloc often hands
     these blocks back, so any field the clone does not set holds the
     pattern, not zero. */
  for (int k = 0; k < 256; k++)
  {
    CHECK(release_patterned_block(sizeof(struct N_Vector_Ops_)) == 0);
    CHECK(release_patterned_block(sizeof(struct N_Vector_)) == 0);
  }

  N_Vector c = N_VCloneEmpty_SensWrapper(w);
  CHECK(c);

  /* The clone shares the wrapper's context. */
  CHECK(c->sunctx == w->sunctx);

  /* A clone copies only the operations the wrapper defines. Every other
     slot, including the optional precision slots, must be NULL. A solver
     guard calls these slots when they are not NULL. */
  CHECK(!c->ops->nvgetprecision && !c->ops->nvclonewithprecision &&
        !c->ops->nvconvert && !c->ops->nvgetarraypointerraw &&
        !c->ops->nvsetarraypointerraw && !c->ops->nvlinearsumcomplex);
  CHECK(c->ops->nvgetcommunicator == w->ops->nvgetcommunicator);
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  CHECK(c->ops->nvhascomplexdata == w->ops->nvhascomplexdata);
#endif
  CHECK(N_VGetPrecision(c) == SUN_PRECISION_WORKING);

  N_VDestroy(c);
  N_VDestroy(w);
  N_VDestroy(y);
  return 0;
}

#if defined(SUNDIALS_SCALAR_TYPE_REAL)
static sunbooleantype complex_data(N_Vector v)
{
  (void)v;
  return SUNTRUE;
}

static sunbooleantype real_data(N_Vector v)
{
  (void)v;
  return SUNFALSE;
}

static SUNComm child_communicator(N_Vector v)
{
  (void)v;
#if SUNDIALS_MPI_ENABLED
  return MPI_COMM_SELF;
#else
  return 42;
#endif
}

/* The guard must use the optional domain query, not the destructor pointer.
   A vector with the wrapper destructor but a different implementation must
   not be read as wrapper content. */
static int test_senswrapper_domain(SUNContext ctx)
{
  N_Vector fake = N_VNewEmpty(ctx);
  CHECK(fake);
  fake->ops->nvdestroy = N_VDestroy_SensWrapper;
  fake->ops->nvgetprecision = NULL;
  CHECK(sunVectorSupportsScalar(fake));
  N_VFreeEmpty(fake);

  N_Vector real_child = N_VNewEmpty(ctx);
  N_Vector complex_child = N_VNewEmpty(ctx);
  N_Vector comm_child = N_VNewEmpty(ctx);
  CHECK(real_child && complex_child && comm_child);
  real_child->ops->nvhascomplexdata = real_data;
  complex_child->ops->nvhascomplexdata = complex_data;
  comm_child->ops->nvgetcommunicator = child_communicator;

  N_Vector w = N_VNewEmpty_SensWrapper(2, ctx);
  CHECK(w);
  NV_VEC_SW(w, 0) = real_child;
  NV_VEC_SW(w, 1) = complex_child;
  CHECK(w->ops->nvhascomplexdata && w->ops->nvhascomplexdata(w));
  CHECK(!sunVectorSupportsScalar(w) && !N_VSupportsScalar(w));

  /* The wrapper finds a communicator even when an earlier child has none. */
  NV_VEC_SW(w, 1) = comm_child;
  CHECK(N_VGetCommunicator(w) == child_communicator(NULL));

  NV_VEC_SW(w, 1) = real_child;
  CHECK(!w->ops->nvhascomplexdata(w));
  CHECK(sunVectorSupportsScalar(w) && N_VSupportsScalar(w));

  N_VDestroy(w);
  N_VFreeEmpty(real_child);
  N_VFreeEmpty(complex_child);
  N_VFreeEmpty(comm_child);
  return 0;
}
#endif

static int test_matvec_guards(SUNContext ctx)
{
  (void)SUNContext_GetLastError(ctx);
  sunscalartype input        = 2, output;
  alternate_real tagged_data = 17;
  N_Vector x                 = N_VMake_Serial(1, &input, ctx);
  N_Vector y                 = N_VMake_Serial(1, &output, ctx);
  N_Vector tagged = N_VMakeWithPrecision_Serial(1, ALTERNATE_PRECISION,
                                                &tagged_data, ctx);
  struct vector_content mock = {.precision = ALTERNATE_PRECISION,
                                .host      = &tagged_data};
  if (!tagged)
  {
    /* Keep the guard test active in working-only builds. */
    CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
    tagged = N_VNewEmpty(ctx);
    CHECK(tagged);
    tagged->content                = &mock;
    tagged->ops->nvgetarraypointer = get_legacy_host;
    tagged->ops->nvgetlength       = vector_length;
    tagged->ops->nvgetprecision    = vector_precision;
  }
  CHECK(x && y && N_VGetPrecision(tagged) == ALTERNATE_PRECISION);

  SUNMatrix matrices[] = {SUNDenseMatrix(1, 1, ctx), SUNBandMatrix(1, 0, 0, ctx),
                          SUNSparseMatrix(1, 1, 1, SUN_CSC_MAT, ctx),
                          SUNSparseMatrix(1, 1, 1, SUN_CSR_MAT, ctx)};
  typedef SUNErrCode (*Matvec)(SUNMatrix, N_Vector, N_Vector);
  const Matvec products[] = {SUNMatMatvec, SUNMatHermitianTransposeVec};
  for (size_t i = 0; i < sizeof(matrices) / sizeof(matrices[0]); ++i)
  {
    SUNMatrix A = matrices[i];
    CHECK(A);
    for (size_t j = 0; j < sizeof(products) / sizeof(products[0]); ++j)
    {
      output = 23;
      CHECK(products[j](A, tagged, y) == SUN_ERR_ARG_INCOMPATIBLE);
      CHECK(output == 23);
      CHECK(products[j](A, x, tagged) == SUN_ERR_ARG_INCOMPATIBLE);
      CHECK(tagged_data == 17);
      A->ops->getprecision = matrix_precision;
      CHECK(products[j](A, x, y) == SUN_ERR_ARG_INCOMPATIBLE);
      CHECK(output == 23);
      A->ops->getprecision = NULL;
      (void)SUNContext_GetLastError(ctx);
      CHECK(products[j](A, x, y) == SUN_SUCCESS && output == 0);
    }
    SUNMatDestroy(A);
  }

  if (tagged->content == &mock) { N_VFreeEmpty(tagged); }
  else { N_VDestroy(tagged); }
  N_VDestroy(y);
  N_VDestroy(x);
  return 0;
}

int main(void)
{
  SUNContext ctx = NULL;
  CHECK(SUNContext_Create(SUN_COMM_NULL, &ctx) == SUN_SUCCESS);
  CHECK(SUNContext_ClearErrHandlers(ctx) == SUN_SUCCESS);
  int failed = test_legacy(ctx) || test_custom_vector(ctx) ||
               test_custom_matrix(ctx) || test_senswrapper_clone(ctx);
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  failed = failed || test_senswrapper_domain(ctx);
#endif
  failed = failed || test_matvec_guards(ctx);
  CHECK(SUNContext_Free(&ctx) == SUN_SUCCESS);
  return failed ? EXIT_FAILURE : EXIT_SUCCESS;
}
