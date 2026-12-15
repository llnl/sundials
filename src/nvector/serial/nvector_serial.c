/* -----------------------------------------------------------------
 * Programmer(s): Scott D. Cohen, Alan C. Hindmarsh, Radu Serban,
 *                Aaron Collier and Mustafa Aggul @ LLNL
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
 * C interface for the Serial NVECTOR.
 * -----------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>

#include <nvector/nvector_serial_deprecated.h>
#include <sundials/priv/sundials_context_impl.h>
#include <sundials/priv/sundials_errors_impl.h>
#include <sundials/sundials_core.h>
#include <sundials/sundials_errors.h>

#include "nvector_serial_impl.h"
#include "sundials_macros.h"

#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
#include <stdint.h>
#include <string.h>
#endif

/* Access the private content directly, not through the compatibility macros. */
#define SERIAL_LENGTH(v) (NV_CONTENT_S(v)->length)
#define SERIAL_OWN_DATA(v) (NV_CONTENT_S(v)->own_data)
#define SERIAL_DATA(v) (NV_CONTENT_S(v)->data)

static SUNErrCode nvBufPack_Serial(N_Vector x, void* buf);
static SUNErrCode nvBufSize_Serial(N_Vector x, sunindextype* size);
static SUNErrCode nvBufUnpack_Serial(N_Vector x, void* buf);
static N_Vector nvCloneEmpty_Serial(N_Vector w);
static N_Vector nvClone_Serial(N_Vector w);
static void nvDestroy_Serial(N_Vector v);
static sunscalartype* nvGetArrayPointer_Serial(N_Vector v);
static sunindextype nvGetLength_Serial(N_Vector v);
static N_Vector_ID nvGetVectorID_Serial(N_Vector v);
static void nvPrintFile_Serial(N_Vector v, FILE* outfile);
static void nvPrint_Serial(N_Vector v);
static void nvSetArrayPointer_Serial(sunscalartype* v_data, N_Vector v);

#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
static SUNPrecision nvGetPrecision_Serial(N_Vector v)
{
  return NV_CONTENT_S(v)->precision;
}

static void* nvGetArrayPointerRaw_Serial(N_Vector v) { return SERIAL_DATA(v); }

static SUNErrCode nvSetArrayPointerRaw_Serial(void* data, N_Vector v);
static N_Vector nvCloneWithPrecision_Serial(N_Vector v, SUNPrecision precision);

static size_t serialLengthLimit(size_t bytes)
{
  const uintmax_t index_max =
    sizeof(sunindextype) == sizeof(int32_t) ? INT32_MAX : INT64_MAX;
  return (size_t)((index_max < SIZE_MAX ? index_max : SIZE_MAX) / bytes);
}

static SUNErrCode serialCheckStorage(sunindextype length,
                                     SUNPrecision precision, SUNContext ctx)
{
  size_t bytes   = serialStorageBytes(precision);
  SUNErrCode err = SUN_SUCCESS;
  if (!bytes) { err = SUN_ERR_ARG_INCOMPATIBLE; }
  else if (length < 0 || (uintmax_t)length > serialLengthLimit(bytes))
  {
    err = SUN_ERR_ARG_OUTOFRANGE;
  }
  if (err != SUN_SUCCESS)
  {
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, NULL, err, ctx);
  }
  return err;
}

static N_Vector serialAllocate(N_Vector v, SUNPrecision precision)
{
  if (!v) { return NULL; }
  NV_CONTENT_S(v)->precision = precision;
  if (SERIAL_LENGTH(v) > 0)
  {
    SERIAL_DATA(v) =
      malloc((size_t)SERIAL_LENGTH(v) * serialStorageBytes(precision));
    if (!SERIAL_DATA(v))
    {
      SUNContext ctx = v->sunctx;
      nvDestroy_Serial(v);
      SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, NULL,
                          SUN_ERR_MALLOC_FAIL, ctx);
      return NULL;
    }
  }
  SERIAL_OWN_DATA(v) = SUNTRUE;
  return v;
}
#endif

/*
 * -----------------------------------------------------------------
 * exported functions
 * -----------------------------------------------------------------
 */

/* ----------------------------------------------------------------------------
 * Function to create a new empty serial vector
 */

#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
static N_Vector serialNewEmpty(sunindextype length, SUNPrecision precision,
                               SUNContext sunctx)
#else
N_Vector N_VNewEmpty_Serial(sunindextype length, SUNContext sunctx)
#endif
{
  SUNFunctionBegin(sunctx);
  N_Vector v;
  N_VectorContent_Serial content;

#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  if (serialCheckStorage(length, precision, sunctx) != SUN_SUCCESS)
  {
    return NULL;
  }
#else
  SUNAssertNull(length >= 0, SUN_ERR_ARG_OUTOFRANGE);
#endif

  /* Create an empty vector object */
  v = NULL;
  v = N_VNewEmpty(sunctx);
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  if (!v) { return NULL; }
#endif
  SUNCheckLastErrNull();

  /* Install the C signatures, including by-value complex coefficients. */

  /* constructors, destructors, and utility operations */
  v->ops->nvgetvectorid     = nvGetVectorID_Serial;
  v->ops->nvclone           = nvClone_Serial;
  v->ops->nvcloneempty      = nvCloneEmpty_Serial;
  v->ops->nvdestroy         = nvDestroy_Serial;
  v->ops->nvgetarraypointer = nvGetArrayPointer_Serial;
  v->ops->nvsetarraypointer = nvSetArrayPointer_Serial;
  v->ops->nvgetlength       = nvGetLength_Serial;
  v->ops->nvgetlocallength  = nvGetLength_Serial;
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  v->ops->nvgetprecision       = nvGetPrecision_Serial;
  v->ops->nvclonewithprecision = nvCloneWithPrecision_Serial;
  v->ops->nvconvert            = serialConvert;
  v->ops->nvgetarraypointerraw = nvGetArrayPointerRaw_Serial;
  v->ops->nvsetarraypointerraw = nvSetArrayPointerRaw_Serial;

  /* Mixed calls may dispatch here even when the owner uses working storage.
     Keep these guarded slots installed independently of the legacy toggles. */
  v->ops->nvlinearsumcomplex            = nvLinearSumComplex_Serial;
  v->ops->nvscalecomplex                = nvScaleComplex_Serial;
  v->ops->nvconstcomplex                = nvConstComplex_Serial;
  v->ops->nvaddconstcomplex             = nvAddConstComplex_Serial;
  v->ops->nvdotprodcomplex              = nvDotProdComplex_Serial;
  v->ops->nvdotprodlocalcomplex         = nvDotProdComplex_Serial;
  v->ops->nvdotprodmulticomplex         = nvDotProdMultiComplex_Serial;
  v->ops->nvdotprodmultilocalcomplex    = nvDotProdMultiComplex_Serial;
  /* Serial has no separate allreduce operation. */
  v->ops->nvlinearcombinationcomplex    = nvLinearCombinationComplex_Serial;
  v->ops->nvscaleaddmulticomplex        = nvScaleAddMultiComplex_Serial;
  v->ops->nvlinearsumvectorarraycomplex = nvLinearSumVectorArrayComplex_Serial;
  v->ops->nvscalevectorarraycomplex     = nvScaleVectorArrayComplex_Serial;
  v->ops->nvconstvectorarraycomplex     = nvConstVectorArrayComplex_Serial;
  v->ops->nvscaleaddmultivectorarraycomplex =
    nvScaleAddMultiVectorArrayComplex_Serial;
  v->ops->nvlinearcombinationvectorarraycomplex =
    nvLinearCombinationVectorArrayComplex_Serial;
#endif

  /* standard vector operations */
  v->ops->nvlinearsum      = nvLinearSum_Serial;
  v->ops->nvconst          = nvConst_Serial;
  v->ops->nvprod           = nvProd_Serial;
  v->ops->nvdiv            = nvDiv_Serial;
  v->ops->nvscale          = nvScale_Serial;
  v->ops->nvabs            = nvAbs_Serial;
  v->ops->nvinv            = nvInv_Serial;
  v->ops->nvaddconst       = nvAddConst_Serial;
  v->ops->nvdotprodreal        = nvDotProdReal_Serial;
  v->ops->nvdotprod = nvDotProd_Serial;
  v->ops->nvmaxnorm        = nvMaxNorm_Serial;
  v->ops->nvwrmsnormmask   = nvWrmsNormMask_Serial;
  v->ops->nvwrmsnorm       = nvWrmsNorm_Serial;
  v->ops->nvmin            = nvMin_Serial;
  v->ops->nvwl2norm        = nvWL2Norm_Serial;
  v->ops->nvl1norm         = nvL1Norm_Serial;
  v->ops->nvcompare        = nvCompare_Serial;
  v->ops->nvinvtest        = nvInvTest_Serial;
  v->ops->nvconstrmask     = nvConstrMask_Serial;
  v->ops->nvminquotient    = nvMinQuotient_Serial;

  /* Fused and vector array optimizations are disabled by default. */
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  N_VEnableFusedOps_Serial(v, SUNFALSE);
#endif

  /* local reduction operations */
  v->ops->nvdotprodlocalreal        = nvDotProdReal_Serial;
  v->ops->nvdotprodlocal = nvDotProd_Serial;
  v->ops->nvmaxnormlocal        = nvMaxNorm_Serial;
  v->ops->nvminlocal            = nvMin_Serial;
  v->ops->nvl1normlocal         = nvL1Norm_Serial;
  v->ops->nvinvtestlocal        = nvInvTest_Serial;
  v->ops->nvconstrmasklocal     = nvConstrMask_Serial;
  v->ops->nvminquotientlocal    = nvMinQuotient_Serial;
  v->ops->nvwsqrsumlocal        = nvWSqrSumLocal_Serial;
  v->ops->nvwsqrsummasklocal    = nvWSqrSumMaskLocal_Serial;

  /* single buffer reduction operations */
  v->ops->nvdotprodmultilocal = nvDotProdMulti_Serial;

  /* XBraid interface operations */
  v->ops->nvbufsize   = nvBufSize_Serial;
  v->ops->nvbufpack   = nvBufPack_Serial;
  v->ops->nvbufunpack = nvBufUnpack_Serial;

  /* debugging functions */
  v->ops->nvprint     = nvPrint_Serial;
  v->ops->nvprintfile = nvPrintFile_Serial;

  /* Create content */
  content = NULL;
  content = (N_VectorContent_Serial)malloc(sizeof *content);
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  if (!content)
  {
    N_VFreeEmpty(v);
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, NULL, SUN_ERR_MALLOC_FAIL,
                        sunctx);
    return NULL;
  }
#else
  SUNAssertNull(content, SUN_ERR_MALLOC_FAIL);
#endif

  /* Attach content */
  v->content = content;

  /* Initialize content */
  content->length    = length;
  content->own_data  = SUNFALSE;
  content->data      = NULL;
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  content->precision = precision;
#else
  content->precision = SUN_PRECISION_WORKING;
#endif

  return (v);
}

#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
N_Vector N_VNewEmpty_Serial(sunindextype length, SUNContext sunctx)
{
  return serialNewEmpty(length, SUN_PRECISION_WORKING, sunctx);
}
#endif

/* ----------------------------------------------------------------------------
 * Function to create a new serial vector
 */

N_Vector N_VNew_Serial(sunindextype length, SUNContext sunctx)
{
  SUNFunctionBegin(sunctx);
  N_Vector v;
  sunscalartype* data;

  SUNAssertNull(length >= 0, SUN_ERR_ARG_OUTOFRANGE);

  v = NULL;
  v = N_VNewEmpty_Serial(length, sunctx);
  SUNCheckLastErrNull();
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  if (!v) { return NULL; }
#endif

  /* Create data */
  data = NULL;
  if (length > 0)
  {
    data = (sunscalartype*)malloc(length * sizeof(sunscalartype));
    SUNAssertNull(data, SUN_ERR_MALLOC_FAIL);
  }

  /* Attach data */
  SERIAL_OWN_DATA(v) = SUNTRUE;
  SERIAL_DATA(v)     = data;

  return (v);
}

/* ----------------------------------------------------------------------------
 * Function to create a serial N_Vector with user data component
 */

N_Vector N_VMake_Serial(sunindextype length, sunscalartype* v_data,
                        SUNContext sunctx)
{
  SUNFunctionBegin(sunctx);
  N_Vector v;

  SUNAssertNull(length >= 0, SUN_ERR_ARG_OUTOFRANGE);

  v = NULL;
  v = N_VNewEmpty_Serial(length, sunctx);
  SUNCheckLastErrNull();
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  if (!v) { return NULL; }
#endif

  if (length > 0)
  {
    /* Attach data */
    SERIAL_OWN_DATA(v) = SUNFALSE;
    SERIAL_DATA(v)     = v_data;
  }

  return (v);
}

N_Vector N_VMakeWithPrecision_Serial(sunindextype length, SUNPrecision precision,
                                     void* v_data, SUNContext sunctx)
{
  if (precision == SUN_PRECISION_WORKING)
  {
    return N_VMake_Serial(length, (sunscalartype*)v_data, sunctx);
  }

#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  N_Vector v = serialNewEmpty(length, precision, sunctx);
  if (!v) { return NULL; }
  if (length > 0) { SERIAL_DATA(v) = v_data; }
  return v;
#else
  SUNHandleErrWithMsg(__LINE__, __func__, __FILE__,
                      "Serial vectors require working precision storage",
                      SUN_ERR_ARG_INCOMPATIBLE, sunctx);
  return NULL;
#endif
}

N_Vector N_VNewWithPrecision_Serial(sunindextype length, SUNPrecision precision,
                                    SUNContext sunctx)
{
  if (precision == SUN_PRECISION_WORKING)
  {
    return N_VNew_Serial(length, sunctx);
  }

#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  return serialAllocate(serialNewEmpty(length, precision, sunctx), precision);
#else
  SUNHandleErrWithMsg(__LINE__, __func__, __FILE__,
                      "Serial vectors require working precision storage",
                      SUN_ERR_ARG_INCOMPATIBLE, sunctx);
  return NULL;
#endif
}

/* ----------------------------------------------------------------
 * Returns vector type ID. Used to identify vector implementation
 * from abstract N_Vector interface.
 */
N_Vector_ID nvGetVectorID_Serial(SUNDIALS_MAYBE_UNUSED N_Vector v)
{
  return SUNDIALS_NVEC_SERIAL;
}

/* ----------------------------------------------------------------------------
 * Function to return number of vector elements
 */
sunindextype nvGetLength_Serial(N_Vector v) { return SERIAL_LENGTH(v); }

sunbooleantype N_VGetOwnData_Serial(N_Vector v) { return SERIAL_OWN_DATA(v); }

/* ----------------------------------------------------------------------------
 * Function to print the a serial vector to stdout
 */

void nvPrint_Serial(N_Vector x)
{
  SUNFunctionBegin(x->sunctx);
  nvPrintFile_Serial(x, stdout);
  SUNCheckLastErrVoid();
}

/* ----------------------------------------------------------------------------
 * Function to print the a serial vector to outfile
 */

void nvPrintFile_Serial(N_Vector x, FILE* outfile)
{
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  if (nvGetPrecision_Serial(x) != SUN_PRECISION_WORKING)
  {
    serialPrint(x, outfile);
    return;
  }
#endif
  sunindextype i, N;
  sunscalartype* xd;

  xd = NULL;

  N  = SERIAL_LENGTH(x);
  xd = SERIAL_DATA(x);

  for (i = 0; i < N; i++)
  {
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    fprintf(outfile, SUN_FORMAT_E " + i" SUN_FORMAT_E "\n", SUN_REAL(xd[i]),
            SUN_IMAG(xd[i]));
#else
    fprintf(outfile, SUN_FORMAT_E "\n", SUN_REAL(xd[i]));
#endif
  }

  return;
}

/*
 * -----------------------------------------------------------------
 * implementation of vector operations
 * -----------------------------------------------------------------
 */

N_Vector nvCloneEmpty_Serial(N_Vector w)
{
  SUNFunctionBegin(w->sunctx);
  N_Vector v;
  N_VectorContent_Serial content;

  /* Create vector */
  v = NULL;
  v = N_VNewEmpty(w->sunctx);
  SUNCheckLastErrNull();

  /* Attach operations */
  SUNCheckCallNull(N_VCopyOps(w, v));

  /* Create content */
  content = NULL;
  content = (N_VectorContent_Serial)malloc(sizeof *content);
  SUNAssertNull(content, SUN_ERR_MALLOC_FAIL);

  /* Attach content */
  v->content = content;

  /* Initialize content */
  content->length    = SERIAL_LENGTH(w);
  content->own_data  = SUNFALSE;
  content->data      = NULL;
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  content->precision = NV_CONTENT_S(w)->precision;
#else
  content->precision = SUN_PRECISION_WORKING;
#endif

  return (v);
}

N_Vector nvClone_Serial(N_Vector w)
{
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  if (nvGetPrecision_Serial(w) != SUN_PRECISION_WORKING)
  {
    return serialAllocate(nvCloneEmpty_Serial(w), nvGetPrecision_Serial(w));
  }
#endif
  SUNFunctionBegin(w->sunctx);
  N_Vector v;
  sunscalartype* data;
  sunindextype length;

  v = NULL;
  v = nvCloneEmpty_Serial(w);
  SUNCheckLastErrNull();

  length = SERIAL_LENGTH(w);

  /* Create data */
  data = NULL;
  if (length > 0)
  {
    data = (sunscalartype*)malloc(length * sizeof(sunscalartype));
    SUNAssertNull(data, SUN_ERR_MALLOC_FAIL);

    /* Attach data */
    SERIAL_OWN_DATA(v) = SUNTRUE;
    SERIAL_DATA(v)     = data;
  }

  return (v);
}

#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
static N_Vector nvCloneWithPrecision_Serial(N_Vector w, SUNPrecision precision)
{
  if (precision == nvGetPrecision_Serial(w)) { return nvClone_Serial(w); }
  if (serialCheckStorage(SERIAL_LENGTH(w), precision, w->sunctx) != SUN_SUCCESS)
  {
    return NULL;
  }
  return serialAllocate(nvCloneEmpty_Serial(w), precision);
}

static SUNErrCode serialRequireWorking(N_Vector v)
{
  if (nvGetPrecision_Serial(v) == SUN_PRECISION_WORKING) { return SUN_SUCCESS; }
  SUNHandleErrWithMsg(__LINE__, __func__, __FILE__,
                      "Legacy array access requires working precision",
                      SUN_ERR_ARG_INCOMPATIBLE, v->sunctx);
  return SUN_ERR_ARG_INCOMPATIBLE;
}
#endif

void nvDestroy_Serial(N_Vector v)
{
  if (v == NULL) { return; }

  /* free content */
  if (v->content != NULL)
  {
    /* free data array if it's owned by the vector */
    if (SERIAL_OWN_DATA(v) && (SERIAL_DATA(v) != NULL))
    {
      free(SERIAL_DATA(v));
      SERIAL_DATA(v) = NULL;
    }
    free(v->content);
    v->content = NULL;
  }

  /* free ops and vector */
  if (v->ops != NULL)
  {
    free(v->ops);
    v->ops = NULL;
  }
  free(v);
  v = NULL;

  return;
}

sunscalartype* nvGetArrayPointer_Serial(N_Vector v)
{
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  if (serialRequireWorking(v) != SUN_SUCCESS) { return NULL; }
#endif
  return ((sunscalartype*)SERIAL_DATA(v));
}

void nvSetArrayPointer_Serial(sunscalartype* v_data, N_Vector v)
{
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  if (serialRequireWorking(v) != SUN_SUCCESS) { return; }
#endif
  if (SERIAL_LENGTH(v) > 0) { SERIAL_DATA(v) = v_data; }

  return;
}

SUNErrCode N_VReplaceArrayPointer_Serial(sunscalartype* v_data, N_Vector v)
{
  SUNFunctionBegin(v ? v->sunctx : NULL);
  SUNErrCode err = SUN_SUCCESS;
  if (!v || !v->ops || !v->ops->nvgetvectorid || !v->content)
  {
    err = SUN_ERR_ARG_CORRUPT;
  }
  else if (N_VGetVectorID(v) != SUNDIALS_NVEC_SERIAL)
  {
    err = SUN_ERR_ARG_WRONGTYPE;
  }
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  else if (serialRequireWorking(v) != SUN_SUCCESS)
  {
    return SUN_ERR_ARG_INCOMPATIBLE;
  }
#endif
  else if (!v_data && SERIAL_LENGTH(v) > 0) { err = SUN_ERR_ARG_CORRUPT; }
  if (err != SUN_SUCCESS)
  {
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, NULL, err, SUNCTX_);
    return err;
  }

  if (v_data == SERIAL_DATA(v)) { return SUN_SUCCESS; }
  if (SERIAL_OWN_DATA(v)) { free(SERIAL_DATA(v)); }
  SERIAL_DATA(v)     = v_data;
  SERIAL_OWN_DATA(v) = SUNFALSE;
  return SUN_SUCCESS;
}

#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
static SUNErrCode nvSetArrayPointerRaw_Serial(void* data, N_Vector v)
{
  if (nvGetPrecision_Serial(v) == SUN_PRECISION_WORKING)
  {
    nvSetArrayPointer_Serial(data, v);
    return SUN_SUCCESS;
  }
  if (SERIAL_LENGTH(v) == 0 || data == SERIAL_DATA(v)) { return SUN_SUCCESS; }
  if (SERIAL_OWN_DATA(v)) { free(SERIAL_DATA(v)); }
  SERIAL_DATA(v)     = data;
  SERIAL_OWN_DATA(v) = SUNFALSE;
  return SUN_SUCCESS;
}
#endif

/*
 * -----------------------------------------------------------------
 * OPTIONAL XBraid interface operations
 * -----------------------------------------------------------------
 */

SUNErrCode nvBufSize_Serial(N_Vector x, sunindextype* size)
{
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  size_t bytes = serialStorageBytes(nvGetPrecision_Serial(x));
  if (!bytes) { return SUN_ERR_ARG_INCOMPATIBLE; }
  if ((uintmax_t)SERIAL_LENGTH(x) > serialLengthLimit(bytes))
  {
    return SUN_ERR_ARG_OUTOFRANGE;
  }
  *size = SERIAL_LENGTH(x) * (sunindextype)bytes;
#else
  *size = SERIAL_LENGTH(x) * (sunindextype)sizeof(sunscalartype);
#endif
  return SUN_SUCCESS;
}

#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
static SUNErrCode serialBufferCopy(N_Vector x, void* buf, sunbooleantype pack)
{
  sunindextype bytes;
  SUNErrCode err = nvBufSize_Serial(x, &bytes);
  if (err != SUN_SUCCESS || bytes == 0) { return err; }
  if (!buf || !SERIAL_DATA(x)) { return SUN_ERR_ARG_CORRUPT; }
  if (pack) { memmove(buf, SERIAL_DATA(x), (size_t)bytes); }
  else { memmove(SERIAL_DATA(x), buf, (size_t)bytes); }
  return SUN_SUCCESS;
}
#endif

SUNErrCode nvBufPack_Serial(N_Vector x, void* buf)
{
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  if (nvGetPrecision_Serial(x) != SUN_PRECISION_WORKING)
  {
    return serialBufferCopy(x, buf, SUNTRUE);
  }
#endif
  SUNFunctionBegin(x->sunctx);
  sunindextype i, N;
  sunscalartype* xd = NULL;
  sunscalartype* bd = NULL;

  SUNAssert(buf, SUN_ERR_ARG_CORRUPT);

  N  = SERIAL_LENGTH(x);
  xd = SERIAL_DATA(x);
  bd = (sunscalartype*)buf;

  for (i = 0; i < N; i++) { bd[i] = xd[i]; }

  return SUN_SUCCESS;
}

SUNErrCode nvBufUnpack_Serial(N_Vector x, void* buf)
{
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
  if (nvGetPrecision_Serial(x) != SUN_PRECISION_WORKING)
  {
    return serialBufferCopy(x, buf, SUNFALSE);
  }
#endif
  SUNFunctionBegin(x->sunctx);
  sunindextype i, N;
  sunscalartype* xd = NULL;
  sunscalartype* bd = NULL;

  SUNAssert(buf, SUN_ERR_ARG_CORRUPT);

  N  = SERIAL_LENGTH(x);
  xd = SERIAL_DATA(x);
  bd = (sunscalartype*)buf;

  for (i = 0; i < N; i++) { xd[i] = bd[i]; }

  return SUN_SUCCESS;
}

/*
 * -----------------------------------------------------------------
 * Enable / Disable fused and vector array operations
 * -----------------------------------------------------------------
 */

/* Generic fallbacks cannot preflight arrays or accumulate before a narrow
   store. In opt-in builds even a working-format vector can dispatch a mixed
   call, so disabling the fast fused slot selects a guarded Serial fallback. */
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
#define SERIAL_OPTION(F) (tf ? F : F##Fallback)
#else
#define SERIAL_OPTION(F) (tf ? F : NULL)
#endif

SUNErrCode N_VEnableFusedOps_Serial(N_Vector v, sunbooleantype tf)
{
  v->ops->nvlinearcombination       = SERIAL_OPTION(nvLinearCombination_Serial);
  v->ops->nvscaleaddmulti           = SERIAL_OPTION(nvScaleAddMulti_Serial);
  v->ops->nvdotprodmulti            = SERIAL_OPTION(nvDotProdMulti_Serial);
  v->ops->nvdotprodmultilocal       = SERIAL_OPTION(nvDotProdMulti_Serial);
  v->ops->nvlinearsumvectorarray   = SERIAL_OPTION(nvLinearSumVectorArray_Serial);
  v->ops->nvscalevectorarray       = SERIAL_OPTION(nvScaleVectorArray_Serial);
  v->ops->nvconstvectorarray       = SERIAL_OPTION(nvConstVectorArray_Serial);
  v->ops->nvwrmsnormvectorarray    = SERIAL_OPTION(nvWrmsNormVectorArray_Serial);
  v->ops->nvwrmsnormmaskvectorarray =
    SERIAL_OPTION(nvWrmsNormMaskVectorArray_Serial);
  v->ops->nvscaleaddmultivectorarray =
    SERIAL_OPTION(nvScaleAddMultiVectorArray_Serial);
  v->ops->nvlinearcombinationvectorarray =
    SERIAL_OPTION(nvLinearCombinationVectorArray_Serial);
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableLinearCombination_Serial(N_Vector v, sunbooleantype tf)
{
  v->ops->nvlinearcombination = SERIAL_OPTION(nvLinearCombination_Serial);
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableScaleAddMulti_Serial(N_Vector v, sunbooleantype tf)
{
  v->ops->nvscaleaddmulti = SERIAL_OPTION(nvScaleAddMulti_Serial);
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableDotProdMulti_Serial(N_Vector v, sunbooleantype tf)
{
  v->ops->nvdotprodmulti      = SERIAL_OPTION(nvDotProdMulti_Serial);
  v->ops->nvdotprodmultilocal = SERIAL_OPTION(nvDotProdMulti_Serial);
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableLinearSumVectorArray_Serial(N_Vector v, sunbooleantype tf)
{
  v->ops->nvlinearsumvectorarray = SERIAL_OPTION(nvLinearSumVectorArray_Serial);
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableScaleVectorArray_Serial(N_Vector v, sunbooleantype tf)
{
  v->ops->nvscalevectorarray = SERIAL_OPTION(nvScaleVectorArray_Serial);
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableConstVectorArray_Serial(N_Vector v, sunbooleantype tf)
{
  v->ops->nvconstvectorarray = SERIAL_OPTION(nvConstVectorArray_Serial);
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableWrmsNormVectorArray_Serial(N_Vector v, sunbooleantype tf)
{
  v->ops->nvwrmsnormvectorarray = SERIAL_OPTION(nvWrmsNormVectorArray_Serial);
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableWrmsNormMaskVectorArray_Serial(N_Vector v, sunbooleantype tf)
{
  v->ops->nvwrmsnormmaskvectorarray =
    SERIAL_OPTION(nvWrmsNormMaskVectorArray_Serial);
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableScaleAddMultiVectorArray_Serial(N_Vector v, sunbooleantype tf)
{
  v->ops->nvscaleaddmultivectorarray =
    SERIAL_OPTION(nvScaleAddMultiVectorArray_Serial);
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableLinearCombinationVectorArray_Serial(N_Vector v,
                                                        sunbooleantype tf)
{
  v->ops->nvlinearcombinationvectorarray =
    SERIAL_OPTION(nvLinearCombinationVectorArray_Serial);
  return SUN_SUCCESS;
}

#undef SERIAL_OPTION

/* Deprecated concrete operation wrappers */

void N_VAbs_Serial(N_Vector x, N_Vector z) { nvAbs_Serial(x, z); }

void N_VAddConst_Serial(N_Vector x, sunscalartype b, N_Vector z)
{
  nvAddConst_Serial(x, b, z);
}

SUNErrCode N_VBufPack_Serial(N_Vector x, void* buf)
{
  return nvBufPack_Serial(x, buf);
}

SUNErrCode N_VBufSize_Serial(N_Vector x, sunindextype* size)
{
  return nvBufSize_Serial(x, size);
}

SUNErrCode N_VBufUnpack_Serial(N_Vector x, void* buf)
{
  return nvBufUnpack_Serial(x, buf);
}

N_Vector N_VCloneEmpty_Serial(N_Vector w) { return nvCloneEmpty_Serial(w); }

N_Vector N_VClone_Serial(N_Vector w) { return nvClone_Serial(w); }

void N_VCompare_Serial(sunrealtype c, N_Vector x, N_Vector z)
{
  nvCompare_Serial(c, x, z);
}

SUNErrCode N_VConstVectorArray_Serial(int nvecs, sunscalartype c, N_Vector* Z)
{
  return nvConstVectorArray_Serial(nvecs, c, Z);
}

void N_VConst_Serial(sunscalartype c, N_Vector z) { nvConst_Serial(c, z); }

sunbooleantype N_VConstrMask_Serial(N_Vector c, N_Vector x, N_Vector m)
{
  return nvConstrMask_Serial(c, x, m);
}

void N_VDestroy_Serial(N_Vector v) { nvDestroy_Serial(v); }

void N_VDiv_Serial(N_Vector x, N_Vector y, N_Vector z)
{
  nvDiv_Serial(x, y, z);
}

SUNErrCode N_VDotProdMulti_Serial(int nvec, N_Vector x, N_Vector* Y,
                                  sunscalartype* dotprods)
{
  return nvDotProdMulti_Serial(nvec, x, Y, dotprods);
}

sunrealtype N_VDotProdReal_Serial(N_Vector x, N_Vector y)
{
  return nvDotProdReal_Serial(x, y);
}

sunscalartype* N_VGetArrayPointer_Serial(N_Vector v)
{
  return nvGetArrayPointer_Serial(v);
}

sunindextype N_VGetLength_Serial(N_Vector v) { return nvGetLength_Serial(v); }

N_Vector_ID N_VGetVectorID_Serial(N_Vector v)
{
  return nvGetVectorID_Serial(v);
}

sunbooleantype N_VInvTest_Serial(N_Vector x, N_Vector z)
{
  return nvInvTest_Serial(x, z);
}

void N_VInv_Serial(N_Vector x, N_Vector z) { nvInv_Serial(x, z); }

sunrealtype N_VL1Norm_Serial(N_Vector x) { return nvL1Norm_Serial(x); }

SUNErrCode N_VLinearCombinationVectorArray_Serial(int nvec, int nsum,
                                                  sunscalartype* c,
                                                  N_Vector** X, N_Vector* Z)
{
  return nvLinearCombinationVectorArray_Serial(nvec, nsum, c, X, Z);
}

SUNErrCode N_VLinearCombination_Serial(int nvec, sunscalartype* c, N_Vector* V,
                                       N_Vector z)
{
  return nvLinearCombination_Serial(nvec, c, V, z);
}

SUNErrCode N_VLinearSumVectorArray_Serial(int nvec, sunscalartype a,
                                          N_Vector* X, sunscalartype b,
                                          N_Vector* Y, N_Vector* Z)
{
  return nvLinearSumVectorArray_Serial(nvec, a, X, b, Y, Z);
}

void N_VLinearSum_Serial(sunscalartype a, N_Vector x, sunscalartype b,
                         N_Vector y, N_Vector z)
{
  nvLinearSum_Serial(a, x, b, y, z);
}

sunrealtype N_VMaxNorm_Serial(N_Vector x) { return nvMaxNorm_Serial(x); }

sunrealtype N_VMinQuotient_Serial(N_Vector num, N_Vector denom)
{
  return nvMinQuotient_Serial(num, denom);
}

sunrealtype N_VMin_Serial(N_Vector x) { return nvMin_Serial(x); }

void N_VPrintFile_Serial(N_Vector v, FILE* outfile)
{
  nvPrintFile_Serial(v, outfile);
}

void N_VPrint_Serial(N_Vector v) { nvPrint_Serial(v); }

void N_VProd_Serial(N_Vector x, N_Vector y, N_Vector z)
{
  nvProd_Serial(x, y, z);
}

SUNErrCode N_VScaleAddMultiVectorArray_Serial(int nvec, int nsum,
                                              sunscalartype* a, N_Vector* X,
                                              N_Vector** Y, N_Vector** Z)
{
  return nvScaleAddMultiVectorArray_Serial(nvec, nsum, a, X, Y, Z);
}

SUNErrCode N_VScaleAddMulti_Serial(int nvec, sunscalartype* a, N_Vector x,
                                   N_Vector* Y, N_Vector* Z)
{
  return nvScaleAddMulti_Serial(nvec, a, x, Y, Z);
}

SUNErrCode N_VScaleVectorArray_Serial(int nvec, sunscalartype* c, N_Vector* X,
                                      N_Vector* Z)
{
  return nvScaleVectorArray_Serial(nvec, c, X, Z);
}

void N_VScale_Serial(sunscalartype c, N_Vector x, N_Vector z)
{
  nvScale_Serial(c, x, z);
}

void N_VSetArrayPointer_Serial(sunscalartype* v_data, N_Vector v)
{
  nvSetArrayPointer_Serial(v_data, v);
}

sunrealtype N_VWL2Norm_Serial(N_Vector x, N_Vector w)
{
  return nvWL2Norm_Serial(x, w);
}

sunrealtype N_VWSqrSumLocal_Serial(N_Vector x, N_Vector w)
{
  return nvWSqrSumLocal_Serial(x, w);
}

sunrealtype N_VWSqrSumMaskLocal_Serial(N_Vector x, N_Vector w, N_Vector id)
{
  return nvWSqrSumMaskLocal_Serial(x, w, id);
}

SUNErrCode N_VWrmsNormMaskVectorArray_Serial(int nvecs, N_Vector* X, N_Vector* W,
                                             N_Vector id, sunrealtype* nrm)
{
  return nvWrmsNormMaskVectorArray_Serial(nvecs, X, W, id, nrm);
}

sunrealtype N_VWrmsNormMask_Serial(N_Vector x, N_Vector w, N_Vector id)
{
  return nvWrmsNormMask_Serial(x, w, id);
}

SUNErrCode N_VWrmsNormVectorArray_Serial(int nvecs, N_Vector* X, N_Vector* W,
                                         sunrealtype* nrm)
{
  return nvWrmsNormVectorArray_Serial(nvecs, X, W, nrm);
}

sunrealtype N_VWrmsNorm_Serial(N_Vector x, N_Vector w)
{
  return nvWrmsNorm_Serial(x, w);
}
