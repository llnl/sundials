/* -----------------------------------------------------------------
 * Programmer(s): Radu Serban, Aaron Collier, and
 *                David J. Gardner @ LLNL
 *                Daniel R. Reynolds @ UMBC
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
 * This is the implementation file for a generic NVECTOR package.
 * It contains the implementation of the N_Vector operations listed
 * in nvector.h.
 * -----------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>
#include <sundials/priv/sundials_context_impl.h>
#include <sundials/sundials_core.h>
#include <sundials/sundials_nvector.h>

#include "sundials/priv/sundials_errors_impl.h"
#include "sundials/sundials_errors.h"
#include "sundials/sundials_types.h"
#include "sundials_precision_impl.h"

#if defined(SUNDIALS_ENABLE_PROFILING) && !defined(SUNDIALS_CALIPER_ENABLED)
static inline SUNProfiler getSUNProfiler(N_Vector v)
{
  return (v->sunctx->profiler);
}
#endif

/* -----------------------------------------------------------------
 * Methods that are not ops (i.e., non-virtual and not overridable).
 * -----------------------------------------------------------------*/

/* Create an empty NVector object */
N_Vector N_VNewEmpty(SUNContext sunctx)
{
  if (sunctx == NULL) { return NULL; }

  SUNFunctionBegin(sunctx);
  N_Vector v;
  N_Vector_Ops ops;

  /* create vector object */
  v = NULL;
  v = (N_Vector)malloc(sizeof *v);
  SUNAssertNull(v, SUN_ERR_MALLOC_FAIL);

  /* create vector ops structure */
  ops = NULL;
  ops = (N_Vector_Ops)malloc(sizeof *ops);
  SUNAssertNull(ops, SUN_ERR_MALLOC_FAIL);

  /* initialize operations to NULL */

  /*
   * REQUIRED operations.
   *
   * These must be implemented by derivations of the generic N_Vector.
   */

  /* constructors, destructors, and utility operations */
  ops->nvgetvectorid           = NULL;
  ops->nvclone                 = NULL;
  ops->nvcloneempty            = NULL;
  ops->nvdestroy               = NULL;
  ops->nvgetarraypointer       = NULL;
  ops->nvgetdevicearraypointer = NULL;
  ops->nvsetarraypointer       = NULL;
  ops->nvsetdevicearraypointer = NULL;
  ops->nvgetcommunicator       = NULL;
  ops->nvgetlength             = NULL;

  /* standard vector operations */
  ops->nvlinearsum    = NULL;
  ops->nvconst        = NULL;
  ops->nvprod         = NULL;
  ops->nvdiv          = NULL;
  ops->nvscale        = NULL;
  ops->nvabs          = NULL;
  ops->nvinv          = NULL;
  ops->nvaddconst     = NULL;
  ops->nvdotprodreal  = NULL;
  ops->nvdotprod      = NULL;
  ops->nvmaxnorm      = NULL;
  ops->nvwrmsnorm     = NULL;
  ops->nvwrmsnormmask = NULL;
  ops->nvmin          = NULL;
  ops->nvwl2norm      = NULL;
  ops->nvl1norm       = NULL;
  ops->nvcompare      = NULL;
  ops->nvinvtest      = NULL;
  ops->nvconstrmask   = NULL;
  ops->nvminquotient  = NULL;

  /*
   * OPTIONAL operations.
   *
   * These operations provide default implementations that may be overridden.
   */

  /* fused vector operations (optional) */
  ops->nvlinearcombination = NULL;
  ops->nvscaleaddmulti     = NULL;
  ops->nvdotprodmulti      = NULL;

  /* vector array operations (optional) */
  ops->nvlinearsumvectorarray         = NULL;
  ops->nvscalevectorarray             = NULL;
  ops->nvconstvectorarray             = NULL;
  ops->nvwrmsnormvectorarray          = NULL;
  ops->nvwrmsnormmaskvectorarray      = NULL;
  ops->nvscaleaddmultivectorarray     = NULL;
  ops->nvlinearcombinationvectorarray = NULL;

  /*
   * OPTIONAL operations with no default implementation.
   */

  ops->nvgetlocallength = NULL;

  /* local reduction operations (optional) */
  ops->nvdotprodlocalreal = NULL;
  ops->nvdotprodlocal     = NULL;
  ops->nvmaxnormlocal     = NULL;
  ops->nvminlocal         = NULL;
  ops->nvl1normlocal      = NULL;
  ops->nvinvtestlocal     = NULL;
  ops->nvconstrmasklocal  = NULL;
  ops->nvminquotientlocal = NULL;
  ops->nvwsqrsumlocal     = NULL;
  ops->nvwsqrsummasklocal = NULL;

  /* single buffer reduction operations */
  ops->nvdotprodmultilocal     = NULL;
  ops->nvdotprodmultiallreduce = NULL;

  /* XBraid interface operations */
  ops->nvbufsize   = NULL;
  ops->nvbufpack   = NULL;
  ops->nvbufunpack = NULL;

  /* debugging functions */
  ops->nvprint     = NULL;
  ops->nvprintfile = NULL;

  /* storage precision operations */
  ops->nvgetprecision             = NULL;
  ops->nvclonewithprecision       = NULL;
  ops->nvconvert                  = NULL;
  ops->nvgetarraypointerraw       = NULL;
  ops->nvgetdevicearraypointerraw = NULL;
  ops->nvsetarraypointerraw       = NULL;
  ops->nvsetdevicearraypointerraw = NULL;

  /* complex operations */
  ops->nvlinearsumcomplex                    = NULL;
  ops->nvscalecomplex                        = NULL;
  ops->nvconstcomplex                        = NULL;
  ops->nvaddconstcomplex                     = NULL;
  ops->nvdotprodcomplex                      = NULL;
  ops->nvdotprodlocalcomplex                 = NULL;
  ops->nvdotprodmulticomplex                 = NULL;
  ops->nvdotprodmultilocalcomplex            = NULL;
  ops->nvdotprodmultiallreducecomplex        = NULL;
  ops->nvlinearcombinationcomplex            = NULL;
  ops->nvscaleaddmulticomplex                = NULL;
  ops->nvlinearsumvectorarraycomplex         = NULL;
  ops->nvscalevectorarraycomplex             = NULL;
  ops->nvconstvectorarraycomplex             = NULL;
  ops->nvscaleaddmultivectorarraycomplex     = NULL;
  ops->nvlinearcombinationvectorarraycomplex = NULL;
  ops->nvhascomplexdata                      = NULL;

  /* attach ops */
  v->ops = ops;

  /* initialize content and sunctx to NULL */
  v->content = NULL;
  v->sunctx  = sunctx;

  return v;
}

/* Free a generic N_Vector (assumes content is already empty) */
void N_VFreeEmpty(N_Vector v)
{
  if (v == NULL) { return; }

  /* free non-NULL ops structure */
  if (v->ops) { free(v->ops); }
  v->ops = NULL;

  /* free overall N_Vector object and return */
  free(v);

  return;
}

/* Copy a vector 'ops' structure */
SUNErrCode N_VCopyOps(N_Vector w, N_Vector v)
{
  SUNFunctionBegin(w->sunctx);
  /* Check that ops structures exist */
  SUNAssert(w && w->ops && v && v->ops, SUN_ERR_ARG_CORRUPT);

  /* Copy ops from w to v */

  /*
   * REQUIRED operations.
   *
   * These must be implemented by derivations of the generic N_Vector.
   */

  /* constructors, destructors, and utility operations */
  v->ops->nvgetvectorid           = w->ops->nvgetvectorid;
  v->ops->nvclone                 = w->ops->nvclone;
  v->ops->nvcloneempty            = w->ops->nvcloneempty;
  v->ops->nvdestroy               = w->ops->nvdestroy;
  v->ops->nvgetarraypointer       = w->ops->nvgetarraypointer;
  v->ops->nvgetdevicearraypointer = w->ops->nvgetdevicearraypointer;
  v->ops->nvsetarraypointer       = w->ops->nvsetarraypointer;
  v->ops->nvsetdevicearraypointer = w->ops->nvsetdevicearraypointer;
  v->ops->nvgetcommunicator       = w->ops->nvgetcommunicator;
  v->ops->nvgetlength             = w->ops->nvgetlength;
  v->ops->nvgetlocallength        = w->ops->nvgetlocallength;

  /* standard vector operations */
  v->ops->nvlinearsum    = w->ops->nvlinearsum;
  v->ops->nvconst        = w->ops->nvconst;
  v->ops->nvprod         = w->ops->nvprod;
  v->ops->nvdiv          = w->ops->nvdiv;
  v->ops->nvscale        = w->ops->nvscale;
  v->ops->nvabs          = w->ops->nvabs;
  v->ops->nvinv          = w->ops->nvinv;
  v->ops->nvaddconst     = w->ops->nvaddconst;
  v->ops->nvdotprodreal  = w->ops->nvdotprodreal;
  v->ops->nvdotprod      = w->ops->nvdotprod;
  v->ops->nvmaxnorm      = w->ops->nvmaxnorm;
  v->ops->nvwrmsnorm     = w->ops->nvwrmsnorm;
  v->ops->nvwrmsnormmask = w->ops->nvwrmsnormmask;
  v->ops->nvmin          = w->ops->nvmin;
  v->ops->nvwl2norm      = w->ops->nvwl2norm;
  v->ops->nvl1norm       = w->ops->nvl1norm;
  v->ops->nvcompare      = w->ops->nvcompare;
  v->ops->nvinvtest      = w->ops->nvinvtest;
  v->ops->nvconstrmask   = w->ops->nvconstrmask;
  v->ops->nvminquotient  = w->ops->nvminquotient;

  /*
   * OPTIONAL operations.
   *
   * These operations provide default implementations that may be overridden.
   */

  /* fused vector operations */
  v->ops->nvlinearcombination = w->ops->nvlinearcombination;
  v->ops->nvscaleaddmulti     = w->ops->nvscaleaddmulti;
  v->ops->nvdotprodmulti      = w->ops->nvdotprodmulti;

  /* vector array operations */
  v->ops->nvlinearsumvectorarray     = w->ops->nvlinearsumvectorarray;
  v->ops->nvscalevectorarray         = w->ops->nvscalevectorarray;
  v->ops->nvconstvectorarray         = w->ops->nvconstvectorarray;
  v->ops->nvwrmsnormvectorarray      = w->ops->nvwrmsnormvectorarray;
  v->ops->nvwrmsnormmaskvectorarray  = w->ops->nvwrmsnormmaskvectorarray;
  v->ops->nvscaleaddmultivectorarray = w->ops->nvscaleaddmultivectorarray;
  v->ops->nvlinearcombinationvectorarray = w->ops->nvlinearcombinationvectorarray;

  /*
   * OPTIONAL operations with no default implementation.
   */

  /* local reduction operations */
  v->ops->nvdotprodlocalreal = w->ops->nvdotprodlocalreal;
  v->ops->nvdotprodlocal     = w->ops->nvdotprodlocal;
  v->ops->nvmaxnormlocal     = w->ops->nvmaxnormlocal;
  v->ops->nvminlocal         = w->ops->nvminlocal;
  v->ops->nvl1normlocal      = w->ops->nvl1normlocal;
  v->ops->nvinvtestlocal     = w->ops->nvinvtestlocal;
  v->ops->nvconstrmasklocal  = w->ops->nvconstrmasklocal;
  v->ops->nvminquotientlocal = w->ops->nvminquotientlocal;
  v->ops->nvwsqrsumlocal     = w->ops->nvwsqrsumlocal;
  v->ops->nvwsqrsummasklocal = w->ops->nvwsqrsummasklocal;

  /* single buffer reduction operations */
  v->ops->nvdotprodmultilocal     = w->ops->nvdotprodmultilocal;
  v->ops->nvdotprodmultiallreduce = w->ops->nvdotprodmultiallreduce;

  /* XBraid interface operations */
  v->ops->nvbufsize   = w->ops->nvbufsize;
  v->ops->nvbufpack   = w->ops->nvbufpack;
  v->ops->nvbufunpack = w->ops->nvbufunpack;

  /* debugging functions  */
  v->ops->nvprint     = w->ops->nvprint;
  v->ops->nvprintfile = w->ops->nvprintfile;

  /* storage precision operations */
  v->ops->nvgetprecision             = w->ops->nvgetprecision;
  v->ops->nvclonewithprecision       = w->ops->nvclonewithprecision;
  v->ops->nvconvert                  = w->ops->nvconvert;
  v->ops->nvgetarraypointerraw       = w->ops->nvgetarraypointerraw;
  v->ops->nvgetdevicearraypointerraw = w->ops->nvgetdevicearraypointerraw;
  v->ops->nvsetarraypointerraw       = w->ops->nvsetarraypointerraw;
  v->ops->nvsetdevicearraypointerraw = w->ops->nvsetdevicearraypointerraw;

  /* complex operations */
  v->ops->nvlinearsumcomplex         = w->ops->nvlinearsumcomplex;
  v->ops->nvscalecomplex             = w->ops->nvscalecomplex;
  v->ops->nvconstcomplex             = w->ops->nvconstcomplex;
  v->ops->nvaddconstcomplex          = w->ops->nvaddconstcomplex;
  v->ops->nvdotprodcomplex           = w->ops->nvdotprodcomplex;
  v->ops->nvdotprodlocalcomplex      = w->ops->nvdotprodlocalcomplex;
  v->ops->nvdotprodmulticomplex      = w->ops->nvdotprodmulticomplex;
  v->ops->nvdotprodmultilocalcomplex = w->ops->nvdotprodmultilocalcomplex;
  v->ops->nvdotprodmultiallreducecomplex = w->ops->nvdotprodmultiallreducecomplex;
  v->ops->nvlinearcombinationcomplex    = w->ops->nvlinearcombinationcomplex;
  v->ops->nvscaleaddmulticomplex        = w->ops->nvscaleaddmulticomplex;
  v->ops->nvlinearsumvectorarraycomplex = w->ops->nvlinearsumvectorarraycomplex;
  v->ops->nvscalevectorarraycomplex     = w->ops->nvscalevectorarraycomplex;
  v->ops->nvconstvectorarraycomplex     = w->ops->nvconstvectorarraycomplex;
  v->ops->nvscaleaddmultivectorarraycomplex =
    w->ops->nvscaleaddmultivectorarraycomplex;
  v->ops->nvlinearcombinationvectorarraycomplex =
    w->ops->nvlinearcombinationvectorarraycomplex;
  v->ops->nvhascomplexdata = w->ops->nvhascomplexdata;

  return SUN_SUCCESS;
}

/* -----------------------------------------------------------------
 * Functions in the 'ops' structure
 * -----------------------------------------------------------------*/

N_Vector_ID N_VGetVectorID(N_Vector w) { return (w->ops->nvgetvectorid(w)); }

N_Vector N_VClone(N_Vector w)
{
  N_Vector result = NULL;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(w));
  result = w->ops->nvclone(w);
  if (result) { result->sunctx = w->sunctx; }
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(w));
  return result;
}

N_Vector N_VCloneEmpty(N_Vector w)
{
  N_Vector result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(w));
  result = w->ops->nvcloneempty(w);
  if (result) { result->sunctx = w->sunctx; }
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(w));
  return result;
}

void N_VDestroy(N_Vector v)
{
  if (v == NULL) { return; }

  /* if the destroy operation exists use it */
  if (v->ops && v->ops->nvdestroy) { v->ops->nvdestroy(v); }
  else
  {
    /* if we reach this point, either ops == NULL or nvdestroy == NULL,
      try to cleanup by freeing the content, ops, and vector */
    if (v->content)
    {
      free(v->content);
      v->content = NULL;
    }
    if (v->ops)
    {
      free(v->ops);
      v->ops = NULL;
    }
    free(v);
    v = NULL;
  }

  return;
}

SUNPrecision N_VGetPrecision(N_Vector v)
{
  if (!v || !v->ops || !v->sunctx) { return SUN_PRECISION_NONE; }
  if (v->ops->nvgetprecision) { return v->ops->nvgetprecision(v); }
  return SUN_PRECISION_WORKING;
}

N_Vector N_VCloneWithPrecision(N_Vector v, SUNPrecision precision)
{
  if (!v || !v->sunctx) { return NULL; }
  if (!v->ops)
  {
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, "Invalid vector operations",
                        SUN_ERR_ARG_CORRUPT, v->sunctx);
    return NULL;
  }
  if (SUNPrecision_GetDescriptor(v->sunctx, precision))
  {
    if (v->ops->nvclonewithprecision)
    {
      SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(v));
      N_Vector result = v->ops->nvclonewithprecision(v, precision);
      SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(v));
      if (result) { result->sunctx = v->sunctx; }
      return result;
    }
    if (v->ops->nvclone && precision == N_VGetPrecision(v))
    {
      return N_VClone(v);
    }
  }

  SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, "Unsupported clone precision",
                      SUN_ERR_ARG_INCOMPATIBLE, v->sunctx);
  return NULL;
}

SUNErrCode N_VConvert(N_Vector source, N_Vector destination)
{
  if (!source || !source->ops || !source->sunctx || !destination ||
      !destination->ops || !destination->sunctx)
  {
    return SUN_ERR_ARG_CORRUPT;
  }
  SUNPrecision src_precision = N_VGetPrecision(source);
  SUNPrecision dst_precision = N_VGetPrecision(destination);
  if (!SUNPrecision_GetDescriptor(source->sunctx, src_precision) ||
      !SUNPrecision_GetDescriptor(destination->sunctx, dst_precision))
  {
    return SUN_ERR_ARG_INCOMPATIBLE;
  }
  if (source == destination) { return SUN_SUCCESS; }
  if (!source->ops->nvgetlength || !destination->ops->nvgetlength ||
      !source->ops->nvgetlocallength || !destination->ops->nvgetlocallength)
  {
    return SUN_ERR_NOT_IMPLEMENTED;
  }
  if (N_VGetLength(source) != N_VGetLength(destination) ||
      N_VGetLocalLength(source) != N_VGetLocalLength(destination))
  {
    return SUN_ERR_ARG_INCOMPATIBLE;
  }
  if (destination->ops->nvconvert)
  {
    SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(destination));
    SUNErrCode err = destination->ops->nvconvert(source, destination);
    SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(destination));
    return err;
  }
  if (src_precision == dst_precision && destination->ops->nvscale &&
      destination->ops->nvscale == source->ops->nvscale)
  {
    N_VScale(SUN_RCONST(1.0), source, destination);
    return SUN_SUCCESS;
  }

  return SUN_ERR_ARG_INCOMPATIBLE;
}

static inline sunbooleantype nvHasWorkingPrecision(N_Vector v)
{
  return !v->ops->nvgetprecision ||
         v->ops->nvgetprecision(v) == SUN_PRECISION_WORKING;
}

static inline sunbooleantype nvCheckLegacyArrayPrecision(N_Vector v,
                                                         const char* func)
{
  if (!v || !v->ops) { return SUNFALSE; }
  if (nvHasWorkingPrecision(v)) { return SUNTRUE; }
  SUNHandleErrWithMsg(__LINE__, func, __FILE__,
                      "Legacy array access requires working precision",
                      SUN_ERR_ARG_INCOMPATIBLE, v->sunctx);
  return SUNFALSE;
}

sunscalartype* N_VGetArrayPointer(N_Vector v)
{
  if (!nvCheckLegacyArrayPrecision(v, __func__) || !v->ops->nvgetarraypointer)
  {
    return NULL;
  }
  return v->ops->nvgetarraypointer(v);
}

sunscalartype* N_VGetDeviceArrayPointer(N_Vector v)
{
  if (!nvCheckLegacyArrayPrecision(v, __func__) ||
      !v->ops->nvgetdevicearraypointer)
  {
    return NULL;
  }
  return v->ops->nvgetdevicearraypointer(v);
}

void N_VSetArrayPointer(sunscalartype* v_data, N_Vector v)
{
  if (nvCheckLegacyArrayPrecision(v, __func__) && v->ops->nvsetarraypointer)
  {
    v->ops->nvsetarraypointer(v_data, v);
  }
}

void N_VSetDeviceArrayPointer(sunscalartype* d_vdata, N_Vector v)
{
  if (nvCheckLegacyArrayPrecision(v, __func__) && v->ops->nvsetdevicearraypointer)
  {
    v->ops->nvsetdevicearraypointer(d_vdata, v);
  }
}

void* N_VGetArrayPointerRaw(N_Vector v)
{
  if (!v || !v->ops) { return NULL; }
  if (v->ops->nvgetarraypointerraw) { return v->ops->nvgetarraypointerraw(v); }
  return v->ops->nvgetarraypointer && nvHasWorkingPrecision(v)
           ? v->ops->nvgetarraypointer(v)
           : NULL;
}

void* N_VGetDeviceArrayPointerRaw(N_Vector v)
{
  if (!v || !v->ops) { return NULL; }
  if (v->ops->nvgetdevicearraypointerraw)
  {
    return v->ops->nvgetdevicearraypointerraw(v);
  }
  return v->ops->nvgetdevicearraypointer && nvHasWorkingPrecision(v)
           ? v->ops->nvgetdevicearraypointer(v)
           : NULL;
}

static SUNErrCode nvSetArrayPointerRaw(void* data, N_Vector v,
                                       sunbooleantype device)
{
  if (!v || !v->ops) { return SUN_ERR_ARG_CORRUPT; }
  SUNErrCode (*setraw)(void*, N_Vector) =
    device ? v->ops->nvsetdevicearraypointerraw : v->ops->nvsetarraypointerraw;
  if (setraw) { return setraw(data, v); }
  void (*set)(sunscalartype*, N_Vector) = device ? v->ops->nvsetdevicearraypointer
                                                 : v->ops->nvsetarraypointer;
  if (set && nvHasWorkingPrecision(v))
  {
    set(data, v);
    return SUN_SUCCESS;
  }

  return SUN_ERR_NOT_IMPLEMENTED;
}

SUNErrCode N_VSetArrayPointerRaw(void* data, N_Vector v)
{
  return nvSetArrayPointerRaw(data, v, SUNFALSE);
}

SUNErrCode N_VSetDeviceArrayPointerRaw(void* data, N_Vector v)
{
  return nvSetArrayPointerRaw(data, v, SUNTRUE);
}

static void* nvGetArrayPointerTyped(N_Vector v, SUNPrecision precision,
                                    sunbooleantype device, const char* func)
{
  if (!v || !v->ops) { return NULL; }
  if (N_VGetPrecision(v) != precision)
  {
    SUNHandleErrWithMsg(__LINE__, func, __FILE__,
                        "Vector precision does not match",
                        SUN_ERR_ARG_INCOMPATIBLE, v->sunctx);
    return NULL;
  }
  return device ? N_VGetDeviceArrayPointerRaw(v) : N_VGetArrayPointerRaw(v);
}

float* N_VGetArrayPointerSingle(N_Vector v)
{
  return nvGetArrayPointerTyped(v, SUN_PRECISION_SINGLE, SUNFALSE, __func__);
}

double* N_VGetArrayPointerDouble(N_Vector v)
{
  return nvGetArrayPointerTyped(v, SUN_PRECISION_DOUBLE, SUNFALSE, __func__);
}

suncomplexfloat* N_VGetArrayPointerComplexSingle(N_Vector v)
{
  return nvGetArrayPointerTyped(v, SUN_PRECISION_COMPLEX_SINGLE, SUNFALSE,
                                __func__);
}

suncomplexdouble* N_VGetArrayPointerComplexDouble(N_Vector v)
{
  return nvGetArrayPointerTyped(v, SUN_PRECISION_COMPLEX_DOUBLE, SUNFALSE,
                                __func__);
}

float* N_VGetDeviceArrayPointerSingle(N_Vector v)
{
  return nvGetArrayPointerTyped(v, SUN_PRECISION_SINGLE, SUNTRUE, __func__);
}

double* N_VGetDeviceArrayPointerDouble(N_Vector v)
{
  return nvGetArrayPointerTyped(v, SUN_PRECISION_DOUBLE, SUNTRUE, __func__);
}

suncomplexfloat* N_VGetDeviceArrayPointerComplexSingle(N_Vector v)
{
  return nvGetArrayPointerTyped(v, SUN_PRECISION_COMPLEX_SINGLE, SUNTRUE,
                                __func__);
}

suncomplexdouble* N_VGetDeviceArrayPointerComplexDouble(N_Vector v)
{
  return nvGetArrayPointerTyped(v, SUN_PRECISION_COMPLEX_DOUBLE, SUNTRUE,
                                __func__);
}

SUNComm N_VGetCommunicator(N_Vector v)
{
  if (v->ops->nvgetcommunicator) { return (v->ops->nvgetcommunicator(v)); }
  else { return (SUN_COMM_NULL); }
}

sunindextype N_VGetLength(N_Vector v)
{
  return ((sunindextype)v->ops->nvgetlength(v));
}

sunindextype N_VGetLocalLength(N_Vector v)
{
  return ((sunindextype)v->ops->nvgetlocallength(v));
}

/* -----------------------------------------------------------------
 * standard vector operations
 * -----------------------------------------------------------------*/

void N_VLinearSum(sunscalartype a, N_Vector x, sunscalartype b, N_Vector y,
                  N_Vector z)
{
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  z->ops->nvlinearsum(a, x, b, y, z);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return;
}

void N_VConst(sunscalartype c, N_Vector z)
{
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(z));
  z->ops->nvconst(c, z);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(z));
  return;
}

void N_VProd(N_Vector x, N_Vector y, N_Vector z)
{
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  z->ops->nvprod(x, y, z);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return;
}

void N_VDiv(N_Vector x, N_Vector y, N_Vector z)
{
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  z->ops->nvdiv(x, y, z);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return;
}

void N_VScale(sunscalartype c, N_Vector x, N_Vector z)
{
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  z->ops->nvscale(c, x, z);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return;
}

void N_VAbs(N_Vector x, N_Vector z)
{
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  z->ops->nvabs(x, z);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return;
}

void N_VInv(N_Vector x, N_Vector z)
{
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  z->ops->nvinv(x, z);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return;
}

void N_VAddConst(N_Vector x, sunscalartype b, N_Vector z)
{
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  z->ops->nvaddconst(x, b, z);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return;
}

static SUNPrecision nvGetRealPrecision(N_Vector v)
{
  SUNPrecision precision = N_VGetPrecision(v);
  if (precision == SUN_PRECISION_NONE) { return SUN_PRECISION_NONE; }
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  if (precision == SUN_PRECISION_WORKING) { return precision; }
#endif
  const SUNPrecisionDescriptor* desc = SUNPrecision_GetDescriptor(v->sunctx,
                                                                  precision);
  return desc && desc->domain == SUN_PRECISION_DOMAIN_REAL ? precision
                                                           : SUN_PRECISION_NONE;
}

/* How a scalar dot (global or local) is computed for vectors like v. This one
   rule backs both the N_VSupportsDotProd* queries and the N_VDotProd*
   dispatch, so the two cannot drift: use the scalar slot if it exists,
   otherwise the real slot if v stores a real format. The real path also needs
   the other operand to have the same real format; dispatch checks that. */
typedef enum
{
  NV_DOT_NONE,
  NV_DOT_SCALAR,
  NV_DOT_REAL
} nvDotPath;

static nvDotPath nvSelectDotPath(N_Vector v, sunbooleantype has_scalar_slot,
                                 sunbooleantype has_real_slot)
{
  if (has_scalar_slot) { return NV_DOT_SCALAR; }
  if (has_real_slot && nvGetRealPrecision(v) != SUN_PRECISION_NONE)
  {
    return NV_DOT_REAL;
  }
  return NV_DOT_NONE;
}

static nvDotPath nvDotPathGlobal(N_Vector v)
{
  return nvSelectDotPath(v, v->ops->nvdotprod != NULL,
                         v->ops->nvdotprodreal != NULL);
}

static nvDotPath nvDotPathLocal(N_Vector v)
{
  return nvSelectDotPath(v, v->ops->nvdotprodlocal != NULL,
                         v->ops->nvdotprodlocalreal != NULL);
}

sunbooleantype N_VSupportsDotProd(N_Vector v)
{
  if (!v || !v->ops) { return SUNFALSE; }
  return nvDotPathGlobal(v) != NV_DOT_NONE;
}

sunbooleantype N_VSupportsDotProdLocal(N_Vector v)
{
  if (!v || !v->ops) { return SUNFALSE; }
  return nvDotPathLocal(v) != NV_DOT_NONE;
}

/* Scalar-domain compatibility, not the presence of an operand: a NULL vector
   is compatible. Composite vectors answer from a value cached (and, for
   MPIManyVector, agreed across ranks) at construction, so this never enters
   a collective. */
sunbooleantype N_VSupportsScalar(N_Vector v)
{
  return sunVectorSupportsScalar(v);
}

/* Real dot slots return a value, so composite vectors report child failures
   through the context. Clear the last error before the call so that a
   failure is detected even when an earlier error is still pending; a new
   negative value is the failure. If nothing new was recorded, restore the
   earlier value. */
static inline sunrealtype nvCallRealDotSlot(sunrealtype (*slot)(N_Vector,
                                                                N_Vector),
                                            N_Vector x, N_Vector y,
                                            SUNErrCode* err)
{
  SUNContext sunctx   = x->sunctx;
  SUNErrCode saved    = sunctx->last_err;
  sunctx->last_err    = SUN_SUCCESS;
  sunrealtype result  = slot(x, y);
  SUNErrCode recorded = sunctx->last_err;
  if (recorded == SUN_SUCCESS) { sunctx->last_err = saved; }
  *err = recorded < 0 ? recorded : SUN_SUCCESS;
  return result;
}

SUNErrCode N_VDotProdReal(N_Vector x, N_Vector y, sunrealtype* result)
{
  SUNErrCode err = SUN_SUCCESS;
  if (!result)
  {
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, "result is NULL",
                        SUN_ERR_ARG_CORRUPT, x->sunctx);
    return SUN_ERR_ARG_CORRUPT;
  }
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  if (y->ops->nvdotprodreal)
  {
    *result = nvCallRealDotSlot(y->ops->nvdotprodreal, x, y, &err);
  }
  else if (y->ops->nvdotprod)
  {
    /* Re(x^H y) is the exact real dot for every format. Call the slot, not
       N_VDotProd, which falls back to this function. */
    sunscalartype scalar_result;
    err = y->ops->nvdotprod(x, y, &scalar_result);
    if (err == SUN_SUCCESS) { *result = SUN_REAL(scalar_result); }
  }
  else
  {
    err = SUN_ERR_NOT_IMPLEMENTED;
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__,
                        "Real dot product is not implemented", err, x->sunctx);
  }
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return err;
}

SUNErrCode N_VDotProd(N_Vector x, N_Vector y, sunscalartype* result)
{
  SUNErrCode err = SUN_SUCCESS;
  if (!result)
  {
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, "result is NULL",
                        SUN_ERR_ARG_CORRUPT, x->sunctx);
    return SUN_ERR_ARG_CORRUPT;
  }
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  nvDotPath path = nvDotPathGlobal(y);
  if (path == NV_DOT_SCALAR) { err = y->ops->nvdotprod(x, y, result); }
  else
  {
    /* A real dot is an exact fallback for matching real formats. The
       build's scalar type alone cannot tell us what x and y store. Call the
       slot, not N_VDotProdReal, which falls back to the scalar slot. */
    if (path == NV_DOT_REAL && nvGetRealPrecision(x) == nvGetRealPrecision(y))
    {
      sunrealtype real_result = nvCallRealDotSlot(y->ops->nvdotprodreal, x, y,
                                                  &err);
      if (err == SUN_SUCCESS) { *result = real_result; }
    }
    else
    {
      err = SUN_ERR_NOT_IMPLEMENTED;
      SUNHandleErrWithMsg(__LINE__, __func__, __FILE__,
                          "Scalar dot fallback requires a real dot slot and "
                          "matching real formats",
                          err, x->sunctx);
    }
  }
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return err;
}

sunrealtype N_VMaxNorm(N_Vector x)
{
  sunrealtype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  result = ((sunrealtype)x->ops->nvmaxnorm(x));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (result);
}

sunrealtype N_VWrmsNorm(N_Vector x, N_Vector w)
{
  sunrealtype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  result = ((sunrealtype)x->ops->nvwrmsnorm(x, w));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (result);
}

sunrealtype N_VWrmsNormMask(N_Vector x, N_Vector w, N_Vector id)
{
  sunrealtype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  result = ((sunrealtype)x->ops->nvwrmsnormmask(x, w, id));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (result);
}

sunrealtype N_VMin(N_Vector x)
{
  sunrealtype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  result = ((sunrealtype)x->ops->nvmin(x));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (result);
}

sunrealtype N_VWL2Norm(N_Vector x, N_Vector w)
{
  sunrealtype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  result = ((sunrealtype)x->ops->nvwl2norm(x, w));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (result);
}

sunrealtype N_VL1Norm(N_Vector x)
{
  sunrealtype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  result = ((sunrealtype)x->ops->nvl1norm(x));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (result);
}

void N_VCompare(sunrealtype c, N_Vector x, N_Vector z)
{
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  z->ops->nvcompare(c, x, z);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return;
}

sunbooleantype N_VInvTest(N_Vector x, N_Vector z)
{
  sunbooleantype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  result = ((sunbooleantype)z->ops->nvinvtest(x, z));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (result);
}

sunbooleantype N_VConstrMask(N_Vector c, N_Vector x, N_Vector m)
{
  sunbooleantype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(c));
  result = ((sunbooleantype)x->ops->nvconstrmask(c, x, m));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(c));
  return (result);
}

sunrealtype N_VMinQuotient(N_Vector num, N_Vector denom)
{
  sunrealtype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(num));
  result = ((sunrealtype)num->ops->nvminquotient(num, denom));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(num));
  return (result);
}

/* -----------------------------------------------------------------
 * OPTIONAL fused vector operations
 * -----------------------------------------------------------------*/

SUNErrCode N_VLinearCombination(int nvec, sunscalartype* c, N_Vector* X,
                                N_Vector z)
{
  int i;
  SUNErrCode ier;

  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(X[0]));

  if (z->ops->nvlinearcombination != NULL)
  {
    ier = z->ops->nvlinearcombination(nvec, c, X, z);
  }
  else
  {
    z->ops->nvscale(c[0], X[0], z);
    for (i = 1; i < nvec; i++)
    {
      z->ops->nvlinearsum(c[i], X[i], SUN_RCONST(1.0), z, z);
    }
    ier = SUN_SUCCESS;
  }

  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(X[0]));
  return (ier);
}

SUNErrCode N_VScaleAddMulti(int nvec, sunscalartype* a, N_Vector x, N_Vector* Y,
                            N_Vector* Z)
{
  int i;
  SUNErrCode ier;

  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));

  if (x->ops->nvscaleaddmulti != NULL)
  {
    ier = x->ops->nvscaleaddmulti(nvec, a, x, Y, Z);
  }
  else
  {
    for (i = 0; i < nvec; i++)
    {
      x->ops->nvlinearsum(a[i], x, SUN_RCONST(1.0), Y[i], Z[i]);
    }
    ier = SUN_SUCCESS;
  }

  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (ier);
}

SUNErrCode N_VDotProdMulti(int nvec, N_Vector x, N_Vector* Y,
                           sunscalartype* dotprods)
{
  int i;
  SUNErrCode ier;

  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));

  if (x->ops->nvdotprodmulti != NULL)
  {
    ier = x->ops->nvdotprodmulti(nvec, x, Y, dotprods);
  }
  else
  {
    ier = SUN_SUCCESS;
    for (i = 0; i < nvec; i++)
    {
      /* The multi-dot conjugates each Y[i]. The scalar dot conjugates its
         first argument, so pass Y[i] first. */
      ier = N_VDotProd(Y[i], x, &dotprods[i]);
      if (ier != SUN_SUCCESS) { break; }
    }
  }

  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (ier);
}

/* -----------------------------------------------------------------
 * OPTIONAL vector array operations
 * -----------------------------------------------------------------*/

SUNErrCode N_VLinearSumVectorArray(int nvec, sunscalartype a, N_Vector* X,
                                   sunscalartype b, N_Vector* Y, N_Vector* Z)
{
  int i;
  SUNErrCode ier;

  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(X[0]));

  if (Z[0]->ops->nvlinearsumvectorarray != NULL)
  {
    ier = Z[0]->ops->nvlinearsumvectorarray(nvec, a, X, b, Y, Z);
  }
  else
  {
    for (i = 0; i < nvec; i++)
    {
      Z[0]->ops->nvlinearsum(a, X[i], b, Y[i], Z[i]);
    }
    ier = SUN_SUCCESS;
  }

  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(X[0]));
  return (ier);
}

SUNErrCode N_VScaleVectorArray(int nvec, sunscalartype* c, N_Vector* X,
                               N_Vector* Z)
{
  int i;
  SUNErrCode ier;

  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(X[0]));

  if (Z[0]->ops->nvscalevectorarray != NULL)
  {
    ier = Z[0]->ops->nvscalevectorarray(nvec, c, X, Z);
  }
  else
  {
    for (i = 0; i < nvec; i++) { Z[0]->ops->nvscale(c[i], X[i], Z[i]); }
    ier = SUN_SUCCESS;
  }

  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(X[0]));
  return (ier);
}

SUNErrCode N_VConstVectorArray(int nvec, sunscalartype c, N_Vector* Z)
{
  int i;
  SUNErrCode ier;

  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(Z[0]));

  if (Z[0]->ops->nvconstvectorarray != NULL)
  {
    ier = Z[0]->ops->nvconstvectorarray(nvec, c, Z);
  }
  else
  {
    for (i = 0; i < nvec; i++) { Z[0]->ops->nvconst(c, Z[i]); }
    ier = SUN_SUCCESS;
  }

  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(Z[0]));
  return (ier);
}

SUNErrCode N_VWrmsNormVectorArray(int nvec, N_Vector* X, N_Vector* W,
                                  sunrealtype* nrm)
{
  int i;
  SUNErrCode ier;

  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(X[0]));

  if (X[0]->ops->nvwrmsnormvectorarray != NULL)
  {
    ier = X[0]->ops->nvwrmsnormvectorarray(nvec, X, W, nrm);
  }
  else
  {
    for (i = 0; i < nvec; i++) { nrm[i] = X[0]->ops->nvwrmsnorm(X[i], W[i]); }
    ier = SUN_SUCCESS;
  }

  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(X[0]));
  return (ier);
}

SUNErrCode N_VWrmsNormMaskVectorArray(int nvec, N_Vector* X, N_Vector* W,
                                      N_Vector id, sunrealtype* nrm)
{
  int i;
  SUNErrCode ier;

  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(X[0]));

  if (id->ops->nvwrmsnormmaskvectorarray != NULL)
  {
    ier = id->ops->nvwrmsnormmaskvectorarray(nvec, X, W, id, nrm);
  }
  else
  {
    for (i = 0; i < nvec; i++)
    {
      nrm[i] = id->ops->nvwrmsnormmask(X[i], W[i], id);
    }
    ier = SUN_SUCCESS;
  }

  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(X[0]));
  return (ier);
}

SUNErrCode N_VScaleAddMultiVectorArray(int nvec, int nsum, sunscalartype* a,
                                       N_Vector* X, N_Vector** Y, N_Vector** Z)
{
  int i, j, ier;
  N_Vector* YY = NULL;
  N_Vector* ZZ = NULL;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(X[0]));

  if (X[0]->ops->nvscaleaddmultivectorarray != NULL)
  {
    ier = X[0]->ops->nvscaleaddmultivectorarray(nvec, nsum, a, X, Y, Z);
  }
  else if (X[0]->ops->nvscaleaddmulti != NULL)
  {
    /* allocate arrays of vectors */
    YY = (N_Vector*)malloc(nsum * sizeof(N_Vector));
    ZZ = (N_Vector*)malloc(nsum * sizeof(N_Vector));

    for (i = 0; i < nvec; i++)
    {
      for (j = 0; j < nsum; j++)
      {
        YY[j] = Y[j][i];
        ZZ[j] = Z[j][i];
      }

      ier = X[0]->ops->nvscaleaddmulti(nsum, a, X[i], YY, ZZ);
      if (ier != 0) { break; }
    }

    /* free array of vectors */
    free(YY);
    free(ZZ);
  }
  else
  {
    for (i = 0; i < nvec; i++)
    {
      for (j = 0; j < nsum; j++)
      {
        X[0]->ops->nvlinearsum(a[j], X[i], SUN_RCONST(1.0), Y[j][i], Z[j][i]);
      }
    }
    ier = SUN_SUCCESS;
  }

  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(X[0]));
  return (ier);
}

SUNErrCode N_VLinearCombinationVectorArray(int nvec, int nsum, sunscalartype* c,
                                           N_Vector** X, N_Vector* Z)
{
  int i, j, ier;
  N_Vector* Y = NULL;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(X[0][0]));

  if (Z[0]->ops->nvlinearcombinationvectorarray != NULL)
  {
    ier = Z[0]->ops->nvlinearcombinationvectorarray(nvec, nsum, c, X, Z);
  }
  else if (Z[0]->ops->nvlinearcombination != NULL)
  {
    /* allocate array of vectors */
    Y = (N_Vector*)malloc(nsum * sizeof(N_Vector));

    for (i = 0; i < nvec; i++)
    {
      for (j = 0; j < nsum; j++) { Y[j] = X[j][i]; }

      ier = Z[0]->ops->nvlinearcombination(nsum, c, Y, Z[i]);
      if (ier != 0) { break; }
    }

    /* free array of vectors */
    free(Y);
  }
  else
  {
    for (i = 0; i < nvec; i++)
    {
      Z[0]->ops->nvscale(c[0], X[0][i], Z[i]);
      for (j = 1; j < nsum; j++)
      {
        Z[0]->ops->nvlinearsum(c[j], X[j][i], SUN_RCONST(1.0), Z[i], Z[i]);
      }
    }
    ier = SUN_SUCCESS;
  }

  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(X[0][0]));
  return (ier);
}

/* -----------------------------------------------------------------
 * OPTIONAL local reduction kernels (no parallel communication)
 * -----------------------------------------------------------------*/

SUNErrCode N_VDotProdLocalReal(N_Vector x, N_Vector y, sunrealtype* result)
{
  SUNErrCode err = SUN_SUCCESS;
  if (!result)
  {
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, "result is NULL",
                        SUN_ERR_ARG_CORRUPT, x->sunctx);
    return SUN_ERR_ARG_CORRUPT;
  }
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  if (y->ops->nvdotprodlocalreal)
  {
    *result = nvCallRealDotSlot(y->ops->nvdotprodlocalreal, x, y, &err);
  }
  else if (y->ops->nvdotprodlocal)
  {
    /* Re(x^H y) is the exact real dot for every format. */
    sunscalartype scalar_result;
    err = y->ops->nvdotprodlocal(x, y, &scalar_result);
    if (err == SUN_SUCCESS) { *result = SUN_REAL(scalar_result); }
  }
  else
  {
    err = SUN_ERR_NOT_IMPLEMENTED;
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__,
                        "Real local dot product is not implemented", err,
                        x->sunctx);
  }
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return err;
}

SUNErrCode N_VDotProdLocal(N_Vector x, N_Vector y, sunscalartype* result)
{
  SUNErrCode err = SUN_SUCCESS;
  if (!result)
  {
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, "result is NULL",
                        SUN_ERR_ARG_CORRUPT, x->sunctx);
    return SUN_ERR_ARG_CORRUPT;
  }
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  nvDotPath path = nvDotPathLocal(y);
  if (path == NV_DOT_SCALAR) { err = y->ops->nvdotprodlocal(x, y, result); }
  else
  {
    /* A real local dot is an exact fallback for matching real formats, as in
       N_VDotProd. Call the slot, not N_VDotProdLocalReal, which falls back to
       this slot. */
    if (path == NV_DOT_REAL && nvGetRealPrecision(x) == nvGetRealPrecision(y))
    {
      sunrealtype real_result = nvCallRealDotSlot(y->ops->nvdotprodlocalreal, x,
                                                  y, &err);
      if (err == SUN_SUCCESS) { *result = real_result; }
    }
    else
    {
      err = SUN_ERR_NOT_IMPLEMENTED;
      SUNHandleErrWithMsg(__LINE__, __func__, __FILE__,
                          "Scalar local dot product is not implemented", err,
                          x->sunctx);
    }
  }
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (err);
}

sunrealtype N_VMaxNormLocal(N_Vector x)
{
  sunrealtype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  result = ((sunrealtype)x->ops->nvmaxnormlocal(x));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (result);
}

sunrealtype N_VMinLocal(N_Vector x)
{
  sunrealtype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  result = ((sunrealtype)x->ops->nvminlocal(x));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (result);
}

sunrealtype N_VL1NormLocal(N_Vector x)
{
  sunrealtype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  result = ((sunrealtype)x->ops->nvl1normlocal(x));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (result);
}

sunrealtype N_VWSqrSumLocal(N_Vector x, N_Vector w)
{
  sunrealtype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  result = ((sunrealtype)x->ops->nvwsqrsumlocal(x, w));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (result);
}

sunrealtype N_VWSqrSumMaskLocal(N_Vector x, N_Vector w, N_Vector id)
{
  sunrealtype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  result = ((sunrealtype)x->ops->nvwsqrsummasklocal(x, w, id));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (result);
}

sunbooleantype N_VInvTestLocal(N_Vector x, N_Vector z)
{
  sunbooleantype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  result = ((sunbooleantype)z->ops->nvinvtestlocal(x, z));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (result);
}

sunbooleantype N_VConstrMaskLocal(N_Vector c, N_Vector x, N_Vector m)
{
  sunbooleantype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  result = ((sunbooleantype)x->ops->nvconstrmasklocal(c, x, m));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (result);
}

sunrealtype N_VMinQuotientLocal(N_Vector num, N_Vector denom)
{
  sunrealtype result;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(num));
  result = ((sunrealtype)num->ops->nvminquotientlocal(num, denom));
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(num));
  return (result);
}

/* -------------------------------------------
 * OPTIONAL single buffer reduction operations
 * -------------------------------------------*/

SUNErrCode N_VDotProdMultiLocal(int nvec, N_Vector x, N_Vector* Y,
                                sunscalartype* dotprods)
{
  SUNFunctionBegin(x->sunctx);
  SUNErrCode ier = SUN_SUCCESS;
  int i          = 0;

  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));

  if (x->ops->nvdotprodmultilocal)
  {
    ier = x->ops->nvdotprodmultilocal(nvec, x, Y, dotprods);
  }
  else if (nvDotPathLocal(x) == NV_DOT_SCALAR)
  {
    /* Multi-dot conjugates Y, unlike the scalar dot's first operand x. */
    for (i = 0; i < nvec; i++)
    {
      ier = x->ops->nvdotprodlocal(Y[i], x, &dotprods[i]);
      if (ier != SUN_SUCCESS) { break; }
    }
  }
  else
  {
    SUNPrecision precision = nvGetRealPrecision(x);
    if (nvDotPathLocal(x) != NV_DOT_REAL || (nvec > 0 && !Y))
    {
      ier = SUN_ERR_NOT_IMPLEMENTED;
    }
    /* Reject the whole real fallback before writing any results. */
    for (i = 0; ier == SUN_SUCCESS && i < nvec; i++)
    {
      if (precision != nvGetRealPrecision(Y[i]))
      {
        ier = SUN_ERR_NOT_IMPLEMENTED;
      }
    }
    if (ier == SUN_SUCCESS)
    {
      for (i = 0; i < nvec; i++)
      {
        dotprods[i] = x->ops->nvdotprodlocalreal(x, Y[i]);
      }
    }
    else
    {
      SUNHandleErrWithMsg(__LINE__, __func__, __FILE__,
                          "Scalar local dot product is not implemented", ier,
                          x->sunctx);
    }
  }

  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));

  return ier;
}

SUNErrCode N_VDotProdMultiAllReduce(int nvec, N_Vector x, sunscalartype* sum)
{
  SUNFunctionBegin(x->sunctx);
  SUNErrCode ier = SUN_SUCCESS;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  SUNAssert(x->ops->nvdotprodmultiallreduce, SUN_ERR_NOT_IMPLEMENTED);
  ier = x->ops->nvdotprodmultiallreduce(nvec, x, sum);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return ier;
}

/* ------------------------------------
 * OPTIONAL XBraid interface operations
 * ------------------------------------*/

SUNErrCode N_VBufSize(N_Vector x, sunindextype* size)
{
  SUNFunctionBegin(x->sunctx);
  SUNErrCode ier = SUN_SUCCESS;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  SUNAssert(x->ops->nvbufsize, SUN_ERR_NOT_IMPLEMENTED);
  ier = x->ops->nvbufsize(x, size);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (ier);
}

SUNErrCode N_VBufPack(N_Vector x, void* buf)
{
  SUNFunctionBegin(x->sunctx);
  SUNErrCode ier = SUN_SUCCESS;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  SUNAssert(x->ops->nvbufpack, SUN_ERR_NOT_IMPLEMENTED);
  ier = x->ops->nvbufpack(x, buf);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (ier);
}

SUNErrCode N_VBufUnpack(N_Vector x, void* buf)
{
  SUNFunctionBegin(x->sunctx);
  SUNErrCode ier = SUN_SUCCESS;
  SUNDIALS_MARK_FUNCTION_BEGIN(getSUNProfiler(x));
  SUNAssert(x->ops->nvbufunpack, SUN_ERR_NOT_IMPLEMENTED);
  ier = x->ops->nvbufunpack(x, buf);
  SUNDIALS_MARK_FUNCTION_END(getSUNProfiler(x));
  return (ier);
}

/* -----------------------------------------------------------------
 * Additional functions exported by the generic NVECTOR:
 *   N_VNewVectorArray
 *   N_VCloneEmptyVectorArray
 *   N_VCloneVectorArray
 *   N_VDestroyVectorArray
 * -----------------------------------------------------------------*/

N_Vector* N_VNewVectorArray(int count, SUNContext sunctx)
{
  SUNFunctionBegin(sunctx);
  N_Vector* vs = NULL;
  vs           = (N_Vector*)malloc(count * sizeof(N_Vector));
  SUNAssertNull(vs, SUN_ERR_MALLOC_FAIL);
  return vs;
}

N_Vector* N_VCloneEmptyVectorArray(int count, N_Vector w)
{
  SUNFunctionBegin(w->sunctx);
  N_Vector* vs = NULL;
  int j;

  SUNAssertNull(count > 0, SUN_ERR_ARG_OUTOFRANGE);

  vs = (N_Vector*)malloc(count * sizeof(N_Vector));
  SUNAssertNull(vs, SUN_ERR_MALLOC_FAIL);

  for (j = 0; j < count; j++)
  {
    vs[j] = N_VCloneEmpty(w);
    SUNCheckLastErrNoRet();
    if (SUNContext_PeekLastError(SUNCTX_) < 0)
    {
      N_VDestroyVectorArray(vs, j - 1);
      return (NULL);
    }
  }

  return (vs);
}

N_Vector* N_VCloneVectorArray(int count, N_Vector w)
{
  SUNFunctionBegin(w->sunctx);
  int j;
  N_Vector* vs = NULL;

  SUNAssertNull(count > 0, SUN_ERR_ARG_OUTOFRANGE);

  vs = (N_Vector*)malloc(count * sizeof(N_Vector));
  SUNAssertNull(vs, SUN_ERR_MALLOC_FAIL);

  for (j = 0; j < count; j++)
  {
    vs[j] = N_VClone(w);
    SUNCheckLastErrNoRet();
    if (SUNContext_PeekLastError(SUNCTX_) < 0)
    {
      N_VDestroyVectorArray(vs, j - 1);
      return (NULL);
    }
  }

  return (vs);
}

void N_VDestroyVectorArray(N_Vector* vs, int count)
{
  int j;

  if (vs == NULL) { return; }

  for (j = 0; j < count; j++)
  {
    N_VDestroy(vs[j]);
    vs[j] = NULL;
  }

  free(vs);

  return;
}

/* These function are really only for users of the Fortran interface */
N_Vector N_VGetVecAtIndexVectorArray(N_Vector* vs, int index)
{
  SUNFunctionBegin(vs[0]->sunctx);
  SUNAssertNull(index >= 0, SUN_ERR_ARG_OUTOFRANGE);
  return vs[index];
}

void N_VSetVecAtIndexVectorArray(N_Vector* vs, int index, N_Vector w)
{
  SUNFunctionBegin(w->sunctx);
  SUNAssertVoid(index >= 0, SUN_ERR_ARG_OUTOFRANGE);
  vs[index] = w;
}

/* -----------------------------------------------------------------
 * Debugging functions
 * ----------------------------------------------------------------- */

void N_VPrint(N_Vector v)
{
  if (v == NULL) { printf("NULL Vector\n"); }
  else if (v->ops->nvprint == NULL) { printf("NULL Print Op\n"); }
  else { v->ops->nvprint(v); }
}

void N_VPrintFile(N_Vector v, FILE* outfile)
{
  if (outfile != NULL)
  {
    if (v == NULL) { fprintf(outfile, "NULL Vector\n"); }
    else if (v->ops->nvprintfile == NULL)
    {
      fprintf(outfile, "NULL PrintFile Op\n");
    }
    else { v->ops->nvprintfile(v, outfile); }
  }
}
