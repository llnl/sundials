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
 * Native C scalar ABI and arithmetic callback wiring for Serial NVECTOR.
 * -----------------------------------------------------------------*/

#include <nvector/nvector_serial_deprecated.h>

#include "nvector_serial_impl.h"

static sunscalartype* getWorking(N_Vector v) { return serialGetWorking(v); }

static void setWorking(sunscalartype* data, N_Vector v)
{
  serialSetWorking(data, v);
}

#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
/* Generic fallbacks cannot preflight mixed arrays or accumulate before a
   narrow store. Keep guarded callbacks even when fast fused ops are disabled. */
#define SERIAL_OPTION(F) (tf ? F : F##Fallback)

static void installOptionalOps(N_Vector v)
{
  N_VEnableFusedOps_Serial(v, SUNFALSE);

  /* The explicit complex slots do not participate in the legacy toggles. */
  v->ops->nvlinearsumcomplex            = nvLinearSumComplex_Serial;
  v->ops->nvscalecomplex                = nvScaleComplex_Serial;
  v->ops->nvconstcomplex                = nvConstComplex_Serial;
  v->ops->nvaddconstcomplex             = nvAddConstComplex_Serial;
  v->ops->nvdotprodcomplex              = nvDotProdComplex_Serial;
  v->ops->nvdotprodlocalcomplex         = nvDotProdComplex_Serial;
  v->ops->nvdotprodmulticomplex         = nvDotProdMultiComplex_Serial;
  v->ops->nvdotprodmultilocalcomplex    = nvDotProdMultiComplex_Serial;
  v->ops->nvlinearcombinationcomplex    = nvLinearCombinationComplex_Serial;
  v->ops->nvscaleaddmulticomplex        = nvScaleAddMultiComplex_Serial;
  v->ops->nvlinearsumvectorarraycomplex = nvLinearSumVectorArrayComplex_Serial;
  v->ops->nvscalevectorarraycomplex     = nvScaleVectorArrayComplex_Serial;
  v->ops->nvconstvectorarraycomplex     = nvConstVectorArrayComplex_Serial;
  v->ops->nvscaleaddmultivectorarraycomplex =
    nvScaleAddMultiVectorArrayComplex_Serial;
  v->ops->nvlinearcombinationvectorarraycomplex =
    nvLinearCombinationVectorArrayComplex_Serial;
}
#else
#define SERIAL_OPTION(F) (tf ? F : NULL)

static void installOptionalOps(N_Vector v)
{
  v->ops->nvdotprodmultilocal = nvDotProdMulti_Serial;
}
#endif

void serialInstallOps(N_Vector v)
{
  v->ops->nvgetarraypointer = getWorking;
  v->ops->nvsetarraypointer = setWorking;

  v->ops->nvlinearsum    = nvLinearSum_Serial;
  v->ops->nvconst        = nvConst_Serial;
  v->ops->nvprod         = nvProd_Serial;
  v->ops->nvdiv          = nvDiv_Serial;
  v->ops->nvscale        = nvScale_Serial;
  v->ops->nvabs          = nvAbs_Serial;
  v->ops->nvinv          = nvInv_Serial;
  v->ops->nvaddconst     = nvAddConst_Serial;
  v->ops->nvdotprodreal  = nvDotProdReal_Serial;
  v->ops->nvdotprod      = nvDotProd_Serial;
  v->ops->nvmaxnorm      = nvMaxNorm_Serial;
  v->ops->nvwrmsnormmask = nvWrmsNormMask_Serial;
  v->ops->nvwrmsnorm     = nvWrmsNorm_Serial;
  v->ops->nvmin          = nvMin_Serial;
  v->ops->nvwl2norm      = nvWL2Norm_Serial;
  v->ops->nvl1norm       = nvL1Norm_Serial;
  v->ops->nvcompare      = nvCompare_Serial;
  v->ops->nvinvtest      = nvInvTest_Serial;
  v->ops->nvconstrmask   = nvConstrMask_Serial;
  v->ops->nvminquotient  = nvMinQuotient_Serial;

  v->ops->nvdotprodlocalreal = nvDotProdReal_Serial;
  v->ops->nvdotprodlocal     = nvDotProd_Serial;
  v->ops->nvmaxnormlocal     = nvMaxNorm_Serial;
  v->ops->nvminlocal         = nvMin_Serial;
  v->ops->nvl1normlocal      = nvL1Norm_Serial;
  v->ops->nvinvtestlocal     = nvInvTest_Serial;
  v->ops->nvconstrmasklocal  = nvConstrMask_Serial;
  v->ops->nvminquotientlocal = nvMinQuotient_Serial;
  v->ops->nvwsqrsumlocal     = nvWSqrSumLocal_Serial;
  v->ops->nvwsqrsummasklocal = nvWSqrSumMaskLocal_Serial;

  installOptionalOps(v);
}

SUNErrCode N_VEnableFusedOps_Serial(N_Vector v, sunbooleantype tf)
{
  N_VEnableLinearCombination_Serial(v, tf);
  N_VEnableScaleAddMulti_Serial(v, tf);
  N_VEnableDotProdMulti_Serial(v, tf);
  N_VEnableLinearSumVectorArray_Serial(v, tf);
  N_VEnableScaleVectorArray_Serial(v, tf);
  N_VEnableConstVectorArray_Serial(v, tf);
  N_VEnableWrmsNormVectorArray_Serial(v, tf);
  N_VEnableWrmsNormMaskVectorArray_Serial(v, tf);
  N_VEnableScaleAddMultiVectorArray_Serial(v, tf);
  N_VEnableLinearCombinationVectorArray_Serial(v, tf);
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
  v->ops->nvdotprodmultilocal = v->ops->nvdotprodmulti;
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

N_Vector N_VMake_Serial(sunindextype length, sunscalartype* data,
                        SUNContext sunctx)
{
  return N_VMakeWithPrecision_Serial(length, SUN_PRECISION_WORKING, data, sunctx);
}

SUNErrCode N_VReplaceArrayPointer_Serial(sunscalartype* data, N_Vector v)
{
  return serialReplaceWorking(data, v);
}

SUNErrCode N_VReplaceArrayPointerRaw_Serial(void* data, N_Vector v)
{
  return serialReplaceRaw(data, v);
}

sunscalartype* N_VGetArrayPointer_Serial(N_Vector v) { return getWorking(v); }

void N_VSetArrayPointer_Serial(sunscalartype* data, N_Vector v)
{
  setWorking(data, v);
}

void N_VAddConst_Serial(N_Vector x, sunscalartype b, N_Vector z)
{
  nvAddConst_Serial(x, b, z);
}

SUNErrCode N_VConstVectorArray_Serial(int nvecs, sunscalartype c, N_Vector* Z)
{
  return nvConstVectorArray_Serial(nvecs, c, Z);
}

void N_VConst_Serial(sunscalartype c, N_Vector z) { nvConst_Serial(c, z); }

SUNErrCode N_VDotProdMulti_Serial(int nvec, N_Vector x, N_Vector* Y,
                                  sunscalartype* dotprods)
{
  return nvDotProdMulti_Serial(nvec, x, Y, dotprods);
}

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
