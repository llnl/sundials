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

#ifndef SUNDIALS_NVECTOR_SERIAL_IMPL_H
#define SUNDIALS_NVECTOR_SERIAL_IMPL_H

#include <nvector/nvector_serial.h>

#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
/* The C and C++ sides must agree on how to pass a coefficient by value.
   std::complex does not use the C calling convention on every platform. */
typedef SUNComplexCoefficient SerialScalar;
#else
typedef sunrealtype SerialScalar;
#endif

struct N_VectorContent_Serial_
{
  sunindextype length;
  sunbooleantype own_data;
  void* data;
  SUNPrecision precision;
};

/* Shared declarations and forwarding arguments for the private C ABI.
   SerialScalar is the native C scalar, including for by-value coefficients. */
#define SERIAL_KERNELS(OP)                                                       \
  OP(void, nvLinearSum_Serial,                                                   \
     (SerialScalar a, N_Vector x, SerialScalar b, N_Vector y, N_Vector z),       \
     (a, x, b, y, z))                                                            \
  OP(void, nvConst_Serial, (SerialScalar c, N_Vector z), (c, z))                 \
  OP(void, nvProd_Serial, (N_Vector x, N_Vector y, N_Vector z), (x, y, z))       \
  OP(void, nvDiv_Serial, (N_Vector x, N_Vector y, N_Vector z), (x, y, z))        \
  OP(void, nvScale_Serial, (SerialScalar c, N_Vector x, N_Vector z), (c, x, z))  \
  OP(void, nvAbs_Serial, (N_Vector x, N_Vector z), (x, z))                       \
  OP(void, nvInv_Serial, (N_Vector x, N_Vector z), (x, z))                       \
  OP(void, nvAddConst_Serial, (N_Vector x, SerialScalar b, N_Vector z),          \
     (x, b, z))                                                                  \
  OP(sunrealtype, nvDotProdReal_Serial, (N_Vector x, N_Vector y), (x, y))        \
  OP(SUNErrCode, nvDotProd_Serial,                                               \
     (N_Vector x, N_Vector y, SerialScalar * result), (x, y, result))            \
  OP(sunrealtype, nvMaxNorm_Serial, (N_Vector x), (x))                           \
  OP(sunrealtype, nvWrmsNorm_Serial, (N_Vector x, N_Vector w), (x, w))           \
  OP(sunrealtype, nvWrmsNormMask_Serial,                                         \
     (N_Vector x, N_Vector w, N_Vector id), (x, w, id))                          \
  OP(sunrealtype, nvMin_Serial, (N_Vector x), (x))                               \
  OP(sunrealtype, nvWL2Norm_Serial, (N_Vector x, N_Vector w), (x, w))            \
  OP(sunrealtype, nvL1Norm_Serial, (N_Vector x), (x))                            \
  OP(void, nvCompare_Serial, (sunrealtype c, N_Vector x, N_Vector z), (c, x, z)) \
  OP(sunbooleantype, nvInvTest_Serial, (N_Vector x, N_Vector z), (x, z))         \
  OP(sunbooleantype, nvConstrMask_Serial,                                        \
     (N_Vector c, N_Vector x, N_Vector m), (c, x, m))                            \
  OP(sunrealtype, nvMinQuotient_Serial, (N_Vector num, N_Vector denom),          \
     (num, denom))                                                               \
  OP(sunrealtype, nvWSqrSumLocal_Serial, (N_Vector x, N_Vector w), (x, w))       \
  OP(sunrealtype, nvWSqrSumMaskLocal_Serial,                                     \
     (N_Vector x, N_Vector w, N_Vector id), (x, w, id))                          \
  SERIAL_OPTIONAL_KERNELS(OP)

#define SERIAL_OPTIONAL_KERNELS(OP)                                             \
  OP(SUNErrCode, nvLinearCombination_Serial,                                     \
     (int nvec, SerialScalar* c, N_Vector* X, N_Vector z), (nvec, c, X, z))      \
  OP(SUNErrCode, nvScaleAddMulti_Serial,                                         \
     (int nvec, SerialScalar* a, N_Vector x, N_Vector* Y, N_Vector* Z),          \
     (nvec, a, x, Y, Z))                                                         \
  OP(SUNErrCode, nvDotProdMulti_Serial,                                          \
     (int nvec, N_Vector x, N_Vector* Y, SerialScalar* dotprods),                \
     (nvec, x, Y, dotprods))                                                     \
  OP(SUNErrCode, nvLinearSumVectorArray_Serial,                                  \
     (int nvec, SerialScalar a, N_Vector* X, SerialScalar b, N_Vector* Y,        \
      N_Vector* Z),                                                              \
     (nvec, a, X, b, Y, Z))                                                      \
  OP(SUNErrCode, nvScaleVectorArray_Serial,                                      \
     (int nvec, SerialScalar* c, N_Vector* X, N_Vector* Z), (nvec, c, X, Z))     \
  OP(SUNErrCode, nvConstVectorArray_Serial,                                      \
     (int nvec, SerialScalar c, N_Vector* Z), (nvec, c, Z))                      \
  OP(SUNErrCode, nvWrmsNormVectorArray_Serial,                                   \
     (int nvec, N_Vector* X, N_Vector* W, sunrealtype* nrm), (nvec, X, W, nrm))  \
  OP(SUNErrCode, nvWrmsNormMaskVectorArray_Serial,                               \
     (int nvec, N_Vector* X, N_Vector* W, N_Vector id, sunrealtype* nrm),        \
     (nvec, X, W, id, nrm))                                                      \
  OP(SUNErrCode, nvScaleAddMultiVectorArray_Serial,                              \
     (int nvec, int nsum, SerialScalar* a, N_Vector* X, N_Vector** Y,            \
      N_Vector** Z),                                                             \
     (nvec, nsum, a, X, Y, Z))                                                   \
  OP(SUNErrCode, nvLinearCombinationVectorArray_Serial,                          \
     (int nvec, int nsum, SerialScalar* c, N_Vector** X, N_Vector* Z),           \
      (nvec, nsum, c, X, Z))

/* By-value arguments use the C ABI carrier. Pointer arguments have the
   public vtable types in both C and C++. */
#define SERIAL_COMPLEX_KERNELS(OP)                                              \
  OP(nvLinearSum,                                                               \
     (SUNComplexCoefficient a, N_Vector x, SUNComplexCoefficient b,              \
      N_Vector y, N_Vector z), (a, x, b, y, z))                                  \
  OP(nvConst, (SUNComplexCoefficient c, N_Vector z), (c, z))                     \
  OP(nvScale, (SUNComplexCoefficient c, N_Vector x, N_Vector z), (c, x, z))      \
  OP(nvAddConst, (N_Vector x, SUNComplexCoefficient b, N_Vector z), (x, b, z))   \
  OP(nvDotProd, (N_Vector x, N_Vector y, suncomplextype* result),                 \
     (x, y, result))                                                            \
  OP(nvDotProdMulti, (int nvec, N_Vector x, N_Vector* Y, suncomplextype* result), \
     (nvec, x, Y, result))                                                       \
  OP(nvLinearCombination, (int nvec, suncomplextype* c, N_Vector* X, N_Vector z),\
     (nvec, c, X, z))                                                            \
  OP(nvScaleAddMulti, (int nvec, suncomplextype* a, N_Vector x, N_Vector* Y,      \
                       N_Vector* Z), (nvec, a, x, Y, Z))                        \
  OP(nvLinearSumVectorArray,                                                     \
     (int nvec, SUNComplexCoefficient a, N_Vector* X, SUNComplexCoefficient b,   \
      N_Vector* Y, N_Vector* Z),                                                 \
     (nvec, a, X, b, Y, Z))                                                      \
  OP(nvScaleVectorArray, (int nvec, suncomplextype* c, N_Vector* X, N_Vector* Z), \
     (nvec, c, X, Z))                                                            \
  OP(nvConstVectorArray, (int nvec, SUNComplexCoefficient c, N_Vector* Z),       \
     (nvec, c, Z))                                                               \
  OP(nvScaleAddMultiVectorArray, (int nvec, int nsum, suncomplextype* a,         \
                                  N_Vector* X, N_Vector** Y, N_Vector** Z),     \
     (nvec, nsum, a, X, Y, Z))                                                   \
  OP(nvLinearCombinationVectorArray, (int nvec, int nsum, suncomplextype* c,     \
                                      N_Vector** X, N_Vector* Z),               \
     (nvec, nsum, c, X, Z))

#ifdef __cplusplus
extern "C" {
#define SERIAL_KERNEL_NOEXCEPT noexcept
#else
#define SERIAL_KERNEL_NOEXCEPT
#endif

SUNDIALS_NO_EXPORT void serialInstallOps(N_Vector v);
SUNDIALS_NO_EXPORT SUNErrCode serialReplaceWorking(void* data, N_Vector v);
SUNDIALS_NO_EXPORT SUNErrCode serialReplaceRaw(void* data, N_Vector v);
SUNDIALS_NO_EXPORT void* serialGetWorking(N_Vector v);
SUNDIALS_NO_EXPORT void serialSetWorking(void* data, N_Vector v);

#define SERIAL_DECLARE(R, F, P, A) \
  SUNDIALS_NO_EXPORT R F P SERIAL_KERNEL_NOEXCEPT;
SERIAL_KERNELS(SERIAL_DECLARE)
#undef SERIAL_DECLARE
#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
#define SERIAL_DECLARE_FALLBACK(R, F, P, A) \
  SUNDIALS_NO_EXPORT R F##Fallback P SERIAL_KERNEL_NOEXCEPT;
SERIAL_OPTIONAL_KERNELS(SERIAL_DECLARE_FALLBACK)
#undef SERIAL_DECLARE_FALLBACK
#define SERIAL_DECLARE_COMPLEX(F, P, A) \
  SUNDIALS_NO_EXPORT SUNErrCode F##Complex_Serial P SERIAL_KERNEL_NOEXCEPT;
SERIAL_COMPLEX_KERNELS(SERIAL_DECLARE_COMPLEX)
#undef SERIAL_DECLARE_COMPLEX
#endif
#undef SERIAL_KERNEL_NOEXCEPT

#ifdef __cplusplus
}
#endif

#endif
