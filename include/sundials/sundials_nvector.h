/* -----------------------------------------------------------------
 * Programmer(s): Radu Serban and Aaron Collier @ LLNL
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
 * This is the header file for a generic NVECTOR package.
 * It defines the N_Vector structure (N_Vector_) which
 * contains the following fields:
 *   - an implementation-dependent 'content' field which contains
 *     the description and actual data of the vector
 *   - an 'ops' filed which contains a structure listing operations
 *     acting on such vectors
 * -----------------------------------------------------------------
 * This header file contains:
 *   - enumeration constants for all SUNDIALS-defined vector types,
 *     as well as a generic type for user-supplied vector types,
 *   - type declarations for the N_Vector_ and
 *     N_Vector_Ops_ structures, as well as references to
 *     pointers to such structures (N_Vector), and
 *   - prototypes for the vector functions which operate on
 *     N_Vector objects.
 * -----------------------------------------------------------------
 * At a minimum, a particular implementation of an NVECTOR must
 * do the following:
 *   - specify the 'content' field of N_Vector,
 *   - implement the operations on those N_Vector objects,
 *   - provide a constructor routine for new N_Vector objects
 *
 * Additionally, an NVECTOR implementation may provide the following:
 *   - macros to access the underlying N_Vector data
 *   - a constructor for an array of N_Vectors
 *   - a constructor for an empty N_Vector (i.e., a new N_Vector with
 *     a NULL data pointer).
 *   - a routine to print the content of an N_Vector
 * -----------------------------------------------------------------*/

#ifndef SUNDIALS_SUNDIALS_NVECTOR_H
#define SUNDIALS_SUNDIALS_NVECTOR_H

#include <stdio.h>
#include <stdlib.h>
#include <sundials/sundials_config.h>
#include <sundials/sundials_context.h>
#include <sundials/sundials_errors.h>
#include <sundials/sundials_precision.h>
#include <sundials/sundials_types.h>

#ifdef __cplusplus /* wrapper to enable C++ usage */
extern "C" {
#endif

/* -----------------------------------------------------------------
 * Implemented N_Vector types
 * ----------------------------------------------------------------- */

enum N_Vector_ID
{
  SUNDIALS_NVEC_SERIAL,
  SUNDIALS_NVEC_PARALLEL,
  SUNDIALS_NVEC_OPENMP,
  SUNDIALS_NVEC_PTHREADS,
  SUNDIALS_NVEC_PARHYP,
  SUNDIALS_NVEC_PETSC,
  SUNDIALS_NVEC_CUDA,
  SUNDIALS_NVEC_HIP,
  SUNDIALS_NVEC_SYCL,
  SUNDIALS_NVEC_RAJA,
  SUNDIALS_NVEC_KOKKOS,
  SUNDIALS_NVEC_OPENMPDEV,
  SUNDIALS_NVEC_TRILINOS,
  SUNDIALS_NVEC_MANYVECTOR,
  SUNDIALS_NVEC_MPIMANYVECTOR,
  SUNDIALS_NVEC_MPIPLUSX,
  SUNDIALS_NVEC_CUSTOM
};

#ifndef SWIG
typedef enum N_Vector_ID N_Vector_ID;
#endif

/* -----------------------------------------------------------------
 * Generic definition of N_Vector
 * ----------------------------------------------------------------- */

/* Forward reference for pointer to N_Vector_Ops object */
typedef SUNDIALS_STRUCT N_Vector_Ops_* N_Vector_Ops;

/* Forward reference for pointer to N_Vector object */
typedef SUNDIALS_STRUCT N_Vector_* N_Vector;

/* Define array of N_Vectors */
/* DEPRECATION NOTICE: N_Vector_S will be removed in the next major release */
typedef N_Vector* N_Vector_S;

/* Structure containing function pointers to vector operations  */
struct N_Vector_Ops_
{
  /*
   * REQUIRED operations.
   *
   * These must be implemented by derivations of the generic N_Vector.
   */

  /* constructors, destructors, and utility operations */
  N_Vector_ID (*nvgetvectorid)(N_Vector);
  N_Vector (*nvclone)(N_Vector);
  N_Vector (*nvcloneempty)(N_Vector);
  void (*nvdestroy)(N_Vector);
  sunscalartype* (*nvgetarraypointer)(N_Vector);
  sunscalartype* (*nvgetdevicearraypointer)(N_Vector);
  void (*nvsetarraypointer)(sunscalartype*, N_Vector);
  void (*nvsetdevicearraypointer)(sunscalartype*, N_Vector);
  SUNComm (*nvgetcommunicator)(N_Vector);
  sunindextype (*nvgetlength)(N_Vector);
  sunindextype (*nvgetlocallength)(N_Vector);

  /* standard vector operations */
  void (*nvlinearsum)(sunscalartype, N_Vector, sunscalartype, N_Vector, N_Vector);
  void (*nvconst)(sunscalartype, N_Vector);
  void (*nvprod)(N_Vector, N_Vector, N_Vector);
  void (*nvdiv)(N_Vector, N_Vector, N_Vector);
  void (*nvscale)(sunscalartype, N_Vector, N_Vector);
  void (*nvabs)(N_Vector, N_Vector);
  void (*nvinv)(N_Vector, N_Vector);
  void (*nvaddconst)(N_Vector, sunscalartype, N_Vector);
  sunrealtype (*nvdotprodreal)(N_Vector, N_Vector);
  SUNErrCode (*nvdotprod)(N_Vector, N_Vector, sunscalartype*);
  sunrealtype (*nvmaxnorm)(N_Vector);
  sunrealtype (*nvwrmsnorm)(N_Vector, N_Vector);
  sunrealtype (*nvwrmsnormmask)(N_Vector, N_Vector, N_Vector);
  sunrealtype (*nvmin)(N_Vector);
  sunrealtype (*nvwl2norm)(N_Vector, N_Vector);
  sunrealtype (*nvl1norm)(N_Vector);
  void (*nvcompare)(sunrealtype, N_Vector, N_Vector);
  sunbooleantype (*nvinvtest)(N_Vector, N_Vector);
  sunbooleantype (*nvconstrmask)(N_Vector, N_Vector, N_Vector);
  sunrealtype (*nvminquotient)(N_Vector, N_Vector);

  /*
   * OPTIONAL operations.
   *
   * These operations provide default implementations that may be overridden.
   */

  /* OPTIONAL fused vector operations */
  SUNErrCode (*nvlinearcombination)(int, sunscalartype*, N_Vector*, N_Vector);
  SUNErrCode (*nvscaleaddmulti)(int, sunscalartype*, N_Vector, N_Vector*,
                                N_Vector*);
  SUNErrCode (*nvdotprodmulti)(int, N_Vector, N_Vector*, sunscalartype*);

  /* OPTIONAL vector array operations */
  SUNErrCode (*nvlinearsumvectorarray)(int, sunscalartype, N_Vector*,
                                       sunscalartype, N_Vector*, N_Vector*);
  SUNErrCode (*nvscalevectorarray)(int, sunscalartype*, N_Vector*, N_Vector*);
  SUNErrCode (*nvconstvectorarray)(int, sunscalartype, N_Vector*);
  SUNErrCode (*nvwrmsnormvectorarray)(int, N_Vector*, N_Vector*, sunrealtype*);
  SUNErrCode (*nvwrmsnormmaskvectorarray)(int, N_Vector*, N_Vector*, N_Vector,
                                          sunrealtype*);
  SUNErrCode (*nvscaleaddmultivectorarray)(int, int, sunscalartype*, N_Vector*,
                                           N_Vector**, N_Vector**);
  SUNErrCode (*nvlinearcombinationvectorarray)(int, int, sunscalartype*,
                                               N_Vector**, N_Vector*);

  /*
   * OPTIONAL operations with no default implementation.
   */

  /* Local reduction kernels (no parallel communication) */
  sunrealtype (*nvdotprodlocalreal)(N_Vector, N_Vector);
  SUNErrCode (*nvdotprodlocal)(N_Vector, N_Vector, sunscalartype*);
  sunrealtype (*nvmaxnormlocal)(N_Vector);
  sunrealtype (*nvminlocal)(N_Vector);
  sunrealtype (*nvl1normlocal)(N_Vector);
  sunbooleantype (*nvinvtestlocal)(N_Vector, N_Vector);
  sunbooleantype (*nvconstrmasklocal)(N_Vector, N_Vector, N_Vector);
  sunrealtype (*nvminquotientlocal)(N_Vector, N_Vector);
  sunrealtype (*nvwsqrsumlocal)(N_Vector, N_Vector);
  sunrealtype (*nvwsqrsummasklocal)(N_Vector, N_Vector, N_Vector);

  /* Single buffer reduction operations */
  SUNErrCode (*nvdotprodmultilocal)(int, N_Vector, N_Vector*, sunscalartype*);
  SUNErrCode (*nvdotprodmultiallreduce)(int, N_Vector, sunscalartype*);

  /* XBraid interface operations */
  SUNErrCode (*nvbufsize)(N_Vector, sunindextype*);
  SUNErrCode (*nvbufpack)(N_Vector, void*);
  SUNErrCode (*nvbufunpack)(N_Vector, void*);

  /* Debugging functions (called when SUNDIALS_DEBUG_PRINTVEC is defined). */
  void (*nvprint)(N_Vector);
  void (*nvprintfile)(N_Vector, FILE*);

  /* Optional storage precision operations. Conversion dispatches on the
     destination, but takes the source as its first argument. */
  SUNPrecision (*nvgetprecision)(N_Vector);
  N_Vector (*nvclonewithprecision)(N_Vector, SUNPrecision);
  SUNErrCode (*nvconvert)(N_Vector, N_Vector);
  void* (*nvgetarraypointerraw)(N_Vector);
  void* (*nvgetdevicearraypointerraw)(N_Vector);
  SUNErrCode (*nvsetarraypointerraw)(void*, N_Vector);
  SUNErrCode (*nvsetdevicearraypointerraw)(void*, N_Vector);

  /* Optional complex-coefficient and complex-result operations. */
  SUNErrCode (*nvlinearsumcomplex)(SUNComplexCoefficient, N_Vector,
                                   SUNComplexCoefficient, N_Vector, N_Vector);
  SUNErrCode (*nvscalecomplex)(SUNComplexCoefficient, N_Vector, N_Vector);
  SUNErrCode (*nvconstcomplex)(SUNComplexCoefficient, N_Vector);
  SUNErrCode (*nvaddconstcomplex)(N_Vector, SUNComplexCoefficient, N_Vector);
  SUNErrCode (*nvdotprodcomplex)(N_Vector, N_Vector, suncomplextype*);
  SUNErrCode (*nvdotprodlocalcomplex)(N_Vector, N_Vector, suncomplextype*);
  SUNErrCode (*nvdotprodmulticomplex)(int, N_Vector, N_Vector*, suncomplextype*);
  SUNErrCode (*nvdotprodmultilocalcomplex)(int, N_Vector, N_Vector*,
                                           suncomplextype*);
  SUNErrCode (*nvdotprodmultiallreducecomplex)(int, N_Vector, suncomplextype*);
  SUNErrCode (*nvlinearcombinationcomplex)(int, suncomplextype*, N_Vector*,
                                           N_Vector);
  SUNErrCode (*nvscaleaddmulticomplex)(int, suncomplextype*, N_Vector,
                                       N_Vector*, N_Vector*);
  SUNErrCode (*nvlinearsumvectorarraycomplex)(int, SUNComplexCoefficient,
                                              N_Vector*, SUNComplexCoefficient,
                                              N_Vector*, N_Vector*);
  SUNErrCode (*nvscalevectorarraycomplex)(int, suncomplextype*, N_Vector*,
                                          N_Vector*);
  SUNErrCode (*nvconstvectorarraycomplex)(int, SUNComplexCoefficient, N_Vector*);
  SUNErrCode (*nvscaleaddmultivectorarraycomplex)(int, int, suncomplextype*,
                                                  N_Vector*, N_Vector**,
                                                  N_Vector**);
  SUNErrCode (*nvlinearcombinationvectorarraycomplex)(int, int, suncomplextype*,
                                                      N_Vector**, N_Vector*);

  /* Optional local domain query for composite or format-aware vectors.
     This callback must not enter a collective. */
  sunbooleantype (*nvhascomplexdata)(N_Vector);
};

/* A vector is a structure with an implementation-dependent
   'content' field, and a pointer to a structure of vector
   operations corresponding to that implementation. */
struct N_Vector_
{
  void* content;
  N_Vector_Ops ops;
  SUNContext sunctx;
};

/* -----------------------------------------------------------------
 * Functions exported by NVECTOR module
 * ----------------------------------------------------------------- */

SUNDIALS_EXPORT N_Vector N_VNewEmpty(SUNContext sunctx);
SUNDIALS_EXPORT void N_VFreeEmpty(N_Vector v);
SUNDIALS_EXPORT SUNErrCode N_VCopyOps(N_Vector w, N_Vector v);

/*
 * Required operations.
 */

SUNDIALS_EXPORT N_Vector_ID N_VGetVectorID(N_Vector w);
SUNDIALS_EXPORT N_Vector N_VClone(N_Vector w);
SUNDIALS_EXPORT N_Vector N_VCloneEmpty(N_Vector w);
SUNDIALS_EXPORT void N_VDestroy(N_Vector v);
SUNDIALS_EXPORT sunscalartype* N_VGetArrayPointer(N_Vector v);
SUNDIALS_EXPORT sunscalartype* N_VGetDeviceArrayPointer(N_Vector v);
SUNDIALS_EXPORT void N_VSetArrayPointer(sunscalartype* v_data_1d, N_Vector v);
SUNDIALS_EXPORT void N_VSetDeviceArrayPointer(sunscalartype* d_vdata_1d,
                                              N_Vector v);
SUNDIALS_EXPORT SUNComm N_VGetCommunicator(N_Vector v);
SUNDIALS_EXPORT sunindextype N_VGetLength(N_Vector v);
SUNDIALS_EXPORT sunindextype N_VGetLocalLength(N_Vector v);

/* Storage precision operations. Legacy vectors default to working precision. */
SUNDIALS_EXPORT SUNPrecision N_VGetPrecision(N_Vector v);
SUNDIALS_EXPORT N_Vector N_VCloneWithPrecision(N_Vector v,
                                               SUNPrecision precision);
SUNDIALS_EXPORT SUNErrCode N_VConvert(N_Vector source, N_Vector destination);
SUNDIALS_EXPORT void* N_VGetArrayPointerRaw(N_Vector v);
SUNDIALS_EXPORT void* N_VGetDeviceArrayPointerRaw(N_Vector v);
SUNDIALS_EXPORT SUNErrCode N_VSetArrayPointerRaw(void* data, N_Vector v);
SUNDIALS_EXPORT SUNErrCode N_VSetDeviceArrayPointerRaw(void* data, N_Vector v);

/* Typed getters require an exact storage precision match. */
SUNDIALS_EXPORT float* N_VGetArrayPointerSingle(N_Vector v);
SUNDIALS_EXPORT double* N_VGetArrayPointerDouble(N_Vector v);
SUNDIALS_EXPORT suncomplexfloat* N_VGetArrayPointerComplexSingle(N_Vector v);
SUNDIALS_EXPORT suncomplexdouble* N_VGetArrayPointerComplexDouble(N_Vector v);
SUNDIALS_EXPORT float* N_VGetDeviceArrayPointerSingle(N_Vector v);
SUNDIALS_EXPORT double* N_VGetDeviceArrayPointerDouble(N_Vector v);
SUNDIALS_EXPORT suncomplexfloat* N_VGetDeviceArrayPointerComplexSingle(N_Vector v);
SUNDIALS_EXPORT suncomplexdouble* N_VGetDeviceArrayPointerComplexDouble(N_Vector v);

/* standard vector operations */
SUNDIALS_EXPORT void N_VLinearSum(sunscalartype a, N_Vector x, sunscalartype b,
                                  N_Vector y, N_Vector z);
SUNDIALS_EXPORT void N_VConst(sunscalartype c, N_Vector z);
SUNDIALS_EXPORT void N_VProd(N_Vector x, N_Vector y, N_Vector z);
SUNDIALS_EXPORT void N_VDiv(N_Vector x, N_Vector y, N_Vector z);
SUNDIALS_EXPORT void N_VScale(sunscalartype c, N_Vector x, N_Vector z);
SUNDIALS_EXPORT void N_VAbs(N_Vector x, N_Vector z);
SUNDIALS_EXPORT void N_VInv(N_Vector x, N_Vector z);
SUNDIALS_EXPORT void N_VAddConst(N_Vector x, sunscalartype b, N_Vector z);
SUNDIALS_EXPORT SUNErrCode N_VDotProdReal(N_Vector x, N_Vector y,
                                          sunrealtype* result);
SUNDIALS_EXPORT SUNErrCode N_VDotProd(N_Vector x, N_Vector y,
                                      sunscalartype* result);
/* Non-collective: SUNTRUE if N_VDotProd can be computed for vectors like v */
SUNDIALS_EXPORT sunbooleantype N_VSupportsDotProd(N_Vector v);
/* Non-collective: SUNTRUE if v's data fits the build's scalar domain (always
   in COMPLEX builds; in REAL builds, v cannot hold complex values) */
SUNDIALS_EXPORT sunbooleantype N_VSupportsScalar(N_Vector v);
SUNDIALS_EXPORT sunrealtype N_VMaxNorm(N_Vector x);
SUNDIALS_EXPORT sunrealtype N_VWrmsNorm(N_Vector x, N_Vector w);
SUNDIALS_EXPORT sunrealtype N_VWrmsNormMask(N_Vector x, N_Vector w, N_Vector id);
SUNDIALS_EXPORT sunrealtype N_VMin(N_Vector x);
SUNDIALS_EXPORT sunrealtype N_VWL2Norm(N_Vector x, N_Vector w);
SUNDIALS_EXPORT sunrealtype N_VL1Norm(N_Vector x);
SUNDIALS_EXPORT void N_VCompare(sunrealtype c, N_Vector x, N_Vector z);
SUNDIALS_EXPORT sunbooleantype N_VInvTest(N_Vector x, N_Vector z);
SUNDIALS_EXPORT sunbooleantype N_VConstrMask(N_Vector c, N_Vector x, N_Vector m);
SUNDIALS_EXPORT sunrealtype N_VMinQuotient(N_Vector num, N_Vector denom);

/*
 * OPTIONAL operations with default implementations.
 */

/* fused vector operations */
SUNDIALS_EXPORT
SUNErrCode N_VLinearCombination(int nvec, sunscalartype* c_1d, N_Vector* X_1d,
                                N_Vector z);

SUNDIALS_EXPORT
SUNErrCode N_VScaleAddMulti(int nvec, sunscalartype* a_1d, N_Vector x,
                            N_Vector* Y_1d, N_Vector* Z_1d);

SUNDIALS_EXPORT
SUNErrCode N_VDotProdMulti(int nvec, N_Vector x, N_Vector* Y_1d,
                           sunscalartype* dotprods_1d);

/* vector array operations */
SUNDIALS_EXPORT
SUNErrCode N_VLinearSumVectorArray(int nvec, sunscalartype a, N_Vector* X_1d,
                                   sunscalartype b, N_Vector* Y_1d,
                                   N_Vector* Z_1d);

SUNDIALS_EXPORT
SUNErrCode N_VScaleVectorArray(int nvec, sunscalartype* c_1d, N_Vector* X_1d,
                               N_Vector* Z_1d);

SUNDIALS_EXPORT
SUNErrCode N_VConstVectorArray(int nvec, sunscalartype c, N_Vector* Z_1d);

SUNDIALS_EXPORT
SUNErrCode N_VWrmsNormVectorArray(int nvec, N_Vector* X_1d, N_Vector* W_1d,
                                  sunrealtype* nrm_1d);

SUNDIALS_EXPORT
SUNErrCode N_VWrmsNormMaskVectorArray(int nvec, N_Vector* X_1d, N_Vector* W_1d,
                                      N_Vector id, sunrealtype* nrm_1d);

SUNDIALS_EXPORT
SUNErrCode N_VScaleAddMultiVectorArray(int nvec, int nsum, sunscalartype* a_1d,
                                       N_Vector* X_1d, N_Vector** Y_2d,
                                       N_Vector** Z_2d);

SUNDIALS_EXPORT
SUNErrCode N_VLinearCombinationVectorArray(int nvec, int nsum,
                                           sunscalartype* c_1d, N_Vector** X_2d,
                                           N_Vector* Z_1d);

/*
 * OPTIONAL operations with no default implementation.
 */

/* local reduction kernels (no parallel communication) */
SUNDIALS_EXPORT SUNErrCode N_VDotProdLocalReal(N_Vector x, N_Vector y,
                                               sunrealtype* result);
SUNDIALS_EXPORT SUNErrCode N_VDotProdLocal(N_Vector x, N_Vector y,
                                           sunscalartype* result);
/* Non-collective: SUNTRUE if N_VDotProdLocal can be computed for vectors like
   v */
SUNDIALS_EXPORT sunbooleantype N_VSupportsDotProdLocal(N_Vector v);
SUNDIALS_EXPORT sunrealtype N_VMaxNormLocal(N_Vector x);
SUNDIALS_EXPORT sunrealtype N_VMinLocal(N_Vector x);
SUNDIALS_EXPORT sunrealtype N_VL1NormLocal(N_Vector x);
SUNDIALS_EXPORT sunrealtype N_VWSqrSumLocal(N_Vector x, N_Vector w);
SUNDIALS_EXPORT sunrealtype N_VWSqrSumMaskLocal(N_Vector x, N_Vector w,
                                                N_Vector id);
SUNDIALS_EXPORT sunbooleantype N_VInvTestLocal(N_Vector x, N_Vector z);
SUNDIALS_EXPORT sunbooleantype N_VConstrMaskLocal(N_Vector c, N_Vector x,
                                                  N_Vector m);
SUNDIALS_EXPORT sunrealtype N_VMinQuotientLocal(N_Vector num, N_Vector denom);

/* single buffer reduction operations */
SUNDIALS_EXPORT SUNErrCode N_VDotProdMultiLocal(int nvec, N_Vector x,
                                                N_Vector* Y_1d,
                                                sunscalartype* dotprods_1d);
SUNDIALS_EXPORT SUNErrCode N_VDotProdMultiAllReduce(int nvec_total, N_Vector x,
                                                    sunscalartype* sum_1d);

/* Complex operations. Without a dedicated operation, REAL builds require
   registered real storage for every vector and use real coefficient parts. */
SUNDIALS_EXPORT SUNErrCode N_VLinearSumComplex(SUNComplexCoefficient a,
                                               N_Vector x,
                                               SUNComplexCoefficient b,
                                               N_Vector y, N_Vector z);
SUNDIALS_EXPORT SUNErrCode N_VScaleComplex(SUNComplexCoefficient c, N_Vector x,
                                           N_Vector z);
SUNDIALS_EXPORT SUNErrCode N_VConstComplex(SUNComplexCoefficient c, N_Vector z);
SUNDIALS_EXPORT SUNErrCode N_VAddConstComplex(N_Vector x, SUNComplexCoefficient b,
                                              N_Vector z);
SUNDIALS_EXPORT SUNErrCode N_VDotProdComplex(N_Vector x, N_Vector y,
                                             suncomplextype* result);
SUNDIALS_EXPORT SUNErrCode N_VDotProdLocalComplex(N_Vector x, N_Vector y,
                                                  suncomplextype* result);
SUNDIALS_EXPORT SUNErrCode N_VDotProdMultiComplex(int nvec, N_Vector x,
                                                  N_Vector* Y_1d,
                                                  suncomplextype* dotprods_1d);
SUNDIALS_EXPORT SUNErrCode N_VDotProdMultiLocalComplex(
  int nvec, N_Vector x, N_Vector* Y_1d, suncomplextype* dotprods_1d);
SUNDIALS_EXPORT SUNErrCode N_VDotProdMultiAllReduceComplex(
  int nvec_total, N_Vector x, suncomplextype* sum_1d);
SUNDIALS_EXPORT SUNErrCode N_VLinearCombinationComplex(int nvec,
                                                       suncomplextype* c_1d,
                                                       N_Vector* X_1d,
                                                       N_Vector z);
SUNDIALS_EXPORT SUNErrCode N_VScaleAddMultiComplex(int nvec, suncomplextype* a_1d,
                                                   N_Vector x, N_Vector* Y_1d,
                                                   N_Vector* Z_1d);
SUNDIALS_EXPORT SUNErrCode N_VLinearSumVectorArrayComplex(
  int nvec, SUNComplexCoefficient a, N_Vector* X_1d, SUNComplexCoefficient b,
  N_Vector* Y_1d, N_Vector* Z_1d);
SUNDIALS_EXPORT SUNErrCode N_VScaleVectorArrayComplex(int nvec,
                                                      suncomplextype* c_1d,
                                                      N_Vector* X_1d,
                                                      N_Vector* Z_1d);
SUNDIALS_EXPORT SUNErrCode N_VConstVectorArrayComplex(int nvec,
                                                      SUNComplexCoefficient c,
                                                      N_Vector* Z_1d);
SUNDIALS_EXPORT SUNErrCode N_VScaleAddMultiVectorArrayComplex(
  int nvec, int nsum, suncomplextype* a_1d, N_Vector* X_1d, N_Vector** Y_2d,
  N_Vector** Z_2d);
SUNDIALS_EXPORT SUNErrCode N_VLinearCombinationVectorArrayComplex(
  int nvec, int nsum, suncomplextype* c_1d, N_Vector** X_2d, N_Vector* Z_1d);

/* XBraid interface operations */
SUNDIALS_EXPORT SUNErrCode N_VBufSize(N_Vector x, sunindextype* size);
SUNDIALS_EXPORT SUNErrCode N_VBufPack(N_Vector x, void* buf);
SUNDIALS_EXPORT SUNErrCode N_VBufUnpack(N_Vector x, void* buf);

/* -----------------------------------------------------------------
 * Additional functions exported by NVECTOR module
 * ----------------------------------------------------------------- */

SUNDIALS_EXPORT N_Vector* N_VNewVectorArray(int count, SUNContext sunctx);
SUNDIALS_EXPORT N_Vector* N_VCloneEmptyVectorArray(int count, N_Vector w);
SUNDIALS_EXPORT N_Vector* N_VCloneVectorArray(int count, N_Vector w);
SUNDIALS_EXPORT void N_VDestroyVectorArray(N_Vector* vs_1d, int count);

/* These function are really only for users of the Fortran interface */
SUNDIALS_EXPORT N_Vector N_VGetVecAtIndexVectorArray(N_Vector* vs_1d, int index);
SUNDIALS_EXPORT void N_VSetVecAtIndexVectorArray(N_Vector* vs_1d, int index,
                                                 N_Vector w);

/* -----------------------------------------------------------------
 * Debugging functions
 * ----------------------------------------------------------------- */

SUNDIALS_EXPORT void N_VPrint(N_Vector v);
SUNDIALS_EXPORT void N_VPrintFile(N_Vector v, FILE* outfile);

#ifdef __cplusplus
}
#endif

#endif
