/* -----------------------------------------------------------------
 * Programmer(s): Daniel R. Reynolds @ UMBC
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
 * This is the implementation file for the ManyVector implementation
 * of the NVECTOR package.
 * -----------------------------------------------------------------*/

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <sundials/priv/sundials_errors_impl.h>
#include <sundials/sundials_errors.h>
#include <sundials/sundials_types.h>
#ifdef MANYVECTOR_BUILD_WITH_MPI
#include <nvector/nvector_mpimanyvector_deprecated.h>
#include <sundials/priv/sundials_mpi_errors_impl.h>
#else
#include <nvector/nvector_manyvector_deprecated.h>
#endif
#include <sundials/priv/sundials_context_impl.h>
#include <sundials/sundials_core.h>

#include "sundials_macros.h"
#include "sundials_precision_impl.h"

/* Macro to handle separate MPI-aware/unaware installations */
#ifdef MANYVECTOR_BUILD_WITH_MPI
#define MVAPPEND(fun) fun##_MPIManyVector
#else
#define MVAPPEND(fun) fun##_ManyVector
#endif

/* Functions attached to the N_Vector */
static SUNErrCode MVAPPEND(nvDotProd)(N_Vector x, N_Vector y,
                                             sunscalartype* result);
static void MVAPPEND(nvAbs)(N_Vector x, N_Vector z);
static void MVAPPEND(nvAddConst)(N_Vector x, sunscalartype b, N_Vector z);
static SUNErrCode MVAPPEND(nvBufPack)(N_Vector x, void* buf);
static SUNErrCode MVAPPEND(nvBufSize)(N_Vector x, sunindextype* size);
static SUNErrCode MVAPPEND(nvBufUnpack)(N_Vector x, void* buf);
static N_Vector MVAPPEND(nvCloneEmpty)(N_Vector w);
static N_Vector MVAPPEND(nvClone)(N_Vector w);
static N_Vector MVAPPEND(nvCloneWithPrecision)(N_Vector w,
                                               SUNPrecision precision);
static SUNErrCode MVAPPEND(nvConvert)(N_Vector source, N_Vector destination);
static void MVAPPEND(nvCompare)(sunrealtype c, N_Vector x, N_Vector z);
static void MVAPPEND(nvConst)(sunscalartype c, N_Vector z);
static sunbooleantype MVAPPEND(nvConstrMaskLocal)(N_Vector c, N_Vector x,
                                                  N_Vector m);
static void MVAPPEND(nvDestroy)(N_Vector v);
static void MVAPPEND(nvDiv)(N_Vector x, N_Vector y, N_Vector z);
static sunrealtype MVAPPEND(nvDotProdLocalReal)(N_Vector x, N_Vector y);
static SUNErrCode MVAPPEND(nvDotProdMultiLocal)(int nvec, N_Vector x, N_Vector* Y,
                                                sunscalartype* dotprods);
static SUNErrCode MVAPPEND(nvDotProdMulti)(int nvec, N_Vector x, N_Vector* Y,
                                           sunscalartype* dotprods);
static SUNErrCode MVAPPEND(nvLinearSumVectorArray)(int nvec, sunscalartype a,
                                                   N_Vector* X, sunscalartype b,
                                                   N_Vector* Y, N_Vector* Z);
static SUNErrCode MVAPPEND(nvScaleVectorArray)(int nvec, sunscalartype* c,
                                               N_Vector* X, N_Vector* Z);
static SUNErrCode MVAPPEND(nvConstVectorArray)(int nvecs, sunscalartype c,
                                               N_Vector* Z);
static sunindextype MVAPPEND(nvGetLength)(N_Vector v);
static sunindextype MVAPPEND(nvGetLocalLength)(N_Vector v);
static SUNPrecision MVAPPEND(nvGetPrecision)(N_Vector v);
static N_Vector_ID MVAPPEND(nvGetVectorID)(N_Vector v);
static sunbooleantype MVAPPEND(nvInvTestLocal)(N_Vector x, N_Vector z);
static void MVAPPEND(nvInv)(N_Vector x, N_Vector z);
static sunrealtype MVAPPEND(nvL1NormLocal)(N_Vector x);
static SUNErrCode MVAPPEND(nvLinearCombination)(int nvec, sunscalartype* c,
                                                N_Vector* V, N_Vector z);
static void MVAPPEND(nvLinearSum)(sunscalartype a, N_Vector x, sunscalartype b,
                                  N_Vector y, N_Vector z);
static sunrealtype MVAPPEND(nvMaxNormLocal)(N_Vector x);
static sunrealtype MVAPPEND(nvMinLocal)(N_Vector x);
static sunrealtype MVAPPEND(nvMinQuotientLocal)(N_Vector num, N_Vector denom);
static void MVAPPEND(nvPrintFile)(N_Vector v, FILE* outfile);
static void MVAPPEND(nvPrint)(N_Vector v);
static void MVAPPEND(nvProd)(N_Vector x, N_Vector y, N_Vector z);
static SUNErrCode MVAPPEND(nvScaleAddMulti)(int nvec, sunscalartype* a,
                                            N_Vector x, N_Vector* Y, N_Vector* Z);
static void MVAPPEND(nvScale)(sunscalartype c, N_Vector x, N_Vector z);
static sunrealtype MVAPPEND(nvWL2Norm)(N_Vector x, N_Vector w);
static sunrealtype MVAPPEND(nvWSqrSumLocal)(N_Vector x, N_Vector w);
static sunrealtype MVAPPEND(nvWSqrSumMaskLocal)(N_Vector x, N_Vector w,
                                                N_Vector id);
static SUNErrCode MVAPPEND(nvWrmsNormMaskVectorArray)(int nvec, N_Vector* X,
                                                      N_Vector* W, N_Vector id,
                                                      sunrealtype* nrm);
static sunrealtype MVAPPEND(nvWrmsNormMask)(N_Vector x, N_Vector w, N_Vector id);
static SUNErrCode MVAPPEND(nvWrmsNormVectorArray)(int nvecs, N_Vector* X,
                                                  N_Vector* W, sunrealtype* nrm);
static sunrealtype MVAPPEND(nvWrmsNorm)(N_Vector x, N_Vector w);
#ifdef MANYVECTOR_BUILD_WITH_MPI
static sunbooleantype MVAPPEND(nvConstrMask)(N_Vector c, N_Vector x, N_Vector m);
static SUNErrCode MVAPPEND(nvDotProdMultiAllReduce)(int nvec_total, N_Vector x,
                                                    sunscalartype* sum);
static sunrealtype MVAPPEND(nvDotProdReal)(N_Vector x, N_Vector y);
static MPI_Comm MVAPPEND(nvGetCommunicator)(N_Vector v);
static sunbooleantype MVAPPEND(nvInvTest)(N_Vector x, N_Vector z);
static sunrealtype MVAPPEND(nvL1Norm)(N_Vector x);
static sunrealtype MVAPPEND(nvMaxNorm)(N_Vector x);
static sunrealtype MVAPPEND(nvMinQuotient)(N_Vector num, N_Vector denom);
static sunrealtype MVAPPEND(nvMin)(N_Vector x);
#endif

#define ZERO SUN_RCONST(0.0)
#ifdef MANYVECTOR_BUILD_WITH_MPI
#define ONE SUN_RCONST(1.0)
#endif

/* -----------------------------------------------------------------
   ManyVector content accessor macros
   -----------------------------------------------------------------*/
#ifdef MANYVECTOR_BUILD_WITH_MPI
#define MANYVECTOR_CONTENT(v) ((N_VectorContent_MPIManyVector)(v->content))
#define MANYVECTOR_COMM(v)    (MANYVECTOR_CONTENT(v)->comm)
#else
#define MANYVECTOR_CONTENT(v) ((N_VectorContent_ManyVector)(v->content))
#endif
#define MANYVECTOR_NUM_SUBVECS(v) (MANYVECTOR_CONTENT(v)->num_subvectors)
#define MANYVECTOR_GLOBLENGTH(v)  (MANYVECTOR_CONTENT(v)->global_length)
#define MANYVECTOR_SUBVECS(v)     (MANYVECTOR_CONTENT(v)->subvec_array)
#define MANYVECTOR_SUBVEC(v, i)   (MANYVECTOR_SUBVECS(v)[i])
#define MANYVECTOR_OWN_DATA(v)    (MANYVECTOR_CONTENT(v)->own_data)
#define MANYVECTOR_INDEX_MAX \
  (sizeof(sunindextype) == sizeof(int32_t) ? INT32_MAX : INT64_MAX)

/* Local walk: may any of the given children hold complex values? The
   constructors cache the answer (an MPIManyVector agrees it across ranks), so
   the nvhascomplexdata query is O(1) and never enters a collective. */
static sunbooleantype ManyVectorAnyChildComplex(sunindextype count,
                                                N_Vector* children)
{
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  for (sunindextype i = 0; i < count; i++)
  {
    if (sunVectorHasComplexData(children[i])) { return SUNTRUE; }
  }
  return SUNFALSE;
#else
  (void)count;
  (void)children;
  return SUNTRUE;
#endif
}

#if defined(SUNDIALS_SCALAR_TYPE_REAL)
static sunbooleantype MVAPPEND(nvHasComplexData)(N_Vector v)
{
  return MANYVECTOR_CONTENT(v)->has_complex_data;
}
#endif

/* -----------------------------------------------------------------
   Prototypes of utility routines
   -----------------------------------------------------------------*/
static N_Vector ManyVectorClone(N_Vector w, sunbooleantype cloneempty,
                                const SUNPrecision* precisions,
                                sunbooleantype per_subvector);
#ifdef MANYVECTOR_BUILD_WITH_MPI
static int SubvectorMPIRank(N_Vector w);

static SUNErrCode ManyVectorAgreeDotError(MPI_Comm comm, SUNErrCode error,
                                         int* deferred)
{
  if (comm == MPI_COMM_NULL) { return error; }

  int inter;
  int count = deferred ? 2 : 1;
  int local[2] = {error, deferred && *deferred ? -1 : 0};
  int remote[2];
  if (MPI_Comm_test_inter(comm, &inter) != MPI_SUCCESS ||
      MPI_Allreduce(local, remote, count, MPI_INT, MPI_MIN, comm) != MPI_SUCCESS)
  {
    return SUN_ERR_MPI_FAIL;
  }

  /* On an intercommunicator the first reduction only sees the remote group.
     Reduce again so both groups see the combined result. */
  if (inter)
  {
    if (MPI_Allreduce(remote, local, count, MPI_INT, MPI_MIN, comm) != MPI_SUCCESS)
    {
      return SUN_ERR_MPI_FAIL;
    }
    for (int i = 0; i < count; i++)
    {
      if (local[i] < remote[i]) { remote[i] = local[i]; }
    }
  }
  if (deferred) { *deferred = remote[1] != 0; }
  return (SUNErrCode)remote[0];
}

static SUNErrCode ManyVectorAgreeError(MPI_Comm comm, SUNErrCode error)
{
  return ManyVectorAgreeDotError(comm, error, NULL);
}
#endif
static SUNErrCode MVAPPEND(VdotProdLocal)(N_Vector x, N_Vector y,
                                                  sunscalartype* result);

#include "nvector_manyvector_complex_coefficients.h"
#include "nvector_manyvector_dots.h"

/* -----------------------------------------------------------------
   ManyVector API routines
   -----------------------------------------------------------------*/

#ifdef MANYVECTOR_BUILD_WITH_MPI

/* This function creates an MPIManyVector from a set of existing
   N_Vector objects, along with a user-created MPI (inter/intra)communicator
   that couples all subvectors together. */
N_Vector N_VMake_MPIManyVector(MPI_Comm comm, sunindextype num_subvectors,
                               N_Vector* vec_array, SUNContext sunctx)
{
  SUNFunctionBegin(sunctx);
  N_Vector v                            = NULL;
  N_VectorContent_MPIManyVector content = NULL;
  sunindextype local_length             = 0;
  SUNErrCode err                        = SUN_SUCCESS;
  int any_complex                       = 0;

  if (!vec_array) { err = SUN_ERR_ARG_CORRUPT; }
  else if (num_subvectors < 0 ||
           (uintmax_t)num_subvectors > SIZE_MAX / sizeof(N_Vector))
  {
    err = SUN_ERR_ARG_OUTOFRANGE;
  }

  /* Only the root of each subvector contributes its global length. */
  for (sunindextype i = 0; err == SUN_SUCCESS && i < num_subvectors; i++)
  {
    N_Vector child = vec_array[i];
    if (!child || !child->ops) { err = SUN_ERR_ARG_CORRUPT; }
    else if (!child->ops->nvgetlength) { err = SUN_ERR_NOT_IMPLEMENTED; }
    else
    {
      int rank = SubvectorMPIRank(child);
      if (rank < 0) { err = SUN_ERR_MPI_FAIL; }
      else if (rank == 0)
      {
        sunindextype length = N_VGetLength(child);
        if (length < 0 || length > MANYVECTOR_INDEX_MAX - local_length)
        {
          err = SUN_ERR_ARG_OUTOFRANGE;
        }
        else { local_length += length; }
      }
    }
  }
  /* Agree, in the same reduction, on whether any child on any rank may hold
     complex values. Later queries then need no collective, and a
     rank-asymmetric composite gives the same answer on every rank. */
  if (err == SUN_SUCCESS)
  {
    any_complex = ManyVectorAnyChildComplex(num_subvectors, vec_array);
  }
  err = ManyVectorAgreeDotError(comm, err, &any_complex);
  if (err != SUN_SUCCESS) { goto fail; }

  v = N_VNewEmpty(sunctx);
  if (v) { content = malloc(sizeof *content); }
  if (content)
  {
    content->comm             = MPI_COMM_NULL;
    content->num_subvectors   = num_subvectors;
    content->own_data         = SUNFALSE;
    content->has_complex_data = any_complex != 0;
    content->subvec_array     = NULL;
    v->content                = content;
    if (num_subvectors > 0)
    {
      content->subvec_array = malloc((size_t)num_subvectors * sizeof(N_Vector));
    }
  }

  /* Attach operations */

  /* constructors, destructors, and utility operations */
  if (!content || (num_subvectors && !content->subvec_array))
  {
    err = SUN_ERR_MALLOC_FAIL;
  }
  err = ManyVectorAgreeError(comm, err);
  if (err != SUN_SUCCESS) { goto fail; }

  v->ops->nvgetvectorid        = nvGetVectorID_MPIManyVector;
  v->ops->nvcloneempty         = nvCloneEmpty_MPIManyVector;
  v->ops->nvclone              = nvClone_MPIManyVector;
  v->ops->nvdestroy            = nvDestroy_MPIManyVector;
  v->ops->nvgetcommunicator    = nvGetCommunicator_MPIManyVector;
  v->ops->nvgetlength          = nvGetLength_MPIManyVector;
  v->ops->nvgetlocallength     = nvGetLocalLength_MPIManyVector;
  v->ops->nvgetprecision       = nvGetPrecision_MPIManyVector;
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  v->ops->nvhascomplexdata     = nvHasComplexData_MPIManyVector;
#endif
  v->ops->nvclonewithprecision = nvCloneWithPrecision_MPIManyVector;
  v->ops->nvconvert            = nvConvert_MPIManyVector;

  /* standard vector operations */
  v->ops->nvlinearsum      = nvLinearSum_MPIManyVector;
  v->ops->nvconst          = nvConst_MPIManyVector;
  v->ops->nvprod           = nvProd_MPIManyVector;
  v->ops->nvdiv            = nvDiv_MPIManyVector;
  v->ops->nvscale          = nvScale_MPIManyVector;
  v->ops->nvabs            = nvAbs_MPIManyVector;
  v->ops->nvinv            = nvInv_MPIManyVector;
  v->ops->nvaddconst       = nvAddConst_MPIManyVector;
  v->ops->nvdotprodreal        = nvDotProdReal_MPIManyVector;
  v->ops->nvdotprod = nvDotProd_MPIManyVector;
  v->ops->nvmaxnorm        = nvMaxNorm_MPIManyVector;
  v->ops->nvwrmsnorm       = nvWrmsNorm_MPIManyVector;
  v->ops->nvwrmsnormmask   = nvWrmsNormMask_MPIManyVector;
  v->ops->nvmin            = nvMin_MPIManyVector;
  v->ops->nvwl2norm        = nvWL2Norm_MPIManyVector;
  v->ops->nvl1norm         = nvL1Norm_MPIManyVector;
  v->ops->nvcompare        = nvCompare_MPIManyVector;
  v->ops->nvinvtest        = nvInvTest_MPIManyVector;
  v->ops->nvconstrmask     = nvConstrMask_MPIManyVector;
  v->ops->nvminquotient    = nvMinQuotient_MPIManyVector;

  /* fused vector operations */
  v->ops->nvlinearcombination = nvLinearCombination_MPIManyVector;
  v->ops->nvscaleaddmulti     = nvScaleAddMulti_MPIManyVector;
  v->ops->nvdotprodmulti      = nvDotProdMulti_MPIManyVector;

  /* vector array operations */
  v->ops->nvwrmsnormvectorarray     = nvWrmsNormVectorArray_MPIManyVector;
  v->ops->nvwrmsnormmaskvectorarray = nvWrmsNormMaskVectorArray_MPIManyVector;

  /* local reduction operations */
  v->ops->nvdotprodlocalreal        = nvDotProdLocalReal_MPIManyVector;
  v->ops->nvdotprodlocal = VdotProdLocal_MPIManyVector;
  v->ops->nvmaxnormlocal        = nvMaxNormLocal_MPIManyVector;
  v->ops->nvminlocal            = nvMinLocal_MPIManyVector;
  v->ops->nvl1normlocal         = nvL1NormLocal_MPIManyVector;
  v->ops->nvinvtestlocal        = nvInvTestLocal_MPIManyVector;
  v->ops->nvconstrmasklocal     = nvConstrMaskLocal_MPIManyVector;
  v->ops->nvminquotientlocal    = nvMinQuotientLocal_MPIManyVector;
  v->ops->nvwsqrsumlocal        = nvWSqrSumLocal_MPIManyVector;
  v->ops->nvwsqrsummasklocal    = nvWSqrSumMaskLocal_MPIManyVector;

  /* single buffer reduction operations */
  v->ops->nvdotprodmultilocal     = nvDotProdMultiLocal_MPIManyVector;
  v->ops->nvdotprodmultiallreduce = nvDotProdMultiAllReduce_MPIManyVector;
  MVAPPEND(SetComplexCoefficientOps)(v);
  MVAPPEND(SetComplexDotOps)(v);

  /* XBraid interface operations */
  v->ops->nvbufsize   = nvBufSize_MPIManyVector;
  v->ops->nvbufpack   = nvBufPack_MPIManyVector;
  v->ops->nvbufunpack = nvBufUnpack_MPIManyVector;

  /* debugging functions */
  v->ops->nvprint     = nvPrint_MPIManyVector;
  v->ops->nvprintfile = nvPrintFile_MPIManyVector;

  for (sunindextype i = 0; i < num_subvectors; i++)
  {
    content->subvec_array[i] = vec_array[i];
  }

  /* duplicate input communicator (if non-NULL) */
  if (comm != MPI_COMM_NULL)
  {
    int status = MPI_Comm_dup(comm, &content->comm);
    err        = ManyVectorAgreeError(comm, status == MPI_SUCCESS ? SUN_SUCCESS
                                                                  : SUN_ERR_MPI_FAIL);
    if (err != SUN_SUCCESS) { goto fail; }
    if (MPI_Allreduce(&local_length, &content->global_length, 1,
                      MPI_SUNINDEXTYPE, MPI_SUM, content->comm) != MPI_SUCCESS)
    {
      err = SUN_ERR_MPI_FAIL;
      goto fail;
    }
  }
  else { content->global_length = local_length; }

  return v;

fail:
  if (v) { nvDestroy_MPIManyVector(v); }
  SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, "Cannot make MPIManyVector",
                      err, SUNCTX_);
  return NULL;
}
#endif

#ifdef MANYVECTOR_BUILD_WITH_MPI
/* This function creates an MPIManyVector from a set of existing
   N_Vector objects, under the requirement that all MPI-aware
   sub-vectors use the same MPI communicator (this is verified
   internally).  If no sub-vector is MPI-aware, then this
   function will return NULL. For single-node partitioning,
   the regular (not MPI aware) manyvector should be used. */
N_Vector N_VNew_MPIManyVector(sunindextype num_subvectors, N_Vector* vec_array,
                              SUNContext sunctx)
{
  SUNFunctionBegin(sunctx);
  MPI_Comm comm  = MPI_COMM_NULL;
  SUNErrCode err = SUN_SUCCESS;
  SUNCheckNull(vec_array, SUN_ERR_ARG_CORRUPT);

  for (sunindextype i = 0; i < num_subvectors; i++)
  {
    if (!vec_array[i] || !vec_array[i]->ops)
    {
      err = SUN_ERR_ARG_CORRUPT;
      continue;
    }
    MPI_Comm vcomm = N_VGetCommunicator(vec_array[i]);
    if (vcomm == MPI_COMM_NULL) { continue; }

    if (comm == MPI_COMM_NULL) { comm = vcomm; }
    else
    {
      int comparison;
      if (MPI_Comm_compare(vcomm, comm, &comparison) != MPI_SUCCESS)
      {
        err = SUN_ERR_MPI_FAIL;
      }
      else if (comparison != MPI_IDENT && comparison != MPI_CONGRUENT)
      {
        err = SUN_ERR_ARG_INCOMPATIBLE;
      }
    }
  }

  err = ManyVectorAgreeError(comm, err);
  if (err != SUN_SUCCESS)
  {
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__,
                        "All MPI subvectors must have matching communicators",
                        err, SUNCTX_);
    return NULL;
  }
  if (comm == MPI_COMM_NULL) { return NULL; }
  return N_VMake_MPIManyVector(comm, num_subvectors, vec_array, sunctx);
}
#else
/* This function creates a ManyVector from a set of existing
   N_Vector objects.  ManyVector objects created with this constructor
   may be used to describe data partitioning within a single node. */
N_Vector N_VNew_ManyVector(sunindextype num_subvectors, N_Vector* vec_array,
                           SUNContext sunctx)
{
  SUNFunctionBegin(sunctx);

  N_Vector v;
  N_VectorContent_ManyVector content;
  sunindextype i, local_length;

  /* Check that input N_Vectors are non-NULL */
  SUNAssertNull(vec_array, SUN_ERR_ARG_CORRUPT);
  for (i = 0; i < num_subvectors; i++)
  {
    SUNAssertNull(vec_array[i], SUN_ERR_ARG_CORRUPT);
  }

  /* Create vector */
  v = NULL;
  v = N_VNewEmpty(sunctx);
  SUNCheckLastErrNull();

  /* Attach operations */

  /* constructors, destructors, and utility operations */
  v->ops->nvgetvectorid        = nvGetVectorID_ManyVector;
  v->ops->nvcloneempty         = nvCloneEmpty_ManyVector;
  v->ops->nvclone              = nvClone_ManyVector;
  v->ops->nvdestroy            = nvDestroy_ManyVector;
  v->ops->nvgetlength          = nvGetLength_ManyVector;
  v->ops->nvgetlocallength     = nvGetLocalLength_ManyVector;
  v->ops->nvgetprecision       = nvGetPrecision_ManyVector;
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  v->ops->nvhascomplexdata     = nvHasComplexData_ManyVector;
#endif
  v->ops->nvclonewithprecision = nvCloneWithPrecision_ManyVector;
  v->ops->nvconvert            = nvConvert_ManyVector;

  /* standard vector operations */
  v->ops->nvlinearsum      = nvLinearSum_ManyVector;
  v->ops->nvconst          = nvConst_ManyVector;
  v->ops->nvprod           = nvProd_ManyVector;
  v->ops->nvdiv            = nvDiv_ManyVector;
  v->ops->nvscale          = nvScale_ManyVector;
  v->ops->nvabs            = nvAbs_ManyVector;
  v->ops->nvinv            = nvInv_ManyVector;
  v->ops->nvaddconst       = nvAddConst_ManyVector;
  v->ops->nvdotprodreal        = nvDotProdLocalReal_ManyVector;
  v->ops->nvdotprod = nvDotProd_ManyVector;
  v->ops->nvmaxnorm        = nvMaxNormLocal_ManyVector;
  v->ops->nvwrmsnorm       = nvWrmsNorm_ManyVector;
  v->ops->nvwrmsnormmask   = nvWrmsNormMask_ManyVector;
  v->ops->nvmin            = nvMinLocal_ManyVector;
  v->ops->nvwl2norm        = nvWL2Norm_ManyVector;
  v->ops->nvl1norm         = nvL1NormLocal_ManyVector;
  v->ops->nvcompare        = nvCompare_ManyVector;
  v->ops->nvinvtest        = nvInvTestLocal_ManyVector;
  v->ops->nvconstrmask     = nvConstrMaskLocal_ManyVector;
  v->ops->nvminquotient    = nvMinQuotientLocal_ManyVector;

  /* fused vector operations */
  v->ops->nvlinearcombination = nvLinearCombination_ManyVector;
  v->ops->nvscaleaddmulti     = nvScaleAddMulti_ManyVector;
  v->ops->nvdotprodmulti      = nvDotProdMulti_ManyVector;

  /* vector array operations */
  v->ops->nvwrmsnormvectorarray     = nvWrmsNormVectorArray_ManyVector;
  v->ops->nvwrmsnormmaskvectorarray = nvWrmsNormMaskVectorArray_ManyVector;

  /* local reduction operations */
  v->ops->nvdotprodlocalreal        = nvDotProdLocalReal_ManyVector;
  v->ops->nvdotprodlocal = VdotProdLocal_ManyVector;
  v->ops->nvmaxnormlocal        = nvMaxNormLocal_ManyVector;
  v->ops->nvminlocal            = nvMinLocal_ManyVector;
  v->ops->nvl1normlocal         = nvL1NormLocal_ManyVector;
  v->ops->nvinvtestlocal        = nvInvTestLocal_ManyVector;
  v->ops->nvconstrmasklocal     = nvConstrMaskLocal_ManyVector;
  v->ops->nvminquotientlocal    = nvMinQuotientLocal_ManyVector;
  v->ops->nvwsqrsumlocal        = nvWSqrSumLocal_ManyVector;
  v->ops->nvwsqrsummasklocal    = nvWSqrSumMaskLocal_ManyVector;

  /* single buffer reduction operations */
  v->ops->nvdotprodmultilocal = nvDotProdMultiLocal_ManyVector;
  MVAPPEND(SetComplexCoefficientOps)(v);
  MVAPPEND(SetComplexDotOps)(v);

  /* XBraid interface operations */
  v->ops->nvbufsize   = nvBufSize_ManyVector;
  v->ops->nvbufpack   = nvBufPack_ManyVector;
  v->ops->nvbufunpack = nvBufUnpack_ManyVector;

  /* debugging functions */
  v->ops->nvprint     = nvPrint_ManyVector;
  v->ops->nvprintfile = nvPrintFile_ManyVector;

  /* Create content */
  content = NULL;
  content = (N_VectorContent_ManyVector)malloc(sizeof *content);
  SUNAssertNull(content, SUN_ERR_MALLOC_FAIL);

  /* Attach content */
  v->content = content;

  /* Attach content components */

  /* allocate and set subvector array */
  content->num_subvectors = num_subvectors;
  content->own_data       = SUNFALSE;

  content->subvec_array = NULL;
  content->subvec_array = (N_Vector*)malloc(num_subvectors * sizeof(N_Vector));
  SUNAssertNull(content->subvec_array, SUN_ERR_MALLOC_FAIL);

  for (i = 0; i < num_subvectors; i++)
  {
    content->subvec_array[i] = vec_array[i];
  }
  content->has_complex_data = ManyVectorAnyChildComplex(num_subvectors,
                                                        vec_array);

  /* Determine overall ManyVector length: sum contributions from all subvectors */
  local_length = 0;
  for (i = 0; i < num_subvectors; i++)
  {
    SUNAssertNull(vec_array[i]->ops->nvgetlength, SUN_ERR_NOT_IMPLEMENTED);
    local_length += N_VGetLength(vec_array[i]);
    SUNCheckLastErrNull();
  }
  content->global_length = local_length;

  return (v);
}
#endif

/* This function returns the vec_num sub-N_Vector from the N_Vector
   array.  If vec_num is outside of applicable bounds, NULL is returned. */
N_Vector MVAPPEND(N_VGetSubvector)(N_Vector v, sunindextype vec_num)
{
  SUNFunctionBegin(v->sunctx);
  SUNAssertNull(vec_num >= 0, SUN_ERR_ARG_OUTOFRANGE);
  SUNAssertNull(vec_num < MANYVECTOR_NUM_SUBVECS(v), SUN_ERR_ARG_OUTOFRANGE);
  return (MANYVECTOR_SUBVEC(v, vec_num));
}

/* This function returns data pointer for the vec_num sub-N_Vector from
   the N_Vector array.  If vec_num is outside of applicable bounds, or if
   the subvector does not support the N_VGetArrayPointer routine, then
   NULL is returned. */
sunscalartype* MVAPPEND(N_VGetSubvectorArrayPointer)(N_Vector v,
                                                     sunindextype vec_num)
{
  SUNFunctionBegin(v->sunctx);
  SUNAssertNull(vec_num >= 0, SUN_ERR_ARG_OUTOFRANGE);
  SUNAssertNull(vec_num < MANYVECTOR_NUM_SUBVECS(v), SUN_ERR_ARG_OUTOFRANGE);
  sunscalartype* arr = NULL;
  if (MANYVECTOR_SUBVEC(v, vec_num)->ops->nvgetarraypointer)
  {
    arr = N_VGetArrayPointer(MANYVECTOR_SUBVEC(v, vec_num));
    SUNCheckLastErrNull();
  }
  return arr;
}

/* This function sets the data pointer for the vec_num sub-N_Vector from
   the N_Vector array.  If vec_num is outside of applicable bounds, or if
   the subvector does not support the N_VSetArrayPointer routine, then
   -1 is returned; otherwise this routine returns 0. */
SUNErrCode MVAPPEND(N_VSetSubvectorArrayPointer)(sunscalartype* v_data,
                                                 N_Vector v, sunindextype vec_num)
{
  SUNFunctionBegin(v->sunctx);
  SUNAssert(vec_num >= 0, SUN_ERR_ARG_OUTOFRANGE);
  SUNAssert(vec_num < MANYVECTOR_NUM_SUBVECS(v), SUN_ERR_ARG_OUTOFRANGE);
  N_VSetArrayPointer(v_data, MANYVECTOR_SUBVEC(v, vec_num));
  SUNCheckLastErr();
  return SUN_SUCCESS;
}

/* This function returns the overall number of sub-vectors.
   It returns a locally stored integer, and is therefore a local call. */
sunindextype MVAPPEND(N_VGetNumSubvectors)(N_Vector v)
{
  return (MANYVECTOR_NUM_SUBVECS(v));
}

/* -----------------------------------------------------------------
   ManyVector implementations of generic NVector routines
   -----------------------------------------------------------------*/

/* Returns vector type ID. Used to identify vector implementation
   from abstract N_Vector interface. */
N_Vector_ID MVAPPEND(nvGetVectorID)(SUNDIALS_MAYBE_UNUSED N_Vector v)
{
#ifdef MANYVECTOR_BUILD_WITH_MPI
  return (SUNDIALS_NVEC_MPIMANYVECTOR);
#else
  return (SUNDIALS_NVEC_MANYVECTOR);
#endif
}

/* Prints the vector to stdout, calling Print on subvectors. */
void MVAPPEND(nvPrint)(N_Vector x)
{
  sunindextype i;
  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    N_VPrint(MANYVECTOR_SUBVEC(x, i));
  }
  return;
}

/* Prints the vector to outfile, calling PrintFile on subvectors. */
void MVAPPEND(nvPrintFile)(N_Vector x, FILE* outfile)
{
  sunindextype i;
  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    N_VPrintFile(MANYVECTOR_SUBVEC(x, i), outfile);
  }
  return;
}

/* Clones a ManyVector, calling CloneEmpty on subvectors. */
N_Vector MVAPPEND(nvCloneEmpty)(N_Vector w)
{
  return ManyVectorClone(w, SUNTRUE, NULL, SUNFALSE);
}

/* Clones a ManyVector, calling Clone on subvectors. */
N_Vector MVAPPEND(nvClone)(N_Vector w)
{
  return ManyVectorClone(w, SUNFALSE, NULL, SUNFALSE);
}

static N_Vector MVAPPEND(nvCloneWithPrecision)(N_Vector w, SUNPrecision precision)
{
  return ManyVectorClone(w, SUNFALSE, &precision, SUNFALSE);
}

N_Vector MVAPPEND(N_VCloneWithPrecisions)(N_Vector w,
                                          const SUNPrecision* precisions)
{
  if (!w || !w->ops || !w->sunctx) { return NULL; }
  if (w->ops->nvclonewithprecision != MVAPPEND(nvCloneWithPrecision))
  {
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, "Not a ManyVector",
                        SUN_ERR_ARG_INCOMPATIBLE, w->sunctx);
    return NULL;
  }
  return ManyVectorClone(w, SUNFALSE, precisions, SUNTRUE);
}

/* Destroys a ManyVector */
void MVAPPEND(nvDestroy)(N_Vector v)
{
  SUNFunctionBegin(v->sunctx);

  sunindextype i;

  if (v == NULL) { return; }

  /* free content */
  if (v->content != NULL)
  {
    /* if subvectors are owned by v, then Destroy those */
    if ((MANYVECTOR_OWN_DATA(v) == SUNTRUE) && (MANYVECTOR_SUBVECS(v) != NULL))
    {
      for (i = 0; i < MANYVECTOR_NUM_SUBVECS(v); i++)
      {
        N_VDestroy(MANYVECTOR_SUBVEC(v, i));
        MANYVECTOR_SUBVEC(v, i) = NULL;
      }
    }

    /* free subvector array */
    free(MANYVECTOR_SUBVECS(v));
    MANYVECTOR_SUBVECS(v) = NULL;

#ifdef MANYVECTOR_BUILD_WITH_MPI
    /* free communicator */
    if (MANYVECTOR_COMM(v) != MPI_COMM_NULL)
    {
      SUNCheckMPICallVoid(MPI_Comm_free(&(MANYVECTOR_COMM(v))));
    }
    MANYVECTOR_COMM(v) = MPI_COMM_NULL;
#endif

    /* free content structure */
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

#ifdef MANYVECTOR_BUILD_WITH_MPI
/* This function retrieves the MPI Communicator from an MPIManyVector object. */
MPI_Comm nvGetCommunicator_MPIManyVector(N_Vector v)
{
  return (MANYVECTOR_COMM(v));
}
#endif

/* This function retrieves the global length of a ManyVector object. */
sunindextype MVAPPEND(nvGetLength)(N_Vector v)
{
  return (MANYVECTOR_GLOBLENGTH(v));
}

static SUNPrecision MVAPPEND(nvGetPrecision)(N_Vector v)
{
  SUNPrecision common = SUN_PRECISION_COMPOSITE;
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(v); i++)
  {
    N_Vector child = MANYVECTOR_SUBVEC(v, i);
    if (!child || !child->sunctx) { return SUN_PRECISION_NONE; }
    SUNPrecision precision = N_VGetPrecision(child);
    if (!SUNPrecision_GetDescriptor(child->sunctx, precision))
    {
      return SUN_PRECISION_NONE;
    }
    if (i == 0) { common = precision; }
    else if (precision != common) { common = SUN_PRECISION_COMPOSITE; }
  }
  return common;
}

sunindextype MVAPPEND(N_VGetSubvectorLocalLength)(N_Vector v, sunindextype vec_num)
{
  N_Vector child = MVAPPEND(N_VGetSubvector)(v, vec_num);
  if (!child || !child->ops) { return -1; }
  if (child->ops->nvgetlocallength) { return N_VGetLocalLength(child); }
  if (child->ops->nvgetlength && N_VGetCommunicator(child) == SUN_COMM_NULL)
  {
    return N_VGetLength(child);
  }
  return -1;
}

static sunindextype MVAPPEND(nvGetLocalLength)(N_Vector v)
{
  sunindextype total = 0;
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(v); i++)
  {
    sunindextype length = MVAPPEND(N_VGetSubvectorLocalLength)(v, i);
    if (length < 0 || length > MANYVECTOR_INDEX_MAX - total) { return -1; }
    total += length;
  }
  return total;
}

static SUNErrCode ManyVectorCheckWritable(N_Vector dest, N_Vector source)
{
  const SUNPrecisionDescriptor* from =
    SUNPrecision_GetDescriptor(source->sunctx, N_VGetPrecision(source));
  const SUNPrecisionDescriptor* to =
    SUNPrecision_GetDescriptor(dest->sunctx, N_VGetPrecision(dest));
  if (!from || !to || (from->domain == SUN_PRECISION_DOMAIN_COMPLEX &&
                      to->domain == SUN_PRECISION_DOMAIN_REAL))
  {
    return SUN_ERR_ARG_INCOMPATIBLE;
  }
  return SUN_SUCCESS;
}

static SUNErrCode ManyVectorCheckConvert(N_Vector dest, N_Vector source)
{
  if (source == dest) { return SUN_SUCCESS; }
  if (!source->ops->nvgetlocallength || !dest->ops->nvgetlocallength)
  {
    return SUN_ERR_NOT_IMPLEMENTED;
  }
  SUNErrCode err = ManyVectorCheckWritable(dest, source);
  if (err != SUN_SUCCESS) { return err; }
  if (dest->ops->nvconvert ||
      (dest->ops->nvscale && dest->ops->nvscale == source->ops->nvscale &&
       N_VGetPrecision(dest) == N_VGetPrecision(source)))
  {
    return SUN_SUCCESS;
  }
  return SUN_ERR_ARG_INCOMPATIBLE;
}

static SUNErrCode MVAPPEND(nvConvert)(N_Vector source, N_Vector destination)
{
  /* Conversion is local: generic N_VConvert can reject the local shape on
     some ranks before dispatching here. Do not enter a parent collective. */
  SUNErrCode err = MVCheckPair(destination, source, ManyVectorCheckConvert);
  if (err != SUN_SUCCESS) { return err; }
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(source); i++)
  {
    err = N_VConvert(MANYVECTOR_SUBVEC(source, i), MANYVECTOR_SUBVEC(destination, i));
    if (err != SUN_SUCCESS) { return err; }
  }
  return SUN_SUCCESS;
}

/* Performs the linear sum z = a*x + b*y by calling N_VLinearSum on all subvectors;
   this routine does not check that x, y and z are ManyVectors, if they have the
   same number of subvectors, or if these subvectors are compatible. */
void MVAPPEND(nvLinearSum)(sunscalartype a, N_Vector x, sunscalartype b,
                           N_Vector y, N_Vector z)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i;
  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    N_VLinearSum(a, MANYVECTOR_SUBVEC(x, i), b, MANYVECTOR_SUBVEC(y, i),
                 MANYVECTOR_SUBVEC(z, i));
    SUNCheckLastErrVoid();
  }
  return;
}

/* Performs the operation z = c by calling N_VConst on all subvectors. */
void MVAPPEND(nvConst)(sunscalartype c, N_Vector z)
{
  SUNFunctionBegin(z->sunctx);
  sunindextype i;
  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(z); i++)
  {
    N_VConst(c, MANYVECTOR_SUBVEC(z, i));
    SUNCheckLastErrVoid();
  }
  return;
}

/* Performs the operation z_j = x_j*y_j by calling N_VProd on all subvectors;
   this routine does not check that x, y and z are ManyVectors, if they have the
   same number of subvectors, or if these subvectors are compatible. */
void MVAPPEND(nvProd)(N_Vector x, N_Vector y, N_Vector z)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i;
  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    N_VProd(MANYVECTOR_SUBVEC(x, i), MANYVECTOR_SUBVEC(y, i),
            MANYVECTOR_SUBVEC(z, i));
    SUNCheckLastErrVoid();
  }
  return;
}

/* Performs the operation z_j = x_j/y_j by calling N_VDiv on all subvectors;
   this routine does not check that x, y and z are ManyVectors, if they have the
   same number of subvectors, or if these subvectors are compatible. */
void MVAPPEND(nvDiv)(N_Vector x, N_Vector y, N_Vector z)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i;
  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    N_VDiv(MANYVECTOR_SUBVEC(x, i), MANYVECTOR_SUBVEC(y, i),
           MANYVECTOR_SUBVEC(z, i));
    SUNCheckLastErrVoid();
  }
  return;
}

/* Performs the operation z_j = c*x_j by calling N_VScale on all subvectors;
   this routine does not check that x and z are ManyVectors, if they have the
   same number of subvectors, or if these subvectors are compatible. */
void MVAPPEND(nvScale)(sunscalartype c, N_Vector x, N_Vector z)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i;
  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    N_VScale(c, MANYVECTOR_SUBVEC(x, i), MANYVECTOR_SUBVEC(z, i));
    SUNCheckLastErrVoid();
  }
  return;
}

/* Performs the operation z_j = |x_j| by calling N_VAbs on all subvectors;
   this routine does not check that x and z are ManyVectors, if they have the
   same number of subvectors, or if these subvectors are compatible. */
void MVAPPEND(nvAbs)(N_Vector x, N_Vector z)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i;
  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    N_VAbs(MANYVECTOR_SUBVEC(x, i), MANYVECTOR_SUBVEC(z, i));
    SUNCheckLastErrVoid();
  }
  return;
}

/* Performs the operation z_j = 1/x_j by calling N_VInv on all subvectors;
   this routine does not check that x and z are ManyVectors, if they have the
   same number of subvectors, or if these subvectors are compatible. */
void MVAPPEND(nvInv)(N_Vector x, N_Vector z)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i;
  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    N_VInv(MANYVECTOR_SUBVEC(x, i), MANYVECTOR_SUBVEC(z, i));
    SUNCheckLastErrVoid();
  }
  return;
}

/* Performs the operation z_j = x_j + b by calling N_VAddConst on all subvectors;
   this routine does not check that x and z are ManyVectors, if they have the
   same number of subvectors, or if these subvectors are compatible. */
void MVAPPEND(nvAddConst)(N_Vector x, sunscalartype b, N_Vector z)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i;
  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    N_VAddConst(MANYVECTOR_SUBVEC(x, i), b, MANYVECTOR_SUBVEC(z, i));
    SUNCheckLastErrVoid();
  }
  return;
}

/* Performs the MPI task-local dot product of two ManyVectors by calling
   N_VDotProdLocalReal on all subvectors; this routine does not check that x and
   y are ManyVectors, if they have the same number of subvectors, or if these
   subvectors are compatible.

   If any subvector implements neither nvdotprodlocalreal nor nvdotprodlocal
   (NULL function pointers), then this routine will call N_VDotProdReal, but only
   accumulate the sum if this is the root task for that subvector's
   communicator (note: serial vectors are always root task). */
sunrealtype MVAPPEND(nvDotProdLocalReal)(N_Vector x, N_Vector y)
{
  SUNFunctionBegin(x->sunctx);
  SUNErrCode retval;
  sunindextype i;
  sunrealtype sum, contrib;
#ifdef MANYVECTOR_BUILD_WITH_MPI
  int rank;
#endif

  /* initialize output*/
  sum = ZERO;

  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
#ifdef MANYVECTOR_BUILD_WITH_MPI

    /* check for a local dot in subvector (N_VDotProdLocalReal falls back to
       the real part of nvdotprodlocal) */
    if (MANYVECTOR_SUBVEC(y, i)->ops->nvdotprodlocalreal ||
        MANYVECTOR_SUBVEC(y, i)->ops->nvdotprodlocal)
    {
      retval = N_VDotProdLocalReal(MANYVECTOR_SUBVEC(x, i),
                                  MANYVECTOR_SUBVEC(y, i), &contrib);
      if (retval != SUN_SUCCESS)
      {
        SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, NULL, retval, x->sunctx);
        return ZERO;
      }
      sum += contrib;
      /* otherwise, call nvdotprodreal and root tasks accumulate to overall sum */
    }
    else
    {
      retval = N_VDotProdReal(MANYVECTOR_SUBVEC(x, i),
                             MANYVECTOR_SUBVEC(y, i), &contrib);
      if (retval != SUN_SUCCESS)
      {
        SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, NULL, retval, x->sunctx);
        return ZERO;
      }

      /* get this task's rank in subvector communicator (note: serial
         subvectors will result in rank==0) */
      rank = SubvectorMPIRank(MANYVECTOR_SUBVEC(x, i));
      if (rank < 0) { return (ZERO); }
      if (rank == 0) { sum += contrib; }
    }

#else

    /* add subvector contribution */
    retval = N_VDotProdReal(MANYVECTOR_SUBVEC(x, i),
                           MANYVECTOR_SUBVEC(y, i), &contrib);
    if (retval != SUN_SUCCESS)
    {
      SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, NULL, retval, x->sunctx);
      return ZERO;
    }
    sum += contrib;

#endif
  }

  return (sum);
}

#ifdef MANYVECTOR_BUILD_WITH_MPI
/* Performs the dot product of two ManyVectors by calling N_VDotProdLocalReal and
   combining the results.  This routine does not check that x and y are
   ManyVectors, if they have the same number of subvectors, or if these
   subvectors are compatible. */
sunrealtype nvDotProdReal_MPIManyVector(N_Vector x, N_Vector y)
{
  SUNFunctionBegin(x->sunctx);
  sunrealtype lsum, gsum;
  lsum = gsum = nvDotProdLocalReal_MPIManyVector(x, y);
  SUNCheckLastErrNoRet();
  if (MANYVECTOR_COMM(x) != MPI_COMM_NULL)
  {
    SUNCheckMPICallNoRet(MPI_Allreduce(&lsum, &gsum, 1, MPI_SUNREALTYPE,
                                       MPI_SUM, MANYVECTOR_COMM(x)));
  }
  return (gsum);
}
#endif

/* Computes the local scalar dot product of two ManyVectors by accumulating
   the corresponding local dot products of their subvectors. */
static SUNErrCode MVAPPEND(VdotProdLocal)(N_Vector x, N_Vector y,
                                                  sunscalartype* result)
{
  return ManyVectorDots(1, x, &y, result, SUNFALSE, SUNTRUE, SUNFALSE);
}

SUNErrCode MVAPPEND(nvDotProd)(N_Vector x, N_Vector y, sunscalartype* result)
{
  return ManyVectorDots(1, x, &y, result, SUNFALSE, SUNFALSE, SUNFALSE);
}

/* Performs the MPI task-local maximum norm of a ManyVector by calling
   N_VMaxNormLocal on all subvectors.

   If any subvector does not implement the N_VMaxNormLocal routine (NULL
   function pointer), then this routine will call N_VMaxNorm instead. */
sunrealtype MVAPPEND(nvMaxNormLocal)(N_Vector x)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i;
  sunrealtype max, lmax;

  /* initialize output*/
  max = ZERO;

  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    /* check for nvmaxnormlocal in subvector */
    if (MANYVECTOR_SUBVEC(x, i)->ops->nvmaxnormlocal)
    {
      lmax = N_VMaxNormLocal(MANYVECTOR_SUBVEC(x, i));
      SUNCheckLastErrNoRet();
      max = (max > lmax) ? max : lmax;

      /* otherwise, call nvmaxnorm and accumulate to overall max */
    }
    else
    {
      lmax = N_VMaxNorm(MANYVECTOR_SUBVEC(x, i));
      SUNCheckLastErrNoRet();
      max = (max > lmax) ? max : lmax;
    }
  }

  return (max);
}

#ifdef MANYVECTOR_BUILD_WITH_MPI
/* Performs the maximum norm of a ManyVector by calling N_VMaxNormLocal and
   combining the results. */
sunrealtype nvMaxNorm_MPIManyVector(N_Vector x)
{
  SUNFunctionBegin(x->sunctx);
  sunrealtype lmax, gmax;
  lmax = gmax = nvMaxNormLocal_MPIManyVector(x);
  SUNCheckLastErrNoRet();
  if (MANYVECTOR_COMM(x) != MPI_COMM_NULL)
  {
    SUNCheckMPICallNoRet(MPI_Allreduce(&lmax, &gmax, 1, MPI_SUNREALTYPE,
                                       MPI_MAX, MANYVECTOR_COMM(x)));
  }
  return (gmax);
}
#endif

/* Performs the MPI task-local weighted squared sum of a ManyVector by calling
   N_VWSqrSumLocal on all subvectors; this routine does not check that x and
   w are ManyVectors, if they have the same number of subvectors, or if these
   subvectors are compatible.

   If any subvector does not implement the N_VWSqrSumLocal routine (NULL
   function pointer), then this routine will call N_VWrmsNorm and N_VGetLength
   to unravel the squared sum of the subvector components.  It will then only
   accumulate this to the overall sum if this is the root task for that
   subvector's communicator (note: serial vectors are always root task). */
sunrealtype MVAPPEND(nvWSqrSumLocal)(N_Vector x, N_Vector w)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i, N;
  sunrealtype sum, contrib;
#ifdef MANYVECTOR_BUILD_WITH_MPI
  int rank;
#endif

  /* initialize output*/
  sum = ZERO;

  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
#ifdef MANYVECTOR_BUILD_WITH_MPI

    /* check for nvwsqrsumlocal in subvector */
    if (MANYVECTOR_SUBVEC(x, i)->ops->nvwsqrsumlocal)
    {
      sum += N_VWSqrSumLocal(MANYVECTOR_SUBVEC(x, i), MANYVECTOR_SUBVEC(w, i));
      SUNCheckLastErrNoRet();

      /* otherwise, call nvwrmsnorm, and accumulate to overall sum on root task */
    }
    else
    {
      contrib = N_VWrmsNorm(MANYVECTOR_SUBVEC(x, i), MANYVECTOR_SUBVEC(w, i));
      SUNCheckLastErrNoRet();

      /* get this task's rank in subvector communicator (note: serial
         subvectors will result in rank==0) */
      rank = SubvectorMPIRank(MANYVECTOR_SUBVEC(x, i));
      if (rank < 0) { return (ZERO); }
      if (rank == 0)
      {
        N = N_VGetLength(MANYVECTOR_SUBVEC(x, i));
        SUNCheckLastErrNoRet();
        sum += (contrib * contrib * N);
      }
    }

#else

    /* accumulate subvector contribution to overall sum */
    contrib = N_VWrmsNorm(MANYVECTOR_SUBVEC(x, i), MANYVECTOR_SUBVEC(w, i));
    SUNCheckLastErrNoRet();
    N = N_VGetLength(MANYVECTOR_SUBVEC(x, i));
    SUNCheckLastErrNoRet();
    sum += (contrib * contrib * N);

#endif
  }

  return (sum);
}

/* Performs the WRMS norm of a ManyVector by calling N_VWSqrSumLocal and
   combining the results; this routine does not check that x and
   w are ManyVectors, if they have the same number of subvectors, or if these
   subvectors are compatible. */
sunrealtype MVAPPEND(nvWrmsNorm)(N_Vector x, N_Vector w)
{
  SUNFunctionBegin(x->sunctx);
  sunrealtype gsum;
#ifdef MANYVECTOR_BUILD_WITH_MPI
  sunrealtype lsum;
  lsum = gsum = nvWSqrSumLocal_MPIManyVector(x, w);
  SUNCheckLastErrNoRet();
  if (MANYVECTOR_COMM(x) != MPI_COMM_NULL)
  {
    SUNCheckMPICallNoRet(MPI_Allreduce(&lsum, &gsum, 1, MPI_SUNREALTYPE,
                                       MPI_SUM, MANYVECTOR_COMM(x)));
  }
#else
  gsum = nvWSqrSumLocal_ManyVector(x, w);
  SUNCheckLastErrNoRet();
#endif
  return (SUNRsqrt(gsum / (MANYVECTOR_GLOBLENGTH(x))));
}

/* Performs the MPI task-local masked weighted squared sum of a ManyVector by
   calling N_VWSqrSumMaskLocal on all subvectors; this routine does not check
   that x, w and id are ManyVectors, if they have the same number of
   subvectors, or if these subvectors are compatible.

   If any subvector does not implement the N_VWSqrSumLocal routine (NULL
   function pointer), then this routine will call N_VWrmsNormMask and
   N_VGetLength to unravel the masked squared sum of the subvector components.
   It will then only accumulate this to the overall sum if this is the root
   task for that subvector's communicator (note: serial vectors are always
   root task). */
sunrealtype MVAPPEND(nvWSqrSumMaskLocal)(N_Vector x, N_Vector w, N_Vector id)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i, N;
  sunrealtype sum, contrib;
#ifdef MANYVECTOR_BUILD_WITH_MPI
  int rank;
#endif

  /* initialize output*/
  sum = ZERO;

  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
#ifdef MANYVECTOR_BUILD_WITH_MPI

    /* check for nvwsqrsummasklocal in subvector */
    if (MANYVECTOR_SUBVEC(x, i)->ops->nvwsqrsummasklocal)
    {
      sum += N_VWSqrSumMaskLocal(MANYVECTOR_SUBVEC(x, i), MANYVECTOR_SUBVEC(w, i),
                                 MANYVECTOR_SUBVEC(id, i));
      SUNCheckLastErrNoRet();

      /* otherwise, call nvwrmsnormmask, and accumulate to overall sum on root task */
    }
    else
    {
      contrib = N_VWrmsNormMask(MANYVECTOR_SUBVEC(x, i), MANYVECTOR_SUBVEC(w, i),
                                MANYVECTOR_SUBVEC(id, i));
      SUNCheckLastErrNoRet();

      /* get this task's rank in subvector communicator (note: serial
         subvectors will result in rank==0) */
      rank = SubvectorMPIRank(MANYVECTOR_SUBVEC(x, i));
      if (rank < 0) { return (ZERO); }
      if (rank == 0)
      {
        N = N_VGetLength(MANYVECTOR_SUBVEC(x, i));
        SUNCheckLastErrNoRet();
        sum += (contrib * contrib * N);
      }
    }

#else

    /* accumulate subvector contribution to overall sum */
    contrib = N_VWrmsNormMask(MANYVECTOR_SUBVEC(x, i), MANYVECTOR_SUBVEC(w, i),
                              MANYVECTOR_SUBVEC(id, i));
    SUNCheckLastErrNoRet();
    N = N_VGetLength(MANYVECTOR_SUBVEC(x, i));
    SUNCheckLastErrNoRet();
    sum += (contrib * contrib * N);

#endif
  }

  return (sum);
}

/* Performs the masked WRMS norm of a ManyVector by calling N_VWSqrSumMaskLocal
   and combining the results; this routine does not check that x, w and id are
   ManyVectors, if they have the same number of subvectors, or if these subvectors
   are compatible. */
sunrealtype MVAPPEND(nvWrmsNormMask)(N_Vector x, N_Vector w, N_Vector id)
{
  SUNFunctionBegin(x->sunctx);
  sunrealtype gsum;
#ifdef MANYVECTOR_BUILD_WITH_MPI
  sunrealtype lsum;
  lsum = gsum = nvWSqrSumMaskLocal_MPIManyVector(x, w, id);
  SUNCheckLastErrNoRet();
  if (MANYVECTOR_COMM(x) != MPI_COMM_NULL)
  {
    SUNCheckMPICallNoRet(MPI_Allreduce(&lsum, &gsum, 1, MPI_SUNREALTYPE,
                                       MPI_SUM, MANYVECTOR_COMM(x)));
  }
#else
  gsum = nvWSqrSumMaskLocal_ManyVector(x, w, id);
  SUNCheckLastErrNoRet();
#endif
  return (SUNRsqrt(gsum / (MANYVECTOR_GLOBLENGTH(x))));
}

/* Computes the MPI task-local minimum entry of a ManyVector by calling
   N_VMinLocal on all subvectors.

   If any subvector does not implement the N_VMinLocal routine (NULL
   function pointer), then this routine will call N_VMin instead. */
sunrealtype MVAPPEND(nvMinLocal)(N_Vector x)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i;
  sunrealtype min, lmin;

  /* initialize output*/
  min = SUN_BIG_REAL;

  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    /* check for nvminlocal in subvector */
    if (MANYVECTOR_SUBVEC(x, i)->ops->nvminlocal)
    {
      lmin = N_VMinLocal(MANYVECTOR_SUBVEC(x, i));
      SUNCheckLastErrNoRet();
      min = (min < lmin) ? min : lmin;

      /* otherwise, call nvmin and accumulate to overall min */
    }
    else
    {
      lmin = N_VMin(MANYVECTOR_SUBVEC(x, i));
      SUNCheckLastErrNoRet();
      min = (min < lmin) ? min : lmin;
    }
  }

  return (min);
}

#ifdef MANYVECTOR_BUILD_WITH_MPI
/* Computes the minimum entry of a ManyVector by calling N_VMinLocal and
   combining the results. */
sunrealtype nvMin_MPIManyVector(N_Vector x)
{
  SUNFunctionBegin(x->sunctx);
  sunrealtype lmin, gmin;
  lmin = gmin = nvMinLocal_MPIManyVector(x);
  SUNCheckLastErrNoRet();
  if (MANYVECTOR_COMM(x) != MPI_COMM_NULL)
  {
    SUNCheckMPICallNoRet(MPI_Allreduce(&lmin, &gmin, 1, MPI_SUNREALTYPE,
                                       MPI_MIN, MANYVECTOR_COMM(x)));
  }
  return (gmin);
}
#endif

/* Performs the WL2 norm of a ManyVector by calling N_VSqrSumLocal and
   'massaging' the result.  This routine does not check that x and w are
   ManyVectors, if they have the same number of subvectors, or if these
   subvectors are compatible. */
sunrealtype MVAPPEND(nvWL2Norm)(N_Vector x, N_Vector w)
{
  SUNFunctionBegin(x->sunctx);
  sunrealtype gsum;
#ifdef MANYVECTOR_BUILD_WITH_MPI
  sunrealtype lsum;
  lsum = gsum = nvWSqrSumLocal_MPIManyVector(x, w);
  SUNCheckLastErrNoRet();
  if (MANYVECTOR_COMM(x) != MPI_COMM_NULL)
  {
    SUNCheckMPICallNoRet(MPI_Allreduce(&lsum, &gsum, 1, MPI_SUNREALTYPE,
                                       MPI_SUM, MANYVECTOR_COMM(x)));
  }
#else
  gsum = nvWSqrSumLocal_ManyVector(x, w);
  SUNCheckLastErrNoRet();
#endif
  return (SUNRsqrt(gsum));
}

/* Performs the MPI task-local L1 norm of a ManyVector by calling N_VL1NormLocal on
   all subvectors.  If any subvector does not implement the N_VL1NormLocal routine
   (NULL function pointer), then this routine will call N_VL1Norm, but only
   accumulate the sum if this is the root task for that subvector's
   communicator (note: serial vectors are always root task). */
sunrealtype MVAPPEND(nvL1NormLocal)(N_Vector x)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i;
  sunrealtype sum;
#ifdef MANYVECTOR_BUILD_WITH_MPI
  sunrealtype contrib;
  int rank;
#endif

  /* initialize output*/
  sum = ZERO;

  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
#ifdef MANYVECTOR_BUILD_WITH_MPI

    /* check for nvl1normlocal in subvector */
    if (MANYVECTOR_SUBVEC(x, i)->ops->nvl1normlocal)
    {
      sum += N_VL1NormLocal(MANYVECTOR_SUBVEC(x, i));
      SUNCheckLastErrNoRet();

      /* otherwise, call nvl1norm and root tasks accumulate to overall sum */
    }
    else
    {
      contrib = N_VL1Norm(MANYVECTOR_SUBVEC(x, i));
      SUNCheckLastErrNoRet();

      /* get this task's rank in subvector communicator (note: serial
         subvectors will result in rank==0) */
      rank = SubvectorMPIRank(MANYVECTOR_SUBVEC(x, i));
      if (rank < 0) { return (ZERO); }
      if (rank == 0) { sum += contrib; }
    }

#else

    /* accumulate subvector contribution to overall sum */
    sum += N_VL1Norm(MANYVECTOR_SUBVEC(x, i));
    SUNCheckLastErrNoRet();

#endif
  }

  return (sum);
}

#ifdef MANYVECTOR_BUILD_WITH_MPI
/* Performs the L1 norm of a ManyVector by calling N_VL1NormLocal and
   combining the results. */
sunrealtype nvL1Norm_MPIManyVector(N_Vector x)
{
  SUNFunctionBegin(x->sunctx);
  sunrealtype lsum, gsum;
  lsum = gsum = nvL1NormLocal_MPIManyVector(x);
  SUNCheckLastErrNoRet();
  if (MANYVECTOR_COMM(x) != MPI_COMM_NULL)
  {
    SUNCheckMPICallNoRet(MPI_Allreduce(&lsum, &gsum, 1, MPI_SUNREALTYPE,
                                       MPI_SUM, MANYVECTOR_COMM(x)));
  }
  return (gsum);
}
#endif

/* Performs N_VCompare on all subvectors; this routine does not check that x and z are
   ManyVectors, if they have the same number of subvectors, or if these subvectors are
   compatible. */
void MVAPPEND(nvCompare)(sunrealtype c, N_Vector x, N_Vector z)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i;
  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    N_VCompare(c, MANYVECTOR_SUBVEC(x, i), MANYVECTOR_SUBVEC(z, i));
    SUNCheckLastErrVoid();
  }
  return;
}

/* Performs the MPI task-local InvTest for a ManyVector by calling N_VInvTestLocal
   on all subvectors and combining the results appropriately.  This routine does
   not check that x and z are ManyVectors, if they have the same number of
   subvectors, or if these subvectors are compatible.

   If any subvector does not implement the N_VInvTestLocal routine (NULL
   function pointer), then this routine will call N_VInvTest instead. */
sunbooleantype MVAPPEND(nvInvTestLocal)(N_Vector x, N_Vector z)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i;
  sunbooleantype val, subval;

  /* initialize output*/
  val = SUNTRUE;

  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    /* check for nvinvtestlocal in subvector */
    if (MANYVECTOR_SUBVEC(x, i)->ops->nvinvtestlocal)
    {
      subval = N_VInvTestLocal(MANYVECTOR_SUBVEC(x, i), MANYVECTOR_SUBVEC(z, i));
      SUNCheckLastErrNoRet();
      val = (val && subval);

      /* otherwise, call nvinvtest and accumulate to overall val */
    }
    else
    {
      subval = N_VInvTest(MANYVECTOR_SUBVEC(x, i), MANYVECTOR_SUBVEC(z, i));
      SUNCheckLastErrNoRet();
      val = (val && subval);
    }
  }

  return (val);
}

#ifdef MANYVECTOR_BUILD_WITH_MPI
/* Performs the InvTest for a ManyVector by calling N_VInvTestLocal and
   combining the results. This routine does not check that x and z
   are ManyVectors, if they have the same number of subvectors, or if these
   subvectors are compatible. */
sunbooleantype nvInvTest_MPIManyVector(N_Vector x, N_Vector z)
{
  SUNFunctionBegin(x->sunctx);
  sunrealtype val, gval;
  sunbooleantype invtest = nvInvTestLocal_MPIManyVector(x, z);
  SUNCheckLastErrNoRet();
  val = gval = (invtest) ? ONE : ZERO;
  if (MANYVECTOR_COMM(x) != MPI_COMM_NULL)
  {
    SUNCheckMPICallNoRet(MPI_Allreduce(&val, &gval, 1, MPI_SUNREALTYPE, MPI_MIN,
                                       MANYVECTOR_COMM(x)));
  }
  return (gval != ZERO);
}
#endif

/* Performs the MPI task-local ConstrMask for a ManyVector by calling N_VConstrMaskLocal
   on all subvectors and combining the results appropriately.  This routine does not
   check that c, x and m are ManyVectors, if they have the same number of subvectors,
   or if these subvectors are compatible.

   If any subvector does not implement the N_VConstrMaskLocal routine (NULL
   function pointer), then this routine will call N_VConstrMask instead. */
sunbooleantype MVAPPEND(nvConstrMaskLocal)(N_Vector c, N_Vector x, N_Vector m)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i;
  sunbooleantype val, subval;

  /* initialize output*/
  val = SUNTRUE;

  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    /* check for nvconstrmasklocal in subvector */
    if (MANYVECTOR_SUBVEC(x, i)->ops->nvconstrmasklocal)
    {
      subval = N_VConstrMaskLocal(MANYVECTOR_SUBVEC(c, i),
                                  MANYVECTOR_SUBVEC(x, i),
                                  MANYVECTOR_SUBVEC(m, i));
      SUNCheckLastErrNoRet();
      val = (val && subval);

      /* otherwise, call nvconstrmask and accumulate to overall val */
    }
    else
    {
      subval = N_VConstrMask(MANYVECTOR_SUBVEC(c, i), MANYVECTOR_SUBVEC(x, i),
                             MANYVECTOR_SUBVEC(m, i));
      SUNCheckLastErrNoRet();
      val = (val && subval);
    }
  }

  return (val);
}

#ifdef MANYVECTOR_BUILD_WITH_MPI
/* Performs the ConstrMask for a ManyVector by calling N_VConstrMaskLocal and
   combining the results.  This routine does not check that c, x and m
   are ManyVectors, if they have the same number of subvectors, or if these
   subvectors are compatible. */
sunbooleantype nvConstrMask_MPIManyVector(N_Vector c, N_Vector x, N_Vector m)
{
  SUNFunctionBegin(x->sunctx);
  sunrealtype val, gval;
  sunbooleantype constrmask = nvConstrMaskLocal_MPIManyVector(c, x, m);
  SUNCheckLastErrNoRet();
  val = gval = (constrmask) ? ONE : ZERO;
  if (MANYVECTOR_COMM(x) != MPI_COMM_NULL)
  {
    SUNCheckMPICallNoRet(MPI_Allreduce(&val, &gval, 1, MPI_SUNREALTYPE, MPI_MIN,
                                       MANYVECTOR_COMM(x)));
  }
  return (gval != ZERO);
}
#endif

/* Performs the MPI task-local MinQuotient for a ManyVector by calling N_VMinQuotientLocal
   on all subvectors and combining the results appropriately.  This routine does not check
   that num and denom are ManyVectors, if they have the same number of subvectors, or if
   these subvectors are compatible.

   If any subvector does not implement the N_VMinQuotientLocal routine (NULL
   function pointer), then this routine will call N_VMinQuotient instead. */
sunrealtype MVAPPEND(nvMinQuotientLocal)(N_Vector num, N_Vector denom)
{
  SUNFunctionBegin(num->sunctx);
  sunindextype i;
  sunrealtype min, lmin;

  /* initialize output*/
  min = SUN_BIG_REAL;

  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(num); i++)
  {
    /* check for nvminquotientlocal in subvector */
    if (MANYVECTOR_SUBVEC(num, i)->ops->nvminquotientlocal)
    {
      lmin = N_VMinQuotientLocal(MANYVECTOR_SUBVEC(num, i),
                                 MANYVECTOR_SUBVEC(denom, i));
      SUNCheckLastErrNoRet();
      min = (min < lmin) ? min : lmin;

      /* otherwise, call nvmin and accumulate to overall min */
    }
    else
    {
      lmin = N_VMinQuotient(MANYVECTOR_SUBVEC(num, i),
                            MANYVECTOR_SUBVEC(denom, i));
      SUNCheckLastErrNoRet();
      min = (min < lmin) ? min : lmin;
    }
  }

  return (min);
}

#ifdef MANYVECTOR_BUILD_WITH_MPI
/* Performs the MinQuotient for a ManyVector by calling N_VMinQuotientLocal
   and combining the results.  This routine does not check that num and
   denom are ManyVectors, if they have the same number of subvectors, or if
   these subvectors are compatible. */
sunrealtype nvMinQuotient_MPIManyVector(N_Vector num, N_Vector denom)
{
  SUNFunctionBegin(num->sunctx);
  sunrealtype lmin, gmin;
  lmin = gmin = nvMinQuotientLocal_MPIManyVector(num, denom);
  SUNCheckLastErrNoRet();
  if (MANYVECTOR_COMM(num) != MPI_COMM_NULL)
  {
    SUNCheckMPICallNoRet(MPI_Allreduce(&lmin, &gmin, 1, MPI_SUNREALTYPE,
                                       MPI_MIN, MANYVECTOR_COMM(num)));
  }
  return (gmin);
}
#endif

/* -----------------------------------------------------------------
   Single buffer reduction operations
   ----------------------------------------------------------------- */

SUNErrCode MVAPPEND(nvDotProdMultiLocal)(int nvec, N_Vector x, N_Vector* Y,
                                         sunscalartype* dotprods)
{
  if (nvec < 0 || (uintmax_t)nvec > SIZE_MAX / sizeof(N_Vector) ||
      (uintmax_t)nvec > SIZE_MAX / sizeof(*dotprods))
  {
    return SUN_ERR_ARG_OUTOFRANGE;
  }
  if (!nvec) { return SUN_SUCCESS; }

  size_t size = (size_t)nvec * sizeof(*dotprods);
  N_Vector* Ysub = malloc((size_t)nvec * sizeof(*Ysub));
  sunscalartype* contrib = malloc(size);
  sunscalartype* sums = calloc((size_t)nvec, sizeof(*sums));
  SUNErrCode err = Ysub && contrib && sums ? SUN_SUCCESS : SUN_ERR_MALLOC_FAIL;

  for (sunindextype i = 0; err == SUN_SUCCESS && i < MANYVECTOR_NUM_SUBVECS(x);
       i++)
  {
    for (int j = 0; j < nvec; j++) { Ysub[j] = MANYVECTOR_SUBVEC(Y[j], i); }
    err = N_VDotProdMultiLocal(nvec, MANYVECTOR_SUBVEC(x, i), Ysub, contrib);
    if (err == SUN_SUCCESS)
    {
      for (int j = 0; j < nvec; j++) { sums[j] += contrib[j]; }
    }
  }

  if (err == SUN_SUCCESS) { memcpy(dotprods, sums, size); }
  free(Ysub);
  free(contrib);
  free(sums);
  return err;
}

#ifdef MANYVECTOR_BUILD_WITH_MPI
SUNErrCode nvDotProdMultiAllReduce_MPIManyVector(int nvec_total, N_Vector x,
                                                 sunscalartype* sum)
{
  return ManyVectorDotAllReduce(nvec_total, x, sum, sizeof(*sum),
                                 MPI_SUNSCALARTYPE);
}
#endif

/* -----------------------------------------------------------------
   Fused vector operations
   ----------------------------------------------------------------- */

SUNErrCode MVAPPEND(nvLinearCombination)(int nvec, sunscalartype* c,
                                         N_Vector* X, N_Vector z)
{
  if (nvec <= 0) { return SUN_ERR_ARG_OUTOFRANGE; }
  if (!c || !X) { return SUN_ERR_ARG_CORRUPT; }
  SUNErrCode err = MVComplexCheckCount(nvec, sizeof(N_Vector));
  if (err != SUN_SUCCESS) { return err; }
  /* Check every input before writing the first child. A later child may
     have complex data even when the first one is real. */
  err = MVCheckWritableLeavesArray(nvec, z, NULL, X);
  if (err != SUN_SUCCESS)
  {
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, NULL, err,
                        z ? z->sunctx : NULL);
    return err;
  }

  N_Vector* Xsub = malloc((size_t)nvec * sizeof(*Xsub));
  if (!Xsub) { return SUN_ERR_MALLOC_FAIL; }
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(z); i++)
  {
    MVComplexProject(nvec, X, i, Xsub);
    err = N_VLinearCombination(nvec, c, Xsub, MANYVECTOR_SUBVEC(z, i));
    if (err != SUN_SUCCESS) { break; }
  }
  free(Xsub);
  return err;
}

/* Performs the ScaleAddMulti operation by calling N_VScaleAddMulti on all
   subvectors; this routine does not check that x, or the components of X and Z are
   ManyVectors, if they have the same number of subvectors, or if these subvectors
   are compatible.

   NOTE: this routine is more challenging, due to the array-of-arrays of
   N_Vectors that comprise Y and Z.  This routine will be passed an array of
   ManyVectors, so to call the subvector-specific routines we must unravel
   the subvectors while retaining an array of outer vectors. */
SUNErrCode MVAPPEND(nvScaleAddMulti)(int nvec, sunscalartype* a, N_Vector x,
                                     N_Vector* Y, N_Vector* Z)
{
  SUNFunctionBegin(x->sunctx);
  sunindextype i, j;
  N_Vector *Ysub, *Zsub;
  SUNErrCode err = SUN_SUCCESS;

  /* Check every output before writing the first child (as in
     nvLinearCombination), so an error cannot leave outputs half-written. */
  for (j = 0; j < nvec && err == SUN_SUCCESS; j++)
  {
    err = MVCheckWritableLeaves(Z[j], x);
    if (err == SUN_SUCCESS) { err = MVCheckWritableLeaves(Z[j], Y[j]); }
  }
  if (err != SUN_SUCCESS)
  {
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, NULL, err, SUNCTX_);
    return err;
  }

  /* create arrays of nvec N_Vector pointers for reuse within loop */
  Ysub = (N_Vector*)malloc(nvec * sizeof(N_Vector));
  Zsub = (N_Vector*)malloc(nvec * sizeof(N_Vector));
  if (!Ysub || !Zsub)
  {
    free(Ysub);
    free(Zsub);
    return SUN_ERR_MALLOC_FAIL;
  }

  /* perform operation by calling N_VScaleAddMulti for each subvector */
  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    /* for each subvector, create the array of subvectors of Y and Z */
    for (j = 0; j < nvec; j++)
    {
      Ysub[j] = MANYVECTOR_SUBVEC(Y[j], i);
      Zsub[j] = MANYVECTOR_SUBVEC(Z[j], i);
    }

    /* now call N_VScaleAddMulti for this array of subvectors */
    err = N_VScaleAddMulti(nvec, a, MANYVECTOR_SUBVEC(x, i), Ysub, Zsub);
    if (err != SUN_SUCCESS) { break; }
  }

  /* clean up and return */
  free(Ysub);
  free(Zsub);
  return err;
}

/* Accumulates child dot products and reduces the full results array at once.
   Assumes that x and each Y entry have compatible subvector layouts. */
SUNErrCode MVAPPEND(nvDotProdMulti)(int nvec, N_Vector x, N_Vector* Y,
                                    sunscalartype* dotprods)
{
  return ManyVectorDots(nvec, x, Y, dotprods, SUNFALSE, SUNFALSE, SUNTRUE);
}

/* -----------------------------------------------------------------
   Vector array operations
   ----------------------------------------------------------------- */

/* Performs the LinearSumVectorArray operation by calling N_VLinearSumVectorArray
   on all subvectors; this routine does not check that the components of X, Y or Z are
   ManyVectors, if they have the same number of subvectors, or if these subvectors
   are compatible.

   NOTE: this routine is more challenging, due to the array-of-arrays of
   N_Vectors that comprise X, Y and Z.  This routine will be passed arrays of
   ManyVectors, so to call the subvector-specific routines we must unravel
   the subvectors while retaining arrays of outer vectors. */
SUNErrCode MVAPPEND(nvLinearSumVectorArray)(int nvec, sunscalartype a,
                                            N_Vector* X, sunscalartype b,
                                            N_Vector* Y, N_Vector* Z)
{
  SUNFunctionBegin(X[0]->sunctx);
  sunindextype i, j;
  N_Vector *Xsub, *Ysub, *Zsub;
  SUNErrCode err = SUN_SUCCESS;

  SUNAssert(nvec > 0, SUN_ERR_ARG_OUTOFRANGE);

  /* Check every output before writing the first child. */
  err = MVCheckWritableLeavesArray(nvec, NULL, Z, X);
  if (err == SUN_SUCCESS)
  {
    err = MVCheckWritableLeavesArray(nvec, NULL, Z, Y);
  }
  if (err != SUN_SUCCESS)
  {
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, NULL, err, SUNCTX_);
    return err;
  }

  /* create arrays of nvec N_Vector pointers for reuse within loop */
  Xsub = (N_Vector*)malloc(nvec * sizeof(N_Vector));
  Ysub = (N_Vector*)malloc(nvec * sizeof(N_Vector));
  Zsub = (N_Vector*)malloc(nvec * sizeof(N_Vector));
  if (!Xsub || !Ysub || !Zsub)
  {
    free(Xsub);
    free(Ysub);
    free(Zsub);
    return SUN_ERR_MALLOC_FAIL;
  }

  /* perform operation by calling N_VLinearSumVectorArray for each subvector */
  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(X[0]); i++)
  {
    /* for each subvector, create the array of subvectors of X, Y and Z */
    for (j = 0; j < nvec; j++)
    {
      Xsub[j] = MANYVECTOR_SUBVEC(X[j], i);
      Ysub[j] = MANYVECTOR_SUBVEC(Y[j], i);
      Zsub[j] = MANYVECTOR_SUBVEC(Z[j], i);
    }

    /* now call N_VLinearSumVectorArray for this array of subvectors */
    err = N_VLinearSumVectorArray(nvec, a, Xsub, b, Ysub, Zsub);
    if (err != SUN_SUCCESS) { break; }
  }

  /* clean up and return */
  free(Xsub);
  free(Ysub);
  free(Zsub);
  return err;
}

/* Performs the ScaleVectorArray operation by calling N_VScaleVectorArray
   on all subvectors; this routine does not check that the components of X or Z are
   ManyVectors, if they have the same number of subvectors, or if these subvectors
   are compatible.

   NOTE: this routine is more challenging, due to the array-of-arrays of
   N_Vectors that comprise X and Z.  This routine will be passed arrays of
   ManyVectors, so to call the subvector-specific routines we must unravel
   the subvectors while retaining arrays of outer vectors. */
SUNErrCode MVAPPEND(nvScaleVectorArray)(int nvec, sunscalartype* c, N_Vector* X,
                                        N_Vector* Z)
{
  SUNFunctionBegin(X[0]->sunctx);
  sunindextype i, j;
  N_Vector *Xsub, *Zsub;
  SUNErrCode err = SUN_SUCCESS;

  SUNAssert(nvec > 0, SUN_ERR_ARG_OUTOFRANGE);

  /* Check every output before writing the first child. */
  err = MVCheckWritableLeavesArray(nvec, NULL, Z, X);
  if (err != SUN_SUCCESS)
  {
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, NULL, err, SUNCTX_);
    return err;
  }

  /* create arrays of nvec N_Vector pointers for reuse within loop */
  Xsub = (N_Vector*)malloc(nvec * sizeof(N_Vector));
  Zsub = (N_Vector*)malloc(nvec * sizeof(N_Vector));
  if (!Xsub || !Zsub)
  {
    free(Xsub);
    free(Zsub);
    return SUN_ERR_MALLOC_FAIL;
  }

  /* perform operation by calling N_VScaleVectorArray for each subvector */
  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(X[0]); i++)
  {
    /* for each subvector, create the array of subvectors of X, Y and Z */
    for (j = 0; j < nvec; j++)
    {
      Xsub[j] = MANYVECTOR_SUBVEC(X[j], i);
      Zsub[j] = MANYVECTOR_SUBVEC(Z[j], i);
    }

    /* now call N_VScaleVectorArray for this array of subvectors */
    err = N_VScaleVectorArray(nvec, c, Xsub, Zsub);
    if (err != SUN_SUCCESS) { break; }
  }

  /* clean up and return */
  free(Xsub);
  free(Zsub);
  return err;
}

/* Performs the ConstVectorArray operation by calling N_VConstVectorArray
   on all subvectors.

   NOTE: this routine is more challenging, due to the array-of-arrays of
   N_Vectors that comprise Z.  This routine will be passed an array of
   ManyVectors, so to call the subvector-specific routines we must unravel
   the subvectors while retaining an array of outer vectors. */
SUNErrCode MVAPPEND(nvConstVectorArray)(int nvec, sunscalartype c, N_Vector* Z)
{
  SUNFunctionBegin(Z[0]->sunctx);
  sunindextype i, j;
  N_Vector* Zsub;
  SUNErrCode err = SUN_SUCCESS;

  SUNAssert(nvec > 0, SUN_ERR_ARG_OUTOFRANGE);

  /* create array of N_Vector pointers for reuse within loop */
  Zsub = (N_Vector*)malloc(nvec * sizeof(N_Vector));
  if (!Zsub) { return SUN_ERR_MALLOC_FAIL; }

  /* perform operation by calling N_VConstVectorArray for each subvector */
  for (i = 0; i < MANYVECTOR_NUM_SUBVECS(Z[0]); i++)
  {
    /* for each subvector, create the array of subvectors of X, Y and Z */
    for (j = 0; j < nvec; j++) { Zsub[j] = MANYVECTOR_SUBVEC(Z[j], i); }

    /* now call N_VConstVectorArray for this array of subvectors */
    err = N_VConstVectorArray(nvec, c, Zsub);
    if (err != SUN_SUCCESS) { break; }
  }

  /* clean up and return */
  free(Zsub);
  return err;
}

/* Performs the WrmsNormVectorArray operation by calling N_VWSqrSumLocal and combining
   results.  This routine does not check that the components of X or W are ManyVectors, if
   they have the same number of subvectors, or if these subvectors are compatible.

   NOTE: if all subvectors implement the N_VWSqrSumLocal routine, then this routine
   will require only a single array-valued reduction operation (in contrast to calling
   N_VWrmsNormVectorArray on all subvectors, where we would require num_subvectors
   separate reductions). */
SUNErrCode MVAPPEND(nvWrmsNormVectorArray)(int nvec, N_Vector* X, N_Vector* W,
                                           sunrealtype* nrm)
{
  SUNFunctionBegin(X[0]->sunctx);
  sunindextype i;

  SUNAssert(nvec > 0, SUN_ERR_ARG_OUTOFRANGE);

  /* call N_VWSqrSumLocal for each (X[i],W[i]) pair */
  for (i = 0; i < nvec; i++)
  {
    nrm[i] = N_VWSqrSumLocal(X[i], W[i]);
    SUNCheckLastErr();
  }

  /* accumulate totals */
#ifdef MANYVECTOR_BUILD_WITH_MPI
  if (MANYVECTOR_COMM(X[0]) != MPI_COMM_NULL)
  {
    SUNCheckMPICall(MPI_Allreduce(MPI_IN_PLACE, nrm, nvec, MPI_SUNREALTYPE,
                                  MPI_SUM, MANYVECTOR_COMM(X[0])));
  }
#endif

  /* finish off WRMS norms and return */
  for (i = 0; i < nvec; i++)
  {
    nrm[i] = SUNRsqrt(nrm[i] / (MANYVECTOR_GLOBLENGTH(X[i])));
  }

  return SUN_SUCCESS;
}

/* Performs the WrmsNormMaskVectorArray operation by calling N_VWSqrSumMaskLocal and
   combining results.  This routine does not check that id or the components of X and
   W are ManyVectors, if they have the same number of subvectors, or if these
   subvectors are compatible.

   NOTE: if all subvectors implement the N_VWSqrSumMaskLocal routine, then this
   routine will require only a single array-valued reduction operation (in contrast
   to calling N_VWrmsNormMaskVectorArray on all subvectors, where we would require
   num_subvectors separate reductions). */
SUNErrCode MVAPPEND(nvWrmsNormMaskVectorArray)(int nvec, N_Vector* X, N_Vector* W,
                                               N_Vector id, sunrealtype* nrm)
{
  SUNFunctionBegin(X[0]->sunctx);

  sunindextype i;

  SUNAssert(nvec > 0, SUN_ERR_ARG_OUTOFRANGE);

  /* call N_VWSqrSumMaskLocal for each (X[i],W[i]) pair */
  for (i = 0; i < nvec; i++)
  {
    nrm[i] = N_VWSqrSumMaskLocal(X[i], W[i], id);
    SUNCheckLastErr();
  }

  /* accumulate totals */
#ifdef MANYVECTOR_BUILD_WITH_MPI
  if (MANYVECTOR_COMM(X[0]) != MPI_COMM_NULL)
  {
    SUNCheckMPICall(MPI_Allreduce(MPI_IN_PLACE, nrm, nvec, MPI_SUNREALTYPE,
                                  MPI_SUM, MANYVECTOR_COMM(X[0])));
  }
#endif

  /* finish off WRMS norms and return */
  for (i = 0; i < nvec; i++)
  {
    nrm[i] = SUNRsqrt(nrm[i] / (MANYVECTOR_GLOBLENGTH(X[i])));
  }

  return SUN_SUCCESS;
}

/* Performs the BufSize operation by calling N_VBufSize for each subvector and
   combining results */
SUNErrCode MVAPPEND(nvBufSize)(N_Vector x, sunindextype* size)
{
  if (!size) { return SUN_ERR_ARG_CORRUPT; }
  sunindextype total = 0;
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    N_Vector child = MANYVECTOR_SUBVEC(x, i);
    if (!child->ops->nvbufsize) { return SUN_ERR_NOT_IMPLEMENTED; }
    sunindextype bytes;
    SUNErrCode err = N_VBufSize(child, &bytes);
    if (err != SUN_SUCCESS) { return err; }
    if (bytes < 0 || bytes > MANYVECTOR_INDEX_MAX - total ||
        (uintmax_t)bytes + (uintmax_t)total > PTRDIFF_MAX)
    {
      return SUN_ERR_ARG_OUTOFRANGE;
    }
    total += bytes;
  }
  *size = total;
  return SUN_SUCCESS;
}

static SUNErrCode ManyVectorBufferCopy(N_Vector x, void* buf, sunbooleantype pack)
{
  if (!buf) { return SUN_ERR_ARG_CORRUPT; }
  sunindextype total;
  SUNErrCode err = MVAPPEND(nvBufSize)(x, &total);
  if (err != SUN_SUCCESS) { return err; }

  /* C99 alignment probe for typed child buffers. Keep the wire layout as
     concatenated bytes, using malloc-aligned scratch only when needed. */
  struct BufferAlignment
  {
    char pad;

    union
    {
      long double real;
      suncomplextype complex_value;
      intmax_t integer;
      void* pointer;
    } value;
  };

  const size_t alignment = offsetof(struct BufferAlignment, value);
  sunindextype offset    = 0;
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    N_Vector child = MANYVECTOR_SUBVEC(x, i);
    sunindextype bytes;
    err = N_VBufSize(child, &bytes);
    if (err != SUN_SUCCESS) { return err; }
    if (bytes < 0 || bytes > total - offset) { return SUN_ERR_ARG_OUTOFRANGE; }
    if (pack ? !child->ops->nvbufpack : !child->ops->nvbufunpack)
    {
      return SUN_ERR_NOT_IMPLEMENTED;
    }

    char* payload = (char*)buf + offset;
    if ((uintptr_t)payload % alignment == 0)
    {
      err = pack ? N_VBufPack(child, payload) : N_VBufUnpack(child, payload);
    }
    else
    {
      void* scratch = malloc(bytes ? (size_t)bytes : 1);
      if (!scratch) { return SUN_ERR_MALLOC_FAIL; }
      if (!pack) { memcpy(scratch, payload, (size_t)bytes); }
      err = pack ? N_VBufPack(child, scratch) : N_VBufUnpack(child, scratch);
      if (pack && err == SUN_SUCCESS)
      {
        memcpy(payload, scratch, (size_t)bytes);
      }
      free(scratch);
    }
    if (err != SUN_SUCCESS) { return err; }
    offset += bytes;
  }
  return SUN_SUCCESS;
}

SUNErrCode MVAPPEND(nvBufPack)(N_Vector x, void* buf)
{
  return ManyVectorBufferCopy(x, buf, SUNTRUE);
}

SUNErrCode MVAPPEND(nvBufUnpack)(N_Vector x, void* buf)
{
  return ManyVectorBufferCopy(x, buf, SUNFALSE);
}

/* -----------------------------------------------------------------
   Enable / Disable fused and vector array operations
   ----------------------------------------------------------------- */

SUNErrCode MVAPPEND(N_VEnableFusedOps)(N_Vector v, sunbooleantype tf)
{
  if (tf)
  {
    /* enable all fused vector operations */
    v->ops->nvlinearcombination = MVAPPEND(nvLinearCombination);
    v->ops->nvscaleaddmulti     = MVAPPEND(nvScaleAddMulti);
    v->ops->nvdotprodmulti      = MVAPPEND(nvDotProdMulti);
    /* enable all vector array operations */
    v->ops->nvlinearsumvectorarray     = MVAPPEND(nvLinearSumVectorArray);
    v->ops->nvscalevectorarray         = MVAPPEND(nvScaleVectorArray);
    v->ops->nvconstvectorarray         = MVAPPEND(nvConstVectorArray);
    v->ops->nvwrmsnormvectorarray      = MVAPPEND(nvWrmsNormVectorArray);
    v->ops->nvwrmsnormmaskvectorarray  = MVAPPEND(nvWrmsNormMaskVectorArray);
    v->ops->nvscaleaddmultivectorarray = NULL;
    v->ops->nvlinearcombinationvectorarray = NULL;
    /* enable single buffer reduction operations */
    v->ops->nvdotprodmultilocal = MVAPPEND(nvDotProdMultiLocal);
  }
  else
  {
    /* disable all fused vector operations */
    v->ops->nvlinearcombination = NULL;
    v->ops->nvscaleaddmulti     = NULL;
    v->ops->nvdotprodmulti      = NULL;
    /* disable all vector array operations */
    v->ops->nvlinearsumvectorarray         = NULL;
    v->ops->nvscalevectorarray             = NULL;
    v->ops->nvconstvectorarray             = NULL;
    v->ops->nvwrmsnormvectorarray          = NULL;
    v->ops->nvwrmsnormmaskvectorarray      = NULL;
    v->ops->nvscaleaddmultivectorarray     = NULL;
    v->ops->nvlinearcombinationvectorarray = NULL;
    /* disable single buffer reduction operations */
    v->ops->nvdotprodmultilocal = NULL;
  }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode MVAPPEND(N_VEnableLinearCombination)(N_Vector v, sunbooleantype tf)
{
  /* enable/disable operation */
  if (tf) { v->ops->nvlinearcombination = MVAPPEND(nvLinearCombination); }
  else { v->ops->nvlinearcombination = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode MVAPPEND(N_VEnableScaleAddMulti)(N_Vector v, sunbooleantype tf)
{
  /* enable/disable operation */
  if (tf) { v->ops->nvscaleaddmulti = MVAPPEND(nvScaleAddMulti); }
  else { v->ops->nvscaleaddmulti = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode MVAPPEND(N_VEnableDotProdMulti)(N_Vector v, sunbooleantype tf)
{
  /* enable/disable operation */
  if (tf) { v->ops->nvdotprodmulti = MVAPPEND(nvDotProdMulti); }
  else { v->ops->nvdotprodmulti = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode MVAPPEND(N_VEnableLinearSumVectorArray)(N_Vector v, sunbooleantype tf)
{
  /* enable/disable operation */
  if (tf) { v->ops->nvlinearsumvectorarray = MVAPPEND(nvLinearSumVectorArray); }
  else { v->ops->nvlinearsumvectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode MVAPPEND(N_VEnableScaleVectorArray)(N_Vector v, sunbooleantype tf)
{
  /* enable/disable operation */
  if (tf) { v->ops->nvscalevectorarray = MVAPPEND(nvScaleVectorArray); }
  else { v->ops->nvscalevectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode MVAPPEND(N_VEnableConstVectorArray)(N_Vector v, sunbooleantype tf)
{
  /* enable/disable operation */
  if (tf) { v->ops->nvconstvectorarray = MVAPPEND(nvConstVectorArray); }
  else { v->ops->nvconstvectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode MVAPPEND(N_VEnableWrmsNormVectorArray)(N_Vector v, sunbooleantype tf)
{
  /* enable/disable operation */
  if (tf) { v->ops->nvwrmsnormvectorarray = MVAPPEND(nvWrmsNormVectorArray); }
  else { v->ops->nvwrmsnormvectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode MVAPPEND(N_VEnableWrmsNormMaskVectorArray)(N_Vector v,
                                                      sunbooleantype tf)
{
  /* enable/disable operation */
  if (tf)
  {
    v->ops->nvwrmsnormmaskvectorarray = MVAPPEND(nvWrmsNormMaskVectorArray);
  }
  else { v->ops->nvwrmsnormmaskvectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode MVAPPEND(N_VEnableDotProdMultiLocal)(N_Vector v, sunbooleantype tf)
{
  /* enable/disable operation */
  if (tf) { v->ops->nvdotprodmultilocal = MVAPPEND(nvDotProdMultiLocal); }
  else { v->ops->nvdotprodmultilocal = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

/* -----------------------------------------------------------------
   Implementation of utility routines
   -----------------------------------------------------------------*/

/* This function performs a generic clone operation on an input N_Vector.
   Based on the 'cloneempty' flag it will either call "nvclone" or
   "nvcloneempty" when creating subvectors in the cloned vector. */
static N_Vector ManyVectorClone(N_Vector w, sunbooleantype cloneempty,
                                const SUNPrecision* precisions,
                                sunbooleantype per_subvector)
{
  SUNFunctionBegin(w->sunctx);
  N_Vector v                        = NULL;
  MVAPPEND(N_VectorContent) content = NULL;
  sunindextype count                = MANYVECTOR_NUM_SUBVECS(w);
  SUNErrCode err                    = SUN_SUCCESS;

  if (per_subvector && !precisions && count > 0) { err = SUN_ERR_ARG_CORRUPT; }
  else if (count < 0 || (uintmax_t)count > SIZE_MAX / sizeof(N_Vector))
  {
    err = SUN_ERR_ARG_OUTOFRANGE;
  }
  else if (precisions && !per_subvector && *precisions == SUN_PRECISION_COMPOSITE)
  {
    err = SUN_ERR_ARG_INCOMPATIBLE;
  }
  else
  {
    v = N_VNewEmpty(w->sunctx);
    if (v) { content = malloc(sizeof *content); }
    if (content)
    {
#ifdef MANYVECTOR_BUILD_WITH_MPI
      content->comm = MPI_COMM_NULL;
#endif
      content->num_subvectors = count;
      content->global_length  = MANYVECTOR_GLOBLENGTH(w);
      content->own_data       = SUNTRUE;
      /* A plain clone has the template's child formats, so it keeps the
         template's (agreed) answer. */
      content->has_complex_data = MANYVECTOR_CONTENT(w)->has_complex_data;
      content->subvec_array     = NULL;
      v->content                = content;
      if (count > 0)
      {
        content->subvec_array = calloc((size_t)count, sizeof(N_Vector));
      }
    }
    if (!content || (count && !content->subvec_array))
    {
      err = SUN_ERR_MALLOC_FAIL;
    }
    else { err = N_VCopyOps(w, v); }
  }

  /* Preflight before a child clone can enter any collectives. */
  for (sunindextype i = 0; err == SUN_SUCCESS && i < count; i++)
  {
    N_Vector child = MANYVECTOR_SUBVEC(w, i);
    if (!child || !child->ops || !child->sunctx) { err = SUN_ERR_ARG_CORRUPT; }
    else if (precisions)
    {
      SUNPrecision precision = precisions[per_subvector ? i : 0];
      if (precision == SUN_PRECISION_COMPOSITE ||
          !SUNPrecision_GetDescriptor(child->sunctx, precision) ||
          (!child->ops->nvclonewithprecision &&
           (!child->ops->nvclone || precision != N_VGetPrecision(child))))
      {
        err = SUN_ERR_ARG_INCOMPATIBLE;
      }
    }
    else if (cloneempty ? !child->ops->nvcloneempty : !child->ops->nvclone)
    {
      err = SUN_ERR_NOT_IMPLEMENTED;
    }
  }
#ifdef MANYVECTOR_BUILD_WITH_MPI
  MPI_Comm comm = MANYVECTOR_COMM(w);
  err           = ManyVectorAgreeError(comm, err);
#endif
  if (err != SUN_SUCCESS) { goto fail; }

  /* Do not skip a later collective child clone after a local failure, or
     put parent collectives between children that may use subcommunicators. */
  for (sunindextype i = 0; i < count; i++)
  {
    N_Vector child = MANYVECTOR_SUBVEC(w, i);
    if (precisions)
    {
      content->subvec_array[i] =
        N_VCloneWithPrecision(child, precisions[per_subvector ? i : 0]);
    }
    else
    {
      content->subvec_array[i] = cloneempty ? N_VCloneEmpty(child)
                                            : N_VClone(child);
    }
    if (!content->subvec_array[i] && err == SUN_SUCCESS)
    {
      err = SUNContext_PeekLastError(child->sunctx);
      if (err == SUN_SUCCESS) { err = SUN_ERR_OP_FAIL; }
    }
#ifdef MANYVECTOR_BUILD_WITH_MPI
    if (comm == MPI_COMM_NULL && err != SUN_SUCCESS) { goto fail; }
#else
    if (err != SUN_SUCCESS) { goto fail; }
#endif
  }

  /* A clone with new formats recomputes the answer from its own children.
     Per-subvector precisions (and local subvector counts) may differ by rank,
     so an MPIManyVector agrees the answer in the reduction that agrees the
     error code. */
  int any_complex = 0;
  if (err == SUN_SUCCESS && precisions)
  {
    any_complex = ManyVectorAnyChildComplex(count, content->subvec_array);
  }

#ifdef MANYVECTOR_BUILD_WITH_MPI
  err = ManyVectorAgreeDotError(comm, err, precisions ? &any_complex : NULL);
  if (err != SUN_SUCCESS) { goto fail; }
  if (comm != MPI_COMM_NULL)
  {
    int status = MPI_Comm_dup(comm, &content->comm);
    err        = ManyVectorAgreeError(comm, status == MPI_SUCCESS ? SUN_SUCCESS
                                                                  : SUN_ERR_MPI_FAIL);
    if (err != SUN_SUCCESS) { goto fail; }
  }
#endif
  if (precisions) { content->has_complex_data = any_complex != 0; }
  return v;

fail:
  if (v) { MVAPPEND(nvDestroy)(v); }
  SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, "Cannot clone ManyVector",
                      err, SUNCTX_);
  return NULL;
}

#ifdef MANYVECTOR_BUILD_WITH_MPI
/* This function returns the rank of this task in the MPI communicator
   associated with the input N_Vector.  If the input N_Vector is MPI-unaware, it
   returns 0.  If an error occurs in the call to MPI_Comm_Rank, it returns -1. */
static int SubvectorMPIRank(N_Vector x)
{
  SUNFunctionBegin(x->sunctx);

  int rank      = 0;
  MPI_Comm comm = N_VGetCommunicator(x);
  SUNCheckLastErrNoRet();

  if (comm != MPI_COMM_NULL)
  {
    int status = MPI_Comm_rank(comm, &rank);
    SUNCheckMPICallNoRet(status);
    if (status != MPI_SUCCESS) { return -1; }
  }

  return rank;
}
#endif

/* Deprecated concrete operation wrappers */

void MVAPPEND(N_VAbs)(N_Vector x, N_Vector z) { MVAPPEND(nvAbs)(x, z); }

void MVAPPEND(N_VAddConst)(N_Vector x, sunscalartype b, N_Vector z)
{
  MVAPPEND(nvAddConst)(x, b, z);
}

SUNErrCode MVAPPEND(N_VLinearSumVectorArray)(int nvec, sunscalartype a,
                                             N_Vector* X, sunscalartype b,
                                             N_Vector* Y, N_Vector* Z)
{
  return MVAPPEND(nvLinearSumVectorArray)(nvec, a, X, b, Y, Z);
}

SUNErrCode MVAPPEND(N_VScaleVectorArray)(int nvec, sunscalartype* c,
                                         N_Vector* X, N_Vector* Z)
{
  return MVAPPEND(nvScaleVectorArray)(nvec, c, X, Z);
}

SUNErrCode MVAPPEND(N_VConstVectorArray)(int nvecs, sunscalartype c, N_Vector* Z)
{
  return MVAPPEND(nvConstVectorArray)(nvecs, c, Z);
}

SUNErrCode MVAPPEND(N_VBufPack)(N_Vector x, void* buf)
{
  return MVAPPEND(nvBufPack)(x, buf);
}

SUNErrCode MVAPPEND(N_VBufSize)(N_Vector x, sunindextype* size)
{
  return MVAPPEND(nvBufSize)(x, size);
}

SUNErrCode MVAPPEND(N_VBufUnpack)(N_Vector x, void* buf)
{
  return MVAPPEND(nvBufUnpack)(x, buf);
}

N_Vector MVAPPEND(N_VCloneEmpty)(N_Vector w)
{
  return MVAPPEND(nvCloneEmpty)(w);
}

N_Vector MVAPPEND(N_VClone)(N_Vector w) { return MVAPPEND(nvClone)(w); }

void MVAPPEND(N_VCompare)(sunrealtype c, N_Vector x, N_Vector z)
{
  MVAPPEND(nvCompare)(c, x, z);
}

void MVAPPEND(N_VConst)(sunscalartype c, N_Vector z)
{
  MVAPPEND(nvConst)(c, z);
}

sunbooleantype MVAPPEND(N_VConstrMaskLocal)(N_Vector c, N_Vector x, N_Vector m)
{
  return MVAPPEND(nvConstrMaskLocal)(c, x, m);
}

void MVAPPEND(N_VDestroy)(N_Vector v) { MVAPPEND(nvDestroy)(v); }

void MVAPPEND(N_VDiv)(N_Vector x, N_Vector y, N_Vector z)
{
  MVAPPEND(nvDiv)(x, y, z);
}

sunrealtype MVAPPEND(N_VDotProdLocalReal)(N_Vector x, N_Vector y)
{
  return MVAPPEND(nvDotProdLocalReal)(x, y);
}

SUNErrCode MVAPPEND(N_VDotProdMultiLocal)(int nvec, N_Vector x, N_Vector* Y,
                                          sunscalartype* dotprods)
{
  return MVAPPEND(nvDotProdMultiLocal)(nvec, x, Y, dotprods);
}

SUNErrCode MVAPPEND(N_VDotProdMulti)(int nvec, N_Vector x, N_Vector* Y,
                                     sunscalartype* dotprods)
{
  return MVAPPEND(nvDotProdMulti)(nvec, x, Y, dotprods);
}

sunindextype MVAPPEND(N_VGetLength)(N_Vector v)
{
  return MVAPPEND(nvGetLength)(v);
}

N_Vector_ID MVAPPEND(N_VGetVectorID)(N_Vector v)
{
  return MVAPPEND(nvGetVectorID)(v);
}

sunbooleantype MVAPPEND(N_VInvTestLocal)(N_Vector x, N_Vector z)
{
  return MVAPPEND(nvInvTestLocal)(x, z);
}

void MVAPPEND(N_VInv)(N_Vector x, N_Vector z) { MVAPPEND(nvInv)(x, z); }

sunrealtype MVAPPEND(N_VL1NormLocal)(N_Vector x)
{
  return MVAPPEND(nvL1NormLocal)(x);
}

SUNErrCode MVAPPEND(N_VLinearCombination)(int nvec, sunscalartype* c,
                                          N_Vector* V, N_Vector z)
{
  return MVAPPEND(nvLinearCombination)(nvec, c, V, z);
}

void MVAPPEND(N_VLinearSum)(sunscalartype a, N_Vector x, sunscalartype b,
                            N_Vector y, N_Vector z)
{
  MVAPPEND(nvLinearSum)(a, x, b, y, z);
}

sunrealtype MVAPPEND(N_VMaxNormLocal)(N_Vector x)
{
  return MVAPPEND(nvMaxNormLocal)(x);
}

sunrealtype MVAPPEND(N_VMinLocal)(N_Vector x)
{
  return MVAPPEND(nvMinLocal)(x);
}

sunrealtype MVAPPEND(N_VMinQuotientLocal)(N_Vector num, N_Vector denom)
{
  return MVAPPEND(nvMinQuotientLocal)(num, denom);
}

void MVAPPEND(N_VPrintFile)(N_Vector v, FILE* outfile)
{
  MVAPPEND(nvPrintFile)(v, outfile);
}

void MVAPPEND(N_VPrint)(N_Vector v) { MVAPPEND(nvPrint)(v); }

void MVAPPEND(N_VProd)(N_Vector x, N_Vector y, N_Vector z)
{
  MVAPPEND(nvProd)(x, y, z);
}

SUNErrCode MVAPPEND(N_VScaleAddMulti)(int nvec, sunscalartype* a, N_Vector x,
                                      N_Vector* Y, N_Vector* Z)
{
  return MVAPPEND(nvScaleAddMulti)(nvec, a, x, Y, Z);
}

void MVAPPEND(N_VScale)(sunscalartype c, N_Vector x, N_Vector z)
{
  MVAPPEND(nvScale)(c, x, z);
}

sunrealtype MVAPPEND(N_VWL2Norm)(N_Vector x, N_Vector w)
{
  return MVAPPEND(nvWL2Norm)(x, w);
}

sunrealtype MVAPPEND(N_VWSqrSumLocal)(N_Vector x, N_Vector w)
{
  return MVAPPEND(nvWSqrSumLocal)(x, w);
}

sunrealtype MVAPPEND(N_VWSqrSumMaskLocal)(N_Vector x, N_Vector w, N_Vector id)
{
  return MVAPPEND(nvWSqrSumMaskLocal)(x, w, id);
}

SUNErrCode MVAPPEND(N_VWrmsNormMaskVectorArray)(int nvec, N_Vector* X,
                                                N_Vector* W, N_Vector id,
                                                sunrealtype* nrm)
{
  return MVAPPEND(nvWrmsNormMaskVectorArray)(nvec, X, W, id, nrm);
}

sunrealtype MVAPPEND(N_VWrmsNormMask)(N_Vector x, N_Vector w, N_Vector id)
{
  return MVAPPEND(nvWrmsNormMask)(x, w, id);
}

SUNErrCode MVAPPEND(N_VWrmsNormVectorArray)(int nvecs, N_Vector* X, N_Vector* W,
                                            sunrealtype* nrm)
{
  return MVAPPEND(nvWrmsNormVectorArray)(nvecs, X, W, nrm);
}

sunrealtype MVAPPEND(N_VWrmsNorm)(N_Vector x, N_Vector w)
{
  return MVAPPEND(nvWrmsNorm)(x, w);
}

#ifdef MANYVECTOR_BUILD_WITH_MPI

sunbooleantype MVAPPEND(N_VConstrMask)(N_Vector c, N_Vector x, N_Vector m)
{
  return MVAPPEND(nvConstrMask)(c, x, m);
}

SUNErrCode MVAPPEND(N_VDotProdMultiAllReduce)(int nvec_total, N_Vector x,
                                              sunscalartype* sum)
{
  return MVAPPEND(nvDotProdMultiAllReduce)(nvec_total, x, sum);
}

sunrealtype MVAPPEND(N_VDotProdReal)(N_Vector x, N_Vector y)
{
  return MVAPPEND(nvDotProdReal)(x, y);
}

MPI_Comm MVAPPEND(N_VGetCommunicator)(N_Vector v)
{
  return MVAPPEND(nvGetCommunicator)(v);
}

sunbooleantype MVAPPEND(N_VInvTest)(N_Vector x, N_Vector z)
{
  return MVAPPEND(nvInvTest)(x, z);
}

sunrealtype MVAPPEND(N_VL1Norm)(N_Vector x) { return MVAPPEND(nvL1Norm)(x); }

sunrealtype MVAPPEND(N_VMaxNorm)(N_Vector x) { return MVAPPEND(nvMaxNorm)(x); }

sunrealtype MVAPPEND(N_VMinQuotient)(N_Vector num, N_Vector denom)
{
  return MVAPPEND(nvMinQuotient)(num, denom);
}

sunrealtype MVAPPEND(N_VMin)(N_Vector x) { return MVAPPEND(nvMin)(x); }

#endif
