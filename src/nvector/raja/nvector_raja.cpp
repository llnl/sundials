/* ---------------------------------------------------------------------------
 * Programmer(s): Slaven Peles, Cody J. Balos, Daniel McGreer, and
 *                David J. Gardner @ LLNL
 * ---------------------------------------------------------------------------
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
 * ---------------------------------------------------------------------------
 * This is the implementation file for a RAJA implementation of the NVECTOR
 * class with support for CUDA, HIP, and SYCL backends.
 * ---------------------------------------------------------------------------*/

#include <RAJA/RAJA.hpp>
#include <nvector/nvector_raja_deprecated.h>
#include <stdio.h>
#include <stdlib.h>

#include "sundials/sundials_errors.h"
#include "sundials_debug.h"
#include "sundials_macros.h"

// RAJA defines
#if defined(SUNDIALS_RAJA_BACKENDS_CUDA)
#include <sunmemory/sunmemory_cuda.h>

#include "sundials_cuda.h"
#define SUNDIALS_RAJA_EXEC_STREAM RAJA::cuda_exec<256>
#define SUNDIALS_RAJA_EXEC_REDUCE RAJA::cuda_exec<256>
#define SUNDIALS_RAJA_REDUCE      RAJA::cuda_reduce
#define SUNDIALS_GPU_PREFIX(val)  cuda##val
#define SUNDIALS_GPU_VERIFY       SUNDIALS_CUDA_VERIFY
#elif defined(SUNDIALS_RAJA_BACKENDS_HIP)
#include <sunmemory/sunmemory_hip.h>

#include "sundials_hip.h"
#define SUNDIALS_RAJA_EXEC_STREAM RAJA::hip_exec<512>
#define SUNDIALS_RAJA_EXEC_REDUCE RAJA::hip_exec<512>
#define SUNDIALS_RAJA_REDUCE      RAJA::hip_reduce
#define SUNDIALS_GPU_PREFIX(val)  hip##val
#define SUNDIALS_GPU_VERIFY       SUNDIALS_HIP_VERIFY
#elif defined(SUNDIALS_RAJA_BACKENDS_SYCL)
#include <sunmemory/sunmemory_sycl.h>
#include <sycl/sycl.hpp>
#define SUNDIALS_RAJA_EXEC_STREAM RAJA::sycl_exec<256>
#if RAJA_VERSION_MAJOR >= 2022
#define SUNDIALS_RAJA_EXEC_REDUCE RAJA::sycl_exec<256>
#else
#define SUNDIALS_RAJA_EXEC_REDUCE RAJA::sycl_exec_nontrivial<256>
#endif
#define SUNDIALS_RAJA_REDUCE RAJA::sycl_reduce
#else
#error "Unknown RAJA backend"
#endif

#define ZERO   SUN_RCONST(0.0)
#define HALF   SUN_RCONST(0.5)
#define ONE    SUN_RCONST(1.0)
#define ONEPT5 SUN_RCONST(1.5)

extern "C" {

// Static constants
static constexpr sunindextype zeroIdx = 0;

// Helpful macros
#define NVEC_RAJA_CONTENT(x) ((N_VectorContent_Raja)(x->content))
#define NVEC_RAJA_MEMSIZE(x) \
  (NVEC_RAJA_CONTENT(x)->length * sizeof(sunrealtype))
#define NVEC_RAJA_MEMHELP(x) (NVEC_RAJA_CONTENT(x)->mem_helper)
#define NVEC_RAJA_HDATAp(x)  ((sunrealtype*)NVEC_RAJA_CONTENT(x)->host_data->ptr)
#define NVEC_RAJA_DDATAp(x) \
  ((sunrealtype*)NVEC_RAJA_CONTENT(x)->device_data->ptr)

// Macros to access vector private content
#define NVEC_RAJA_PRIVATE(x) \
  ((N_PrivateVectorContent_Raja)(NVEC_RAJA_CONTENT(x)->priv))
#define NVEC_RAJA_HBUFFERp(x) \
  ((sunrealtype*)NVEC_RAJA_PRIVATE(x)->reduce_buffer_host->ptr)
#define NVEC_RAJA_DBUFFERp(x) \
  ((sunrealtype*)NVEC_RAJA_PRIVATE(x)->reduce_buffer_dev->ptr)

/*
 * Private structure definition
 */

struct N_PrivateVectorContent_Raja_
{
  sunbooleantype use_managed_mem; /* do data pointers use managed memory */

  /* fused op workspace */
  SUNMemory fused_buffer_dev;  /* device memory for fused ops    */
  SUNMemory fused_buffer_host; /* host memory for fused ops      */
  size_t fused_buffer_bytes;   /* current size of the buffers    */
  size_t fused_buffer_offset;  /* current offset into the buffer */
};

typedef struct N_PrivateVectorContent_Raja_* N_PrivateVectorContent_Raja;

/*
 * Utility functions
 */

/* Functions attached to the N_Vector */
static void nvAbs_Raja(N_Vector x, N_Vector z);
static void nvAddConst_Raja(N_Vector x, sunrealtype b, N_Vector z);
static SUNErrCode nvBufPack_Raja(N_Vector x, void* buf);
static SUNErrCode nvBufSize_Raja(N_Vector x, sunindextype* size);
static SUNErrCode nvBufUnpack_Raja(N_Vector x, void* buf);
static N_Vector nvCloneEmpty_Raja(N_Vector w);
static N_Vector nvClone_Raja(N_Vector w);
static void nvCompare_Raja(sunrealtype c, N_Vector x, N_Vector z);
static SUNErrCode nvConstVectorArray_Raja(int nvec, sunrealtype c, N_Vector* Z);
static void nvConst_Raja(sunrealtype c, N_Vector z);
static sunbooleantype nvConstrMask_Raja(N_Vector c, N_Vector x, N_Vector m);
static void nvDestroy_Raja(N_Vector v);
static void nvDiv_Raja(N_Vector x, N_Vector y, N_Vector z);
static sunrealtype nvDotProdReal_Raja(N_Vector x, N_Vector y);
static sunrealtype* nvGetDeviceArrayPointer_Raja(N_Vector x);
static sunrealtype* nvGetHostArrayPointer_Raja(N_Vector x);
static sunindextype nvGetLength_Raja(N_Vector x);
static N_Vector_ID nvGetVectorID_Raja(N_Vector v);
static sunbooleantype nvInvTest_Raja(N_Vector x, N_Vector z);
static void nvInv_Raja(N_Vector x, N_Vector z);
static sunrealtype nvL1Norm_Raja(N_Vector x);
static SUNErrCode nvLinearCombinationVectorArray_Raja(int nvec, int nsum,
                                                      sunrealtype* c,
                                                      N_Vector** X, N_Vector* Z);
static SUNErrCode nvLinearCombination_Raja(int nvec, sunrealtype* c,
                                           N_Vector* X, N_Vector z);
static SUNErrCode nvLinearSumVectorArray_Raja(int nvec, sunrealtype a,
                                              N_Vector* X, sunrealtype b,
                                              N_Vector* Y, N_Vector* Z);
static void nvLinearSum_Raja(sunrealtype a, N_Vector x, sunrealtype b,
                             N_Vector y, N_Vector z);
static sunrealtype nvMaxNorm_Raja(N_Vector x);
static sunrealtype nvMinQuotient_Raja(N_Vector num, N_Vector denom);
static sunrealtype nvMin_Raja(N_Vector x);
static void nvPrintFile_Raja(N_Vector v, FILE* outfile);
static void nvPrint_Raja(N_Vector v);
static void nvProd_Raja(N_Vector x, N_Vector y, N_Vector z);
static SUNErrCode nvScaleAddMultiVectorArray_Raja(int nvec, int nsum,
                                                  sunrealtype* a, N_Vector* X,
                                                  N_Vector** Y, N_Vector** Z);
static SUNErrCode nvScaleAddMulti_Raja(int nvec, sunrealtype* c, N_Vector x,
                                       N_Vector* Y, N_Vector* Z);
static SUNErrCode nvScaleVectorArray_Raja(int nvec, sunrealtype* c, N_Vector* X,
                                          N_Vector* Z);
static void nvScale_Raja(sunrealtype c, N_Vector x, N_Vector z);
static void nvSetDeviceArrayPointer_Raja(sunrealtype* d_vdata_1d, N_Vector v);
static void nvSetHostArrayPointer_Raja(sunrealtype* h_vdata_1d, N_Vector v);
static sunrealtype nvWL2Norm_Raja(N_Vector x, N_Vector w);
static sunrealtype nvWSqrSumLocal_Raja(N_Vector x, N_Vector w);
static sunrealtype nvWSqrSumMaskLocal_Raja(N_Vector x, N_Vector w, N_Vector id);
static sunrealtype nvWrmsNormMask_Raja(N_Vector x, N_Vector w, N_Vector id);
static sunrealtype nvWrmsNorm_Raja(N_Vector x, N_Vector w);

// Allocate vector data
static int AllocateData(N_Vector v);

// Fused operation buffer functions
static int FusedBuffer_Init(N_Vector v, int nreal, int nptr);
static int FusedBuffer_CopyRealArray(N_Vector v, sunrealtype* r_data, int nval,
                                     sunrealtype** shortcut);
static int FusedBuffer_CopyPtrArray1D(N_Vector v, N_Vector* X, int nvec,
                                      sunrealtype*** shortcut);
static int FusedBuffer_CopyPtrArray2D(N_Vector v, N_Vector** X, int nvec,
                                      int nsum, sunrealtype*** shortcut);
static int FusedBuffer_CopyToDevice(N_Vector v);
static int FusedBuffer_Free(N_Vector v);

N_Vector N_VNewEmpty_Raja(SUNContext sunctx)
{
  N_Vector v;

  /* Create an empty vector object */
  v = NULL;
  v = N_VNewEmpty(sunctx);
  if (v == NULL) { return (NULL); }

  /* Attach operations */

  /* constructors, destructors, and utility operations */
  v->ops->nvgetvectorid           = nvGetVectorID_Raja;
  v->ops->nvclone                 = nvClone_Raja;
  v->ops->nvcloneempty            = nvCloneEmpty_Raja;
  v->ops->nvdestroy               = nvDestroy_Raja;
  v->ops->nvgetlength             = nvGetLength_Raja;
  v->ops->nvgetarraypointer       = nvGetHostArrayPointer_Raja;
  v->ops->nvgetdevicearraypointer = nvGetDeviceArrayPointer_Raja;
  v->ops->nvsetarraypointer       = nvSetHostArrayPointer_Raja;
  v->ops->nvsetdevicearraypointer = nvSetDeviceArrayPointer_Raja;

  /* standard vector operations */
  v->ops->nvlinearsum    = nvLinearSum_Raja;
  v->ops->nvconst        = nvConst_Raja;
  v->ops->nvprod         = nvProd_Raja;
  v->ops->nvdiv          = nvDiv_Raja;
  v->ops->nvscale        = nvScale_Raja;
  v->ops->nvabs          = nvAbs_Raja;
  v->ops->nvinv          = nvInv_Raja;
  v->ops->nvaddconst     = nvAddConst_Raja;
  v->ops->nvdotprodreal      = nvDotProdReal_Raja;
  v->ops->nvmaxnorm      = nvMaxNorm_Raja;
  v->ops->nvmin          = nvMin_Raja;
  v->ops->nvl1norm       = nvL1Norm_Raja;
  v->ops->nvinvtest      = nvInvTest_Raja;
  v->ops->nvconstrmask   = nvConstrMask_Raja;
  v->ops->nvminquotient  = nvMinQuotient_Raja;
  v->ops->nvwrmsnormmask = nvWrmsNormMask_Raja;
  v->ops->nvwrmsnorm     = nvWrmsNorm_Raja;
  v->ops->nvwl2norm      = nvWL2Norm_Raja;
  v->ops->nvcompare      = nvCompare_Raja;

  /* fused and vector array operations are disabled (NULL) by default */

  /* local reduction operations */
  v->ops->nvwsqrsumlocal     = nvWSqrSumLocal_Raja;
  v->ops->nvwsqrsummasklocal = nvWSqrSumMaskLocal_Raja;
  v->ops->nvdotprodlocalreal     = nvDotProdReal_Raja;
  v->ops->nvmaxnormlocal     = nvMaxNorm_Raja;
  v->ops->nvminlocal         = nvMin_Raja;
  v->ops->nvl1normlocal      = nvL1Norm_Raja;
  v->ops->nvinvtestlocal     = nvInvTest_Raja;
  v->ops->nvconstrmasklocal  = nvConstrMask_Raja;
  v->ops->nvminquotientlocal = nvMinQuotient_Raja;

  /* XBraid interface operations */
  v->ops->nvbufsize   = nvBufSize_Raja;
  v->ops->nvbufpack   = nvBufPack_Raja;
  v->ops->nvbufunpack = nvBufUnpack_Raja;

  /* print operation for debugging */
  v->ops->nvprint     = nvPrint_Raja;
  v->ops->nvprintfile = nvPrintFile_Raja;

  v->content = (N_VectorContent_Raja)malloc(sizeof(N_VectorContent_Raja_));
  if (v->content == NULL)
  {
    N_VDestroy(v);
    return NULL;
  }

  NVEC_RAJA_CONTENT(v)->priv = malloc(sizeof(N_PrivateVectorContent_Raja_));
  if (NVEC_RAJA_CONTENT(v)->priv == NULL)
  {
    N_VDestroy(v);
    return NULL;
  }

  NVEC_RAJA_CONTENT(v)->length      = 0;
  NVEC_RAJA_CONTENT(v)->mem_helper  = NULL;
  NVEC_RAJA_CONTENT(v)->own_helper  = SUNFALSE;
  NVEC_RAJA_CONTENT(v)->host_data   = NULL;
  NVEC_RAJA_CONTENT(v)->device_data = NULL;

  NVEC_RAJA_PRIVATE(v)->use_managed_mem     = SUNFALSE;
  NVEC_RAJA_PRIVATE(v)->fused_buffer_dev    = NULL;
  NVEC_RAJA_PRIVATE(v)->fused_buffer_host   = NULL;
  NVEC_RAJA_PRIVATE(v)->fused_buffer_bytes  = 0;
  NVEC_RAJA_PRIVATE(v)->fused_buffer_offset = 0;

  return (v);
}

N_Vector N_VNew_Raja(sunindextype length, SUNContext sunctx)
{
  N_Vector v;

  v = NULL;
  v = N_VNewEmpty_Raja(sunctx);
  if (v == NULL) { return (NULL); }

  NVEC_RAJA_CONTENT(v)->length = length;
#if defined(SUNDIALS_RAJA_BACKENDS_CUDA)
  NVEC_RAJA_CONTENT(v)->mem_helper = SUNMemoryHelper_Cuda(sunctx);
#elif defined(SUNDIALS_RAJA_BACKENDS_HIP)
  NVEC_RAJA_CONTENT(v)->mem_helper = SUNMemoryHelper_Hip(sunctx);
#elif defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  NVEC_RAJA_CONTENT(v)->mem_helper = SUNMemoryHelper_Sycl(sunctx);
#endif
  NVEC_RAJA_CONTENT(v)->own_helper      = SUNTRUE;
  NVEC_RAJA_CONTENT(v)->host_data       = NULL;
  NVEC_RAJA_CONTENT(v)->device_data     = NULL;
  NVEC_RAJA_PRIVATE(v)->use_managed_mem = SUNFALSE;

  if (NVEC_RAJA_MEMHELP(v) == NULL)
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VNew_Raja: memory helper is NULL\n");
    N_VDestroy(v);
    return (NULL);
  }

  if (AllocateData(v))
  {
    SUNDIALS_DEBUG_PRINT(
      "ERROR in N_VNew_Raja: AllocateData returned nonzero\n");
    N_VDestroy(v);
    return NULL;
  }

  return (v);
}

N_Vector N_VNewWithMemHelp_Raja(sunindextype length,
                                sunbooleantype use_managed_mem,
                                SUNMemoryHelper helper, SUNContext sunctx)
{
  N_Vector v;

  if (helper == NULL)
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VNewWithMemHelp_Raja: helper is NULL\n");
    return (NULL);
  }

  if (!SUNMemoryHelper_ImplementsRequiredOps(helper))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VNewWithMemHelp_Raja: helper doesn't "
                         "implement all required ops\n");
    return (NULL);
  }

  v = NULL;
  v = N_VNewEmpty_Raja(sunctx);
  if (v == NULL) { return (NULL); }

  NVEC_RAJA_CONTENT(v)->length          = length;
  NVEC_RAJA_CONTENT(v)->mem_helper      = helper;
  NVEC_RAJA_CONTENT(v)->own_helper      = SUNFALSE;
  NVEC_RAJA_CONTENT(v)->host_data       = NULL;
  NVEC_RAJA_CONTENT(v)->device_data     = NULL;
  NVEC_RAJA_PRIVATE(v)->use_managed_mem = use_managed_mem;

  if (AllocateData(v))
  {
    SUNDIALS_DEBUG_PRINT(
      "ERROR in N_VNewWithMemHelp_Raja: AllocateData returned nonzero\n");
    N_VDestroy(v);
    return (NULL);
  }

  return (v);
}

N_Vector N_VNewManaged_Raja(sunindextype length, SUNContext sunctx)
{
  N_Vector v;

  v = NULL;
  v = N_VNewEmpty_Raja(sunctx);
  if (v == NULL) { return (NULL); }

  NVEC_RAJA_CONTENT(v)->length = length;
#if defined(SUNDIALS_RAJA_BACKENDS_CUDA)
  NVEC_RAJA_CONTENT(v)->mem_helper = SUNMemoryHelper_Cuda(sunctx);
#elif defined(SUNDIALS_RAJA_BACKENDS_HIP)
  NVEC_RAJA_CONTENT(v)->mem_helper = SUNMemoryHelper_Hip(sunctx);
#elif defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  NVEC_RAJA_CONTENT(v)->mem_helper = SUNMemoryHelper_Sycl(sunctx);
#endif
  NVEC_RAJA_CONTENT(v)->own_helper      = SUNTRUE;
  NVEC_RAJA_CONTENT(v)->host_data       = NULL;
  NVEC_RAJA_CONTENT(v)->device_data     = NULL;
  NVEC_RAJA_PRIVATE(v)->use_managed_mem = SUNTRUE;

  if (NVEC_RAJA_MEMHELP(v) == NULL)
  {
    SUNDIALS_DEBUG_PRINT(
      "ERROR in N_VNewManaged_Raja: memory helper is NULL\n");
    N_VDestroy(v);
    return (NULL);
  }

  if (AllocateData(v))
  {
    SUNDIALS_DEBUG_PRINT(
      "ERROR in N_VNewManaged_Raja: AllocateData returned nonzero\n");
    N_VDestroy(v);
    return NULL;
  }

  return (v);
}

N_Vector N_VMake_Raja(sunindextype length, sunrealtype* h_vdata,
                      sunrealtype* d_vdata, SUNContext sunctx)
{
  N_Vector v;

  if (h_vdata == NULL || d_vdata == NULL) { return (NULL); }

  v = NULL;
  v = N_VNewEmpty_Raja(sunctx);
  if (v == NULL) { return (NULL); }

  NVEC_RAJA_CONTENT(v)->length = length;
#if defined(SUNDIALS_RAJA_BACKENDS_CUDA)
  NVEC_RAJA_CONTENT(v)->mem_helper = SUNMemoryHelper_Cuda(sunctx);
#elif defined(SUNDIALS_RAJA_BACKENDS_HIP)
  NVEC_RAJA_CONTENT(v)->mem_helper = SUNMemoryHelper_Hip(sunctx);
#elif defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  NVEC_RAJA_CONTENT(v)->mem_helper = SUNMemoryHelper_Sycl(sunctx);
#endif
  NVEC_RAJA_CONTENT(v)->own_helper = SUNTRUE;
  NVEC_RAJA_CONTENT(v)->host_data =
    SUNMemoryHelper_Wrap(NVEC_RAJA_MEMHELP(v), h_vdata, SUNMEMTYPE_HOST);
  NVEC_RAJA_CONTENT(v)->device_data =
    SUNMemoryHelper_Wrap(NVEC_RAJA_MEMHELP(v), d_vdata, SUNMEMTYPE_DEVICE);
  NVEC_RAJA_PRIVATE(v)->use_managed_mem = SUNFALSE;

  if (NVEC_RAJA_MEMHELP(v) == NULL)
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VMake_Raja: memory helper is NULL\n");
    N_VDestroy(v);
    return (NULL);
  }

  if (NVEC_RAJA_CONTENT(v)->device_data == NULL ||
      NVEC_RAJA_CONTENT(v)->host_data == NULL)
  {
    SUNDIALS_DEBUG_PRINT(
      "ERROR in N_VMake_Raja: SUNMemoryHelper_Wrap returned NULL\n");
    N_VDestroy(v);
    return (NULL);
  }

  return (v);
}

N_Vector N_VMakeManaged_Raja(sunindextype length, sunrealtype* vdata,
                             SUNContext sunctx)
{
  N_Vector v;

  if (vdata == NULL) { return (NULL); }

  v = NULL;
  v = N_VNewEmpty_Raja(sunctx);
  if (v == NULL) { return (NULL); }

  NVEC_RAJA_CONTENT(v)->length = length;
#if defined(SUNDIALS_RAJA_BACKENDS_CUDA)
  NVEC_RAJA_CONTENT(v)->mem_helper = SUNMemoryHelper_Cuda(sunctx);
#elif defined(SUNDIALS_RAJA_BACKENDS_HIP)
  NVEC_RAJA_CONTENT(v)->mem_helper = SUNMemoryHelper_Hip(sunctx);
#elif defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  NVEC_RAJA_CONTENT(v)->mem_helper = SUNMemoryHelper_Sycl(sunctx);
#endif
  NVEC_RAJA_CONTENT(v)->host_data =
    SUNMemoryHelper_Wrap(NVEC_RAJA_CONTENT(v)->mem_helper, vdata, SUNMEMTYPE_UVM);
  NVEC_RAJA_CONTENT(v)->device_data =
    SUNMemoryHelper_Alias(NVEC_RAJA_CONTENT(v)->mem_helper,
                          NVEC_RAJA_CONTENT(v)->host_data);
  NVEC_RAJA_CONTENT(v)->own_helper      = SUNTRUE;
  NVEC_RAJA_PRIVATE(v)->use_managed_mem = SUNTRUE;

  if (NVEC_RAJA_MEMHELP(v) == NULL)
  {
    SUNDIALS_DEBUG_PRINT(
      "ERROR in N_VMakeManaged_Raja: memory helper is NULL\n");
    N_VDestroy(v);
    return (NULL);
  }

  if (NVEC_RAJA_CONTENT(v)->device_data == NULL ||
      NVEC_RAJA_CONTENT(v)->host_data == NULL)
  {
    SUNDIALS_DEBUG_PRINT(
      "ERROR in N_VMake_Raja: SUNMemoryHelper_Wrap returned NULL\n");
    N_VDestroy(v);
    return (NULL);
  }

  return (v);
}

/* -----------------------------------------------------------------
 * Function to return the vector ID.
 */
N_Vector_ID nvGetVectorID_Raja(SUNDIALS_MAYBE_UNUSED N_Vector v)
{
  return SUNDIALS_NVEC_RAJA;
}

/* -----------------------------------------------------------------
 * Function to return the global length of the vector.
 */
sunindextype nvGetLength_Raja(N_Vector x)
{
  N_VectorContent_Raja content = (N_VectorContent_Raja)x->content;
  return content->length;
}

/* ----------------------------------------------------------------------------
 * Return pointer to the raw host data.
 */
sunrealtype* nvGetHostArrayPointer_Raja(N_Vector x)
{
  N_VectorContent_Raja content = (N_VectorContent_Raja)x->content;
  return (content->host_data == NULL ? NULL
                                     : (sunrealtype*)content->host_data->ptr);
}

/* ----------------------------------------------------------------------------
 * Return pointer to the raw device data.
 */
sunrealtype* nvGetDeviceArrayPointer_Raja(N_Vector x)
{
  N_VectorContent_Raja content = (N_VectorContent_Raja)x->content;
  return (content->device_data == NULL ? NULL
                                       : (sunrealtype*)content->device_data->ptr);
}

/* ----------------------------------------------------------------------------
 * Set pointer to the raw host data. Does not free the existing pointer.
 */

void nvSetHostArrayPointer_Raja(sunrealtype* h_vdata, N_Vector v)
{
  if (N_VIsManagedMemory_Raja(v))
  {
    if (NVEC_RAJA_CONTENT(v)->host_data)
    {
      NVEC_RAJA_CONTENT(v)->host_data->ptr   = (void*)h_vdata;
      NVEC_RAJA_CONTENT(v)->device_data->ptr = (void*)h_vdata;
    }
    else
    {
      NVEC_RAJA_CONTENT(v)->host_data =
        SUNMemoryHelper_Wrap(NVEC_RAJA_MEMHELP(v), (void*)h_vdata,
                             SUNMEMTYPE_UVM);
      NVEC_RAJA_CONTENT(v)->device_data =
        SUNMemoryHelper_Alias(NVEC_RAJA_MEMHELP(v),
                              NVEC_RAJA_CONTENT(v)->host_data);
    }
  }
  else
  {
    if (NVEC_RAJA_CONTENT(v)->host_data)
    {
      NVEC_RAJA_CONTENT(v)->host_data->ptr = (void*)h_vdata;
    }
    else
    {
      NVEC_RAJA_CONTENT(v)->host_data =
        SUNMemoryHelper_Wrap(NVEC_RAJA_MEMHELP(v), (void*)h_vdata,
                             SUNMEMTYPE_HOST);
    }
  }
}

/* ----------------------------------------------------------------------------
 * Set pointer to the raw device data
 */

void nvSetDeviceArrayPointer_Raja(sunrealtype* d_vdata, N_Vector v)
{
  if (N_VIsManagedMemory_Raja(v))
  {
    if (NVEC_RAJA_CONTENT(v)->device_data)
    {
      NVEC_RAJA_CONTENT(v)->device_data->ptr = (void*)d_vdata;
      NVEC_RAJA_CONTENT(v)->host_data->ptr   = (void*)d_vdata;
    }
    else
    {
      NVEC_RAJA_CONTENT(v)->device_data =
        SUNMemoryHelper_Wrap(NVEC_RAJA_MEMHELP(v), (void*)d_vdata,
                             SUNMEMTYPE_UVM);
      NVEC_RAJA_CONTENT(v)->host_data =
        SUNMemoryHelper_Alias(NVEC_RAJA_MEMHELP(v),
                              NVEC_RAJA_CONTENT(v)->device_data);
    }
  }
  else
  {
    if (NVEC_RAJA_CONTENT(v)->device_data)
    {
      NVEC_RAJA_CONTENT(v)->device_data->ptr = (void*)d_vdata;
    }
    else
    {
      NVEC_RAJA_CONTENT(v)->device_data =
        SUNMemoryHelper_Wrap(NVEC_RAJA_MEMHELP(v), (void*)d_vdata,
                             SUNMEMTYPE_DEVICE);
    }
  }
}

/* ----------------------------------------------------------------------------
 * Return a flag indicating if the memory for the vector data is managed
 */
sunbooleantype N_VIsManagedMemory_Raja(N_Vector x)
{
  return NVEC_RAJA_PRIVATE(x)->use_managed_mem;
}

/* ----------------------------------------------------------------------------
 * Copy vector data to the device
 */

void N_VCopyToDevice_Raja(N_Vector x)
{
  int copy_fail;

#if defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  void* queue = static_cast<void*>(::RAJA::sycl::detail::getQueue());
#else
  void* queue = nullptr;
#endif

  copy_fail = SUNMemoryHelper_CopyAsync(NVEC_RAJA_MEMHELP(x),
                                        NVEC_RAJA_CONTENT(x)->device_data,
                                        NVEC_RAJA_CONTENT(x)->host_data,
                                        NVEC_RAJA_MEMSIZE(x), queue);

  if (copy_fail)
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VCopyToDevice_Raja: "
                         "SUNMemoryHelper_CopyAsync returned nonzero\n");
  }

  /* we synchronize with respect to the host, but on the default stream currently */
#if defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  ::sycl::queue* q = ::RAJA::sycl::detail::getQueue();
  q->wait_and_throw();
#else
  SUNDIALS_GPU_VERIFY(SUNDIALS_GPU_PREFIX(StreamSynchronize)(0));
#endif
}

/* ----------------------------------------------------------------------------
 * Copy vector data from the device to the host
 */

void N_VCopyFromDevice_Raja(N_Vector x)
{
  int copy_fail;

#if defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  void* queue = static_cast<void*>(::RAJA::sycl::detail::getQueue());
#else
  void* queue = nullptr;
#endif

  copy_fail = SUNMemoryHelper_CopyAsync(NVEC_RAJA_MEMHELP(x),
                                        NVEC_RAJA_CONTENT(x)->host_data,
                                        NVEC_RAJA_CONTENT(x)->device_data,
                                        NVEC_RAJA_MEMSIZE(x), queue);

  if (copy_fail)
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VCopyFromDevice_Raja: "
                         "SUNMemoryHelper_CopyAsync returned nonzero\n");
  }

  /* we synchronize with respect to the host, but only in this stream */
#if defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  ::sycl::queue* q = ::RAJA::sycl::detail::getQueue();
  q->wait_and_throw();
#else
  SUNDIALS_GPU_VERIFY(SUNDIALS_GPU_PREFIX(StreamSynchronize)(0));
#endif
}

/* ----------------------------------------------------------------------------
 * Function to print the a serial vector to stdout
 */

void nvPrint_Raja(N_Vector X) { nvPrintFile_Raja(X, stdout); }

/* ----------------------------------------------------------------------------
 * Function to print the a serial vector to outfile
 */

void nvPrintFile_Raja(N_Vector X, FILE* outfile)
{
  sunindextype i;

  for (i = 0; i < NVEC_RAJA_CONTENT(X)->length; i++)
  {
    fprintf(outfile, SUN_FORMAT_E "\n", NVEC_RAJA_HDATAp(X)[i]);
  }

  return;
}

/*
 * -----------------------------------------------------------------
 * implementation of vector operations
 * -----------------------------------------------------------------
 */

N_Vector nvCloneEmpty_Raja(N_Vector w)
{
  N_Vector v;

  if (w == NULL) { return (NULL); }

  /* Create vector */
  v = NULL;
  v = N_VNewEmpty_Raja(w->sunctx);
  if (v == NULL) { return (NULL); }

  /* Attach operations */
  if (N_VCopyOps(w, v))
  {
    N_VDestroy(v);
    return (NULL);
  }

  /* Set content */
  NVEC_RAJA_CONTENT(v)->length          = NVEC_RAJA_CONTENT(w)->length;
  NVEC_RAJA_CONTENT(v)->host_data       = NULL;
  NVEC_RAJA_CONTENT(v)->device_data     = NULL;
  NVEC_RAJA_PRIVATE(v)->use_managed_mem = NVEC_RAJA_PRIVATE(w)->use_managed_mem;

  return (v);
}

N_Vector nvClone_Raja(N_Vector w)
{
  N_Vector v;
  v = NULL;
  v = nvCloneEmpty_Raja(w);
  if (v == NULL) { return (NULL); }

  NVEC_RAJA_CONTENT(v)->mem_helper = SUNMemoryHelper_Clone(NVEC_RAJA_MEMHELP(w));
  NVEC_RAJA_CONTENT(v)->own_helper = SUNTRUE;

  if (AllocateData(v))
  {
    SUNDIALS_DEBUG_PRINT(
      "ERROR in nvClone_Raja: AllocateData returned nonzero\n");
    N_VDestroy(v);
    return NULL;
  }

  return (v);
}

void nvDestroy_Raja(N_Vector v)
{
  N_VectorContent_Raja vc;
  N_PrivateVectorContent_Raja vcp;

  if (v == NULL) { return; }

  /* free ops structure */
  if (v->ops != NULL)
  {
    free(v->ops);
    v->ops = NULL;
  }

  /* extract content */
  vc = NVEC_RAJA_CONTENT(v);
  if (vc == NULL)
  {
    free(v);
    v = NULL;
    return;
  }

  /* free private content */
  vcp = (N_PrivateVectorContent_Raja)vc->priv;
  if (vcp != NULL)
  {
    /* free items in private content */
    FusedBuffer_Free(v);
    free(vcp);
    vc->priv = NULL;
  }

  /* free items in content */
  if (NVEC_RAJA_MEMHELP(v))
  {
#if defined(SUNDIALS_RAJA_BACKENDS_SYCL)
    void* queue = static_cast<void*>(::RAJA::sycl::detail::getQueue());
#else
    void* queue = nullptr;
#endif

    SUNMemoryHelper_Dealloc(NVEC_RAJA_MEMHELP(v), vc->host_data, queue);
    vc->host_data = NULL;
    SUNMemoryHelper_Dealloc(NVEC_RAJA_MEMHELP(v), vc->device_data, queue);
    vc->device_data = NULL;
    if (vc->own_helper) { SUNMemoryHelper_Destroy(vc->mem_helper); }
    vc->mem_helper = NULL;
  }
  else
  {
    SUNDIALS_DEBUG_PRINT(
      "WARNING in nvDestroy_Raja: mem_helper was NULL when trying to dealloc "
      "data, this could result in a memory leak\n");
  }

  /* free content struct */
  free(vc);

  /* free vector */
  free(v);

  return;
}

void nvConst_Raja(sunrealtype c, N_Vector Z)
{
  const sunindextype N = NVEC_RAJA_CONTENT(Z)->length;
  sunrealtype* zdata   = NVEC_RAJA_DDATAp(Z);

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          { zdata[i] = c; });
}

void nvLinearSum_Raja(sunrealtype a, N_Vector X, sunrealtype b, N_Vector Y,
                      N_Vector Z)
{
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(X);
  const sunrealtype* ydata = NVEC_RAJA_DDATAp(Y);
  const sunindextype N     = NVEC_RAJA_CONTENT(X)->length;
  sunrealtype* zdata       = NVEC_RAJA_DDATAp(Z);

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i) {
                                            zdata[i] = a * xdata[i] +
                                                       b * ydata[i];
                                          });
}

void nvProd_Raja(N_Vector X, N_Vector Y, N_Vector Z)
{
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(X);
  const sunrealtype* ydata = NVEC_RAJA_DDATAp(Y);
  const sunindextype N     = NVEC_RAJA_CONTENT(X)->length;
  sunrealtype* zdata       = NVEC_RAJA_DDATAp(Z);

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          { zdata[i] = xdata[i] * ydata[i]; });
}

void nvDiv_Raja(N_Vector X, N_Vector Y, N_Vector Z)
{
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(X);
  const sunrealtype* ydata = NVEC_RAJA_DDATAp(Y);
  const sunindextype N     = NVEC_RAJA_CONTENT(X)->length;
  sunrealtype* zdata       = NVEC_RAJA_DDATAp(Z);

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          { zdata[i] = xdata[i] / ydata[i]; });
}

void nvScale_Raja(sunrealtype c, N_Vector X, N_Vector Z)
{
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(X);
  const sunindextype N     = NVEC_RAJA_CONTENT(X)->length;
  sunrealtype* zdata       = NVEC_RAJA_DDATAp(Z);

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          { zdata[i] = c * xdata[i]; });
}

void nvAbs_Raja(N_Vector X, N_Vector Z)
{
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(X);
  const sunindextype N     = NVEC_RAJA_CONTENT(X)->length;
  sunrealtype* zdata       = NVEC_RAJA_DDATAp(Z);

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          { zdata[i] = abs(xdata[i]); });
}

void nvInv_Raja(N_Vector X, N_Vector Z)
{
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(X);
  const sunindextype N     = NVEC_RAJA_CONTENT(X)->length;
  sunrealtype* zdata       = NVEC_RAJA_DDATAp(Z);

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          { zdata[i] = ONE / xdata[i]; });
}

void nvAddConst_Raja(N_Vector X, sunrealtype b, N_Vector Z)
{
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(X);
  const sunindextype N     = NVEC_RAJA_CONTENT(X)->length;
  sunrealtype* zdata       = NVEC_RAJA_DDATAp(Z);

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          { zdata[i] = xdata[i] + b; });
}

sunrealtype nvDotProdReal_Raja(N_Vector X, N_Vector Y)
{
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(X);
  const sunrealtype* ydata = NVEC_RAJA_DDATAp(Y);
  const sunindextype N     = NVEC_RAJA_CONTENT(X)->length;

  RAJA::ReduceSum<SUNDIALS_RAJA_REDUCE, sunrealtype> gpu_result(0.0);
  RAJA::forall<SUNDIALS_RAJA_EXEC_REDUCE>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          { gpu_result += xdata[i] * ydata[i]; });

  return (static_cast<sunrealtype>(gpu_result));
}

sunrealtype nvMaxNorm_Raja(N_Vector X)
{
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(X);
  const sunindextype N     = NVEC_RAJA_CONTENT(X)->length;

  RAJA::ReduceMax<SUNDIALS_RAJA_REDUCE, sunrealtype> gpu_result(0.0);
  RAJA::forall<SUNDIALS_RAJA_EXEC_REDUCE>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          { gpu_result.max(abs(xdata[i])); });

  return (static_cast<sunrealtype>(gpu_result));
}

sunrealtype nvWSqrSumLocal_Raja(N_Vector X, N_Vector W)
{
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(X);
  const sunrealtype* wdata = NVEC_RAJA_DDATAp(W);
  const sunindextype N     = NVEC_RAJA_CONTENT(X)->length;

  RAJA::ReduceSum<SUNDIALS_RAJA_REDUCE, sunrealtype> gpu_result(0.0);
  RAJA::forall<SUNDIALS_RAJA_EXEC_REDUCE>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i) {
                                            gpu_result += (xdata[i] * wdata[i] *
                                                           xdata[i] * wdata[i]);
                                          });

  return (static_cast<sunrealtype>(gpu_result));
}

sunrealtype nvWrmsNorm_Raja(N_Vector X, N_Vector W)
{
  const sunrealtype sum = nvWSqrSumLocal_Raja(X, W);
  const sunindextype N  = NVEC_RAJA_CONTENT(X)->length;
  return std::sqrt(sum / N);
}

sunrealtype nvWSqrSumMaskLocal_Raja(N_Vector X, N_Vector W, N_Vector ID)
{
  const sunrealtype* xdata  = NVEC_RAJA_DDATAp(X);
  const sunrealtype* wdata  = NVEC_RAJA_DDATAp(W);
  const sunrealtype* iddata = NVEC_RAJA_DDATAp(ID);
  const sunindextype N      = NVEC_RAJA_CONTENT(X)->length;

  RAJA::ReduceSum<SUNDIALS_RAJA_REDUCE, sunrealtype> gpu_result(0.0);
  RAJA::forall<SUNDIALS_RAJA_EXEC_REDUCE>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          {
                                            if (iddata[i] > ZERO)
                                              gpu_result += (xdata[i] * wdata[i] *
                                                             xdata[i] * wdata[i]);
                                          });

  return (static_cast<sunrealtype>(gpu_result));
}

sunrealtype nvWrmsNormMask_Raja(N_Vector X, N_Vector W, N_Vector ID)
{
  const sunrealtype sum = nvWSqrSumMaskLocal_Raja(X, W, ID);
  const sunindextype N  = NVEC_RAJA_CONTENT(X)->length;
  return std::sqrt(sum / N);
}

sunrealtype nvMin_Raja(N_Vector X)
{
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(X);
  const sunindextype N     = NVEC_RAJA_CONTENT(X)->length;

  RAJA::ReduceMin<SUNDIALS_RAJA_REDUCE, sunrealtype> gpu_result(
    std::numeric_limits<sunrealtype>::max());
  RAJA::forall<SUNDIALS_RAJA_EXEC_REDUCE>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          { gpu_result.min(xdata[i]); });

  return (static_cast<sunrealtype>(gpu_result));
}

sunrealtype nvWL2Norm_Raja(N_Vector X, N_Vector W)
{
  return std::sqrt(nvWSqrSumLocal_Raja(X, W));
}

sunrealtype nvL1Norm_Raja(N_Vector X)
{
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(X);
  const sunindextype N     = NVEC_RAJA_CONTENT(X)->length;

  RAJA::ReduceSum<SUNDIALS_RAJA_REDUCE, sunrealtype> gpu_result(0.0);
  RAJA::forall<SUNDIALS_RAJA_EXEC_REDUCE>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          { gpu_result += (abs(xdata[i])); });

  return (static_cast<sunrealtype>(gpu_result));
}

void nvCompare_Raja(sunrealtype c, N_Vector X, N_Vector Z)
{
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(X);
  const sunindextype N     = NVEC_RAJA_CONTENT(X)->length;
  sunrealtype* zdata       = NVEC_RAJA_DDATAp(Z);

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i) {
                                            zdata[i] = abs(xdata[i]) >= c ? ONE
                                                                          : ZERO;
                                          });
}

sunbooleantype nvInvTest_Raja(N_Vector x, N_Vector z)
{
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(x);
  const sunindextype N     = NVEC_RAJA_CONTENT(x)->length;
  sunrealtype* zdata       = NVEC_RAJA_DDATAp(z);

  RAJA::ReduceSum<SUNDIALS_RAJA_REDUCE, sunrealtype> gpu_result(ZERO);
  RAJA::forall<SUNDIALS_RAJA_EXEC_REDUCE>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          {
                                            if (xdata[i] == ZERO)
                                            {
                                              gpu_result += ONE;
                                            }
                                            else { zdata[i] = ONE / xdata[i]; }
                                          });
  sunrealtype minimum = static_cast<sunrealtype>(gpu_result);
  return (minimum < HALF);
}

sunbooleantype nvConstrMask_Raja(N_Vector c, N_Vector x, N_Vector m)
{
  const sunrealtype* cdata = NVEC_RAJA_DDATAp(c);
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(x);
  const sunindextype N     = NVEC_RAJA_CONTENT(x)->length;
  sunrealtype* mdata       = NVEC_RAJA_DDATAp(m);

  RAJA::ReduceSum<SUNDIALS_RAJA_REDUCE, sunrealtype> gpu_result(ZERO);
  RAJA::forall<SUNDIALS_RAJA_EXEC_REDUCE>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          {
                                            bool test =
                                              (abs(cdata[i]) > ONEPT5 &&
                                               cdata[i] * xdata[i] <= ZERO) ||
                                              (abs(cdata[i]) > HALF &&
                                               cdata[i] * xdata[i] < ZERO);
                                            mdata[i] = test ? ONE : ZERO;
                                            gpu_result += mdata[i];
                                          });

  sunrealtype sum = static_cast<sunrealtype>(gpu_result);
  return (sum < HALF);
}

sunrealtype nvMinQuotient_Raja(N_Vector num, N_Vector denom)
{
  const sunrealtype* ndata = NVEC_RAJA_DDATAp(num);
  const sunrealtype* ddata = NVEC_RAJA_DDATAp(denom);
  const sunindextype N     = NVEC_RAJA_CONTENT(num)->length;

  RAJA::ReduceMin<SUNDIALS_RAJA_REDUCE, sunrealtype> gpu_result(
    std::numeric_limits<sunrealtype>::max());
  RAJA::forall<SUNDIALS_RAJA_EXEC_REDUCE>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          {
                                            if (ddata[i] != ZERO)
                                              gpu_result.min(ndata[i] / ddata[i]);
                                          });
  return (static_cast<sunrealtype>(gpu_result));
}

/*
 * -----------------------------------------------------------------------------
 * fused vector operations
 * -----------------------------------------------------------------------------
 */

SUNErrCode nvLinearCombination_Raja(int nvec, sunrealtype* c, N_Vector* X,
                                    N_Vector z)
{
  const sunindextype N = NVEC_RAJA_CONTENT(z)->length;
  sunrealtype* zdata   = NVEC_RAJA_DDATAp(z);

  // Fused op workspace shortcuts
  sunrealtype* cdata  = NULL;
  sunrealtype** xdata = NULL;

  // Setup the fused op workspace
  if (FusedBuffer_Init(z, nvec, nvec))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in nvLinearCombination_Raja: FusedBuffer_Init "
                         "returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyRealArray(z, c, nvec, &cdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in nvLinearCombination_Raja: "
                         "FusedBuffer_CopyRealArray returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyPtrArray1D(z, X, nvec, &xdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in nvLinearCombination_Raja: "
                         "FusedBuffer_CopyPtrArray1D returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyToDevice(z))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in nvLinearCombination_Raja: "
                         "FusedBuffer_CopyToDevice returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          {
                                            zdata[i] = cdata[0] * xdata[0][i];
                                            for (int j = 1; j < nvec; j++)
                                              zdata[i] += cdata[j] * xdata[j][i];
                                          });

  return SUN_SUCCESS;
}

SUNErrCode nvScaleAddMulti_Raja(int nvec, sunrealtype* c, N_Vector x,
                                N_Vector* Y, N_Vector* Z)
{
  const sunindextype N     = NVEC_RAJA_CONTENT(x)->length;
  const sunrealtype* xdata = NVEC_RAJA_DDATAp(x);

  // Shortcuts to the fused op workspace
  sunrealtype* cdata  = NULL;
  sunrealtype** ydata = NULL;
  sunrealtype** zdata = NULL;

  // Setup the fused op workspace
  if (FusedBuffer_Init(x, nvec, 2 * nvec))
  {
    SUNDIALS_DEBUG_PRINT(
      "ERROR in nvScaleAddMulti_Raja: FusedBuffer_Init returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyRealArray(x, c, nvec, &cdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in nvScaleAddMulti_Raja: "
                         "FusedBuffer_CopyRealArray returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyPtrArray1D(x, Y, nvec, &ydata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in nvScaleAddMulti_Raja: "
                         "FusedBuffer_CopyPtrArray1D returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyPtrArray1D(x, Z, nvec, &zdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in nvScaleAddMulti_Raja: "
                         "FusedBuffer_CopyPtrArray1D returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyToDevice(x))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in nvScaleAddMulti_Raja: "
                         "FusedBuffer_CopyToDevice returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          {
                                            for (int j = 0; j < nvec; j++)
                                              zdata[j][i] = cdata[j] * xdata[i] +
                                                            ydata[j][i];
                                          });

  return SUN_SUCCESS;
}

/*
 * -----------------------------------------------------------------------------
 * vector array operations
 * -----------------------------------------------------------------------------
 */

SUNErrCode nvLinearSumVectorArray_Raja(int nvec, sunrealtype a, N_Vector* X,
                                       sunrealtype b, N_Vector* Y, N_Vector* Z)
{
  const sunindextype N = NVEC_RAJA_CONTENT(Z[0])->length;

  // Shortcuts to the fused op workspace
  sunrealtype** xdata = NULL;
  sunrealtype** ydata = NULL;
  sunrealtype** zdata = NULL;

  // Setup the fused op workspace
  if (FusedBuffer_Init(Z[0], 0, 3 * nvec))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VLinearSumVectorArray_Sycl: "
                         "FusedBuffer_Init returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyPtrArray1D(Z[0], X, nvec, &xdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VLinearSumVectorArray_Sycl: "
                         "FusedBuffer_CopyPtrArray1D returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyPtrArray1D(Z[0], Y, nvec, &ydata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VLinearSumVectorArray_Sycl: "
                         "FusedBuffer_CopyPtrArray1D returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyPtrArray1D(Z[0], Z, nvec, &zdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VLinearSumVectorArray_Sycl: "
                         "FusedBuffer_CopyPtrArray1D returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyToDevice(Z[0]))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VLinaerSumVectorArray_Sycl: "
                         "FusedBuffer_CopyToDevice returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          {
                                            for (int j = 0; j < nvec; j++)
                                              zdata[j][i] = a * xdata[j][i] +
                                                            b * ydata[j][i];
                                          });

  return SUN_SUCCESS;
}

SUNErrCode nvScaleVectorArray_Raja(int nvec, sunrealtype* c, N_Vector* X,
                                   N_Vector* Z)
{
  const sunindextype N = NVEC_RAJA_CONTENT(Z[0])->length;

  // Shortcuts to the fused op workspace arrays
  sunrealtype* cdata  = NULL;
  sunrealtype** xdata = NULL;
  sunrealtype** zdata = NULL;

  // Setup the fused op workspace
  if (FusedBuffer_Init(Z[0], nvec, 2 * nvec))
  {
    SUNDIALS_DEBUG_PRINT(
      "ERROR in N_VScaleVectorArray_Sycl: FusedBuffer_Init returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyRealArray(Z[0], c, nvec, &cdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VScaleVectorArray_Sycl: "
                         "FusedBuffer_CopyReadArray returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyPtrArray1D(Z[0], X, nvec, &xdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VScaleVectorArray_Sycl: "
                         "FusedBuffer_CopyPtrArray1D returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyPtrArray1D(Z[0], Z, nvec, &zdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VScaleVectorArray_Sycl: "
                         "FusedBuffer_CopyPtrArray1D returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyToDevice(Z[0]))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VScaleVectorArray_Sycl: "
                         "FusedBuffer_CopyToDevice returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          {
                                            for (int j = 0; j < nvec; j++)
                                              zdata[j][i] = cdata[j] *
                                                            xdata[j][i];
                                          });

  return SUN_SUCCESS;
}

SUNErrCode nvConstVectorArray_Raja(int nvec, sunrealtype c, N_Vector* Z)
{
  const sunindextype N = NVEC_RAJA_CONTENT(Z[0])->length;

  // Shortcuts to the fused op workspace arrays
  sunrealtype** zdata = NULL;

  // Setup the fused op workspace
  if (FusedBuffer_Init(Z[0], 0, nvec))
  {
    SUNDIALS_DEBUG_PRINT(
      "ERROR in N_VConstVectorArray_Sycl: FusedBuffer_Init returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyPtrArray1D(Z[0], Z, nvec, &zdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VConstVectorArray_Sycl: "
                         "FusedBuffer_CopyPtrArray1D returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyToDevice(Z[0]))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VConstVectorArray_Sycl: "
                         "FusedBuffer_CopyToDevice returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          {
                                            for (int j = 0; j < nvec; j++)
                                              zdata[j][i] = c;
                                          });

  return SUN_SUCCESS;
}

SUNErrCode nvScaleAddMultiVectorArray_Raja(int nvec, int nsum, sunrealtype* c,
                                           N_Vector* X, N_Vector** Y,
                                           N_Vector** Z)
{
  const sunindextype N = NVEC_RAJA_CONTENT(X[0])->length;

  // Shortcuts to the fused op workspace
  sunrealtype* cdata  = NULL;
  sunrealtype** xdata = NULL;
  sunrealtype** ydata = NULL;
  sunrealtype** zdata = NULL;

  // Setup the fused op workspace
  if (FusedBuffer_Init(X[0], nsum, nvec + 2 * nvec * nsum))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VScaleAddMultiArray_Sycl: "
                         "FusedBuffer_Init returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyRealArray(X[0], c, nsum, &cdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VScaleAddMultiArray_Sycl: "
                         "FusedBuffer_CopyRealArray returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyPtrArray1D(X[0], X, nvec, &xdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VScaleAddMultiVectorArray_Sycl: "
                         "FusedBuffer_CopyPtrArray1D returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyPtrArray2D(X[0], Y, nvec, nsum, &ydata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VScaleAddMultiVectorArray_Sycl: "
                         "FusedBuffer_CopyPtrArray2D returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyPtrArray2D(X[0], Z, nvec, nsum, &zdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VScaleAddMultiVectorArray_Sycl: "
                         "FusedBuffer_CopyPtrArray2D returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyToDevice(X[0]))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VScaleVectorArray_Sycl: "
                         "FusedBuffer_CopyToDevice returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          {
                                            for (int j = 0; j < nvec; j++)
                                              for (int k = 0; k < nsum; k++)
                                                zdata[j * nsum + k][i] =
                                                  cdata[k] * xdata[j][i] +
                                                  ydata[j * nsum + k][i];
                                          });

  return SUN_SUCCESS;
}

SUNErrCode nvLinearCombinationVectorArray_Raja(int nvec, int nsum, sunrealtype* c,
                                               N_Vector** X, N_Vector* Z)
{
  const sunindextype N = NVEC_RAJA_CONTENT(Z[0])->length;

  // Shortcuts to the fused op workspace arrays
  sunrealtype* cdata  = NULL;
  sunrealtype** xdata = NULL;
  sunrealtype** zdata = NULL;

  // Setup the fused op workspace
  if (FusedBuffer_Init(Z[0], nsum, nvec + nvec * nsum))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VLinearCombinationVectorArray_Sycl: "
                         "FusedBuffer_Init returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyRealArray(Z[0], c, nsum, &cdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VLinearCombinationVectorArray_Sycl: "
                         "FusedBuffer_CopyRealArray returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyPtrArray2D(Z[0], X, nvec, nsum, &xdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VLinearCombinationVectorArray_Sycl: "
                         "FusedBuffer_CopyPtrArray2D returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyPtrArray1D(Z[0], Z, nvec, &zdata))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VLinearCombinationVectorArray_Sycl: "
                         "FusedBuffer_CopyPtrArray1D returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  if (FusedBuffer_CopyToDevice(Z[0]))
  {
    SUNDIALS_DEBUG_PRINT("ERROR in N_VLinearCombinationVectorArray_Sycl: "
                         "FusedBuffer_CopyToDevice returned nonzero\n");
    return SUN_ERR_GENERIC;
  }

  RAJA::forall<SUNDIALS_RAJA_EXEC_STREAM>(RAJA::RangeSegment(zeroIdx, N),
                                          [=] RAJA_DEVICE(sunindextype i)
                                          {
                                            for (int j = 0; j < nvec; j++)
                                            {
                                              zdata[j][i] = cdata[0] *
                                                            xdata[j * nsum][i];
                                              for (int k = 1; k < nsum; k++)
                                              {
                                                zdata[j][i] +=
                                                  cdata[k] *
                                                  xdata[j * nsum + k][i];
                                              }
                                            }
                                          });

  return SUN_SUCCESS;
}

/*
 * -----------------------------------------------------------------
 * OPTIONAL XBraid interface operations
 * -----------------------------------------------------------------
 */

SUNErrCode nvBufSize_Raja(N_Vector x, sunindextype* size)
{
  if (x == NULL) { return SUN_ERR_GENERIC; }
  *size = (sunindextype)NVEC_RAJA_MEMSIZE(x);
  return SUN_SUCCESS;
}

SUNErrCode nvBufPack_Raja(N_Vector x, void* buf)
{
  int copy_fail = 0;
#if !defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  SUNDIALS_GPU_PREFIX(Error_t) cuerr;
#endif

  if (x == NULL || buf == NULL) { return SUN_ERR_GENERIC; }

  SUNMemory buf_mem = SUNMemoryHelper_Wrap(NVEC_RAJA_MEMHELP(x), buf,
                                           SUNMEMTYPE_HOST);
  if (buf_mem == NULL) { return SUN_ERR_GENERIC; }

#if defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  void* queue = static_cast<void*>(::RAJA::sycl::detail::getQueue());
#else
  void* queue = nullptr;
#endif

  copy_fail = SUNMemoryHelper_CopyAsync(NVEC_RAJA_MEMHELP(x), buf_mem,
                                        NVEC_RAJA_CONTENT(x)->device_data,
                                        NVEC_RAJA_MEMSIZE(x), queue);

  /* we synchronize with respect to the host, but only in this stream */
#if defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  ::sycl::queue* q = ::RAJA::sycl::detail::getQueue();
  q->wait_and_throw();
#else
  cuerr = SUNDIALS_GPU_PREFIX(StreamSynchronize)(0);
#endif

  SUNMemoryHelper_Dealloc(NVEC_RAJA_MEMHELP(x), buf_mem, queue);

#if defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  return (copy_fail ? SUN_ERR_GENERIC : SUN_SUCCESS);
#else
  return (!SUNDIALS_GPU_VERIFY(cuerr) || copy_fail ? SUN_ERR_GENERIC
                                                   : SUN_SUCCESS);
#endif
}

SUNErrCode nvBufUnpack_Raja(N_Vector x, void* buf)
{
  int copy_fail = 0;
#if !defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  SUNDIALS_GPU_PREFIX(Error_t) cuerr;
#endif

  if (x == NULL || buf == NULL) { return SUN_ERR_GENERIC; }

  SUNMemory buf_mem = SUNMemoryHelper_Wrap(NVEC_RAJA_MEMHELP(x), buf,
                                           SUNMEMTYPE_HOST);
  if (buf_mem == NULL) { return SUN_ERR_GENERIC; }

#if defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  void* queue = static_cast<void*>(::RAJA::sycl::detail::getQueue());
#else
  void* queue = nullptr;
#endif

  copy_fail = SUNMemoryHelper_CopyAsync(NVEC_RAJA_MEMHELP(x),
                                        NVEC_RAJA_CONTENT(x)->device_data,
                                        buf_mem, NVEC_RAJA_MEMSIZE(x), queue);

  /* we synchronize with respect to the host, but only in this stream */
#if defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  ::sycl::queue* q = ::RAJA::sycl::detail::getQueue();
  q->wait_and_throw();
#else
  cuerr = SUNDIALS_GPU_PREFIX(StreamSynchronize)(0);
#endif

  SUNMemoryHelper_Dealloc(NVEC_RAJA_MEMHELP(x), buf_mem, queue);

#if defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  return (copy_fail ? SUN_ERR_GENERIC : SUN_SUCCESS);
#else
  return (!SUNDIALS_GPU_VERIFY(cuerr) || copy_fail ? SUN_ERR_GENERIC
                                                   : SUN_SUCCESS);
#endif
}

/*
 * -----------------------------------------------------------------
 * Enable / Disable fused and vector array operations
 * -----------------------------------------------------------------
 */

SUNErrCode N_VEnableFusedOps_Raja(N_Vector v, sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  if (tf)
  {
    /* enable all fused vector operations */
    v->ops->nvlinearcombination = nvLinearCombination_Raja;
    v->ops->nvscaleaddmulti     = nvScaleAddMulti_Raja;
    v->ops->nvdotprodmulti      = NULL;
    /* enable all vector array operations */
    v->ops->nvlinearsumvectorarray     = nvLinearSumVectorArray_Raja;
    v->ops->nvscalevectorarray         = nvScaleVectorArray_Raja;
    v->ops->nvconstvectorarray         = nvConstVectorArray_Raja;
    v->ops->nvwrmsnormvectorarray      = NULL;
    v->ops->nvwrmsnormmaskvectorarray  = NULL;
    v->ops->nvscaleaddmultivectorarray = nvScaleAddMultiVectorArray_Raja;
    v->ops->nvlinearcombinationvectorarray = nvLinearCombinationVectorArray_Raja;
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
  }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableLinearCombination_Raja(N_Vector v, sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf) { v->ops->nvlinearcombination = nvLinearCombination_Raja; }
  else { v->ops->nvlinearcombination = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableScaleAddMulti_Raja(N_Vector v, sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf) { v->ops->nvscaleaddmulti = nvScaleAddMulti_Raja; }
  else { v->ops->nvscaleaddmulti = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableLinearSumVectorArray_Raja(N_Vector v, sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf) { v->ops->nvlinearsumvectorarray = nvLinearSumVectorArray_Raja; }
  else { v->ops->nvlinearsumvectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableScaleVectorArray_Raja(N_Vector v, sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf) { v->ops->nvscalevectorarray = nvScaleVectorArray_Raja; }
  else { v->ops->nvscalevectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableConstVectorArray_Raja(N_Vector v, sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf) { v->ops->nvconstvectorarray = nvConstVectorArray_Raja; }
  else { v->ops->nvconstvectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableScaleAddMultiVectorArray_Raja(N_Vector v, sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf)
  {
    v->ops->nvscaleaddmultivectorarray = nvScaleAddMultiVectorArray_Raja;
  }
  else { v->ops->nvscaleaddmultivectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableLinearCombinationVectorArray_Raja(N_Vector v,
                                                      sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf)
  {
    v->ops->nvlinearcombinationvectorarray = nvLinearCombinationVectorArray_Raja;
  }
  else { v->ops->nvlinearcombinationvectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

/*
 * -----------------------------------------------------------------
 * Private utility functions
 * -----------------------------------------------------------------
 */

int AllocateData(N_Vector v)
{
  int alloc_fail                  = 0;
  N_VectorContent_Raja vc         = NVEC_RAJA_CONTENT(v);
  N_PrivateVectorContent_Raja vcp = NVEC_RAJA_PRIVATE(v);

  if (nvGetLength_Raja(v) == 0) { return SUN_SUCCESS; }

#if defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  void* queue = static_cast<void*>(::RAJA::sycl::detail::getQueue());
#else
  void* queue = nullptr;
#endif

  if (vcp->use_managed_mem)
  {
    alloc_fail = SUNMemoryHelper_Alloc(NVEC_RAJA_MEMHELP(v), &(vc->device_data),
                                       NVEC_RAJA_MEMSIZE(v), SUNMEMTYPE_UVM,
                                       queue);
    if (alloc_fail)
    {
      SUNDIALS_DEBUG_PRINT("ERROR in AllocateData: SUNMemoryHelper_Alloc "
                           "failed for SUNMEMTYPE_UVM\n");
    }
    vc->host_data = SUNMemoryHelper_Alias(NVEC_RAJA_MEMHELP(v), vc->device_data);
  }
  else
  {
    alloc_fail = SUNMemoryHelper_Alloc(NVEC_RAJA_MEMHELP(v), &(vc->host_data),
                                       NVEC_RAJA_MEMSIZE(v), SUNMEMTYPE_HOST,
                                       queue);
    if (alloc_fail)
    {
      SUNDIALS_DEBUG_PRINT("ERROR in AllocateData: SUNMemoryHelper_Alloc "
                           "failed to alloc SUNMEMTYPE_HOST\n");
    }

    alloc_fail = SUNMemoryHelper_Alloc(NVEC_RAJA_MEMHELP(v), &(vc->device_data),
                                       NVEC_RAJA_MEMSIZE(v), SUNMEMTYPE_DEVICE,
                                       queue);
    if (alloc_fail)
    {
      SUNDIALS_DEBUG_PRINT("ERROR in AllocateData: SUNMemoryHelper_Alloc "
                           "failed to alloc SUNMEMTYPE_DEVICE\n");
    }
  }

  return (alloc_fail ? SUN_ERR_GENERIC : SUN_SUCCESS);
}

static int FusedBuffer_Init(N_Vector v, int nreal, int nptr)
{
  int alloc_fail           = 0;
  sunbooleantype alloc_mem = SUNFALSE;
  size_t bytes = nreal * sizeof(sunrealtype) + nptr * sizeof(sunrealtype*);

  // Get the vector private memory structure
  N_PrivateVectorContent_Raja vcp = NVEC_RAJA_PRIVATE(v);

  // Check if the existing memory is not large enough
  if (vcp->fused_buffer_bytes < bytes)
  {
    FusedBuffer_Free(v);
    alloc_mem = SUNTRUE;
  }

  if (alloc_mem)
  {
#if defined(SUNDIALS_RAJA_BACKENDS_SYCL)
    void* queue = static_cast<void*>(::RAJA::sycl::detail::getQueue());
#else
    void* queue = nullptr;
#endif

    // allocate pinned memory on the host
    alloc_fail = SUNMemoryHelper_Alloc(NVEC_RAJA_MEMHELP(v),
                                       &(vcp->fused_buffer_host), bytes,
                                       SUNMEMTYPE_PINNED, queue);
    if (alloc_fail)
    {
      SUNDIALS_DEBUG_PRINT(
        "WARNING in FusedBuffer_Init: SUNMemoryHelper_Alloc failed to alloc "
        "SUNMEMTYPE_PINNED, using SUNMEMTYPE_HOST instead\n");

      // if pinned alloc failed, allocate plain host memory
      alloc_fail = SUNMemoryHelper_Alloc(NVEC_RAJA_MEMHELP(v),
                                         &(vcp->fused_buffer_host), bytes,
                                         SUNMEMTYPE_HOST, queue);
      if (alloc_fail)
      {
        SUNDIALS_DEBUG_PRINT("ERROR in FusedBuffer_Init: SUNMemoryHelper_Alloc "
                             "failed to alloc SUNMEMTYPE_HOST\n");
        return SUN_ERR_GENERIC;
      }
    }

    // allocate device memory
    alloc_fail = SUNMemoryHelper_Alloc(NVEC_RAJA_MEMHELP(v),
                                       &(vcp->fused_buffer_dev), bytes,
                                       SUNMEMTYPE_DEVICE, queue);
    if (alloc_fail)
    {
      SUNDIALS_DEBUG_PRINT("ERROR in FusedBuffer_Init: SUNMemoryHelper_Alloc "
                           "failed to alloc SUNMEMTYPE_DEVICE\n");
      return SUN_ERR_GENERIC;
    }

    // Store the size of the fused op buffer
    vcp->fused_buffer_bytes = bytes;
  }

  // Reset the buffer offset
  vcp->fused_buffer_offset = 0;

  return SUN_SUCCESS;
}

static int FusedBuffer_CopyRealArray(N_Vector v, sunrealtype* rdata, int nval,
                                     sunrealtype** shortcut)
{
  // Get the vector private memory structure
  N_PrivateVectorContent_Raja vcp = NVEC_RAJA_PRIVATE(v);

  // Check buffer space and fill the host buffer
  if (vcp->fused_buffer_offset >= vcp->fused_buffer_bytes)
  {
    SUNDIALS_DEBUG_PRINT("ERROR in FusedBuffer_CopyRealArray: Buffer offset is "
                         "exceedes the buffer size\n");
    return SUN_ERR_GENERIC;
  }

  sunrealtype* h_buffer = (sunrealtype*)((char*)(vcp->fused_buffer_host->ptr) +
                                         vcp->fused_buffer_offset);

  for (int j = 0; j < nval; j++) { h_buffer[j] = rdata[j]; }

  // Set shortcut to the device buffer and update offset
  *shortcut = (sunrealtype*)((char*)(vcp->fused_buffer_dev->ptr) +
                             vcp->fused_buffer_offset);

  vcp->fused_buffer_offset += nval * sizeof(sunrealtype);

  return SUN_SUCCESS;
}

static int FusedBuffer_CopyPtrArray1D(N_Vector v, N_Vector* X, int nvec,
                                      sunrealtype*** shortcut)
{
  // Get the vector private memory structure
  N_PrivateVectorContent_Raja vcp = NVEC_RAJA_PRIVATE(v);

  // Check buffer space and fill the host buffer
  if (vcp->fused_buffer_offset >= vcp->fused_buffer_bytes)
  {
    SUNDIALS_DEBUG_PRINT("ERROR in FusedBuffer_CopyPtrArray1D: Buffer offset "
                         "is exceedes the buffer size\n");
    return SUN_ERR_GENERIC;
  }

  sunrealtype** h_buffer = (sunrealtype**)((char*)(vcp->fused_buffer_host->ptr) +
                                           vcp->fused_buffer_offset);

  for (int j = 0; j < nvec; j++) { h_buffer[j] = NVEC_RAJA_DDATAp(X[j]); }

  // Set shortcut to the device buffer and update offset
  *shortcut = (sunrealtype**)((char*)(vcp->fused_buffer_dev->ptr) +
                              vcp->fused_buffer_offset);

  vcp->fused_buffer_offset += nvec * sizeof(sunrealtype*);

  return SUN_SUCCESS;
}

static int FusedBuffer_CopyPtrArray2D(N_Vector v, N_Vector** X, int nvec,
                                      int nsum, sunrealtype*** shortcut)
{
  // Get the vector private memory structure
  N_PrivateVectorContent_Raja vcp = NVEC_RAJA_PRIVATE(v);

  // Check buffer space and fill the host buffer
  if (vcp->fused_buffer_offset >= vcp->fused_buffer_bytes)
  {
    SUNDIALS_DEBUG_PRINT("ERROR in FusedBuffer_CopyPtrArray2D: Buffer offset "
                         "is exceedes the buffer size\n");
    return SUN_ERR_GENERIC;
  }

  sunrealtype** h_buffer = (sunrealtype**)((char*)(vcp->fused_buffer_host->ptr) +
                                           vcp->fused_buffer_offset);

  for (int j = 0; j < nvec; j++)
  {
    for (int k = 0; k < nsum; k++)
    {
      h_buffer[j * nsum + k] = NVEC_RAJA_DDATAp(X[k][j]);
    }
  }

  // Set shortcut to the device buffer and update offset
  *shortcut = (sunrealtype**)((char*)(vcp->fused_buffer_dev->ptr) +
                              vcp->fused_buffer_offset);

  // Update the offset
  vcp->fused_buffer_offset += nvec * nsum * sizeof(sunrealtype*);

  return SUN_SUCCESS;
}

static int FusedBuffer_CopyToDevice(N_Vector v)
{
  // Get the vector private memory structure
  N_PrivateVectorContent_Raja vcp = NVEC_RAJA_PRIVATE(v);

#if defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  void* queue = static_cast<void*>(::RAJA::sycl::detail::getQueue());
#else
  void* queue = nullptr;
#endif

  // Copy the fused buffer to the device
  int copy_fail = SUNMemoryHelper_CopyAsync(NVEC_RAJA_MEMHELP(v),
                                            vcp->fused_buffer_dev,
                                            vcp->fused_buffer_host,
                                            vcp->fused_buffer_offset, queue);
  if (copy_fail)
  {
    SUNDIALS_DEBUG_PRINT(
      "ERROR in FusedBuffer_CopyToDevice: SUNMemoryHelper_CopyAsync failed\n");
    return SUN_ERR_GENERIC;
  }

  return SUN_SUCCESS;
}

static int FusedBuffer_Free(N_Vector v)
{
  N_PrivateVectorContent_Raja vcp = NVEC_RAJA_PRIVATE(v);

  if (vcp == NULL) { return SUN_SUCCESS; }

#if defined(SUNDIALS_RAJA_BACKENDS_SYCL)
  void* queue = static_cast<void*>(::RAJA::sycl::detail::getQueue());
#else
  void* queue = nullptr;
#endif

  if (vcp->fused_buffer_host)
  {
    SUNMemoryHelper_Dealloc(NVEC_RAJA_MEMHELP(v), vcp->fused_buffer_host, queue);
    vcp->fused_buffer_host = NULL;
  }

  if (vcp->fused_buffer_dev)
  {
    SUNMemoryHelper_Dealloc(NVEC_RAJA_MEMHELP(v), vcp->fused_buffer_dev, queue);
    vcp->fused_buffer_dev = NULL;
  }

  vcp->fused_buffer_bytes  = 0;
  vcp->fused_buffer_offset = 0;

  return SUN_SUCCESS;
}

} // extern "C"

/* Deprecated concrete operation wrappers */

extern "C" {

void N_VAbs_Raja(N_Vector x, N_Vector z) { nvAbs_Raja(x, z); }

void N_VAddConst_Raja(N_Vector x, sunrealtype b, N_Vector z)
{
  nvAddConst_Raja(x, b, z);
}

SUNErrCode N_VBufPack_Raja(N_Vector x, void* buf)
{
  return nvBufPack_Raja(x, buf);
}

SUNErrCode N_VBufSize_Raja(N_Vector x, sunindextype* size)
{
  return nvBufSize_Raja(x, size);
}

SUNErrCode N_VBufUnpack_Raja(N_Vector x, void* buf)
{
  return nvBufUnpack_Raja(x, buf);
}

N_Vector N_VCloneEmpty_Raja(N_Vector w) { return nvCloneEmpty_Raja(w); }

N_Vector N_VClone_Raja(N_Vector w) { return nvClone_Raja(w); }

void N_VCompare_Raja(sunrealtype c, N_Vector x, N_Vector z)
{
  nvCompare_Raja(c, x, z);
}

SUNErrCode N_VConstVectorArray_Raja(int nvec, sunrealtype c, N_Vector* Z)
{
  return nvConstVectorArray_Raja(nvec, c, Z);
}

void N_VConst_Raja(sunrealtype c, N_Vector z) { nvConst_Raja(c, z); }

sunbooleantype N_VConstrMask_Raja(N_Vector c, N_Vector x, N_Vector m)
{
  return nvConstrMask_Raja(c, x, m);
}

void N_VDestroy_Raja(N_Vector v) { nvDestroy_Raja(v); }

void N_VDiv_Raja(N_Vector x, N_Vector y, N_Vector z) { nvDiv_Raja(x, y, z); }

sunrealtype N_VDotProdReal_Raja(N_Vector x, N_Vector y)
{
  return nvDotProdReal_Raja(x, y);
}

sunbooleantype N_VInvTest_Raja(N_Vector x, N_Vector z)
{
  return nvInvTest_Raja(x, z);
}

void N_VInv_Raja(N_Vector x, N_Vector z) { nvInv_Raja(x, z); }

sunrealtype N_VL1Norm_Raja(N_Vector x) { return nvL1Norm_Raja(x); }

SUNErrCode N_VLinearCombinationVectorArray_Raja(int nvec, int nsum,
                                                sunrealtype* c, N_Vector** X,
                                                N_Vector* Z)
{
  return nvLinearCombinationVectorArray_Raja(nvec, nsum, c, X, Z);
}

SUNErrCode N_VLinearCombination_Raja(int nvec, sunrealtype* c, N_Vector* X,
                                     N_Vector z)
{
  return nvLinearCombination_Raja(nvec, c, X, z);
}

SUNErrCode N_VLinearSumVectorArray_Raja(int nvec, sunrealtype a, N_Vector* X,
                                        sunrealtype b, N_Vector* Y, N_Vector* Z)
{
  return nvLinearSumVectorArray_Raja(nvec, a, X, b, Y, Z);
}

void N_VLinearSum_Raja(sunrealtype a, N_Vector x, sunrealtype b, N_Vector y,
                       N_Vector z)
{
  nvLinearSum_Raja(a, x, b, y, z);
}

sunrealtype N_VMaxNorm_Raja(N_Vector x) { return nvMaxNorm_Raja(x); }

sunrealtype N_VMinQuotient_Raja(N_Vector num, N_Vector denom)
{
  return nvMinQuotient_Raja(num, denom);
}

sunrealtype N_VMin_Raja(N_Vector x) { return nvMin_Raja(x); }

void N_VPrintFile_Raja(N_Vector v, FILE* outfile)
{
  nvPrintFile_Raja(v, outfile);
}

void N_VPrint_Raja(N_Vector v) { nvPrint_Raja(v); }

void N_VProd_Raja(N_Vector x, N_Vector y, N_Vector z) { nvProd_Raja(x, y, z); }

SUNErrCode N_VScaleAddMultiVectorArray_Raja(int nvec, int nsum, sunrealtype* a,
                                            N_Vector* X, N_Vector** Y,
                                            N_Vector** Z)
{
  return nvScaleAddMultiVectorArray_Raja(nvec, nsum, a, X, Y, Z);
}

SUNErrCode N_VScaleAddMulti_Raja(int nvec, sunrealtype* c, N_Vector x,
                                 N_Vector* Y, N_Vector* Z)
{
  return nvScaleAddMulti_Raja(nvec, c, x, Y, Z);
}

SUNErrCode N_VScaleVectorArray_Raja(int nvec, sunrealtype* c, N_Vector* X,
                                    N_Vector* Z)
{
  return nvScaleVectorArray_Raja(nvec, c, X, Z);
}

void N_VScale_Raja(sunrealtype c, N_Vector x, N_Vector z)
{
  nvScale_Raja(c, x, z);
}

void N_VSetDeviceArrayPointer_Raja(sunrealtype* d_vdata_1d, N_Vector v)
{
  nvSetDeviceArrayPointer_Raja(d_vdata_1d, v);
}

void N_VSetHostArrayPointer_Raja(sunrealtype* h_vdata_1d, N_Vector v)
{
  nvSetHostArrayPointer_Raja(h_vdata_1d, v);
}

sunrealtype N_VWL2Norm_Raja(N_Vector x, N_Vector w)
{
  return nvWL2Norm_Raja(x, w);
}

sunrealtype N_VWSqrSumLocal_Raja(N_Vector x, N_Vector w)
{
  return nvWSqrSumLocal_Raja(x, w);
}

sunrealtype N_VWSqrSumMaskLocal_Raja(N_Vector x, N_Vector w, N_Vector id)
{
  return nvWSqrSumMaskLocal_Raja(x, w, id);
}

sunrealtype N_VWrmsNormMask_Raja(N_Vector x, N_Vector w, N_Vector id)
{
  return nvWrmsNormMask_Raja(x, w, id);
}

sunrealtype N_VWrmsNorm_Raja(N_Vector x, N_Vector w)
{
  return nvWrmsNorm_Raja(x, w);
}

} // extern "C"
