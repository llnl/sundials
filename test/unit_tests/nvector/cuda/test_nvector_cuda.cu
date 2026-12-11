/* -----------------------------------------------------------------
 * Programmer(s): Slaven Peles, and Cody J. Balos @ LLNL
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
 * This is the testing routine to check the NVECTOR CUDA module
 * implementation.
 * -----------------------------------------------------------------*/

#include <nvector/nvector_cuda.h>
#include <nvector/nvector_serial.h>
#include <stdio.h>
#include <stdlib.h>
#include <sundials/sundials_math.h>
#include <sundials/sundials_types.h>

#include "custom_memory_helper_gpu.h"
#include "test_nvector.h"

/* CUDA vector variants */
enum mem_type
{
  UNMANAGED,
  MANAGED,
  SUNMEMORY
};

enum pol_type
{
  DEFAULT_POL,
  DEFAULT_POL_W_STREAM,
  GRID_STRIDE,
  LDS_REDUCTIONS
};

static int Test_CudaStorageAPIs(N_Vector x, bool custom_helper);

/* ----------------------------------------------------------------------
 * Main NVector Testing Routine
 * --------------------------------------------------------------------*/
int main(int argc, char* argv[])
{
  int fails = 0;          /* counter for test failures  */
  int retval;             /* function return value      */
  sunindextype length;    /* vector length              */
  N_Vector U, V, X, Y, Z; /* test vectors               */
  int print_timing;       /* turn timing on/off         */
  int threadsPerBlock;    /* cuda block size            */
  cudaStream_t stream;    /* cuda stream                */
  int memtype, policy;

  Test_Init(SUN_COMM_NULL);

  /* check input and set vector length */
  if (argc < 4)
  {
    printf("ERROR: THREE (3) Inputs required: vector length, CUDA threads per "
           "block (0 for default), print timing \n");
    Test_Abort(1);
  }

  length = (sunindextype)atol(argv[1]);
  if (length <= 0)
  {
    printf("ERROR: length of vector must be a positive integer\n");
    Test_Abort(1);
  }

  threadsPerBlock = (int)atoi(argv[2]);
  if (threadsPerBlock < 0 || threadsPerBlock % 32)
  {
    printf("ERROR: CUDA threads per block must be 0 to use the default or a "
           "multiple of 32\n");
    Test_Abort(1);
  }

  print_timing = atoi(argv[3]);
  SetTiming(print_timing, 0);

  /* test with all policy variants */
  for (policy = DEFAULT_POL; policy <= LDS_REDUCTIONS; ++policy)
  {
    int actualThreadsPerBlock = threadsPerBlock ? threadsPerBlock : 256;
    SUNCudaExecPolicy* stream_exec_policy = NULL;
    SUNCudaExecPolicy* reduce_exec_policy = NULL;
    cudaStreamCreate(&stream);

    if (policy == DEFAULT_POL_W_STREAM)
    {
      stream_exec_policy =
        new SUNCudaThreadDirectExecPolicy(actualThreadsPerBlock, stream);
      reduce_exec_policy =
        new SUNCudaBlockReduceAtomicExecPolicy(actualThreadsPerBlock, 0, stream);
    }
    else if (policy == GRID_STRIDE)
    {
      stream_exec_policy =
        new SUNCudaGridStrideExecPolicy(actualThreadsPerBlock, 1);
      reduce_exec_policy =
        new SUNCudaBlockReduceAtomicExecPolicy(actualThreadsPerBlock, 1);
    }
    else if (policy == LDS_REDUCTIONS)
    {
      stream_exec_policy =
        new SUNCudaThreadDirectExecPolicy(actualThreadsPerBlock);
      reduce_exec_policy = new SUNCudaBlockReduceExecPolicy(actualThreadsPerBlock);
    }

    /* test with all memory variants */
    for (memtype = UNMANAGED; memtype <= SUNMEMORY; ++memtype)
    {
      SUNMemoryHelper mem_helper = NULL;

      printf("=====> Beginning setup\n\n");

      if (memtype == UNMANAGED)
      {
        printf("Testing CUDA N_Vector, policy %d\n", policy);
      }
      else if (memtype == MANAGED)
      {
        printf("Testing CUDA N_Vector with managed memory, policy %d\n", policy);
      }
      else if (memtype == SUNMEMORY)
      {
        printf("Testing CUDA N_Vector with SUNMemoryHelper, policy %d\n", policy);
        mem_helper = MyMemoryHelper(sunctx);
      }
      printf("Vector length: %ld \n", (long int)length);

      /* Create new vectors */
      if (memtype == UNMANAGED) { X = N_VNew_Cuda(length, sunctx); }
      else if (memtype == MANAGED) { X = N_VNewManaged_Cuda(length, sunctx); }
      else if (memtype == SUNMEMORY)
      {
        X = N_VNewWithMemHelp_Cuda(length, SUNFALSE, mem_helper, sunctx);
      }
      if (X == NULL)
      {
        delete stream_exec_policy;
        delete reduce_exec_policy;
        if (mem_helper) { SUNMemoryHelper_Destroy(mem_helper); }
        printf("FAIL: Unable to create a new vector \n\n");
        Test_Abort(1);
      }

      if (stream_exec_policy != NULL && reduce_exec_policy != NULL)
      {
        if (N_VSetKernelExecPolicy_Cuda(X, stream_exec_policy, reduce_exec_policy))
        {
          N_VDestroy(X);
          delete stream_exec_policy;
          delete reduce_exec_policy;
          if (mem_helper) { SUNMemoryHelper_Destroy(mem_helper); }
          printf("FAIL: Unable to set kernel execution policy \n\n");
          Test_Abort(1);
        }
        printf("Using non-default kernel execution policy\n");
        printf("Threads per block: %d\n\n", actualThreadsPerBlock);
      }

      /* Fill vector with uniform random data in [-1,1] */
      sunrealtype* xdata = N_VGetArrayPointer(X);
      for (sunindextype j = 0; j < length; j++)
      {
        xdata[j] = ((sunrealtype)rand() / (sunrealtype)RAND_MAX) * 2 - 1;
      }
      N_VCopyToDevice_Cuda(X);

      /* Clone additional vectors for testing */
      Y = N_VClone(X);
      if (Y == NULL)
      {
        N_VDestroy(X);
        printf("FAIL: Unable to create a new vector \n\n");
        delete stream_exec_policy;
        delete reduce_exec_policy;
        if (mem_helper) { SUNMemoryHelper_Destroy(mem_helper); }
        Test_Abort(1);
      }

      Z = N_VClone(X);
      if (Z == NULL)
      {
        N_VDestroy(X);
        N_VDestroy(Y);
        delete stream_exec_policy;
        delete reduce_exec_policy;
        if (mem_helper) { SUNMemoryHelper_Destroy(mem_helper); }
        printf("FAIL: Unable to create a new vector \n\n");
        Test_Abort(1);
      }

      /* Fill vectors with uniform random data in [-1,1] */
      sunrealtype* ydata = N_VGetArrayPointer(Y);
      sunrealtype* zdata = N_VGetArrayPointer(Z);
      for (sunindextype j = 0; j < length; j++)
      {
        ydata[j] = ((sunrealtype)rand() / (sunrealtype)RAND_MAX) * 2 - 1;
        zdata[j] = ((sunrealtype)rand() / (sunrealtype)RAND_MAX) * 2 - 1;
      }
      N_VCopyToDevice_Cuda(Y);
      N_VCopyToDevice_Cuda(Z);

      printf("=====> Setup complete\n");
      printf("=====> Beginning tests\n\n");

      /* Standard vector operation tests */
      printf("\nTesting standard vector operations:\n\n");

      /* Check vector ID */
      fails += Test_N_VGetVectorID(X, SUNDIALS_NVEC_CUDA, 0);

      /* Check vector length */
      fails += Test_N_VGetLength(X, 0);

      /* Check vector communicator */
      fails += Test_N_VGetCommunicator(X, SUN_COMM_NULL, 0);

      fails += Test_CudaStorageAPIs(X, memtype == SUNMEMORY);

      /* Test clone functions */
      fails += Test_N_VCloneEmpty(X, 0);
      fails += Test_N_VClone(X, length, 0);
      fails += Test_N_VCloneEmptyVectorArray(5, X, 0);
      fails += Test_N_VCloneVectorArray(5, X, length, 0);

      /* Test vector math kernels */
      fails += Test_N_VConst(X, length, 0);
      fails += Test_N_VLinearSum(X, Y, Z, length, 0);
      fails += Test_N_VProd(X, Y, Z, length, 0);
      fails += Test_N_VDiv(X, Y, Z, length, 0);
      fails += Test_N_VScale(X, Z, length, 0);
      fails += Test_N_VAbs(X, Z, length, 0);
      fails += Test_N_VInv(X, Z, length, 0);
      fails += Test_N_VAddConst(X, Z, length, 0);
      fails += Test_N_VDotProdReal(X, Y, length, 0);
      fails += Test_N_VDotProd(X, Y, length, 0);
      fails += Test_N_VMaxNorm(X, length, 0);
      fails += Test_N_VWrmsNorm(X, Y, length, 0);
      fails += Test_N_VWrmsNormMask(X, Y, Z, length, 0);
      fails += Test_N_VMin(X, length, 0);
      fails += Test_N_VWL2Norm(X, Y, length, 0);
      fails += Test_N_VL1Norm(X, length, 0);
      if (length >= 3) { fails += Test_N_VCompare(X, Z, length, 0); }
      fails += Test_N_VInvTest(X, Z, length, 0);
      if (length >= 7) { fails += Test_N_VConstrMask(X, Y, Z, length, 0); }
      fails += Test_N_VMinQuotient(X, Y, length, 0);

      /* Fused and vector array operations tests (disabled) */
      printf("\nTesting fused and vector array operations (disabled):\n\n");

      /* create vector and disable all fused and vector array operations */
      U = N_VClone(X);
      if (U == NULL)
      {
        N_VDestroy(X);
        N_VDestroy(Y);
        delete stream_exec_policy;
        delete reduce_exec_policy;
        if (mem_helper) { SUNMemoryHelper_Destroy(mem_helper); }
        printf("FAIL: Unable to create a new vector \n\n");
        Test_Abort(1);
      }
      retval = N_VEnableFusedOps_Cuda(U, SUNFALSE);
      if (retval != 0)
      {
        N_VDestroy(X);
        N_VDestroy(Y);
        N_VDestroy(Z);
        N_VDestroy(U);
        delete stream_exec_policy;
        delete reduce_exec_policy;
        if (mem_helper) { SUNMemoryHelper_Destroy(mem_helper); }
        printf("FAIL: Unable to create a new vector \n\n");
        Test_Abort(1);
      }

      /* fused operations */
      fails += Test_N_VLinearCombination(U, length, 0);
      fails += Test_N_VScaleAddMulti(U, length, 0);
      fails += Test_N_VDotProdMulti(U, length, 0);

      /* vector array operations */
      fails += Test_N_VLinearSumVectorArray(U, length, 0);
      fails += Test_N_VScaleVectorArray(U, length, 0);
      fails += Test_N_VConstVectorArray(U, length, 0);
      fails += Test_N_VWrmsNormVectorArray(U, length, 0);
      fails += Test_N_VWrmsNormMaskVectorArray(U, length, 0);
      fails += Test_N_VScaleAddMultiVectorArray(U, length, 0);
      fails += Test_N_VLinearCombinationVectorArray(U, length, 0);

      /* Fused and vector array operations tests (enabled) */
      printf("\nTesting fused and vector array operations (enabled):\n\n");

      /* create vector and enable all fused and vector array operations */
      V      = N_VClone(X);
      retval = N_VEnableFusedOps_Cuda(V, SUNTRUE);
      if (V == NULL)
      {
        N_VDestroy(X);
        N_VDestroy(Y);
        N_VDestroy(Z);
        N_VDestroy(U);
        delete stream_exec_policy;
        delete reduce_exec_policy;
        if (mem_helper) { SUNMemoryHelper_Destroy(mem_helper); }
        printf("FAIL: Unable to create a new vector \n\n");
        Test_Abort(1);
      }
      if (retval != 0)
      {
        N_VDestroy(X);
        N_VDestroy(Y);
        N_VDestroy(Z);
        N_VDestroy(U);
        N_VDestroy(V);
        delete stream_exec_policy;
        delete reduce_exec_policy;
        if (mem_helper) { SUNMemoryHelper_Destroy(mem_helper); }
        printf("FAIL: Unable to create a new vector \n\n");
        Test_Abort(1);
      }

      /* fused operations */
      fails += Test_N_VLinearCombination(V, length, 0);
      fails += Test_N_VScaleAddMulti(V, length, 0);
      fails += Test_N_VDotProdMulti(V, length, 0);

      /* vector array operations */
      fails += Test_N_VLinearSumVectorArray(V, length, 0);
      fails += Test_N_VScaleVectorArray(V, length, 0);
      fails += Test_N_VConstVectorArray(V, length, 0);
      fails += Test_N_VWrmsNormVectorArray(V, length, 0);
      fails += Test_N_VWrmsNormMaskVectorArray(V, length, 0);
      fails += Test_N_VScaleAddMultiVectorArray(V, length, 0);
      fails += Test_N_VLinearCombinationVectorArray(V, length, 0);

      /* local reduction operations */
      printf("\nTesting local reduction operations:\n\n");

      fails += Test_N_VDotProdLocalReal(X, Y, length, 0);
      fails += Test_N_VMaxNormLocal(X, length, 0);
      fails += Test_N_VMinLocal(X, length, 0);
      fails += Test_N_VL1NormLocal(X, length, 0);
      fails += Test_N_VWSqrSumLocal(X, Y, length, 0);
      fails += Test_N_VWSqrSumMaskLocal(X, Y, Z, length, 0);
      fails += Test_N_VInvTestLocal(X, Z, length, 0);
      if (length >= 7) { fails += Test_N_VConstrMaskLocal(X, Y, Z, length, 0); }
      fails += Test_N_VMinQuotientLocal(X, Y, length, 0);

      /* local fused reduction operations */
      printf("\nTesting local fused reduction operations:\n\n");
      fails += Test_N_VDotProdMultiLocal(V, length, 0);

      /* XBraid interface operations */
      printf("\nTesting XBraid interface operations:\n\n");

      fails += Test_N_VBufSize(X, length, 0);
      fails += Test_N_VBufPack(X, length, 0);
      fails += Test_N_VBufUnpack(X, length, 0);

      printf("\n=====> Beginning teardown\n");

      /* Free vectors */
      N_VDestroy(X);
      N_VDestroy(Y);
      N_VDestroy(Z);
      N_VDestroy(U);
      N_VDestroy(V);

      if (mem_helper) { SUNMemoryHelper_Destroy(mem_helper); }

      /* Synchronize */
      cudaDeviceSynchronize();

      printf("=====> Teardown complete\n\n");
    }

    /* Print result */
    if (fails)
    {
      printf("\n\nFAIL: NVector module failed %i tests \n\n", fails);
    }
    else { printf("\n\nSUCCESS: NVector module passed all tests \n\n"); }

    cudaStreamDestroy(stream);
    delete stream_exec_policy;
    delete reduce_exec_policy;
  }

  cudaDeviceSynchronize();
  cudaDeviceReset();
  Test_Finalize();
  return (fails);
}

/* Instrument a dedicated helper without changing the harness vectors. */
static SUNMemoryHelper_Ops_ storage_ops;
static int storage_deallocs, storage_copies, storage_fail_after;
static int storage_host_deallocs, storage_device_deallocs;
static bool storage_copy_fail;
static void* storage_queue;
static bool storage_queue_ok;

static SUNErrCode StorageDealloc(SUNMemoryHelper helper, SUNMemory mem, void* queue)
{
  storage_queue_ok = storage_queue_ok && queue == storage_queue;
  if (mem && mem->own)
  {
    if (storage_fail_after == 0) { return SUN_ERR_MEM_FAIL; }
    if (storage_fail_after > 0) { storage_fail_after--; }
    storage_deallocs++;
    if (mem->type == SUNMEMTYPE_HOST) { storage_host_deallocs++; }
    else { storage_device_deallocs++; }
  }
  return storage_ops.dealloc(helper, mem, queue);
}

static SUNErrCode StorageCopy(SUNMemoryHelper helper, SUNMemory dst, SUNMemory src,
                               size_t bytes, void* queue)
{
  storage_queue_ok = storage_queue_ok && queue == storage_queue;
  storage_copies++;
  if (storage_copy_fail) { return SUN_ERR_MEM_FAIL; }
  if (storage_ops.copyasync)
  {
    return storage_ops.copyasync(helper, dst, src, bytes, queue);
  }
  return storage_ops.copy(helper, dst, src, bytes, queue);
}

static void StorageIgnoreError(int, const char*, const char*, const char*,
                                SUNErrCode, void*, SUNContext)
{}

static int Test_CudaStorageAPIs(N_Vector x, bool custom_helper)
{
  int fails = 0;
  const sunindextype length = 4;
  const bool managed = N_VIsManagedMemory_Cuda(x);
  SUNCudaExecPolicy* policy = N_VGetKernelExecPolicy_Cuda(x);
  SUNMemoryHelper helper = custom_helper ? MyMemoryHelper(sunctx) :
                                          SUNMemoryHelper_Cuda(sunctx);
  if (!helper) { return 1; }
  N_Vector w = N_VNewWithMemHelp_Cuda(length, managed, helper, sunctx);
  N_Vector r = N_VNewWithMemHelp_Cuda(length, managed, helper, sunctx);
  N_Vector f = N_VNewWithMemHelp_Cuda(length, managed, helper, sunctx);
  N_Vector serial = N_VNew_Serial(length, sunctx);
  if (!w || !r || !f || !serial || !policy)
  {
    N_VDestroy(w);
    N_VDestroy(r);
    N_VDestroy(f);
    N_VDestroy(serial);
    SUNMemoryHelper_Destroy(helper);
    return 1;
  }
  N_VSetKernelExecPolicy_Cuda(w, policy, NULL);
  N_VSetKernelExecPolicy_Cuda(f, policy, NULL);
  storage_ops = *helper->ops;
  storage_deallocs = storage_copies = 0;
  storage_host_deallocs = storage_device_deallocs = 0;
  storage_fail_after = -1;
  storage_copy_fail = false;
  storage_queue = (void*)N_VGetKernelExecPolicy_Cuda(w)->stream();
  storage_queue_ok = true;
  helper->ops->dealloc = StorageDealloc;
  /* Exercise the synchronous fallback as well as the asynchronous helper. */
  if (custom_helper) { helper->ops->copy = StorageCopy; }
  else { helper->ops->copyasync = StorageCopy; }
  SUNContext_PushErrHandler(sunctx, StorageIgnoreError, NULL);

#define CUDA_STORAGE_CHECK(expr)                                      \
  do                                                                 \
  {                                                                  \
    if (!(expr))                                                     \
    {                                                                \
      printf("FAIL: CUDA storage API check at line %d\n", __LINE__); \
      fails++;                                                       \
    }                                                                \
  }                                                                  \
  while (0)

  CUDA_STORAGE_CHECK(N_VGetKernelExecPolicy_Cuda(x) == policy);
  CUDA_STORAGE_CHECK(*N_VGetKernelExecPolicy_Cuda(w)->stream() == *policy->stream());
  CUDA_STORAGE_CHECK(N_VGetKernelExecPolicy_Cuda(NULL) == NULL);
  CUDA_STORAGE_CHECK(N_VGetKernelExecPolicy_Cuda(serial) == NULL);
  CUDA_STORAGE_CHECK(N_VReplaceArrayPointer_Cuda(NULL, NULL, NULL) ==
                     SUN_ERR_ARG_CORRUPT);
  CUDA_STORAGE_CHECK(N_VReplaceArrayPointer_Cuda(NULL, NULL, serial) ==
                     SUN_ERR_ARG_WRONGTYPE);
  CUDA_STORAGE_CHECK(N_VCopyFromArray_Cuda(NULL, SUNMEMTYPE_HOST, NULL) ==
                     SUN_ERR_ARG_CORRUPT);
  CUDA_STORAGE_CHECK(N_VCopyFromArray_Cuda(NULL, SUNMEMTYPE_HOST, serial) ==
                     SUN_ERR_ARG_WRONGTYPE);
  SUNContext_GetLastError(sunctx);

  sunrealtype* h = N_VGetArrayPointer(w);
  sunrealtype* d = N_VGetDeviceArrayPointer(w);
  sunrealtype* rh = N_VGetArrayPointer(r);
  sunrealtype* rd = N_VGetDeviceArrayPointer(r);
  CUDA_STORAGE_CHECK(N_VReplaceArrayPointer_Cuda(h, d, w) == SUN_SUCCESS);
  CUDA_STORAGE_CHECK(N_VGetArrayPointer(w) == h &&
                     N_VGetDeviceArrayPointer(w) == d);
  CUDA_STORAGE_CHECK(storage_deallocs == 0);

  sunrealtype data[4] = {SUN_RCONST(1.0), SUN_RCONST(2.0), SUN_RCONST(3.0),
                         SUN_RCONST(4.0)};
  CUDA_STORAGE_CHECK(N_VCopyFromArray_Cuda(data, SUNMEMTYPE_HOST, w) == SUN_SUCCESS);
  cudaStreamSynchronize(*policy->stream());
  N_VCopyFromDevice_Cuda(w);
  for (int i = 0; i < 4; i++) { CUDA_STORAGE_CHECK(h[i] == data[i]); }
  CUDA_STORAGE_CHECK(N_VGetArrayPointer(w) == h &&
                     N_VGetDeviceArrayPointer(w) == d);
  CUDA_STORAGE_CHECK(storage_deallocs == 0);
  CUDA_STORAGE_CHECK(storage_copies == 2);

  N_VConst(SUN_RCONST(7.0), r);
  cudaDeviceSynchronize();
  CUDA_STORAGE_CHECK(N_VCopyFromArray_Cuda(rd, managed ? SUNMEMTYPE_UVM :
                                         SUNMEMTYPE_DEVICE, w) == SUN_SUCCESS);
  cudaStreamSynchronize(*policy->stream());
  N_VCopyFromDevice_Cuda(w);
  for (int i = 0; i < 4; i++) { CUDA_STORAGE_CHECK(h[i] == SUN_RCONST(7.0)); }

  if (!custom_helper)
  {
    for (int kind = 0; kind < 2; kind++)
    {
      sunrealtype* source = NULL;
      cudaError_t err = kind ? cudaMallocManaged((void**)&source, sizeof(data)) :
                              cudaMallocHost((void**)&source, sizeof(data));
      CUDA_STORAGE_CHECK(err == cudaSuccess);
      if (err != cudaSuccess) { continue; }
      for (int i = 0; i < 4; i++) { source[i] = data[i]; }
      CUDA_STORAGE_CHECK(N_VCopyFromArray_Cuda(source, kind ? SUNMEMTYPE_UVM :
                                             SUNMEMTYPE_PINNED, w) == SUN_SUCCESS);
      cudaStreamSynchronize(*policy->stream());
      N_VCopyFromDevice_Cuda(w);
      for (int i = 0; i < 4; i++) { CUDA_STORAGE_CHECK(h[i] == data[i]); }
      if (kind) { cudaFree(source); }
      else { cudaFreeHost(source); }
    }
  }
  CUDA_STORAGE_CHECK(N_VCopyFromArray_Cuda(NULL, SUNMEMTYPE_HOST, w) ==
                     SUN_ERR_ARG_CORRUPT);
  CUDA_STORAGE_CHECK(N_VCopyFromArray_Cuda(data, (SUNMemoryType)-1, w) ==
                     SUN_ERR_ARG_OUTOFRANGE);
  storage_copy_fail = true;
  CUDA_STORAGE_CHECK(N_VCopyFromArray_Cuda(data, SUNMEMTYPE_HOST, w) == SUN_ERR_MEM_FAIL);
  storage_copy_fail = false;
  CUDA_STORAGE_CHECK(N_VGetArrayPointer(w) == h &&
                     N_VGetDeviceArrayPointer(w) == d);
  CUDA_STORAGE_CHECK(storage_deallocs == 0);
  SUNContext_GetLastError(sunctx);

  if (managed)
  {
    CUDA_STORAGE_CHECK(N_VReplaceArrayPointer_Cuda(rh, d, w) ==
                       SUN_ERR_ARG_INCOMPATIBLE);
    CUDA_STORAGE_CHECK(N_VGetArrayPointer(w) == h &&
                       N_VGetDeviceArrayPointer(w) == d);
    CUDA_STORAGE_CHECK(storage_deallocs == 0);
    SUNContext_GetLastError(sunctx);
    CUDA_STORAGE_CHECK(N_VReplaceArrayPointer_Cuda(rh, rd, w) == SUN_SUCCESS);
    CUDA_STORAGE_CHECK(storage_deallocs == 1);
    CUDA_STORAGE_CHECK(N_VGetArrayPointer(w) ==
                       N_VGetDeviceArrayPointer(w));
    CUDA_STORAGE_CHECK(storage_host_deallocs == 0 &&
                       storage_device_deallocs == 1);
  }
  else
  {
    CUDA_STORAGE_CHECK(N_VReplaceArrayPointer_Cuda(rh, d, w) == SUN_SUCCESS);
    CUDA_STORAGE_CHECK(storage_deallocs == 1);
    CUDA_STORAGE_CHECK(N_VGetArrayPointer(w) == rh &&
                       N_VGetDeviceArrayPointer(w) == d);
    CUDA_STORAGE_CHECK(storage_host_deallocs == 1 &&
                       storage_device_deallocs == 0);
    CUDA_STORAGE_CHECK(N_VReplaceArrayPointer_Cuda(rh, rd, w) == SUN_SUCCESS);
    CUDA_STORAGE_CHECK(storage_deallocs == 2);
    CUDA_STORAGE_CHECK(storage_host_deallocs == 1 &&
                       storage_device_deallocs == 1);
  }
  CUDA_STORAGE_CHECK(N_VGetArrayPointer(w) == rh &&
                     N_VGetDeviceArrayPointer(w) == rd);
  int deallocs = storage_deallocs;
  CUDA_STORAGE_CHECK(N_VReplaceArrayPointer_Cuda(rh, rd, w) == SUN_SUCCESS);
  CUDA_STORAGE_CHECK(N_VGetArrayPointer(w) == rh &&
                     N_VGetDeviceArrayPointer(w) == rd);
  CUDA_STORAGE_CHECK(storage_deallocs == deallocs);
  N_VCopyFromDevice_Cuda(w);
  for (int i = 0; i < 4; i++) { CUDA_STORAGE_CHECK(rh[i] == SUN_RCONST(7.0)); }

  /* A first-release failure must preserve both pointers and their data. */
  storage_queue = (void*)N_VGetKernelExecPolicy_Cuda(f)->stream();
  sunrealtype* fh = N_VGetArrayPointer(f);
  sunrealtype* fd = N_VGetDeviceArrayPointer(f);
  N_VConst(SUN_RCONST(9.0), f);
  cudaStreamSynchronize(*policy->stream());
  storage_fail_after = 0;
  CUDA_STORAGE_CHECK(N_VReplaceArrayPointer_Cuda(rh, rd, f) == SUN_ERR_MEM_FAIL);
  CUDA_STORAGE_CHECK(N_VGetArrayPointer(f) == fh &&
                     N_VGetDeviceArrayPointer(f) == fd);
  CUDA_STORAGE_CHECK(storage_deallocs == deallocs);
  SUNContext_GetLastError(sunctx);
  N_VCopyFromDevice_Cuda(f);
  for (int i = 0; i < 4; i++) { CUDA_STORAGE_CHECK(fh[i] == SUN_RCONST(9.0)); }

  /* Fail the owning managed release or the second unmanaged release. */
  storage_fail_after = managed ? 0 : 1;
  CUDA_STORAGE_CHECK(N_VReplaceArrayPointer_Cuda(rh, rd, f) == SUN_ERR_MEM_FAIL);
  CUDA_STORAGE_CHECK(N_VGetDeviceArrayPointer(f) == fd);
  CUDA_STORAGE_CHECK(N_VGetArrayPointer(f) == (managed ? fh : NULL));
  CUDA_STORAGE_CHECK(storage_deallocs == deallocs + (managed ? 0 : 1));
  /* Retry with the earlier error still recorded in the context. */
  storage_fail_after = -1;
  CUDA_STORAGE_CHECK(N_VReplaceArrayPointer_Cuda(rh, rd, f) == SUN_SUCCESS);
  CUDA_STORAGE_CHECK(N_VGetArrayPointer(f) == rh &&
                     N_VGetDeviceArrayPointer(f) == rd);
  CUDA_STORAGE_CHECK(storage_deallocs == deallocs + (managed ? 1 : 2));

  if (!managed)
  {
    /* Device-only replacement must retain host storage and its ownership. */
    int borrowed_releases = storage_deallocs;
    N_VDestroy(f);
    CUDA_STORAGE_CHECK(storage_deallocs == borrowed_releases);
    *helper->ops = storage_ops;
    f = N_VNewWithMemHelp_Cuda(length, SUNFALSE, helper, sunctx);
    if (!f) { Test_Abort(1); }
    N_VSetKernelExecPolicy_Cuda(f, policy, NULL);
    helper->ops->dealloc = StorageDealloc;
    storage_queue = (void*)N_VGetKernelExecPolicy_Cuda(f)->stream();
    fh = N_VGetArrayPointer(f);
    for (int i = 0; i < 4; i++) { fh[i] = data[i]; }
    int releases = storage_deallocs;
    int host_releases = storage_host_deallocs;
    CUDA_STORAGE_CHECK(N_VReplaceArrayPointer_Cuda(fh, rd, f) == SUN_SUCCESS);
    CUDA_STORAGE_CHECK(N_VGetArrayPointer(f) == fh &&
                       N_VGetDeviceArrayPointer(f) == rd);
    for (int i = 0; i < 4; i++) { CUDA_STORAGE_CHECK(fh[i] == data[i]); }
    CUDA_STORAGE_CHECK(storage_deallocs == releases + 1);
    CUDA_STORAGE_CHECK(storage_host_deallocs == host_releases);
  }

  /* Changing borrowed storage must not release the external allocation. */
  storage_queue = (void*)N_VGetKernelExecPolicy_Cuda(w)->stream();
  int releases = storage_deallocs;
  sunrealtype* borrowed = N_VGetArrayPointer(x);
  CUDA_STORAGE_CHECK(N_VReplaceArrayPointer_Cuda(
                       borrowed, managed ? borrowed : rd, w) == SUN_SUCCESS);
  CUDA_STORAGE_CHECK(N_VGetArrayPointer(w) == borrowed);
  CUDA_STORAGE_CHECK(N_VGetDeviceArrayPointer(w) ==
                     (managed ? borrowed : rd));
  CUDA_STORAGE_CHECK(storage_deallocs == releases);
  CUDA_STORAGE_CHECK(N_VReplaceArrayPointer_Cuda(rh, rd, w) == SUN_SUCCESS);
  deallocs = storage_deallocs;
  CUDA_STORAGE_CHECK(N_VReplaceArrayPointer_Cuda(NULL, NULL, w) == SUN_SUCCESS);
  CUDA_STORAGE_CHECK(N_VGetArrayPointer(w) == NULL &&
                     N_VGetDeviceArrayPointer(w) == NULL);
  CUDA_STORAGE_CHECK(storage_deallocs == deallocs);
  CUDA_STORAGE_CHECK(N_VCopyFromArray_Cuda(data, SUNMEMTYPE_HOST, w) ==
                     SUN_ERR_ARG_CORRUPT);
  N_VDestroy(w);
  CUDA_STORAGE_CHECK(storage_deallocs == deallocs);
  storage_queue = (void*)N_VGetKernelExecPolicy_Cuda(f)->stream();
  int host_releases = storage_host_deallocs;
  N_VDestroy(f);
  CUDA_STORAGE_CHECK(storage_deallocs == deallocs + (managed ? 0 : 1));
  CUDA_STORAGE_CHECK(storage_host_deallocs == host_releases + (managed ? 0 : 1));
  CUDA_STORAGE_CHECK(storage_queue_ok);
  *helper->ops = storage_ops;
  /* Destroying borrowed vectors must not free r's storage. */
  N_VCopyFromDevice_Cuda(r);
  for (int i = 0; i < 4; i++) { CUDA_STORAGE_CHECK(rh[i] == SUN_RCONST(7.0)); }
  N_VDestroy(r);
  N_VDestroy(serial);
  SUNMemoryHelper_Destroy(helper);
  SUNContext_GetLastError(sunctx);
  SUNContext_PopErrHandler(sunctx);
  if (!fails) { printf("PASSED test -- CUDA storage APIs\n"); }
#undef CUDA_STORAGE_CHECK
  return fails;
}

/* ----------------------------------------------------------------------
 * Implementation specific utility functions for vector tests
 * --------------------------------------------------------------------*/
int check_ans(sunrealtype ans, N_Vector X, sunindextype length)
{
  int failure = 0;
  sunindextype i;
  sunrealtype* Xdata;

  N_VCopyFromDevice_Cuda(X);
  Xdata = N_VGetArrayPointer(X);

  /* check vector data */
  for (i = 0; i < length; i++)
  {
    if (failure += SUNRCompare(Xdata[i], ans))
    {
      printf("check_ans fail: Xdata[%ld] = %f, expected Xdata[%ld] = %f\n",
             (long int)i, Xdata[i], (long int)i, ans);
    }
  }

  return (failure > ZERO) ? (1) : (0);
}

sunbooleantype has_data(N_Vector X)
{
  /* check if vector data is non-null */
  if ((N_VGetArrayPointer(X) == NULL) && (N_VGetDeviceArrayPointer(X) == NULL))
  {
    return SUNFALSE;
  }
  return SUNTRUE;
}

void set_element(N_Vector X, sunindextype i, sunrealtype val)
{
  /* set i-th element of data array */
  set_element_range(X, i, i, val);
}

void set_element_range(N_Vector X, sunindextype is, sunindextype ie,
                       sunrealtype val)
{
  sunindextype i;
  sunrealtype* xd;

  /* set elements [is,ie] of the data array */
  N_VCopyFromDevice_Cuda(X);
  xd = N_VGetArrayPointer(X);
  for (i = is; i <= ie; i++) { xd[i] = val; }
  N_VCopyToDevice_Cuda(X);
}

sunrealtype get_element(N_Vector X, sunindextype i)
{
  /* get i-th element of data array */
  N_VCopyFromDevice_Cuda(X);
  return (N_VGetArrayPointer(X))[i];
}

double max_time(N_Vector X, double time)
{
  /* not running in parallel, just return input time */
  return (time);
}

void sync_device(N_Vector x)
{
  /* sync with GPU */
  cudaDeviceSynchronize();
  return;
}
