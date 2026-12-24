/* -----------------------------------------------------------------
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
 * -----------------------------------------------------------------*/

#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sundials/sundials_math.h>

#if defined(NVECTOR_BATCHED_CUDA)
#include <nvector/nvector_cuda.h>
#else
#include <nvector/nvector_serial.h>
#if defined(NVECTOR_BATCHED_MPI)
#include <nvector/nvector_mpiplusx.h>
#elif defined(_WIN32)
#include <windows.h>
#else
#include <time.h>
#endif
#endif

enum Operation
{
  LINEAR_SUM,
  SCALE,
  DOT_PROD_MULTI
};

static uintmax_t positive_integer(const char* arg)
{
  char* end;
  if (*arg < '0' || *arg > '9') { return 0; }
  errno           = 0;
  uintmax_t value = strtoumax(arg, &end, 10);
  return (errno == 0 && *end == '\0') ? value : 0;
}

static SUNErrCode run_batch(enum Operation op, uintmax_t calls, N_Vector x,
                            N_Vector* y, N_Vector z, sunscalartype* dots)
{
  switch (op)
  {
  case LINEAR_SUM:
    for (uintmax_t i = 0; i < calls; i++)
    {
      N_VLinearSum(SUN_RCONST(2.0), x, SUN_RCONST(3.0), y[0], z);
    }
    break;
  case SCALE:
    for (uintmax_t i = 0; i < calls; i++) { N_VScale(SUN_RCONST(2.0), x, z); }
    break;
  case DOT_PROD_MULTI:
    for (uintmax_t i = 0; i < calls; i++)
    {
      SUNErrCode err = N_VDotProdMulti(2, x, y, dots);
      if (err != SUN_SUCCESS) { return err; }
    }
    break;
  }
  return SUN_SUCCESS;
}

#if defined(NVECTOR_BATCHED_CUDA)
static int cuda_ok(cudaError_t err, const char* call)
{
  if (err == cudaSuccess) { return 1; }
  fprintf(stderr, "%s: %s\n", call, cudaGetErrorString(err));
  return 0;
}

#define CUDA_OK(call) cuda_ok((call), #call)
#else
static double wall_time(void)
{
#if defined(NVECTOR_BATCHED_MPI)
  return MPI_Wtime();
#elif defined(_WIN32)
  LARGE_INTEGER counter, frequency;
  if (!QueryPerformanceFrequency(&frequency) ||
      !QueryPerformanceCounter(&counter))
  {
    return -1.0;
  }
  return (double)counter.QuadPart / (double)frequency.QuadPart;
#else
  struct timespec now;
  if (clock_gettime(CLOCK_MONOTONIC, &now) != 0) { return -1.0; }
  return (double)now.tv_sec + (double)now.tv_nsec * 1e-9;
#endif
}
#endif

int main(int argc, char** argv)
{
  enum Operation op;
  uintmax_t length, calls;
  int rank = 0, ranks = 1;
#if defined(SUNDIALS_INT32_T)
  const uintmax_t index_max = INT32_MAX;
#else
  const uintmax_t index_max = INT64_MAX;
#endif
  SUNComm comm   = SUN_COMM_NULL;
  SUNContext ctx = NULL;
  N_Vector x     = NULL;
  N_Vector y[2]  = {NULL, NULL};
  N_Vector z     = NULL;
  sunscalartype dots[2];
  sunscalartype xval = SUN_RCONST(2.0), check;
  sunscalartype* zdata;
  double seconds;
  SUNErrCode batch_status;
  int status = EXIT_FAILURE;
#if defined(NVECTOR_BATCHED_CUDA)
  cudaStream_t stream = NULL;
  cudaEvent_t start = NULL, stop = NULL;
  float milliseconds;
#else
  double start, stop;
#endif
#if defined(NVECTOR_BATCHED_MPI)
  N_Vector local = NULL;
  double slowest;
  if (MPI_Init(&argc, &argv) != MPI_SUCCESS) { return EXIT_FAILURE; }
  comm = MPI_COMM_WORLD;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &ranks);
#endif

  if (argc != 4) { goto usage; }
  length = positive_integer(argv[1]);
  calls  = positive_integer(argv[2]);
  if (length == 0 || length > index_max / (uintmax_t)ranks ||
      length > SIZE_MAX / sizeof(sunscalartype) || calls == 0)
  {
    goto usage;
  }
  if (strcmp(argv[3], "linear_sum") == 0) { op = LINEAR_SUM; }
  else if (strcmp(argv[3], "scale") == 0) { op = SCALE; }
  else if (strcmp(argv[3], "dot_prod_multi") == 0) { op = DOT_PROD_MULTI; }
  else { goto usage; }

  if (SUNContext_Create(comm, &ctx) != SUN_SUCCESS) { goto failure; }
#if defined(NVECTOR_BATCHED_CUDA)
  if (!CUDA_OK(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking)) ||
      !CUDA_OK(cudaEventCreate(&start)) || !CUDA_OK(cudaEventCreate(&stop)))
  {
    goto failure;
  }
  x = N_VNew_Cuda((sunindextype)length, ctx);
  if (!x) { goto failure; }
  {
    /* Clones inherit both policies, so every kernel uses this stream. */
    SUNCudaThreadDirectExecPolicy stream_policy(256, stream);
    SUNCudaBlockReduceAtomicExecPolicy reduce_policy(256, 0, stream);
    if (N_VSetKernelExecPolicy_Cuda(x, &stream_policy, &reduce_policy) !=
          SUN_SUCCESS ||
        N_VEnableDotProdMulti_Cuda(x, SUNTRUE) != SUN_SUCCESS)
    {
      goto failure;
    }
  }
#elif defined(NVECTOR_BATCHED_MPI)
  local = N_VNew_Serial((sunindextype)length, ctx);
  if (!local) { goto failure; }
  x = N_VMake_MPIPlusX(comm, local, ctx);
  if (!x || N_VEnableFusedOps_MPIPlusX(x, SUNTRUE) != SUN_SUCCESS)
  {
    goto failure;
  }
#else
  x = N_VNew_Serial((sunindextype)length, ctx);
  if (!x || N_VEnableDotProdMulti_Serial(x, SUNTRUE) != SUN_SUCCESS)
  {
    goto failure;
  }
#endif

#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
  xval += SUN_I;
#endif
  N_VConst(xval, x);
  if (op != SCALE)
  {
    y[0] = N_VClone(x);
    if (!y[0]) { goto failure; }
    N_VConst(SUN_RCONST(3.0), y[0]);
  }
  if (op == DOT_PROD_MULTI)
  {
    y[1] = N_VClone(x);
    if (!y[1]) { goto failure; }
    N_VConst(SUN_RCONST(4.0), y[1]);
  }
  else
  {
    z = N_VClone(x);
    if (!z) { goto failure; }
  }
  if (SUNContext_GetLastError(ctx) != SUN_SUCCESS ||
      run_batch(op, 5, x, y, z, dots) != SUN_SUCCESS ||
      SUNContext_GetLastError(ctx) != SUN_SUCCESS)
  {
    goto failure;
  }

#if defined(NVECTOR_BATCHED_CUDA)
  if (!CUDA_OK(cudaStreamSynchronize(stream)) || !CUDA_OK(cudaGetLastError()) ||
      !CUDA_OK(cudaEventRecord(start, stream)))
  {
    goto failure;
  }
#else
#if defined(NVECTOR_BATCHED_MPI)
  if (MPI_Barrier(comm) != MPI_SUCCESS) { goto failure; }
#endif
  start = wall_time();
#endif

  batch_status = run_batch(op, calls, x, y, z, dots);

#if defined(NVECTOR_BATCHED_CUDA)
  if (!CUDA_OK(cudaEventRecord(stop, stream)) ||
      !CUDA_OK(cudaEventSynchronize(stop)) || !CUDA_OK(cudaGetLastError()) ||
      !CUDA_OK(cudaEventElapsedTime(&milliseconds, start, stop)))
  {
    goto failure;
  }
  seconds = (double)milliseconds * 1e-3;
#else
  stop = wall_time();
  if (start < 0.0 || stop < start) { goto failure; }
  seconds = stop - start;
#endif
  if (batch_status != SUN_SUCCESS || SUNContext_GetLastError(ctx) != SUN_SUCCESS)
  {
    goto failure;
  }
#if defined(NVECTOR_BATCHED_MPI)
  if (MPI_Reduce(&seconds, &slowest, 1, MPI_DOUBLE, MPI_MAX, 0, comm) !=
      MPI_SUCCESS)
  {
    goto failure;
  }
  if (rank == 0) { seconds = slowest; }
#endif

  if (op == DOT_PROD_MULTI) { check = dots[0] + dots[1]; }
  else
  {
#if defined(NVECTOR_BATCHED_CUDA)
    zdata = N_VGetDeviceArrayPointer_Cuda(z);
    if (!zdata ||
        !CUDA_OK(cudaMemcpyAsync(&check, zdata, sizeof(check),
                                 cudaMemcpyDeviceToHost, stream)) ||
        !CUDA_OK(cudaStreamSynchronize(stream)))
    {
      goto failure;
    }
#else
    zdata = N_VGetArrayPointer(z);
    if (!zdata) { goto failure; }
    check = zdata[0];
#endif
  }
  if (!isfinite(SUN_REAL(check)) || !isfinite(seconds) ||
      (rank == 0 && seconds <= 0.0))
  {
    goto failure;
  }
  status = EXIT_SUCCESS;
  goto cleanup;

usage:
  if (rank == 0)
  {
    fprintf(stderr, "Usage: %s <length> <batch-calls> {linear_sum|scale|dot_prod_multi}\n",
            argv[0]);
  }
  goto cleanup;

failure:
  fprintf(stderr, "%s: benchmark failed on rank %d\n", argv[0], rank);
#if defined(NVECTOR_BATCHED_MPI)
  /* A peer may be inside an operation's collective. */
  MPI_Abort(comm, EXIT_FAILURE);
#elif defined(NVECTOR_BATCHED_CUDA)
  if (stream) { CUDA_OK(cudaStreamSynchronize(stream)); }
#endif

cleanup:
  N_VDestroy(z);
  N_VDestroy(y[1]);
  N_VDestroy(y[0]);
  N_VDestroy(x);
#if defined(NVECTOR_BATCHED_MPI)
  N_VDestroy(local);
#endif
  if (ctx) { SUNContext_Free(&ctx); }
#if defined(NVECTOR_BATCHED_CUDA)
  if (stop && !CUDA_OK(cudaEventDestroy(stop))) { status = EXIT_FAILURE; }
  if (start && !CUDA_OK(cudaEventDestroy(start))) { status = EXIT_FAILURE; }
  if (stream && !CUDA_OK(cudaStreamDestroy(stream))) { status = EXIT_FAILURE; }
#elif defined(NVECTOR_BATCHED_MPI)
  if (MPI_Finalize() != MPI_SUCCESS) { status = EXIT_FAILURE; }
#endif
  if (status == EXIT_SUCCESS && rank == 0)
  {
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    printf("seconds=%.17g check=%.21Lg%+.21Lgi\n", seconds / (double)calls,
           (long double)SUN_REAL(check), (long double)SUN_IMAG(check));
#else
    printf("seconds=%.17g check=%.21Lg\n", seconds / (double)calls,
           (long double)SUN_REAL(check));
#endif
  }
  return status;
}
