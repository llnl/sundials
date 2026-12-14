// SUNDIALS Copyright Start
// Copyright (c) 2025-2026, Lawrence Livermore National Security,
// University of Maryland Baltimore County, and the SUNDIALS contributors.
// See the top-level LICENSE and NOTICE files for details.
// SPDX-License-Identifier: BSD-3-Clause
// SUNDIALS Copyright End

#if defined(SUNDIALS_PROBE_HALF)
#include <cuda_fp16.h>
using ProbeType = __half;
#define SUNDIALS_PROBE_MIN_ARCH 530
#else
#include <cuda_bf16.h>
using ProbeType = __nv_bfloat16;
#define SUNDIALS_PROBE_MIN_ARCH 800
#endif

// The intrinsics may be emulated on older architectures or available on the
// host. Require native arithmetic in every device compilation pass.
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ < SUNDIALS_PROBE_MIN_ARCH
#error Native arithmetic is not available on this architecture
#endif

static_assert(sizeof(ProbeType) == 2, "Expected a 16-bit type");

__global__ void arith(ProbeType* out, ProbeType x, ProbeType y)
{
  *out = __hadd(__hmul(x, y), x);
}
