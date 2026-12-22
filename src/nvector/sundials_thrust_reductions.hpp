/*
 * -----------------------------------------------------------------
 * Programmer(s): Paul Mullowney @ AMD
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
 * Thrust implementations of N_Vector reduction operations that are
 * shared by the GPU N_Vector implementations. The Thrust device
 * system (rocThrust for HIP or Thrust for CUDA) is selected by the
 * THRUST_DEVICE_SYSTEM macro of the Thrust installation in use.
 * -----------------------------------------------------------------
 */

#ifndef SUNDIALS_SUNDIALS_THRUST_REDUCTIONS_HPP
#define SUNDIALS_SUNDIALS_THRUST_REDUCTIONS_HPP

#include <sundials/sundials_types.h>
#include <thrust/execution_policy.h>

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
#include <cuda_runtime.h>
#elif THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_HIP
#include <hip/hip_runtime.h>
#else
#error "Thrust reductions require the CUDA or HIP Thrust device system"
#endif

namespace sundials {
namespace thrust_reductions {

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
using stream_type = cudaStream_t;
#else
using stream_type = hipStream_t;
#endif

/* Each function operates on device arrays of length n > 0, executes on the
 * given stream, and returns the result on the host. */

/* Returns sum_i x[i] * y[i] */
sunrealtype DotProd(const sunrealtype* x, const sunrealtype* y, sunindextype n,
                    stream_type stream);

/* Returns max_i |x[i]| */
sunrealtype MaxNorm(const sunrealtype* x, sunindextype n, stream_type stream);

/* Returns sum_i (x[i] * w[i])^2 */
sunrealtype WSqrSum(const sunrealtype* x, const sunrealtype* w, sunindextype n,
                    stream_type stream);

/* Returns min_i x[i] */
sunrealtype Min(const sunrealtype* x, sunindextype n, stream_type stream);

} // namespace thrust_reductions
} // namespace sundials

#endif
