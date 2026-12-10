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
 * shared by the GPU N_Vector implementations.
 * -----------------------------------------------------------------
 */

#include "sundials_thrust_reductions.hpp"

#include <limits>
#include <thrust/functional.h>
#include <thrust/inner_product.h>
#include <thrust/iterator/zip_iterator.h>
#include <thrust/reduce.h>
#include <thrust/transform_reduce.h>
#include <thrust/tuple.h>

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
#include <thrust/system/cuda/execution_policy.h>
#else
#include <thrust/system/hip/execution_policy.h>
#endif

#define ZERO SUN_RCONST(0.0)

namespace sundials {
namespace thrust_reductions {

namespace {

auto ExecOn(stream_type stream)
{
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
  return thrust::cuda::par.on(stream);
#else
  return thrust::hip::par.on(stream);
#endif
}

/* Maps x to |x| */
struct Abs
{
  __host__ __device__ sunrealtype operator()(const sunrealtype& x) const
  {
    return (x < ZERO ? -x : x);
  }
};

/* Maps a (x, w) pair to the weighted square (x * w)^2 */
struct WeightedSquare
{
  __host__ __device__ sunrealtype
  operator()(const thrust::tuple<sunrealtype, sunrealtype>& xw) const
  {
    const sunrealtype xiwi = thrust::get<0>(xw) * thrust::get<1>(xw);
    return xiwi * xiwi;
  }
};

} // namespace

sunrealtype DotProd(const sunrealtype* x, const sunrealtype* y, sunindextype n,
                    stream_type stream)
{
  return thrust::inner_product(ExecOn(stream), x, x + n, y, ZERO);
}

sunrealtype MaxNorm(const sunrealtype* x, sunindextype n, stream_type stream)
{
  return thrust::transform_reduce(ExecOn(stream), x, x + n, Abs(), ZERO,
                                  thrust::maximum<sunrealtype>());
}

sunrealtype WSqrSum(const sunrealtype* x, const sunrealtype* w, sunindextype n,
                    stream_type stream)
{
  const auto begin = thrust::make_zip_iterator(thrust::make_tuple(x, w));
  return thrust::transform_reduce(ExecOn(stream), begin, begin + n,
                                  WeightedSquare(), ZERO,
                                  thrust::plus<sunrealtype>());
}

sunrealtype Min(const sunrealtype* x, sunindextype n, stream_type stream)
{
  return thrust::reduce(ExecOn(stream), x, x + n,
                        std::numeric_limits<sunrealtype>::max(),
                        thrust::minimum<sunrealtype>());
}

} // namespace thrust_reductions
} // namespace sundials
