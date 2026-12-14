/* -----------------------------------------------------------------------------
 * Programmer(s): Cody J. Balos @ LLNL
 * -----------------------------------------------------------------------------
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
 * -----------------------------------------------------------------------------
 * C++ view of SUNDIALS NVector
 * ---------------------------------------------------------------------------*/

#ifndef SUNDIALS_SUNDIALS_NVECTOR_HPP
#define SUNDIALS_SUNDIALS_NVECTOR_HPP

#include <memory>
#include <utility>

#include <sundials/sundials_base.hpp>
#include <sundials/sundials_classview.hpp>
#include <sundials/sundials_nvector.h>
#include "sundials/priv/sundials_context_impl.h"

namespace sundials {
namespace impl {
using BaseNVector = BaseObject<N_Vector_, N_Vector_Ops_>;
} // namespace impl

// The typed C getters require an exact storage precision match.
template<class T>
T* GetArrayPointer(N_Vector) = delete;

template<>
inline float* GetArrayPointer<float>(N_Vector v)
{
  return N_VGetArrayPointerSingle(v);
}

template<>
inline double* GetArrayPointer<double>(N_Vector v)
{
  return N_VGetArrayPointerDouble(v);
}

template<>
inline suncomplexfloat* GetArrayPointer<suncomplexfloat>(N_Vector v)
{
  return N_VGetArrayPointerComplexSingle(v);
}

template<>
inline suncomplexdouble* GetArrayPointer<suncomplexdouble>(N_Vector v)
{
  return N_VGetArrayPointerComplexDouble(v);
}

template<class T>
T* GetDeviceArrayPointer(N_Vector) = delete;

template<>
inline float* GetDeviceArrayPointer<float>(N_Vector v)
{
  return N_VGetDeviceArrayPointerSingle(v);
}

template<>
inline double* GetDeviceArrayPointer<double>(N_Vector v)
{
  return N_VGetDeviceArrayPointerDouble(v);
}

template<>
inline suncomplexfloat* GetDeviceArrayPointer<suncomplexfloat>(N_Vector v)
{
  return N_VGetDeviceArrayPointerComplexSingle(v);
}

template<>
inline suncomplexdouble* GetDeviceArrayPointer<suncomplexdouble>(N_Vector v)
{
  return N_VGetDeviceArrayPointerComplexDouble(v);
}

namespace experimental {

struct N_VectorDeleter
{
  void operator()(N_Vector v) { N_VDestroy(v); }
};

using N_VectorView = ClassView<N_Vector, N_VectorDeleter>;
} // namespace experimental
} // namespace sundials

#endif
