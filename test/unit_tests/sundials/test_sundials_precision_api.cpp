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

#include <type_traits>

#include <sundials/sundials_matrix.h>
#include <sundials/sundials_nvector.h>

static_assert(
  std::is_same_v<decltype(&N_VGetPrecision), SUNPrecision (*)(N_Vector)>);
static_assert(std::is_same_v<decltype(&N_VCloneWithPrecision),
                             N_Vector (*)(N_Vector, SUNPrecision)>);
static_assert(
  std::is_same_v<decltype(&N_VConvert), SUNErrCode (*)(N_Vector, N_Vector)>);
static_assert(std::is_same_v<decltype(&N_VGetArrayPointerRaw), void* (*)(N_Vector)>);
static_assert(
  std::is_same_v<decltype(&N_VGetDeviceArrayPointerRaw), void* (*)(N_Vector)>);
static_assert(std::is_same_v<decltype(&N_VSetArrayPointerRaw),
                             SUNErrCode (*)(void*, N_Vector)>);
static_assert(std::is_same_v<decltype(&N_VSetDeviceArrayPointerRaw),
                             SUNErrCode (*)(void*, N_Vector)>);
static_assert(
  std::is_same_v<decltype(&SUNMatGetPrecision), SUNPrecision (*)(SUNMatrix)>);
static_assert(std::is_same_v<decltype(&SUNMatCloneWithPrecision),
                             SUNMatrix (*)(SUNMatrix, SUNPrecision)>);
static_assert(
  std::is_same_v<decltype(&SUNMatConvert), SUNErrCode (*)(SUNMatrix, SUNMatrix)>);
static_assert(std::is_same_v<decltype(&SUNMatGetDataRaw), void* (*)(SUNMatrix)>);

extern "C" int check_precision_api_cpp(N_Vector v, void* host, void* device)
{
  suncomplexdouble* host_data   = N_VGetArrayPointerComplexDouble(v);
  suncomplexdouble* device_data = N_VGetDeviceArrayPointerComplexDouble(v);
  return N_VGetPrecision(v) != SUN_PRECISION_COMPLEX_DOUBLE ||
         host_data != host || device_data != device;
}
