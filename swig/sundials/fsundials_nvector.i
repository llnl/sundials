// ---------------------------------------------------------------
// Programmer: Cody J. Balos @ LLNL
// ---------------------------------------------------------------
// SUNDIALS Copyright Start
// Copyright (c) 2025-2026, Lawrence Livermore National Security,
// University of Maryland Baltimore County, and the SUNDIALS contributors.
// Copyright (c) 2013-2025, Lawrence Livermore National Security
// and Southern Methodist University.
// Copyright (c) 2002-2013, Lawrence Livermore National Security.
// All rights reserved.
//
// See the top-level LICENSE and NOTICE files for details.
//
// SPDX-License-Identifier: BSD-3-Clause
// SUNDIALS Copyright End
// ---------------------------------------------------------------
// Swig interface file
// ---------------------------------------------------------------


// insert the include into the swig wrapper
%{
#include "sundials/sundials_nvector.h"
%}

// Ignore functions with arrays of vector arrays since they are not supported
%ignore N_VScaleAddMultiVectorArray;
%ignore N_VLinearCombinationVectorArray;

// Ignore GetArrayPointer functions because we manually insert them
%ignore N_VGetArrayPointer;
%ignore N_VGetDeviceArrayPointer;

// Keep the ops layout, but defer the storage precision API in Fortran.
%ignore N_VGetPrecision;
%ignore N_VCloneWithPrecision;
%ignore N_VConvert;
%ignore N_VGetArrayPointerRaw;
%ignore N_VGetDeviceArrayPointerRaw;
%ignore N_VSetArrayPointerRaw;
%ignore N_VSetDeviceArrayPointerRaw;
%ignore N_VGetArrayPointerSingle;
%ignore N_VGetArrayPointerDouble;
%ignore N_VGetArrayPointerComplexSingle;
%ignore N_VGetArrayPointerComplexDouble;
%ignore N_VGetDeviceArrayPointerSingle;
%ignore N_VGetDeviceArrayPointerDouble;
%ignore N_VGetDeviceArrayPointerComplexSingle;
%ignore N_VGetDeviceArrayPointerComplexDouble;

// Keep the ops layout, but defer the complex coefficient API in Fortran.
%ignore N_VLinearSumComplex;
%ignore N_VScaleComplex;
%ignore N_VConstComplex;
%ignore N_VAddConstComplex;
%ignore N_VDotProdComplex;
%ignore N_VDotProdLocalComplex;
%ignore N_VDotProdMultiComplex;
%ignore N_VDotProdMultiLocalComplex;
%ignore N_VDotProdMultiAllReduceComplex;
%ignore N_VLinearCombinationComplex;
%ignore N_VScaleAddMultiComplex;
%ignore N_VLinearSumVectorArrayComplex;
%ignore N_VScaleVectorArrayComplex;
%ignore N_VConstVectorArrayComplex;
%ignore N_VScaleAddMultiVectorArrayComplex;
%ignore N_VLinearCombinationVectorArrayComplex;

// Process and wrap functions in the following files
%include "sundials/sundials_nvector.h"

%insert("wrapper") %{
SWIGEXPORT sunscalartype * _wrap_FN_VGetArrayPointer(N_Vector farg1) {
  sunscalartype * fresult ;
  N_Vector arg1 = (N_Vector) 0 ;
  sunscalartype *result = 0 ;
  arg1 = (N_Vector)(farg1);
  result = (sunscalartype *)N_VGetArrayPointer(arg1);
  fresult = result;
  return fresult;
}


SWIGEXPORT sunscalartype * _wrap_FN_VGetDeviceArrayPointer(N_Vector farg1) {
  sunscalartype * fresult ;
  N_Vector arg1 = (N_Vector) 0 ;
  sunscalartype *result = 0 ;
  arg1 = (N_Vector)(farg1);
  result = (sunscalartype *)N_VGetDeviceArrayPointer(arg1);
  fresult = result;
  return fresult;
}
%}

%insert("fdecl") %{
 public :: FN_VGetArrayPointer
 public :: FN_VGetDeviceArrayPointer
%}

%insert("finterfaces") %{
function swigc_FN_VGetArrayPointer(farg1) &
bind(C, name="_wrap_FN_VGetArrayPointer") &
result(fresult)
use, intrinsic :: ISO_C_BINDING
type(C_PTR), value :: farg1
type(C_PTR) :: fresult
end function

function swigc_FN_VGetDeviceArrayPointer(farg1) &
bind(C, name="_wrap_FN_VGetDeviceArrayPointer") &
result(fresult)
use, intrinsic :: ISO_C_BINDING
type(C_PTR), value :: farg1
type(C_PTR) :: fresult
end function
%}

%insert("fsubprograms") %{
function FN_VGetArrayPointer(v) &
result(swig_result)
use, intrinsic :: ISO_C_BINDING
#ifdef SUNDIALS_SCALAR_TYPE_COMPLEX
complex(C_DOUBLE_COMPLEX), dimension(:), pointer :: swig_result
#else
real(C_DOUBLE), dimension(:), pointer :: swig_result
#endif
type(N_Vector), target, intent(inout) :: v
type(C_PTR) :: fresult
type(C_PTR) :: farg1

farg1 = c_loc(v)
fresult = swigc_FN_VGetArrayPointer(farg1)
call c_f_pointer(fresult, swig_result, [FN_VGetLocalLength(v)])
end function

function FN_VGetDeviceArrayPointer(v) &
result(swig_result)
use, intrinsic :: ISO_C_BINDING
#ifdef SUNDIALS_SCALAR_TYPE_COMPLEX
complex(C_DOUBLE_COMPLEX), dimension(:), pointer :: swig_result
#else
real(C_DOUBLE), dimension(:), pointer :: swig_result
#endif
type(N_Vector), target, intent(inout) :: v
type(C_PTR) :: fresult
type(C_PTR) :: farg1

farg1 = c_loc(v)
fresult = swigc_FN_VGetDeviceArrayPointer(farg1)
call c_f_pointer(fresult, swig_result, [FN_VGetLocalLength(v)])
end function
%}
