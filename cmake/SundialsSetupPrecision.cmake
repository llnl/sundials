# SUNDIALS Copyright Start
# Copyright (c) 2025-2026, Lawrence Livermore National Security,
# University of Maryland Baltimore County, and the SUNDIALS contributors.
# See the top-level LICENSE and NOTICE files for details.
# SPDX-License-Identifier: BSD-3-Clause
# SUNDIALS Copyright End

include(CheckCXXSourceCompiles)

function(sundials_check_low_precision)
  # Test whether the compiler accepts the arithmetic without linking or
  # running a program on the target machine.
  set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
  # A single CUDA compile targets all configured architectures, including
  # virtual architectures. Do not reuse a result after the targets change.
  list(APPEND CMAKE_TRY_COMPILE_PLATFORM_VARIABLES CMAKE_CUDA_ARCHITECTURES)
  foreach(_format IN ITEMS HALF BFLOAT16)
    if(_format STREQUAL "HALF")
      set(_type _Float16)
    else()
      set(_type __bf16)
    endif()
    check_cxx_source_compiles(
      "static_assert(sizeof(${_type}) == 2);
       ${_type} arith(${_type} x, ${_type} y) { return x * y + x; }"
      SUNDIALS_HOST_HAVE_NATIVE_${_format})

    if(SUNDIALS_ENABLE_CUDA)
      set(_result SUNDIALS_CUDA_HAVE_NATIVE_${_format})
      message(CHECK_START "Checking CUDA native ${_format} arithmetic")
      try_compile(
        ${_result} "${CMAKE_CURRENT_BINARY_DIR}"
        "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/probes/SundialsCudaLowPrecision.cu"
        COMPILE_DEFINITIONS "-DSUNDIALS_PROBE_${_format}")
      if(${_result})
        message(CHECK_PASS "available")
      else()
        message(CHECK_FAIL "unavailable on one or more targets")
      endif()
      set(${_result} "${${_result}}" PARENT_SCOPE)
      unset(${_result} CACHE)
    else()
      set(SUNDIALS_CUDA_HAVE_NATIVE_${_format} FALSE PARENT_SCOPE)
    endif()
  endforeach()
endfunction()

sundials_check_low_precision()

set(SUNDIALS_CONFIGH_PRECISIONS "")
foreach(_backend IN LISTS _SUNDIALS_PRECISION_BACKENDS)
  foreach(_format IN LISTS SUNDIALS_${_backend}_REQUESTED_PRECISIONS)
    string(APPEND SUNDIALS_CONFIGH_PRECISIONS
           "#define SUNDIALS_${_backend}_REQUEST_PRECISION_${_format} 1\n")
  endforeach()

  # In complex builds the legacy CUDA vector is disabled.
  if(_backend STREQUAL "CUDA" AND NOT SUNDIALS_ENABLE_NVECTOR_CUDA)
    continue()
  endif()

  set(_compiled "${_SUNDIALS_WORKING_FORMAT}")
  if(_backend STREQUAL "SERIAL")
    set(_serial_multi FALSE)
    foreach(_format IN LISTS SUNDIALS_SERIAL_REQUESTED_PRECISIONS)
      if(NOT _format STREQUAL _SUNDIALS_WORKING_FORMAT AND
         _format MATCHES "^(COMPLEX_)?(SINGLE|DOUBLE)$")
        list(APPEND _compiled "${_format}")
        set(_serial_multi TRUE)
      endif()
    endforeach()
    if(_serial_multi)
      string(APPEND SUNDIALS_CONFIGH_PRECISIONS
             "#define SUNDIALS_SERIAL_MULTI_FORMAT 1\n")
    endif()
  endif()
  foreach(_format IN LISTS _compiled)
    string(APPEND SUNDIALS_CONFIGH_PRECISIONS
           "#define SUNDIALS_${_backend}_HAVE_PRECISION_${_format} 1\n")
  endforeach()
endforeach()

set(SUNDIALS_CONFIGH_COMPUTE_PRECISIONS "")
foreach(_backend IN ITEMS HOST CUDA)
  if(_backend STREQUAL "CUDA" AND NOT SUNDIALS_ENABLE_CUDA)
    continue()
  endif()
  foreach(_format IN ITEMS HALF BFLOAT16)
    set(_compute SINGLE)
    if(SUNDIALS_${_backend}_HAVE_NATIVE_${_format}
       AND NOT SUNDIALS_TEST_FORCE_LOW_PRECISION_FALLBACK)
      set(_compute "${_format}")
    endif()
    string(APPEND SUNDIALS_CONFIGH_COMPUTE_PRECISIONS
           "#define SUNDIALS_${_backend}_COMPUTE_PRECISION_${_format} SUN_PRECISION_${_compute}\n")
  endforeach()
  string(APPEND SUNDIALS_CONFIGH_COMPUTE_PRECISIONS
         "#define SUNDIALS_${_backend}_COMPUTE_PRECISION_COMPLEX_HALF SUN_PRECISION_COMPLEX_SINGLE\n")
endforeach()
