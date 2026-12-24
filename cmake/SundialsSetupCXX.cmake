# ---------------------------------------------------------------
# Programmer(s): Daniel R. Reynolds @ UMBC
#                Cody J. Balos @ LLNL
# ---------------------------------------------------------------
# SUNDIALS Copyright Start
# Copyright (c) 2025-2026, Lawrence Livermore National Security,
# University of Maryland Baltimore County, and the SUNDIALS contributors.
# Copyright (c) 2013-2025, Lawrence Livermore National Security
# and Southern Methodist University.
# Copyright (c) 2002-2013, Lawrence Livermore National Security.
# All rights reserved.
#
# See the top-level LICENSE and NOTICE files for details.
#
# SPDX-License-Identifier: BSD-3-Clause
# SUNDIALS Copyright End
# ---------------------------------------------------------------
# C++-related tests for SUNDIALS CMake-based configuration.
# ---------------------------------------------------------------

set(CXX_FOUND TRUE)

# ---------------------------------------------------------------
# Option to specify the C++ standard SUNDIALS will use. Defined here so it is
# set in the same configuration pass as the C++ compiler and related options.
# ---------------------------------------------------------------

# SUNDIALS was added by a parent project (add_subdirectory). In this mode
# SUNDIALS neither sets nor checks CMAKE_CXX_STANDARD_REQUIRED and
# CMAKE_CXX_EXTENSIONS; the per-target cxx_std_20 compile feature enforces the
# minimum standard instead.
set(_sundials_parent_mode FALSE)
if(NOT CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
  set(_sundials_parent_mode TRUE)
endif()

# Do not allow decaying to previous standards -- generates error if the standard
# is not supported
if(NOT _sundials_parent_mode)
  sundials_option(CMAKE_CXX_STANDARD_REQUIRED BOOL
                  "Require C++ standard version" ON)
  if(NOT CMAKE_CXX_STANDARD_REQUIRED)
    message(FATAL_ERROR "CMAKE_CXX_STANDARD_REQUIRED must be ON")
  endif()
endif()

# C++20 is the minimum. Any newer standard is accepted, so the option has no
# fixed list. Standard 98 predates 11, so it counts as older than 20.
macro(_sundials_cxx_standard_below_minimum _value _result)
  if("${_value}" STREQUAL "98" OR "${_value}" LESS 20)
    set(${_result} TRUE)
  else()
    set(${_result} FALSE)
  endif()
endmacro()

set(DOCSTR "The C++ standard to use (20 or newer)")
set(_sundials_parent_cxx_below_minimum FALSE)
if(DEFINED CMAKE_CXX_STANDARD AND _sundials_parent_mode)
  _sundials_cxx_standard_below_minimum("${CMAKE_CXX_STANDARD}"
                                       _sundials_parent_cxx_below_minimum)
endif()
if(_sundials_parent_cxx_below_minimum)
  # A parent project chose an older standard. Leave its variable and cache
  # alone; SUNDIALS targets request at least C++20 through cxx_std_20 instead.
  message(WARNING "CMAKE_CXX_STANDARD=${CMAKE_CXX_STANDARD} set by the parent "
                  "project; SUNDIALS C++ sources are compiled as at least "
                  "C++20.")
  set(_SUNDIALS_CXX_STANDARD 20)
else()
  sundials_option(CMAKE_CXX_STANDARD STRING "${DOCSTR}" "20")
  if(NOT CMAKE_CXX_STANDARD MATCHES "^[0-9]+$")
    message(FATAL_ERROR "CMAKE_CXX_STANDARD must be a number, 20 or newer")
  endif()
  _sundials_cxx_standard_below_minimum("${CMAKE_CXX_STANDARD}"
                                       _sundials_cxx_below_minimum)
  if(_sundials_cxx_below_minimum)
    message(FATAL_ERROR "CMAKE_CXX_STANDARD=${CMAKE_CXX_STANDARD} is not "
                        "supported; SUNDIALS requires C++20 or newer. Set "
                        "-DCMAKE_CXX_STANDARD=20 (or newer), or remove the "
                        "cached value.")
  endif()
  set(_SUNDIALS_CXX_STANDARD ${CMAKE_CXX_STANDARD})
endif()
message(STATUS "CXX standard set to ${_SUNDIALS_CXX_STANDARD}")

set(DOCSTR "Enable C++ compiler specific extensions")
if(NOT _sundials_parent_mode)
  sundials_option(CMAKE_CXX_EXTENSIONS BOOL "${DOCSTR}" ON)
endif()
if(DEFINED CMAKE_CXX_EXTENSIONS)
  message(STATUS "C++ extensions set to ${CMAKE_CXX_EXTENSIONS}")
else()
  message(STATUS "C++ extensions not set (parent project, CMake default)")
endif()

# Check support even when no optional C++ targets are enabled.
# try_compile uses CMAKE_CXX_STANDARD, so check with the standard SUNDIALS
# targets use, then restore the parent's value. Like CMake's cxx_std_20, accept
# any value above 201703L, so compilers with partial C++20 support (for example
# GCC 10, which reports 201709L) pass.
include(CheckCXXSourceCompiles)
set(_sundials_saved_cxx_standard "${CMAKE_CXX_STANDARD}")
if(NOT CMAKE_CXX_STANDARD STREQUAL _SUNDIALS_CXX_STANDARD)
  set(CMAKE_CXX_STANDARD ${_SUNDIALS_CXX_STANDARD})
endif()
check_cxx_source_compiles(
  "#if __cplusplus <= 201703L && (!defined(_MSVC_LANG) || _MSVC_LANG <= 201703L)
   #error C++20 (full or partial support) or newer is required
   #endif
   int main() { return 0; }"
  SUNDIALS_CXX20_SUPPORTED)
if(NOT _sundials_saved_cxx_standard STREQUAL _SUNDIALS_CXX_STANDARD)
  set(CMAKE_CXX_STANDARD "${_sundials_saved_cxx_standard}")
endif()
if(NOT SUNDIALS_CXX20_SUPPORTED)
  message(FATAL_ERROR "SUNDIALS requires a compiler supporting C++20 or newer "
                      "(__cplusplus > 201703L; partial C++20 support, such as "
                      "GCC 10, is accepted)")
endif()

# Thrust (rocThrust/rocPRIM) requires at least the SUNDIALS minimum, C++20
if(SUNDIALS_ENABLE_THRUST_REDUCTIONS AND (_SUNDIALS_CXX_STANDARD LESS "20"))
  message(FATAL_ERROR "CMAKE_CXX_STANDARD must be >= 20 because "
                      "SUNDIALS_ENABLE_THRUST_REDUCTIONS=ON")
endif()
