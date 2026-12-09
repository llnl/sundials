# ---------------------------------------------------------------
# Programmer(s): Cody J. Balos @ LLNL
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
# CMakeLists.txt file for the hip NVECTOR library
# ---------------------------------------------------------------

install(CODE "MESSAGE(\"\nInstall NVECTOR_HIP\n\")")

set(nvechip_SOURCES nvector_hip.hip.cpp)
if(SUNDIALS_ENABLE_THRUST_REDUCTIONS)
  list(APPEND nvechip_SOURCES
       ${SUNDIALS_SOURCE_DIR}/src/nvector/sundials_thrust_reductions.cpp)
endif()

# Create the library
sundials_add_library(
  sundials_nvechip
  SOURCES ${nvechip_SOURCES}
  HEADERS ${SUNDIALS_SOURCE_DIR}/include/nvector/nvector_hip.h
          ${SUNDIALS_SOURCE_DIR}/include/nvector/nvector_hip_deprecated.h
  INCLUDE_SUBDIR nvector
  LINK_LIBRARIES PUBLIC sundials_core
  OBJECT_LIBRARIES sundials_sunmemhip_obj
  LINK_LIBRARIES PUBLIC hip::device
  OUTPUT_NAME sundials_nvechip
  VERSION ${nveclib_VERSION}
  SOVERSION ${nveclib_SOVERSION})

message(STATUS "Added NVECTOR_HIP module")
