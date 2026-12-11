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

message(STATUS "Added MPIPlusX NVECTOR benchmark")

sundials_add_nvector_benchmark(
  nvector_mpiplusx_benchmark
  SOURCES test_nvector_performance_mpiplusx.c
  SUNDIALS_TARGETS sundials_nvecserial sundials_nvecmpiplusx
  LINK_LIBRARIES MPI::MPI_CXX
  INSTALL_SUBDIR nvector/mpiplusx)

sundials_add_nvector_batched(mpiplusx ../test_nvector_batched.c
                             sundials_nvecserial sundials_nvecmpiplusx MPI::MPI_C)
target_compile_definitions(nvector_mpiplusx_batched PRIVATE NVECTOR_BATCHED_MPI)
