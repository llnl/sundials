# SUNDIALS Copyright Start
# Copyright (c) 2025-2026, Lawrence Livermore National Security,
# University of Maryland Baltimore County, and the SUNDIALS contributors.
# All rights reserved.
#
# See the top-level LICENSE and NOTICE files for details.
#
# SPDX-License-Identifier: BSD-3-Clause
# SUNDIALS Copyright End

add_executable(arkstep_benchmark arkstep_benchmark.c)
target_link_libraries(arkstep_benchmark PRIVATE sundials_arkode
                                                sundials_nvecserial)

if(BUILD_TESTING)
  add_test(NAME arkstep_benchmark_smoke COMMAND arkstep_benchmark 32 8 2)
endif()
