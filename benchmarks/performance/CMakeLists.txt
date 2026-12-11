# SUNDIALS Copyright Start
# Copyright (c) 2025-2026, Lawrence Livermore National Security,
# University of Maryland Baltimore County, and the SUNDIALS contributors.
# All rights reserved.
#
# See the top-level LICENSE and NOTICE files for details.
#
# SPDX-License-Identifier: BSD-3-Clause
# SUNDIALS Copyright End

# Standalone build of identical harnesses against either SUNDIALS installation.
cmake_minimum_required(VERSION 3.18)
project(SUNDIALSPerformance C)
set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)

find_package(SUNDIALS CONFIG REQUIRED COMPONENTS nvecserial)

add_executable(nvector_serial_batched ../nvector/test_nvector_batched.c)
target_link_libraries(nvector_serial_batched PRIVATE SUNDIALS::nvecserial)

if(TARGET SUNDIALS::nvecmpiplusx)
  add_executable(nvector_mpiplusx_batched ../nvector/test_nvector_batched.c)
  target_compile_definitions(nvector_mpiplusx_batched PRIVATE NVECTOR_BATCHED_MPI)
  target_link_libraries(nvector_mpiplusx_batched PRIVATE SUNDIALS::nvecserial
                                                        SUNDIALS::nvecmpiplusx
                                                        MPI::MPI_C)
endif()

if(TARGET SUNDIALS::nveccuda)
  enable_language(CUDA)
  add_executable(nvector_cuda_batched ../nvector/cuda/test_nvector_batched_cuda.cu)
  target_compile_definitions(nvector_cuda_batched PRIVATE NVECTOR_BATCHED_CUDA)
  target_link_libraries(nvector_cuda_batched PRIVATE SUNDIALS::nveccuda
                                                     CUDA::cudart)
endif()

if(TARGET SUNDIALS::arkode)
  add_executable(arkstep_benchmark ../arkstep/arkstep_benchmark.c)
  target_link_libraries(arkstep_benchmark PRIVATE SUNDIALS::arkode
                                                 SUNDIALS::nvecserial)
endif()
