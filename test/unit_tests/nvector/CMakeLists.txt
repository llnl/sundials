# ---------------------------------------------------------------
# Programmer(s): David J. Gardner, Slaven Peles, and
#                Cody Balos @ LLNL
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
# test/unit_tests/nvector level CMakeLists.txt for SUNDIALS
# ---------------------------------------------------------------

if(SUNDIALS_ENABLE_CALIPER AND SUNDIALS_ENABLE_PROFILING)
  set(EXE_EXTRA_LINK_LIBS ${EXE_EXTRA_LINK_LIBS} caliper)
endif()

# Always add the nvector serial examples
add_subdirectory(serial)

# Build the nvector test utilities
add_library(test_nvector_obj OBJECT test_nvector.c)
sundials_add_platform_definitions(test_nvector_obj)
if(BUILD_SHARED_LIBS)
  # need PIC when shared libs are used since the example executables will link
  # to the shared lib
  set_property(TARGET test_nvector_obj PROPERTY POSITION_INDEPENDENT_CODE TRUE)
endif()
target_link_libraries(test_nvector_obj PRIVATE sundials_nvecserial)
target_include_directories(test_nvector_obj PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

if(SUNDIALS_ENABLE_MPI)
  add_subdirectory(parallel)
  if(SUNDIALS_ENABLE_NVECTOR_MPIMANYVECTOR)
    add_subdirectory(mpimanyvector)
  endif()
  add_subdirectory(mpiplusx)
  # Build the mpi nvector test utilities
  add_library(test_nvectormpi_obj OBJECT test_mpinvector.c)
  sundials_add_platform_definitions(test_nvectormpi_obj)
  if(BUILD_SHARED_LIBS)
    set_property(TARGET test_nvectormpi_obj PROPERTY POSITION_INDEPENDENT_CODE
                                                     TRUE)
  endif()
  target_link_libraries(test_nvectormpi_obj PRIVATE MPI::MPI_C
                                                    sundials_nvecparallel)
  target_include_directories(test_nvectormpi_obj
                             PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
endif()
if(SUNDIALS_ENABLE_NVECTOR_MANYVECTOR)
  add_subdirectory(manyvector)
endif()

# Always exercise the working format; enable explicit-format cases as requested.
set(manyvector_format_test_definitions)
if("SINGLE" IN_LIST SUNDIALS_SERIAL_REQUESTED_PRECISIONS AND "DOUBLE" IN_LIST
   SUNDIALS_SERIAL_REQUESTED_PRECISIONS)
  list(APPEND manyvector_format_test_definitions TEST_MIXED_REAL_FORMATS)
endif()
foreach(format IN ITEMS COMPLEX_SINGLE COMPLEX_DOUBLE)
  if(format IN_LIST SUNDIALS_SERIAL_REQUESTED_PRECISIONS
     AND NOT format STREQUAL _SUNDIALS_WORKING_FORMAT)
    list(APPEND manyvector_format_test_definitions TEST_${format})
  endif()
endforeach()

if(SUNDIALS_ENABLE_NVECTOR_MANYVECTOR)
  sundials_add_executable(test_nvector_manyvector_formats
                          test_nvector_manyvector_formats.cpp)
  target_compile_definitions(test_nvector_manyvector_formats
                             PRIVATE ${manyvector_format_test_definitions})
  target_link_libraries(test_nvector_manyvector_formats
                        PRIVATE sundials_nvecmanyvector sundials_nvecserial
                                sundials_sunlinsolspgmr)
  sundials_add_test(test_nvector_manyvector_formats
                    test_nvector_manyvector_formats NO_DIFF)
endif()
if(SUNDIALS_ENABLE_MPI AND SUNDIALS_ENABLE_NVECTOR_MPIMANYVECTOR)
  sundials_add_executable(test_nvector_mpimanyvector_formats
                          test_nvector_manyvector_formats.cpp)
  target_compile_definitions(
    test_nvector_mpimanyvector_formats
    PRIVATE TEST_MPIMANYVECTOR ${manyvector_format_test_definitions})
  target_link_libraries(
    test_nvector_mpimanyvector_formats PRIVATE sundials_nvecmpimanyvector
                                               sundials_nvecmpiplusx
                                               sundials_nvecserial
                                               sundials_sunlinsolspgmr MPI::MPI_C)
  sundials_add_test(
    test_nvector_mpimanyvector_formats test_nvector_mpimanyvector_formats
    MPI_NPROCS 2 NO_DIFF)
  set_tests_properties(test_nvector_mpimanyvector_formats
                       PROPERTIES TIMEOUT 30 PROCESSORS 2)
endif()

if(SUNDIALS_ENABLE_NVECTOR_PARHYP)
  add_subdirectory(parhyp)
endif()

if(SUNDIALS_ENABLE_NVECTOR_PTHREADS)
  add_subdirectory(pthreads)
endif()

if(SUNDIALS_ENABLE_NVECTOR_OPENMP)
  add_subdirectory(C_openmp)
endif()

if(SUNDIALS_ENABLE_NVECTOR_OPENMPDEV)
  add_subdirectory(openmpdev)
endif()

if(SUNDIALS_ENABLE_NVECTOR_PETSC)
  add_subdirectory(petsc)
endif()

if(SUNDIALS_ENABLE_NVECTOR_CUDA)
  add_subdirectory(cuda)
  if(SUNDIALS_ENABLE_MPI)
    add_subdirectory(mpicuda)
  endif()
endif()

if(SUNDIALS_ENABLE_NVECTOR_HIP)
  add_subdirectory(hip)
endif()

if(SUNDIALS_ENABLE_NVECTOR_SYCL)
  add_subdirectory(sycl)
endif()

if(SUNDIALS_ENABLE_NVECTOR_RAJA)
  add_subdirectory(raja)
  if(SUNDIALS_ENABLE_MPI)
    add_subdirectory(mpiraja)
  endif()
endif()

if(SUNDIALS_ENABLE_NVECTOR_TRILINOS)
  add_subdirectory(trilinos)
endif()

if(SUNDIALS_ENABLE_NVECTOR_KOKKOS)
  add_subdirectory(kokkos)
endif()
