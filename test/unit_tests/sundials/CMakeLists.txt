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

### TESTS THAT REQUIRE GTEST ###

# List of test tuples of the form "name\;args"
set(unit_tests "test_sundials_datanode\;" "test_sundials_stlvector\;"
               "test_sundials_hashmap\;" "test_sundials_logger\;")

if(SUNDIALS_ENABLE_ERROR_CHECKS)
  list(APPEND gtest_tests "test_sundials_errors\;")
endif()

# Add the build and install targets for each test
if(TARGET GTest::gtest_main AND TARGET GTest::gmock)
  foreach(test_tuple ${gtest_tests})
    # parse the test tuple
    list(GET test_tuple 0 test)
    list(GET test_tuple 1 test_args)

    add_executable(
      ${test} ${test}.cpp ${PROJECT_SOURCE_DIR}/src/sundials/sundials_hashmap.c)
    sundials_add_platform_definitions(${test})
    target_link_libraries(
      ${test} PRIVATE sundials_core sundials_nvecserial sundials_sunmemsys_obj
                      GTest::gtest_main GTest::gmock)

    if(test STREQUAL "test_sundials_logger")
      gtest_discover_tests(${test} PROPERTIES LABELS "logging")
    else()
      gtest_discover_tests(${test})
    endif()
  endforeach()
endif()


### REMAINING TESTS ###
foreach(test IN ITEMS test_format_traits test_format_dispatch
                      test_precision_tolerance)
  add_executable(${test} precision/${test}.cpp)
  target_link_libraries(${test} PRIVATE sundials_core)
  add_test(NAME ${test} COMMAND ${test})
endforeach()

add_executable(test_sundials_precision_registry test_sundials_precision_registry.c)
target_link_libraries(test_sundials_precision_registry PRIVATE sundials_core)
add_test(NAME test_sundials_precision_registry
         COMMAND test_sundials_precision_registry)

add_executable(test_sundials_precision_header test_sundials_precision_header.cpp)
target_link_libraries(test_sundials_precision_header PRIVATE sundials_core)
add_test(NAME test_sundials_precision_header
         COMMAND test_sundials_precision_header)

add_executable(test_sundials_precision_api test_sundials_precision_api.c
                                           test_sundials_precision_api.cpp)
target_include_directories(test_sundials_precision_api
                           PRIVATE ${PROJECT_SOURCE_DIR}/src/sundials)

target_link_libraries(
  test_sundials_precision_api
  PRIVATE sundials_core sundials_nvecserial sundials_sunmatrixband
          sundials_sunmatrixdense sundials_sunmatrixsparse)
add_test(NAME test_sundials_precision_api COMMAND test_sundials_precision_api)

add_executable(test_sundials_complex_api test_sundials_complex_api.c
                                         test_sundials_complex_api.cpp)
# Keep the C and C++ ABI callers in separate translation units.
set_target_properties(
  test_sundials_complex_api
  PROPERTIES C_EXTENSIONS OFF CXX_EXTENSIONS OFF
             INTERPROCEDURAL_OPTIMIZATION OFF UNITY_BUILD OFF)
target_link_libraries(
  test_sundials_complex_api PRIVATE sundials_core sundials_nvecserial
                                    sundials_sunmatrixdense)
add_test(NAME test_sundials_complex_api COMMAND test_sundials_complex_api)

if(TARGET sundials_nvecparallel AND MPIEXEC_EXECUTABLE)
  add_executable(test_sundials_complex_api_mpi test_sundials_complex_api_mpi.c)
  target_link_libraries(test_sundials_complex_api_mpi
                        PRIVATE sundials_nvecparallel)
  add_test(NAME test_sundials_complex_api_mpi
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                   ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_sundials_complex_api_mpi>
                   ${MPIEXEC_POSTFLAGS})
  set_tests_properties(test_sundials_complex_api_mpi PROPERTIES PROCESSORS 2)
endif()

add_executable(test_sundials_format_guards test_sundials_format_guards.c)
target_include_directories(test_sundials_format_guards
                           PRIVATE ${PROJECT_SOURCE_DIR}/src/sundials)
target_link_libraries(
  test_sundials_format_guards
  PRIVATE sundials_core
          sundials_nvecserial
          sundials_sunlinsoldense
          sundials_sunlinsolpcg
          sundials_sunlinsolspbcgs
          sundials_sunlinsolspfgmr
          sundials_sunlinsolspgmr
          sundials_sunlinsolsptfqmr
          sundials_sunnonlinsolauto
          sundials_sunnonlinsolfixedpoint
          sundials_sunnonlinsolnewton)
add_test(NAME test_sundials_format_guards COMMAND test_sundials_format_guards)

# CVODE/CVODES and IDA/IDAS export the same init symbols.
foreach(package arkode cvode cvodes ida idas kinsol)
  if(TARGET sundials_${package})
    set(test test_sundials_format_guards_${package})
    string(TOUPPER "${package}" package_upper)
    add_executable(${test} test_sundials_format_guards.c)
    target_compile_definitions(${test} PRIVATE TEST_${package_upper})
    target_link_libraries(${test} PRIVATE sundials_${package} sundials_nvecserial)
    add_test(NAME ${test} COMMAND ${test})
  endif()
endforeach()

# Probe the compiler's C-compatible carrier independently of SUNDIALS scalar
# configuration. On MSVC-compatible toolchains use the CRT complex structs.
if(MSVC OR (NOT WIN32
            AND CMAKE_C_COMPILER_ID MATCHES "^(GNU|Clang|AppleClang)$"
            AND CMAKE_CXX_COMPILER_ID MATCHES "^(GNU|Clang|AppleClang)$"))
  add_executable(test_sundials_complex_abi test_sundials_complex_abi.c
                                          test_sundials_complex_abi.cpp)
  set_target_properties(
    test_sundials_complex_abi
    PROPERTIES C_EXTENSIONS OFF CXX_EXTENSIONS OFF
               INTERPROCEDURAL_OPTIMIZATION OFF UNITY_BUILD OFF)
  add_test(NAME test_sundials_complex_abi COMMAND test_sundials_complex_abi)
endif()

# List of test tuples of the form "name\;args"
set(unit_tests "test_sundials_QRfactorization\;" 
               "test_sundials_GramSchmidt\;ClassicalGS\;"
               "test_sundials_GramSchmidt\;ModifiedGS\;"
               "test_sundials_QRAddVariants\;sunqradd_mgs\;"
               "test_sundials_QRAddVariants\;sunqradd_icwy\;"
               "test_sundials_QRAddVariants\;sunqradd_cgs2\;"
               "test_sundials_QRAddVariants\;sunqradd_dcgs2\;")
                

# Add the build and install targets for each test
foreach(test_tuple ${unit_tests})
  # parse the test tuple
  list(GET test_tuple 0 test)
  list(GET test_tuple 1 test_args)

  # check if this example has already been added, only need to add example
  # source files once for testing with different inputs
  if(NOT TARGET ${test})
    # example source files
    add_executable(${test} ${test}.cpp)

    # libraries to link against
    target_link_libraries(${test} sundials_core sundials_nvecserial)
  endif()

  if("${test_args}" STREQUAL "")
    set(test_name ${test})
  else()
    set(test_name ${test}_${test_args})
  endif()

  # add example to regression tests
  sundials_add_test(
    ${test_name} ${test}
    TEST_ARGS ${test_args})
endforeach()
