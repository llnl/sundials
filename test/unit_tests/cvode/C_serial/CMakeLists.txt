# ---------------------------------------------------------------
# Programmer(s): David J. Gardner @ LLNL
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
# CVODE C serial unit tests
# ---------------------------------------------------------------

# List of test tuples of the form "name\;args"
set(unit_tests "cv_test_getuserdata\;" "cv_test_sparse_dq_jac\;"
               "cv_test_tstop\;")

# Add the build and install targets for each test
foreach(test_tuple ${unit_tests})

  # parse the test tuple
  list(GET test_tuple 0 test)
  list(GET test_tuple 1 test_args)

  # check if this test has already been added, only need to add test source
  # files once for testing with different inputs
  if(NOT TARGET ${test})

    # test source files
    sundials_add_executable(${test} ${test}.c)

    set_target_properties(${test} PROPERTIES FOLDER "unit_tests")

    # include location of public and private header files
    target_include_directories(
      ${test} PRIVATE $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}/include>
                      ${CMAKE_SOURCE_DIR}/include ${CMAKE_SOURCE_DIR}/src)

    # When fused kernels are enabled, the cvode objects reference the fused
    # routines, so link the stubs (as is done for the installed library).
    if(SUNDIALS_ENABLE_PACKAGE_FUSED_KERNELS)
      set(_fused_link_lib sundials_cvode_fused_stubs_obj)
    endif()

    # We explicitly choose which object libraries to link to and link in the
    # cvode objects so that we have access to private functions w/o changing
    # their visibility in the installed libraries. Use $<TARGET_OBJECTS:...> to
    # avoid bringing in the target link dependencies and duplicating what is
    # linked explicitly below (causing duplicate symbol errors with MSVC).
    target_link_libraries(
      ${test}
      PRIVATE $<TARGET_OBJECTS:sundials_cvode_obj>
              ${_fused_link_lib}
              sundials_sunmemsys_obj
              sundials_nvecserial_obj
              sundials_sunmatrixband_obj
              sundials_sunmatrixdense_obj
              sundials_sunmatrixsparse_obj
              $<TARGET_OBJECTS:sundials_sunlinsolband_obj>
              $<TARGET_OBJECTS:sundials_sunlinsoldense_obj>
              sundials_sunlinsolspbcgs_obj
              sundials_sunlinsolspfgmr_obj
              sundials_sunlinsolspgmr_obj
              sundials_sunlinsolsptfqmr_obj
              sundials_sunlinsolpcg_obj
              $<TARGET_OBJECTS:sundials_sunnonlinsolauto_obj>
              sundials_sunnonlinsolnewton_obj
              sundials_sunnonlinsolfixedpoint_obj
              ${EXE_EXTRA_LINK_LIBS})

    # Tell CMake that we depend on the <foo> library since it does not pick that
    # up from $<TARGET_OBJECTS:sundials_<foo>_obj>.
    add_dependencies(${test} sundials_cvode_obj sundials_sunlinsolband_obj
                     sundials_sunlinsoldense_obj sundials_sunnonlinsolauto_obj)

  endif()

  # check if test args are provided and set the test name
  if("${test_args}" STREQUAL "")
    set(test_name ${test})
  else()
    string(REPLACE " " "_" test_name "${test}_${test_args}")
    string(REPLACE " " ";" test_args "${test_args}")
  endif()

  # add test to regression tests
  add_test(NAME ${test_name} COMMAND ${test} ${test_args})

endforeach()

# Verify that a C-only consumer can link CVODE's static target. CVODE embeds the
# C++ Serial objects, so this checks C++ runtime propagation through embedded
# object libraries.
if(BUILD_STATIC_LIBS
   AND NOT WIN32
   AND NOT CMAKE_CROSSCOMPILING)
  configure_file(test_static_consumer.cmake.in test_static_consumer.cmake @ONLY)
  add_test(NAME test_cvode_static_c_consumer
           COMMAND ${CMAKE_COMMAND} "-DTEST_CONFIG=$<CONFIG>" -P
                   "${CMAKE_CURRENT_BINARY_DIR}/test_static_consumer.cmake")
  set_tests_properties(test_cvode_static_c_consumer PROPERTIES LABELS "static"
                                                               TIMEOUT 300)
endif()

message(STATUS "Added CVODE C serial units tests")
