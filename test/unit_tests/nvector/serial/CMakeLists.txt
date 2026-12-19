# ---------------------------------------------------------------
# Programmer(s): Steven Smith and Cody J. Balos @ LLNL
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
# CMakeLists.txt file for serial nvector examples
# ---------------------------------------------------------------

# Example lists are tuples "name\;args\;type" where the type is 'develop' for
# examples excluded from 'make test' in releases

# Examples using SUNDIALS serial nvector
set(nvector_serial_examples "test_nvector_serial\;1000 0\;"
                            "test_nvector_serial\;10000 0\;")

# If building F2003 tests
if(SUNDIALS_ENABLE_FORTRAN)
  set(nvector_serial_fortran_examples "test_fnvector_serial_mod\;\;")
endif()

# Specify libraries to link against
set(NVECS_LIB sundials_nvecserial)
if(SUNDIALS_ENABLE_FORTRAN)
  list(APPEND NVECS_LIB sundials_fnvecserial_mod)
endif()

# Set-up linker flags and link libraries
set(SUNDIALS_LIBS ${NVECS_LIB} ${EXE_EXTRA_LINK_LIBS})

# Add the build and install targets for each example
foreach(example_tuple ${nvector_serial_examples})

  # parse the example tuple
  list(GET example_tuple 0 example)
  list(GET example_tuple 1 example_args)
  list(GET example_tuple 2 example_type)

  # check if this example has already been added, only need to add example
  # source files once for testing with different inputs
  if(NOT TARGET ${example})
    # example source files
    sundials_add_executable(${example} ${example}.c)

    # link vector test utilities
    target_link_libraries(${example} PRIVATE test_nvector_obj)

    # libraries to link against
    target_link_libraries(${example} PRIVATE ${SUNDIALS_LIBS})

    # folder to organize targets in an IDE
    set_target_properties(${example} PROPERTIES FOLDER "Examples")
  endif()

  # check if example args are provided and set the test name
  if("${example_args}" STREQUAL "")
    set(test_name ${example})
  else()
    string(REGEX REPLACE " " "_" test_name ${example}_${example_args})
  endif()

  # add example to regression tests
  sundials_add_test(
    ${test_name} ${example}
    TEST_ARGS ${example_args}
    EXAMPLE_TYPE ${example_type}
    NO_DIFF)

endforeach(example_tuple ${nvector_serial_examples})

sundials_add_executable(test_nvector_serial_formats
                        test_nvector_serial_formats.cpp)
target_link_libraries(test_nvector_serial_formats PRIVATE sundials_nvecserial)
# Require requested formats independently of the backend's capability gates.
set(serial_format_test_args)
foreach(format IN LISTS SUNDIALS_SERIAL_REQUESTED_PRECISIONS)
  if(format MATCHES "^(COMPLEX_)?(SINGLE|DOUBLE)$")
    list(APPEND serial_format_test_args ${format})
  endif()
endforeach()
sundials_add_test(
  test_nvector_serial_formats test_nvector_serial_formats
  TEST_ARGS ${serial_format_test_args}
  NO_DIFF)

# Verify that a C-only target can link the static library, whose implementation
# is C++. The same consumer is also tested against an installed package below.
if(BUILD_STATIC_LIBS)
  sundials_add_executable(test_nvector_serial_static
                          test_nvector_serial_static.c)
  target_link_libraries(test_nvector_serial_static
                        PRIVATE sundials_nvecserial_static)
  sundials_add_test(test_nvector_serial_static test_nvector_serial_static
                    NO_DIFF LABELS static)

  if(NOT WIN32 AND NOT CMAKE_CROSSCOMPILING)
    configure_file(test_install_consumer.cmake.in test_install_consumer.cmake
                   @ONLY)
    add_test(NAME test_nvector_serial_install_c
             COMMAND ${CMAKE_COMMAND} "-DTEST_CONFIG=$<CONFIG>" -P
                     "${CMAKE_CURRENT_BINARY_DIR}/test_install_consumer.cmake")
    set_tests_properties(test_nvector_serial_install_c
                         PROPERTIES LABELS "static;install" TIMEOUT 300)
  endif()
endif()

# Add the build and install targets for each example
foreach(example_tuple ${nvector_serial_fortran_examples})

  # parse the example tuple
  list(GET example_tuple 0 example)
  list(GET example_tuple 1 example_args)
  list(GET example_tuple 2 example_type)

  # check if this example has already been added, only need to add example
  # source files once for testing with different inputs
  if(NOT TARGET ${example})
    # build fortran modules into a unique directory to avoid naming collisions
    set(CMAKE_Fortran_MODULE_DIRECTORY
        ${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/${example}.dir)

    # example source files
    sundials_add_executable(
      ${example} ${example}.f90
      ${SUNDIALS_SOURCE_DIR}/test/unit_tests/utilities/test_utilities.f90
      ${SUNDIALS_SOURCE_DIR}/test/unit_tests/nvector/test_nvector.f90)

    # folder to organize targets in an IDE
    set_target_properties(${example} PROPERTIES FOLDER "Examples")

    # libraries to link against
    target_link_libraries(${example} ${SUNDIALS_LIBS})
  endif()

  # check if example args are provided and set the test name
  if("${example_args}" STREQUAL "")
    set(test_name ${example})
  else()
    string(REGEX REPLACE " " "_" test_name ${example}_${example_args})
  endif()

  # add example to regression tests
  sundials_add_test(
    ${test_name} ${example}
    TEST_ARGS ${example_args}
    EXAMPLE_TYPE ${example_type}
    NO_DIFF)

endforeach(example_tuple ${nvector_serial_fortran_examples})
