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
# Enable SUNDIALS Testing
# ---------------------------------------------------------------

# Enable testing with 'make test'
include(CTest)

#
# Check if the test runner is needed
#
if(SUNDIALS_TEST_ENABLE_DIFF_OUTPUT OR (SUNDIALS_TEST_ENABLE_PROFILING
                                        AND SUNDIALS_ENABLE_CALIPER))
  set(SUNDIALS_TEST_USE_RUNNER TRUE)
  # Python is needed to use the test runner
  find_package(Python3 REQUIRED)
  # Look for the testRunner script in the test directory
  find_program(
    TESTRUNNER testRunner
    PATHS test
    NO_DEFAULT_PATH REQUIRED)
  message(STATUS "Found testRunner: ${TESTRUNNER}")
  set(TESTRUNNER
      ${TESTRUNNER}
      CACHE INTERNAL "")
else()
  set(SUNDIALS_TEST_USE_RUNNER FALSE)
endif()

#
# Print comparison settings
#
if(SUNDIALS_TEST_ENABLE_DIFF_OUTPUT)
  message(STATUS "Enabled comparing test output with answer files")

  # Create the test output directory
  if(NOT EXISTS ${SUNDIALS_TEST_OUTPUT_DIR})
    file(MAKE_DIRECTORY ${SUNDIALS_TEST_OUTPUT_DIR})
  endif()
  message(STATUS "Test output directory: ${SUNDIALS_TEST_OUTPUT_DIR}")

  # If a non-default answer directory was provided make sure it exists
  if(SUNDIALS_TEST_ANSWER_DIR)
    message(STATUS "Test answer directory: ${SUNDIALS_TEST_ANSWER_DIR}")
    if(NOT EXISTS ${SUNDIALS_TEST_ANSWER_DIR})
      message(FATAL_ERROR "${SUNDIALS_TEST_ANSWER_DIR} does not exist!")
    endif()
  endif()

  message(
    STATUS
      "Test float comparison precision (number of digits): ${SUNDIALS_TEST_FLOAT_PRECISION}"
  )
  message(
    STATUS
      "Test integer comparison precision (percent difference): ${SUNDIALS_TEST_INTEGER_PRECISION}"
  )
endif()

#
# Print Caliper profiling settings
#
if(SUNDIALS_TEST_ENABLE_PROFILING AND SUNDIALS_ENABLE_CALIPER)
  message(STATUS "Enabled test profiling with Caliper")
  if(NOT EXISTS ${SUNDIALS_TEST_CALIPER_OUTPUT_DIR})
    file(MAKE_DIRECTORY ${SUNDIALS_TEST_CALIPER_OUTPUT_DIR})
  endif()
  message(
    STATUS "Test Caliper output directory: ${SUNDIALS_TEST_CALIPER_OUTPUT_DIR}")
endif()

#
# Target to run tests in CI containers
#
if(NOT SUNDIALS_TEST_CONTAINER_EXE)
  find_program(container_exe docker)
  if(NOT container_exe)
    find_program(container_exe podman)
  endif()
  set(SUNDIALS_TEST_CONTAINER_EXE
      ${container_exe}
      CACHE PATH "Path to docker or podman" FORCE)
endif()

if(SUNDIALS_TEST_CONTAINER_EXE)
  add_custom_target(setup_local_ci ${CMAKE_COMMAND} -E cmake_echo_color --cyan
                                   "Pulled SUNDIALS CI containers.")

  add_custom_target(
    test_local_ci ${CMAKE_COMMAND} -E cmake_echo_color --cyan
                  "All testing with SUNDIALS CI containers complete.")

  macro(add_local_ci_target index_size precision tag)
    string(TOLOWER "${precision}" precision_)
    set(container sundials-ci-int${index_size}-${precision_})
    set(container_exe_args
        run
        ${SUNDIALS_TEST_CONTAINER_RUN_EXTRA_ARGS}
        -t
        -d
        --name
        ${container}
        --cap-add
        SYS_PTRACE
        -v
        ${CMAKE_SOURCE_DIR}:${SUNDIALS_TEST_CONTAINER_MNT}
        ghcr.io/llnl/${container}:${tag})
    add_custom_target(
      setup_local_ci_${index_size}_${precision_}
      COMMENT "Pulling SUNDIALS CI container ghcr.io/llnl/${container}:${tag}"
      COMMAND ${SUNDIALS_TEST_CONTAINER_EXE} ${container_exe_args})
    add_dependencies(setup_local_ci setup_local_ci_${index_size}_${precision_})

    set(container_test_exe ./test_driver.sh)
    set(container_test_exe_args
        --testtype
        CUSTOM
        --env
        env/docker.sh
        --tpls
        --sunrealtype
        ${precision_}
        --indexsize
        ${index_size})
    set(container_exe_args
        exec -w ${SUNDIALS_TEST_CONTAINER_MNT}/test ${container}
        ${container_test_exe} ${container_test_exe_args})
    add_custom_target(
      test_local_ci_${index_size}_${precision_}
      COMMENT "Running tests in CI container ${container}:${tag}"
      WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
      COMMAND ${SUNDIALS_TEST_CONTAINER_EXE} ${container_exe_args}
      VERBATIM)
    add_dependencies(test_local_ci test_local_ci_${index_size}_${precision_})

    unset(container)
    unset(container_exe_args)
    unset(container_test_exe)
    unset(container_test_exe_args)
  endmacro()

  add_local_ci_target(${SUNDIALS_INDEX_SIZE} ${SUNDIALS_PRECISION} latest)
endif()

#
# Create `make codecov`
#
if(SUNDIALS_ENABLE_CODE_COVERAGE)
  find_program(GCOVR_EXECUTABLE gcovr REQUIRED)

  if(CMAKE_C_COMPILER_ID MATCHES "Clang|AppleClang"
     OR (CXX_FOUND AND CMAKE_CXX_COMPILER_ID MATCHES "Clang|AppleClang")
     OR (Fortran_FOUND AND CMAKE_Fortran_COMPILER_ID MATCHES "Clang|AppleClang"
        ))
    find_program(LLVM_COV_EXECUTABLE llvm-cov REQUIRED)
    set(SUNDIALS_GCOV_EXECUTABLE "${LLVM_COV_EXECUTABLE} gcov")
  else()
    set(SUNDIALS_GCOV_EXECUTABLE gcov)
  endif()

  set(SUNDIALS_COVERAGE_OUTPUT_DIR "${PROJECT_BINARY_DIR}/coverage")

  set(SUNDIALS_COVERAGE_REPORT_COMMANDS
      COMMAND ${CMAKE_COMMAND} -E make_directory
      "${SUNDIALS_COVERAGE_OUTPUT_DIR}" COMMAND "${GCOVR_EXECUTABLE}"
      "${PROJECT_BINARY_DIR}" --root "${PROJECT_SOURCE_DIR}" --filter
      "${PROJECT_SOURCE_DIR}/src/" --filter "${PROJECT_SOURCE_DIR}/include/"
      --print-summary --txt "${SUNDIALS_COVERAGE_OUTPUT_DIR}/coverage.txt"
      --xml-pretty --xml "${SUNDIALS_COVERAGE_OUTPUT_DIR}/coverage.xml"
      --gcov-executable "${SUNDIALS_GCOV_EXECUTABLE}"
      --gcov-ignore-parse-errors negative_hits.warn_once_per_file
      --gcov-ignore-parse-errors suspicious_hits.warn_once_per_file
      --html-details "${SUNDIALS_COVERAGE_OUTPUT_DIR}/index.html")

  add_custom_target(
    codecov-report
    ${SUNDIALS_COVERAGE_REPORT_COMMANDS}
    WORKING_DIRECTORY "${PROJECT_BINARY_DIR}"
    USES_TERMINAL
    COMMENT "Generating SUNDIALS code coverage reports")

  add_custom_target(
    codecov
    COMMAND ${CMAKE_COMMAND} --build "${PROJECT_BINARY_DIR}" --parallel
    COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure -j 2
            ${SUNDIALS_COVERAGE_REPORT_COMMANDS}
    WORKING_DIRECTORY "${PROJECT_BINARY_DIR}"
    USES_TERMINAL
    COMMENT "Building, testing, and measuring SUNDIALS code coverage")
endif()

#
# Check if GTest is needed
#
if(SUNDIALS_TEST_ENABLE_GTEST)
  # Prevent installing gtest targets
  set(INSTALL_GTEST
      OFF
      CACHE BOOL "" FORCE)
  # find_package(GTest)
  if(NOT (TARGET GTest::gtest_main OR TARGET GTest::Main))
    # GoogleTest's own CMakeLists call include_directories, which triggers the
    # CMD_NON_TARGET_DIRECTIVE diagnostic and fails the configure under -W
    # error=dev in CMake 4.5. Demote author diagnostics to warnings while
    # GoogleTest is processed. FetchContent keeps the diagnostic state from the
    # time it was included, so the push must come before include(FetchContent).
    if(CMAKE_VERSION VERSION_GREATER_EQUAL 4.4)
      cmake_diagnostic(PUSH)
      cmake_diagnostic(DEMOTE CMD_AUTHOR WARN)
    endif()
    include(FetchContent)
    FetchContent_Declare(
      googletest
      URL https://github.com/google/googletest/releases/download/v1.18.0/googletest-1.18.0.tar.gz
      URL_HASH
        SHA256=6e3191c1455468b3fc35a417fb565c1c5071aee1b7e7f85e30cf48a98d37d8b5)
    if(WIN32)
      # For Windows: Prevent overriding the parent project's compiler/linker
      # settings
      set(gtest_force_shared_crt
          ON
          CACHE BOOL "" FORCE)
    endif()
    # Build googletest without the SUNDIALS warning flags or warnings as errors
    set(_sundials_c_flags "${CMAKE_C_FLAGS}")
    set(_sundials_cxx_flags "${CMAKE_CXX_FLAGS}")
    set(_sundials_warning_as_error "${CMAKE_COMPILE_WARNING_AS_ERROR}")
    set(CMAKE_C_FLAGS "${SUNDIALS_C_FLAGS_WITHOUT_WARNINGS}")
    set(CMAKE_CXX_FLAGS "${SUNDIALS_CXX_FLAGS_WITHOUT_WARNINGS}")
    set(CMAKE_COMPILE_WARNING_AS_ERROR OFF)

    FetchContent_MakeAvailable(googletest)
    # Restore the diagnostic state so -W error=dev applies to SUNDIALS again
    if(CMAKE_VERSION VERSION_GREATER_EQUAL 4.4)
      cmake_diagnostic(POP)
    endif()

    set(CMAKE_C_FLAGS "${_sundials_c_flags}")
    set(CMAKE_CXX_FLAGS "${_sundials_cxx_flags}")
    set(CMAKE_COMPILE_WARNING_AS_ERROR "${_sundials_warning_as_error}")

    # Treat googletest headers as system headers so the SUNDIALS warning flags
    # do not apply to them when compiling SUNDIALS tests
    foreach(_target gtest gtest_main gmock gmock_main)
      if(TARGET ${_target})
        get_target_property(_dirs ${_target} INTERFACE_INCLUDE_DIRECTORIES)
        if(_dirs)
          set_target_properties(
            ${_target} PROPERTIES INTERFACE_SYSTEM_INCLUDE_DIRECTORIES
                                  "${_dirs}")
        endif()
      endif()
    endforeach()

    include(GoogleTest)
  endif()
endif()

#
# Create `make test_install` and `make test_install_all`
#
if(SUNDIALS_ENABLE_EXAMPLES_INSTALL)

  # Directories for installation testing
  set(TEST_INSTALL_DIR ${PROJECT_BINARY_DIR}/Testing_Install)
  set(TEST_INSTALL_ALL_DIR ${PROJECT_BINARY_DIR}/Testing_Install_All)

  # Create installation testing directories
  if(NOT EXISTS ${TEST_INSTALL_DIR})
    file(MAKE_DIRECTORY ${TEST_INSTALL_DIR})
  endif()

  if(NOT EXISTS ${TEST_INSTALL_ALL_DIR})
    file(MAKE_DIRECTORY ${TEST_INSTALL_ALL_DIR})
  endif()

  # Create test_install and test_install_all targets
  add_custom_target(test_install ${CMAKE_COMMAND} -E cmake_echo_color --cyan
                                 "All installation tests complete.")

  add_custom_target(test_install_all ${CMAKE_COMMAND} -E cmake_echo_color
                                     --cyan "All installation tests complete.")

endif()
