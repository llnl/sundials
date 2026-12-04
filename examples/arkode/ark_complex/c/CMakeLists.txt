# -----------------------------------------------------------------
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
# -----------------------------------------------------------------
sundials_add_example(
  ark_complex
  SOURCES ark_complex.c
  SCALAR_TYPE complex
  LINK_LIBRARIES PRIVATE sundials_arkode sundials_nvecserial
                 ${EXE_EXTRA_LINK_LIBS})
sundials_add_example(
  ark_complex_explicit
  SOURCES ark_complex_explicit.c
  SCALAR_TYPE complex
  LINK_LIBRARIES PRIVATE sundials_arkode sundials_nvecserial
                 ${EXE_EXTRA_LINK_LIBS})
sundials_add_example(
  ark_complex_implicit
  SOURCES ark_complex_implicit.c
  SCALAR_TYPE complex
  TEST_NAME ark_complex_implicit_0
  TEST_ARGS 0
  INSTALL_FILES ark_complex_implicit_1.out ark_complex_implicit_2.out
                ark_complex_implicit_3.out ark_complex_implicit_4.out
  LINK_LIBRARIES PRIVATE sundials_arkode sundials_nvecserial
                 ${EXE_EXTRA_LINK_LIBS})
if(TARGET ark_complex_implicit)
  foreach(test_arg 1 2 3 4)
    sundials_add_test(
      ark_complex_implicit_${test_arg} ark_complex_implicit
      TEST_ARGS ${test_arg}
      ANSWER_DIR ${CMAKE_CURRENT_SOURCE_DIR}
      ANSWER_FILE ark_complex_implicit_${test_arg}.out)
  endforeach()
endif()
