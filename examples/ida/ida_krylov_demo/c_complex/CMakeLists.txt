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
  idaComplex
  SOURCES idaComplex.c
  SCALAR_TYPE complex
  EXAMPLE_TYPE develop
  LINK_LIBRARIES PRIVATE ${IDA_C_LIBS} sundials_nvecserial
                 ${EXE_EXTRA_LINK_LIBS})
sundials_add_example(
  idaComplex_implicit
  SOURCES idaComplex_implicit.c
  SCALAR_TYPE complex
  TEST_NAME idaComplex_implicit_0
  TEST_ARGS 0
  EXAMPLE_TYPE develop
  INSTALL_FILES idaComplex_implicit_1.out idaComplex_implicit_2.out
                idaComplex_implicit_3.out
  LINK_LIBRARIES PRIVATE ${IDA_C_LIBS} sundials_nvecserial
                 ${EXE_EXTRA_LINK_LIBS})
if(TARGET idaComplex_implicit)
  foreach(test_arg 1 2 3)
    sundials_add_test(
      idaComplex_implicit_${test_arg} idaComplex_implicit
      TEST_ARGS ${test_arg}
      ANSWER_DIR ${CMAKE_CURRENT_SOURCE_DIR}
      ANSWER_FILE idaComplex_implicit_${test_arg}.out
      EXAMPLE_TYPE develop)
  endforeach()
endif()
