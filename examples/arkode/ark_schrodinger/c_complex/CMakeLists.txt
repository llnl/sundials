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
  ark_schrodinger_complex
  SOURCES ark_schrodinger_complex.c
  SCALAR_TYPE complex
  EXAMPLE_TYPE exclude-single
  INSTALL_FILES ark_schrodinger_complex_1.out
  LINK_LIBRARIES PRIVATE sundials_arkode sundials_nvecserial
                 ${EXE_EXTRA_LINK_LIBS})
if(TARGET ark_schrodinger_complex)
  sundials_add_test(
    ark_schrodinger_complex_1 ark_schrodinger_complex
    TEST_ARGS 1
    ANSWER_DIR ${CMAKE_CURRENT_SOURCE_DIR}
    ANSWER_FILE ark_schrodinger_complex_1.out
    EXAMPLE_TYPE exclude-single)
endif()
