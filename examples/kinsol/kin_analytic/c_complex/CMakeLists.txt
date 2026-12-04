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
  kinAnalytic_complex
  SOURCES kinAnalytic_complex.c
  SCALAR_TYPE complex
  TEST_NAME kinAnalytic_complex_--linear_solver_0
  TEST_ARGS --linear_solver 0
  INSTALL_FILES kinAnalytic_complex.out
                kinAnalytic_complex_--linear_solver_1.out
                kinAnalytic_complex_--linear_solver_2.out
                kinAnalytic_complex_--linear_solver_3.out
  LINK_LIBRARIES PRIVATE ${KINSOL_C_LIBS} sundials_nvecserial
                 ${EXE_EXTRA_LINK_LIBS})
if(TARGET kinAnalytic_complex)
  foreach(test_arg 1 2 3)
    sundials_add_test(
      kinAnalytic_complex_--linear_solver_${test_arg} kinAnalytic_complex
      TEST_ARGS --linear_solver ${test_arg}
      ANSWER_DIR ${CMAKE_CURRENT_SOURCE_DIR}
      ANSWER_FILE kinAnalytic_complex_--linear_solver_${test_arg}.out)
  endforeach()
endif()

sundials_add_example(
  kinAnalytic_fp_complex
  SOURCES kinAnalytic_fp_complex.c
  SCALAR_TYPE complex
  INSTALL_FILES kinAnalytic_fp_complex_--damping_fn.out
                kinAnalytic_fp_complex_--damping_fp_0.5.out
                kinAnalytic_fp_complex_--m_aa_2.out
                kinAnalytic_fp_complex_--m_aa_2_--damping_aa_0.5.out
                kinAnalytic_fp_complex_--m_aa_2_--damping_fn.out
                kinAnalytic_fp_complex_--m_aa_2_--delay_aa_2.out
                kinAnalytic_fp_complex_--m_aa_2_--orth_aa_1.out
                kinAnalytic_fp_complex_--m_aa_2_--orth_aa_2.out
                kinAnalytic_fp_complex_--m_aa_2_--orth_aa_3.out
  LINK_LIBRARIES PRIVATE ${KINSOL_C_LIBS} sundials_nvecserial
                 ${EXE_EXTRA_LINK_LIBS})
if(TARGET kinAnalytic_fp_complex)
  set(_kin_analytic_complex_tests
      "--damping_fp 0.5"
      "--damping_fn"
      "--m_aa 2"
      "--m_aa 2 --delay_aa 2"
      "--m_aa 2 --damping_aa 0.5"
      "--m_aa 2 --damping_fn"
      "--m_aa 2 --orth_aa 1"
      "--m_aa 2 --orth_aa 2"
      "--m_aa 2 --orth_aa 3")
  foreach(test_args ${_kin_analytic_complex_tests})
    string(REPLACE " " "_" test_suffix "${test_args}")
    set(test_options)
    if(NOT test_args STREQUAL "--m_aa 2"
       AND NOT test_args STREQUAL "--m_aa 2 --delay_aa 2"
       AND NOT test_args MATCHES "--orth_aa")
      list(APPEND test_options EXAMPLE_TYPE develop)
    endif()
    sundials_add_test(
      kinAnalytic_fp_complex_${test_suffix} kinAnalytic_fp_complex
      TEST_ARGS ${test_args}
      ANSWER_DIR ${CMAKE_CURRENT_SOURCE_DIR}
      ANSWER_FILE kinAnalytic_fp_complex_${test_suffix}.out ${test_options})
  endforeach()
endif()
