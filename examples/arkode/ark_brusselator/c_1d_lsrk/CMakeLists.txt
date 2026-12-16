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
  ark_brusselator_1d_lsrk
  SOURCES ark_brusselator_1d_lsrk.c
  TEST_NAME ark_brusselator_1d_lsrk_rkc_1e-4
  TEST_ARGS rkc 1e-4
  ANSWER_FILE ark_brusselator_1d_lsrk_rkc_1e-4.out
  EXAMPLE_TYPE exclude-single
  INSTALL_FILES
    ark_brusselator_1d_lsrk_rkl_1e-4.out
    ark_brusselator_1d_lsrk_rock2_1e-4.out
    ark_brusselator_1d_lsrk_rock4_1e-4.out
    ark_brusselator_1d_lsrk_rock4_1e-7.out
    ark_brusselator_1d_lsrk_rock2_1e-4_128_1.out
  LINK_LIBRARIES PRIVATE sundials_arkode sundials_nvecserial
                 sundials_sundomeigestpower ${EXE_EXTRA_LINK_LIBS})

foreach(_case "rkl 1e-4" "rock2 1e-4" "rock4 1e-4" "rock4 1e-7"
              "rock2 1e-4 128 1")
  string(REPLACE " " "_" _suffix "${_case}")
  string(REPLACE " " ";" _args "${_case}")
  sundials_add_test(
    ark_brusselator_1d_lsrk_${_suffix} ark_brusselator_1d_lsrk
    TEST_ARGS ${_args}
    ANSWER_DIR ${CMAKE_CURRENT_SOURCE_DIR}
    ANSWER_FILE ark_brusselator_1d_lsrk_${_suffix}.out
    EXAMPLE_TYPE exclude-single)
endforeach()
