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
  ark_adr_1d_extsts
  SOURCES ark_adr_1d_extsts.cpp
  EXAMPLE_TYPE develop
  INSTALL_FILES
    ark_adr_1d_extsts.hpp
    ark_adr_1d_extsts_--sts_method_2.out
    ark_adr_1d_extsts_--sts_method_3_--no-reaction_--mri_method_ARKODE_MRI_GARK_ERK45a.out
  INCLUDE_DIRECTORIES PRIVATE ${PROJECT_SOURCE_DIR}/examples/utilities
  LINK_LIBRARIES PRIVATE sundials_arkode sundials_nvecserial
                 ${EXE_EXTRA_LINK_LIBS})

# ROCK2 with the default second-order ExtSTS coupling, and ROCK4 with a
# fourth-order explicit MRI-GARK coupling (advection-diffusion only)
foreach(_case "--sts_method 2"
              "--sts_method 3 --no-reaction --mri_method ARKODE_MRI_GARK_ERK45a")
  string(REPLACE " " "_" _suffix "${_case}")
  string(REPLACE " " ";" _args "${_case}")
  sundials_add_test(
    ark_adr_1d_extsts_${_suffix} ark_adr_1d_extsts
    TEST_ARGS ${_args}
    ANSWER_DIR ${CMAKE_CURRENT_SOURCE_DIR}
    ANSWER_FILE ark_adr_1d_extsts_${_suffix}.out
    EXAMPLE_TYPE develop)
endforeach()
