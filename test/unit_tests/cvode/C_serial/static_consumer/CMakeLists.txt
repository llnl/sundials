# ---------------------------------------------------------------
# SUNDIALS Copyright Start
# Copyright (c) 2025-2026, Lawrence Livermore National Security,
# University of Maryland Baltimore County, and the SUNDIALS contributors.
# All rights reserved.
#
# See the top-level LICENSE and NOTICE files for details.
#
# SPDX-License-Identifier: BSD-3-Clause
# SUNDIALS Copyright End
# ---------------------------------------------------------------
# Minimal C-only consumer of the CVODE static library. CVODE embeds the Serial
# objects, so this also checks that their C++ runtime requirement is exported.
# ---------------------------------------------------------------

cmake_minimum_required(VERSION 3.18)
project(sundials_cvode_c_consumer C)

find_package(SUNDIALS REQUIRED CONFIG COMPONENTS cvode PATHS "${SUNDIALS_ROOT}"
                                                 NO_DEFAULT_PATH)

add_executable(sundials_cvode_c_consumer
               "${CMAKE_CURRENT_LIST_DIR}/../cv_test_getuserdata.c")
target_link_libraries(sundials_cvode_c_consumer PRIVATE SUNDIALS::cvode_static)
