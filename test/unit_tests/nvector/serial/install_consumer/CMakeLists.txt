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
# Minimal C-only consumer of the installed static Serial package.
# ---------------------------------------------------------------

cmake_minimum_required(VERSION 3.18)
project(sundials_serial_c_consumer C)

find_package(SUNDIALS REQUIRED CONFIG COMPONENTS nvecserial)

add_executable(sundials_serial_c_consumer
               "${CMAKE_CURRENT_LIST_DIR}/../test_nvector_serial_static.c")
target_link_libraries(sundials_serial_c_consumer
                      PRIVATE SUNDIALS::nvecserial_static)
