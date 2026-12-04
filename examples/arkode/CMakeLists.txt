# ---------------------------------------------------------------
# Programmer(s): David J. Gardner and Slaven Peles @ LLNL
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
# examples/arkode level CMakeLists.txt for SUNDIALS
# ---------------------------------------------------------------

# Examples are grouped by problem. Each problem directory contains variants
# grouped by implementation language and optional third-party libraries.
if(SUNDIALS_SCALAR_TYPE STREQUAL "COMPLEX")
  add_subdirectory(ark_complex)
  add_subdirectory(ark_schrodinger)
else()
  # Existing examples, including custom Fortran vectors, require real scalars.
  add_subdirectory(ark_advection_diffusion_reaction)
  add_subdirectory(ark_analytic)
  add_subdirectory(ark_brusselator)
  add_subdirectory(ark_butcher)
  add_subdirectory(ark_diffusion_reaction)
  add_subdirectory(ark_diurnal)
  add_subdirectory(ark_entropy)
  add_subdirectory(ark_fortran_custom)
  add_subdirectory(ark_harmonic)
  add_subdirectory(ark_heat_1d)
  add_subdirectory(ark_heat_2d)
  add_subdirectory(ark_kepler)
  add_subdirectory(ark_kpr)
  add_subdirectory(ark_krylov_demo_prec)
  add_subdirectory(ark_lotka_volterra)
  add_subdirectory(ark_one_way_couple)
  add_subdirectory(ark_two_way_couple)
  add_subdirectory(ark_reaction_diffusion)
  add_subdirectory(ark_pendulum)
  add_subdirectory(ark_petsc)
  add_subdirectory(ark_robertson)
  add_subdirectory(ark_sod)
endif()

if(SUNDIALS_ENABLE_EXAMPLES_INSTALL)
  # Register each installed variant as an independent test project.
  get_property(
    _arkode_problem_directories
    DIRECTORY
    PROPERTY SUBDIRECTORIES)
  set(_arkode_example_directories)
  foreach(_problem_dir ${_arkode_problem_directories})
    get_property(
      _variant_dirs
      DIRECTORY ${_problem_dir}
      PROPERTY SUBDIRECTORIES)
    list(APPEND _arkode_example_directories ${_variant_dirs})
  endforeach()

  foreach(_example_dir ${_arkode_example_directories})
    file(RELATIVE_PATH _example_rel_dir ${CMAKE_CURRENT_SOURCE_DIR}
         ${_example_dir})
    if(_example_rel_dir STREQUAL "ark_brusselator/c")
      sundials_add_test_install(arkode ${_example_rel_dir}
                                EXECUTABLE ark_brusselator)
    else()
      sundials_add_test_install(arkode ${_example_rel_dir})
    endif()
  endforeach()
endif()
