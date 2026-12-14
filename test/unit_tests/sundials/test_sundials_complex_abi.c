/* -----------------------------------------------------------------
 * SUNDIALS Copyright Start
 * Copyright (c) 2025-2026, Lawrence Livermore National Security,
 * University of Maryland Baltimore County, and the SUNDIALS contributors.
 * Copyright (c) 2013-2025, Lawrence Livermore National Security
 * and Southern Methodist University.
 * Copyright (c) 2002-2013, Lawrence Livermore National Security.
 * All rights reserved.
 *
 * See the top-level LICENSE and NOTICE files for details.
 *
 * SPDX-License-Identifier: BSD-3-Clause
 * SUNDIALS Copyright End
 * ----------------------------------------------------------------- */

#include "test_sundials_complex_abi.h"

DEFINE_COMPLEX_ABI_CASE(c, cxx, float, 1.25f, -2.5f)
DEFINE_COMPLEX_ABI_CASE(c, cxx, double, -3.5, 4.25)
DEFINE_COMPLEX_ABI_CASE(c, cxx, long_double, 5.75L, -6.5L)

int main(void)
{
  int failed = test_float();
  failed |= test_double();
  failed |= test_long_double();
  failed |= abi_run_cxx();
  return failed;
}
