/* -----------------------------------------------------------------
 * SUNDIALS Copyright Start
 * Copyright (c) 2025-2026, Lawrence Livermore National Security,
 * University of Maryland Baltimore County, and the SUNDIALS contributors.
 * All rights reserved.
 *
 * See the top-level LICENSE and NOTICE files for details.
 *
 * SPDX-License-Identifier: BSD-3-Clause
 * SUNDIALS Copyright End
 * -----------------------------------------------------------------*/

#include <sundials/sundials_precision.h>

static_assert(SUN_PRECISION_NONE == 0 && SUN_PRECISION_HALF == 1 &&
              SUN_PRECISION_BFLOAT16 == 2 && SUN_PRECISION_SINGLE == 3 &&
              SUN_PRECISION_DOUBLE == 4 && SUN_PRECISION_EXTENDED == 5 &&
              SUN_PRECISION_QUAD == 6);
static_assert(SUN_PRECISION_COMPLEX_HALF == 7 &&
              SUN_PRECISION_COMPLEX_SINGLE == 8 &&
              SUN_PRECISION_COMPLEX_DOUBLE == 9 &&
              SUN_PRECISION_COMPLEX_EXTENDED == 10 &&
              SUN_PRECISION_COMPOSITE == 255 && SUN_PRECISION_USER_MIN == 1024);

constexpr SUNPrecision working = SUN_PRECISION_WORKING;

#if defined(SUNDIALS_SINGLE_PRECISION)
constexpr SUNPrecision real    = SUN_PRECISION_SINGLE;
constexpr SUNPrecision complex = SUN_PRECISION_COMPLEX_SINGLE;
#elif defined(SUNDIALS_DOUBLE_PRECISION)
constexpr SUNPrecision real    = SUN_PRECISION_DOUBLE;
constexpr SUNPrecision complex = SUN_PRECISION_COMPLEX_DOUBLE;
#elif defined(SUNDIALS_EXTENDED_PRECISION)
constexpr SUNPrecision real    = SUN_PRECISION_EXTENDED;
constexpr SUNPrecision complex = SUN_PRECISION_COMPLEX_EXTENDED;
#endif

#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
constexpr bool use_complex = true;
#else
constexpr bool use_complex = false;
#endif
static_assert(working == (use_complex ? complex : real));

int main() { return 0; }
