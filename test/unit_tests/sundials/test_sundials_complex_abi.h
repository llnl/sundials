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

#ifndef TEST_SUNDIALS_COMPLEX_ABI_H
#define TEST_SUNDIALS_COMPLEX_ABI_H

#include <stdio.h>

/* Phase 2f's new public API is pointer-only. This probes by-value coefficient
 * arguments for future C++ thunks, not std::complex ABI or SUNDIALS scalar
 * typedefs. The C and C++ objects test only the ABI they were built for. */
#ifdef _MSC_VER
#include <complex.h>
typedef _Fcomplex abi_float;
typedef _Dcomplex abi_double;
typedef _Lcomplex abi_long_double;
#define ABI_REAL(z) ((z)._Val[0])
#define ABI_IMAG(z) ((z)._Val[1])
#else
__extension__ typedef float _Complex abi_float;
__extension__ typedef double _Complex abi_double;
__extension__ typedef long double _Complex abi_long_double;
#define ABI_REAL(z) (__real__(z))
#define ABI_IMAG(z) (__imag__(z))
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef int abi_float_fn(int, abi_float, double);
typedef int abi_double_fn(int, abi_double, double);
typedef int abi_long_double_fn(int, abi_long_double, double);

abi_float_fn abi_c_float, abi_cxx_float;
abi_double_fn abi_c_double, abi_cxx_double;
abi_long_double_fn abi_c_long_double, abi_cxx_long_double;

int abi_run_cxx(void);

#ifdef __cplusplus
}
#endif

/* Instantiate a receiver and a caller in each language. Volatile keeps the
 * typed function-pointer call indirect even in an optimized build. */
#define DEFINE_COMPLEX_ABI_CASE(local, peer, kind, re, im)                     \
  int abi_##local##_##kind(int before, abi_##kind z, double after)             \
  {                                                                            \
    return before == 137 && ABI_REAL(z) == (re) && ABI_IMAG(z) == (im) &&      \
           after == -19.25;                                                    \
  }                                                                            \
  static int test_##kind(void)                                                 \
  {                                                                            \
    abi_##kind z;                                                              \
    abi_##kind##_fn* volatile indirect = abi_##peer##_##kind;                  \
    int failed                         = 0;                                    \
    ABI_REAL(z)                        = (re);                                 \
    ABI_IMAG(z)                        = (im);                                 \
    if (!abi_##peer##_##kind(137, z, -19.25))                                  \
    {                                                                          \
      fputs(#local " -> " #peer " " #kind ": direct call failed\n", stderr);   \
      failed = 1;                                                              \
    }                                                                          \
    if (!indirect(137, z, -19.25))                                             \
    {                                                                          \
      fputs(#local " -> " #peer " " #kind ": indirect call failed\n", stderr); \
      failed = 1;                                                              \
    }                                                                          \
    return failed;                                                             \
  }

#endif
