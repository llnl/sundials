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

#ifndef SUNDIALS_SUNDIALS_PRECISION_H
#define SUNDIALS_SUNDIALS_PRECISION_H

#include <stddef.h>
#include <sundials/sundials_context.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef int SUNPrecision;

enum
{
  SUN_PRECISION_NONE             = 0,
  SUN_PRECISION_HALF             = 1,
  SUN_PRECISION_BFLOAT16         = 2,
  SUN_PRECISION_SINGLE           = 3,
  SUN_PRECISION_DOUBLE           = 4,
  SUN_PRECISION_EXTENDED         = 5,
  SUN_PRECISION_QUAD             = 6,
  SUN_PRECISION_COMPLEX_HALF     = 7,
  SUN_PRECISION_COMPLEX_SINGLE   = 8,
  SUN_PRECISION_COMPLEX_DOUBLE   = 9,
  SUN_PRECISION_COMPLEX_EXTENDED = 10,
  SUN_PRECISION_COMPOSITE        = 255,
  SUN_PRECISION_USER_MIN         = 1024
};

#if defined(SUNDIALS_SINGLE_PRECISION)
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
#define SUN_PRECISION_WORKING SUN_PRECISION_COMPLEX_SINGLE
#else
#define SUN_PRECISION_WORKING SUN_PRECISION_SINGLE
#endif
#elif defined(SUNDIALS_DOUBLE_PRECISION)
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
#define SUN_PRECISION_WORKING SUN_PRECISION_COMPLEX_DOUBLE
#else
#define SUN_PRECISION_WORKING SUN_PRECISION_DOUBLE
#endif
#elif defined(SUNDIALS_EXTENDED_PRECISION)
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
#define SUN_PRECISION_WORKING SUN_PRECISION_COMPLEX_EXTENDED
#else
#define SUN_PRECISION_WORKING SUN_PRECISION_EXTENDED
#endif
#endif

typedef enum
{
  SUN_PRECISION_DOMAIN_REAL,
  SUN_PRECISION_DOMAIN_COMPLEX,
  SUN_PRECISION_DOMAIN_COMPOSITE
} SUNPrecisionDomain;

/* Storage properties. For complex formats, numerical limits describe the
   real component. Exponents refer to normal values, in the C <float.h>
   convention. NONE marks an inapplicable component or compute precision. */
typedef struct
{
  SUNPrecision id;
  const char* name;
  SUNPrecisionDomain domain;
  SUNPrecision component;
  size_t bytes_per_element;
  size_t alignment;
  int mantissa_digits;
  int min_exponent;
  int max_exponent;
  long double unit_roundoff;
  SUNPrecision native_compute;
  SUNPrecision fallback_compute;
  SUNPrecision scalar_minimum;
} SUNPrecisionDescriptor;

/* Registers a custom descriptor and copies its name into sunctx. An
   identical registration succeeds, including for a built-in. A different
   descriptor at the same ID returns SUN_ERR_ARG_INCOMPATIBLE. Custom IDs
   must be >= SUN_PRECISION_USER_MIN. Register before concurrent lookup. */
SUNDIALS_EXPORT SUNErrCode
SUNPrecision_Register(SUNContext sunctx, const SUNPrecisionDescriptor* desc);

/* Returns immutable metadata, or NULL for an unknown ID or NULL context.
   Returned metadata is valid until sunctx is freed. Metadata does not imply
   format support by a particular backend. */
SUNDIALS_EXPORT const SUNPrecisionDescriptor* SUNPrecision_GetDescriptor(
  SUNContext sunctx, SUNPrecision id);

#ifdef __cplusplus
}
#endif

#endif
