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

#include <float.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <sundials/sundials_errors.h>

/* Keep checks active in Release builds. */
#define CHECK(condition)                                              \
  do {                                                                \
    if (!(condition))                                                 \
    {                                                                 \
      fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); \
      return 1;                                                       \
    }                                                                 \
  }                                                                   \
  while (0)

#define CHECK_STATUS(call, expected)                                         \
  do {                                                                       \
    SUNErrCode status = (call);                                              \
    if (status != (expected))                                                \
    {                                                                        \
      fprintf(stderr, "%s:%d: %s returned %d, expected %s (%d)\n", __FILE__, \
              __LINE__, #call, (int)status, #expected, (int)(expected));     \
      return 1;                                                              \
    }                                                                        \
  }                                                                          \
  while (0)

static int test_builtins(SUNContext ctx)
{
  const struct
  {
    SUNPrecision id;
    size_t bytes;
    int digits;
    int min_exponent;
    int max_exponent;
    long double roundoff;
  } real[] = {
    {SUN_PRECISION_HALF, 2, 11, -13, 16, 0x1p-11L},
    {SUN_PRECISION_BFLOAT16, 2, 8, -125, 128, 0x1p-8L},
    {SUN_PRECISION_SINGLE, sizeof(float), FLT_MANT_DIG, FLT_MIN_EXP,
     FLT_MAX_EXP, FLT_EPSILON / 2.0L},
    {SUN_PRECISION_DOUBLE, sizeof(double), DBL_MANT_DIG, DBL_MIN_EXP,
     DBL_MAX_EXP, DBL_EPSILON / 2.0L},
    {SUN_PRECISION_EXTENDED, sizeof(long double), LDBL_MANT_DIG, LDBL_MIN_EXP,
     LDBL_MAX_EXP, LDBL_EPSILON / 2.0L},
    {SUN_PRECISION_QUAD, 16, 113, -16381, 16384, 0x1p-113L},
  };

  const SUNPrecision complex_ids[][2] = {
    {SUN_PRECISION_COMPLEX_HALF, SUN_PRECISION_HALF},
    {SUN_PRECISION_COMPLEX_SINGLE, SUN_PRECISION_SINGLE},
    {SUN_PRECISION_COMPLEX_DOUBLE, SUN_PRECISION_DOUBLE},
    {SUN_PRECISION_COMPLEX_EXTENDED, SUN_PRECISION_EXTENDED},
  };

  for (size_t i = 0; i < sizeof(real) / sizeof(real[0]); ++i)
  {
    const SUNPrecision id              = real[i].id;
    const SUNPrecisionDescriptor* desc = SUNPrecision_GetDescriptor(ctx, id);
    CHECK(desc && desc->id == real[i].id && desc->name && desc->name[0]);
    CHECK(desc->domain == SUN_PRECISION_DOMAIN_REAL);
    CHECK(desc->component == SUN_PRECISION_NONE);
    CHECK(desc->bytes_per_element == real[i].bytes && desc->alignment > 0);
    CHECK(desc->mantissa_digits == real[i].digits);
    CHECK(desc->min_exponent == real[i].min_exponent);
    CHECK(desc->max_exponent == real[i].max_exponent);
    CHECK(desc->unit_roundoff == real[i].roundoff);
  }

  for (size_t i = 0; i < sizeof(complex_ids) / sizeof(complex_ids[0]); ++i)
  {
    const SUNPrecisionDescriptor* desc =
      SUNPrecision_GetDescriptor(ctx, complex_ids[i][0]);
    const SUNPrecisionDescriptor* component =
      SUNPrecision_GetDescriptor(ctx, complex_ids[i][1]);
    CHECK(desc && desc->id == complex_ids[i][0] && desc->name && desc->name[0]);
    CHECK(desc->domain == SUN_PRECISION_DOMAIN_COMPLEX);
    CHECK(desc->component == complex_ids[i][1]);
    CHECK(component &&
          desc->bytes_per_element == 2 * component->bytes_per_element);
    CHECK(desc->alignment == component->alignment);
    CHECK(desc->mantissa_digits == component->mantissa_digits);
    CHECK(desc->min_exponent == component->min_exponent);
    CHECK(desc->max_exponent == component->max_exponent);
    CHECK(desc->unit_roundoff == component->unit_roundoff);
  }

  const SUNPrecisionDescriptor* complex_half =
    SUNPrecision_GetDescriptor(ctx, SUN_PRECISION_COMPLEX_HALF);
  CHECK(complex_half && complex_half->alignment == 2);
  CHECK(complex_half->native_compute == SUN_PRECISION_NONE);
  CHECK(complex_half->fallback_compute == SUN_PRECISION_COMPLEX_SINGLE);
  CHECK(complex_half->scalar_minimum == SUN_PRECISION_COMPLEX_SINGLE);

  const SUNPrecisionDescriptor* composite =
    SUNPrecision_GetDescriptor(ctx, SUN_PRECISION_COMPOSITE);
  CHECK(composite && composite->id == SUN_PRECISION_COMPOSITE);
  CHECK(composite->name && composite->name[0]);
  CHECK(composite->domain == SUN_PRECISION_DOMAIN_COMPOSITE);
  CHECK(composite->component == SUN_PRECISION_NONE);
  CHECK(composite->bytes_per_element == 0 && composite->alignment == 0);
  CHECK(composite->mantissa_digits == 0 && composite->min_exponent == 0 &&
        composite->max_exponent == 0 && composite->unit_roundoff == 0.0L);
  CHECK(composite->native_compute == SUN_PRECISION_NONE &&
        composite->fallback_compute == SUN_PRECISION_NONE &&
        composite->scalar_minimum == SUN_PRECISION_NONE);

  const SUNPrecisionDescriptor* working =
    SUNPrecision_GetDescriptor(ctx, SUN_PRECISION_WORKING);
  CHECK(working && working->bytes_per_element == sizeof(sunscalartype));
  /* The registry reports round-to-nearest unit roundoff, not epsilon. */
  CHECK(working->unit_roundoff == SUN_UNIT_ROUNDOFF / 2.0L);
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
  CHECK(working->domain == SUN_PRECISION_DOMAIN_COMPLEX);
#else
  CHECK(working->domain == SUN_PRECISION_DOMAIN_REAL);
#endif
  return 0;
}

static int test_validation(SUNContext ctx)
{
  const SUNPrecision user    = SUN_PRECISION_USER_MIN;
  const SUNPrecision unknown = user + 1;
  const SUNPrecisionDescriptor* builtin =
    SUNPrecision_GetDescriptor(ctx, SUN_PRECISION_DOUBLE);
  CHECK(builtin);
  CHECK_STATUS(SUNPrecision_Register(NULL, builtin), SUN_ERR_SUNCTX_CORRUPT);
  CHECK_STATUS(SUNPrecision_Register(ctx, NULL), SUN_ERR_ARG_CORRUPT);
  CHECK(SUNPrecision_GetDescriptor(NULL, SUN_PRECISION_DOUBLE) == NULL);
  CHECK(SUNPrecision_GetDescriptor(ctx, unknown) == NULL);

  SUNPrecisionDescriptor desc   = *builtin;
  const SUNPrecision reserved[] = {-1, SUN_PRECISION_NONE, user - 1};
  for (size_t i = 0; i < sizeof(reserved) / sizeof(reserved[0]); ++i)
  {
    desc.id = reserved[i];
    CHECK(SUNPrecision_GetDescriptor(ctx, desc.id) == NULL);
    CHECK_STATUS(SUNPrecision_Register(ctx, &desc), SUN_ERR_ARG_OUTOFRANGE);
  }

  desc.id               = user;
  desc.name             = "validation-real";
  desc.native_compute   = user;
  desc.fallback_compute = SUN_PRECISION_NONE;
  desc.scalar_minimum   = SUN_PRECISION_DOUBLE;

#define CHECK_INVALID(field, value)                             \
  do {                                                          \
    SUNPrecisionDescriptor invalid = desc;                      \
    invalid.field                  = (value);                   \
    CHECK_STATUS(SUNPrecision_Register(ctx, &invalid),          \
                 SUN_ERR_ARG_INCOMPATIBLE);                     \
    CHECK(SUNPrecision_GetDescriptor(ctx, invalid.id) == NULL); \
  }                                                             \
  while (0)

  CHECK_INVALID(name, NULL);
  CHECK_INVALID(name, "");
  CHECK_INVALID(domain, SUN_PRECISION_DOMAIN_COMPOSITE);
  CHECK_INVALID(bytes_per_element, 0);
  CHECK_INVALID(alignment, 0);
  CHECK_INVALID(alignment, 3);
  CHECK_INVALID(mantissa_digits, 0);
  CHECK_INVALID(min_exponent, desc.max_exponent + 1);
  CHECK_INVALID(unit_roundoff, 0.0L);
  CHECK_INVALID(component, SUN_PRECISION_DOUBLE);
  CHECK_INVALID(native_compute, SUN_PRECISION_NONE);
  CHECK_INVALID(native_compute, unknown);
  CHECK_INVALID(native_compute, SUN_PRECISION_COMPLEX_DOUBLE);
  CHECK_INVALID(fallback_compute, unknown);
  CHECK_INVALID(fallback_compute, SUN_PRECISION_COMPLEX_DOUBLE);
  CHECK_INVALID(scalar_minimum, SUN_PRECISION_NONE);
  CHECK_INVALID(scalar_minimum, unknown);
  CHECK_INVALID(scalar_minimum, SUN_PRECISION_COMPLEX_DOUBLE);
  CHECK_STATUS(SUNPrecision_Register(ctx, &desc), SUN_SUCCESS);

  const SUNPrecisionDescriptor* complex_desc =
    SUNPrecision_GetDescriptor(ctx, SUN_PRECISION_COMPLEX_DOUBLE);
  CHECK(complex_desc);
  desc                  = *complex_desc;
  desc.id               = user + 2;
  desc.name             = "validation-complex";
  desc.component        = user;
  desc.native_compute   = SUN_PRECISION_NONE;
  desc.fallback_compute = SUN_PRECISION_COMPLEX_DOUBLE;
  desc.scalar_minimum   = desc.id;
  CHECK_INVALID(component, SUN_PRECISION_NONE);
  CHECK_INVALID(component, unknown);
  CHECK_INVALID(component, SUN_PRECISION_COMPLEX_DOUBLE);
  CHECK_INVALID(component, desc.id);
  CHECK_INVALID(mantissa_digits, desc.mantissa_digits - 1);
  CHECK_INVALID(fallback_compute, user);
  CHECK_STATUS(SUNPrecision_Register(ctx, &desc), SUN_SUCCESS);
#undef CHECK_INVALID

  return 0;
}

static int test_registration(SUNContext ctx, SUNContext other)
{
  const SUNPrecision id = SUN_PRECISION_USER_MIN + 3;
  const SUNPrecisionDescriptor* builtin =
    SUNPrecision_GetDescriptor(ctx, SUN_PRECISION_DOUBLE);
  CHECK(builtin);
  SUNPrecisionDescriptor desc = *builtin;
  CHECK_STATUS(SUNPrecision_Register(ctx, &desc), SUN_SUCCESS);
  desc.name = "builtin collision";
  CHECK_STATUS(SUNPrecision_Register(ctx, &desc), SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(SUNPrecision_GetDescriptor(ctx, SUN_PRECISION_DOUBLE) == builtin);

  char name[]           = "owned-real";
  desc                  = *builtin;
  desc.id               = id;
  desc.name             = name;
  desc.native_compute   = id;
  desc.fallback_compute = SUN_PRECISION_NONE;
  desc.scalar_minimum   = id;
  CHECK_STATUS(SUNPrecision_Register(ctx, &desc), SUN_SUCCESS);

  const SUNPrecisionDescriptor* stored = SUNPrecision_GetDescriptor(ctx, id);
  CHECK(stored && stored != &desc && stored->name && stored->name != name);
  const char* stored_name       = stored->name;
  SUNPrecisionDescriptor repeat = desc;
  char same_name[]              = "owned-real";
  repeat.name                   = same_name;
  name[0]                       = 'X';
  desc.mantissa_digits          = 1;
  CHECK(stored->mantissa_digits == repeat.mantissa_digits);
  CHECK(strcmp(stored_name, same_name) == 0);
  CHECK_STATUS(SUNPrecision_Register(ctx, &repeat), SUN_SUCCESS);
  desc.name = same_name;
  CHECK_STATUS(SUNPrecision_Register(ctx, &desc), SUN_ERR_ARG_INCOMPATIBLE);

  CHECK(SUNPrecision_GetDescriptor(other, id) == NULL);
  desc      = repeat;
  desc.name = "other-context";
  CHECK_STATUS(SUNPrecision_Register(other, &desc), SUN_SUCCESS);
  const SUNPrecisionDescriptor* other_stored = SUNPrecision_GetDescriptor(other,
                                                                          id);
  CHECK(other_stored && other_stored != stored && other_stored->name);
  CHECK(strcmp(other_stored->name, desc.name) == 0);

  /* Enough inserts to exercise growth without relying on registry internals. */
  desc      = repeat;
  desc.name = "additional-real";
  for (int i = 1; i <= 64; ++i)
  {
    desc.id = id + i;
    CHECK_STATUS(SUNPrecision_Register(ctx, &desc), SUN_SUCCESS);
  }
  CHECK(SUNPrecision_GetDescriptor(ctx, id) == stored);
  CHECK(stored->name == stored_name && strcmp(stored_name, same_name) == 0);
  CHECK(stored->id == id && stored->mantissa_digits == repeat.mantissa_digits);
  CHECK(SUNPrecision_GetDescriptor(other, id + 1) == NULL);
  return 0;
}

int main(void)
{
  SUNContext ctx   = NULL;
  SUNContext other = NULL;
  CHECK_STATUS(SUNContext_Create(SUN_COMM_NULL, &ctx), SUN_SUCCESS);
  SUNErrCode created = SUNContext_Create(SUN_COMM_NULL, &other);
  if (created != SUN_SUCCESS) { SUNContext_Free(&ctx); }
  CHECK_STATUS(created, SUN_SUCCESS);

  int failed = test_builtins(ctx) || test_validation(ctx) ||
               test_registration(ctx, other);
  SUNErrCode other_freed = SUNContext_Free(&other);
  SUNErrCode ctx_freed   = SUNContext_Free(&ctx);
  CHECK_STATUS(other_freed, SUN_SUCCESS);
  CHECK_STATUS(ctx_freed, SUN_SUCCESS);
  return failed ? EXIT_FAILURE : EXIT_SUCCESS;
}
