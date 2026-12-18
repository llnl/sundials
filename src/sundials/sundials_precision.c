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

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include <sundials/priv/sundials_context_impl.h>
#include <sundials/priv/sundials_errors_impl.h>
#include <sundials/sundials_precision.h>

struct SUNPrecisionRegistryEntry_
{
  struct SUNPrecisionRegistryEntry_* next;
  SUNPrecisionDescriptor desc;
  char name[];
};

struct sun_float_alignment
{
  char pad;
  float value;
};

struct sun_double_alignment
{
  char pad;
  double value;
};

struct sun_long_double_alignment
{
  char pad;
  long double value;
};

/* Interleaved complex storage has the alignment of its real component. */
#define SUN_C_FORMAT(type, align_struct, limits, count)           \
  ((count) * sizeof(type)), offsetof(struct align_struct, value), \
    limits##_MANT_DIG, limits##_MIN_EXP, limits##_MAX_EXP,        \
    (limits##_EPSILON / 2.L)

#define SUN_HALF_FORMAT(count) ((count) * 2), 2, 11, -13, 16, 0x1p-11L

static const SUNPrecisionDescriptor sun_builtin_precisions[] = {
  [SUN_PRECISION_HALF] = {SUN_PRECISION_HALF, "half", SUN_PRECISION_DOMAIN_REAL,
                          SUN_PRECISION_NONE, SUN_HALF_FORMAT(1),
                          SUN_PRECISION_HALF, SUN_PRECISION_SINGLE,
                          SUN_PRECISION_SINGLE},
  [SUN_PRECISION_BFLOAT16] = {SUN_PRECISION_BFLOAT16, "bfloat16",
                              SUN_PRECISION_DOMAIN_REAL, SUN_PRECISION_NONE, 2,
                              2, 8, -125, 128, 0x1p-8L, SUN_PRECISION_BFLOAT16,
                              SUN_PRECISION_SINGLE, SUN_PRECISION_SINGLE},
  [SUN_PRECISION_SINGLE]   = {SUN_PRECISION_SINGLE, "single",
                              SUN_PRECISION_DOMAIN_REAL, SUN_PRECISION_NONE,
                              SUN_C_FORMAT(float, sun_float_alignment, FLT, 1),
                              SUN_PRECISION_SINGLE, SUN_PRECISION_NONE,
                              SUN_PRECISION_SINGLE},
  [SUN_PRECISION_DOUBLE]   = {SUN_PRECISION_DOUBLE, "double",
                              SUN_PRECISION_DOMAIN_REAL, SUN_PRECISION_NONE,
                              SUN_C_FORMAT(double, sun_double_alignment, DBL, 1),
                              SUN_PRECISION_DOUBLE, SUN_PRECISION_NONE,
                              SUN_PRECISION_DOUBLE},
  [SUN_PRECISION_EXTENDED] = {SUN_PRECISION_EXTENDED, "extended",
                              SUN_PRECISION_DOMAIN_REAL, SUN_PRECISION_NONE,
                              SUN_C_FORMAT(long double,
                                           sun_long_double_alignment, LDBL, 1),
                              SUN_PRECISION_EXTENDED, SUN_PRECISION_NONE,
                              SUN_PRECISION_EXTENDED},
  [SUN_PRECISION_QUAD] = {SUN_PRECISION_QUAD, "quad", SUN_PRECISION_DOMAIN_REAL,
                          SUN_PRECISION_NONE, 16, 16, 113, -16381, 16384,
                          0x1p-113L, SUN_PRECISION_QUAD, SUN_PRECISION_NONE,
                          SUN_PRECISION_QUAD},
  [SUN_PRECISION_COMPLEX_HALF] = {SUN_PRECISION_COMPLEX_HALF, "complex_half",
                                  SUN_PRECISION_DOMAIN_COMPLEX,
                                  SUN_PRECISION_HALF, SUN_HALF_FORMAT(2),
                                  SUN_PRECISION_NONE, SUN_PRECISION_COMPLEX_SINGLE,
                                  SUN_PRECISION_COMPLEX_SINGLE},
  [SUN_PRECISION_COMPLEX_SINGLE] =
    {SUN_PRECISION_COMPLEX_SINGLE, "complex_single", SUN_PRECISION_DOMAIN_COMPLEX,
     SUN_PRECISION_SINGLE, SUN_C_FORMAT(float, sun_float_alignment, FLT, 2),
     SUN_PRECISION_COMPLEX_SINGLE, SUN_PRECISION_NONE,
     SUN_PRECISION_COMPLEX_SINGLE},
  [SUN_PRECISION_COMPLEX_DOUBLE] =
    {SUN_PRECISION_COMPLEX_DOUBLE, "complex_double", SUN_PRECISION_DOMAIN_COMPLEX,
     SUN_PRECISION_DOUBLE, SUN_C_FORMAT(double, sun_double_alignment, DBL, 2),
     SUN_PRECISION_COMPLEX_DOUBLE, SUN_PRECISION_NONE,
     SUN_PRECISION_COMPLEX_DOUBLE},
  [SUN_PRECISION_COMPLEX_EXTENDED] =
    {SUN_PRECISION_COMPLEX_EXTENDED, "complex_extended",
     SUN_PRECISION_DOMAIN_COMPLEX, SUN_PRECISION_EXTENDED,
     SUN_C_FORMAT(long double, sun_long_double_alignment, LDBL, 2),
     SUN_PRECISION_COMPLEX_EXTENDED, SUN_PRECISION_NONE,
     SUN_PRECISION_COMPLEX_EXTENDED},
};

static const SUNPrecisionDescriptor sun_composite_precision =
  {.id     = SUN_PRECISION_COMPOSITE,
   .name   = "composite",
   .domain = SUN_PRECISION_DOMAIN_COMPOSITE};

#undef SUN_HALF_FORMAT
#undef SUN_C_FORMAT

const SUNPrecisionDescriptor* SUNPrecision_GetDescriptor(SUNContext sunctx,
                                                         SUNPrecision id)
{
  if (!sunctx || id <= SUN_PRECISION_NONE) { return NULL; }

  if (id == SUN_PRECISION_COMPOSITE) { return &sun_composite_precision; }
  if ((size_t)id <
      sizeof(sun_builtin_precisions) / sizeof(*sun_builtin_precisions))
  {
    const SUNPrecisionDescriptor* desc = &sun_builtin_precisions[id];
    return desc->name ? desc : NULL;
  }

  if (id < SUN_PRECISION_USER_MIN) { return NULL; }
  for (const struct SUNPrecisionRegistryEntry_* entry = sunctx->precision_registry;
       entry; entry = entry->next)
  {
    if (entry->desc.id == id) { return &entry->desc; }
  }
  return NULL;
}

static int sunPrecisionEqual(const SUNPrecisionDescriptor* a,
                             const SUNPrecisionDescriptor* b)
{
  return a->id == b->id && a->domain == b->domain &&
         a->component == b->component &&
         a->bytes_per_element == b->bytes_per_element &&
         a->alignment == b->alignment &&
         a->mantissa_digits == b->mantissa_digits &&
         a->min_exponent == b->min_exponent &&
         a->max_exponent == b->max_exponent &&
         a->unit_roundoff == b->unit_roundoff &&
         a->native_compute == b->native_compute &&
         a->fallback_compute == b->fallback_compute &&
         a->scalar_minimum == b->scalar_minimum && b->name &&
         strcmp(a->name, b->name) == 0;
}

static int sunPrecisionValid(SUNContext sunctx, const SUNPrecisionDescriptor* desc)
{
  if (!desc->name || !desc->name[0] ||
      (desc->domain != SUN_PRECISION_DOMAIN_REAL &&
       desc->domain != SUN_PRECISION_DOMAIN_COMPLEX) ||
      !desc->bytes_per_element || !desc->alignment ||
      (desc->alignment & (desc->alignment - 1)) ||
      desc->bytes_per_element % desc->alignment || desc->mantissa_digits <= 0 ||
      desc->min_exponent >= desc->max_exponent || !isfinite(desc->unit_roundoff) ||
      desc->unit_roundoff <= 0.L || desc->unit_roundoff >= 1.L)
  {
    return 0;
  }

  if (desc->domain == SUN_PRECISION_DOMAIN_REAL)
  {
    if (desc->component != SUN_PRECISION_NONE) { return 0; }
  }
  else
  {
    const SUNPrecisionDescriptor* component =
      SUNPrecision_GetDescriptor(sunctx, desc->component);
    if (!component || component->domain != SUN_PRECISION_DOMAIN_REAL ||
        component->bytes_per_element > SIZE_MAX / 2 ||
        desc->bytes_per_element != 2 * component->bytes_per_element ||
        desc->alignment < component->alignment ||
        desc->mantissa_digits != component->mantissa_digits ||
        desc->min_exponent != component->min_exponent ||
        desc->max_exponent != component->max_exponent ||
        desc->unit_roundoff != component->unit_roundoff)
    {
      return 0;
    }
  }

  if (desc->scalar_minimum == SUN_PRECISION_NONE ||
      (desc->native_compute == SUN_PRECISION_NONE &&
       desc->fallback_compute == SUN_PRECISION_NONE))
  {
    return 0;
  }

  const SUNPrecision compute[] = {desc->native_compute, desc->fallback_compute,
                                  desc->scalar_minimum};
  for (size_t i = 0; i < sizeof(compute) / sizeof(compute[0]); i++)
  {
    if (compute[i] == SUN_PRECISION_NONE || compute[i] == desc->id)
    {
      continue;
    }
    const SUNPrecisionDescriptor* target =
      SUNPrecision_GetDescriptor(sunctx, compute[i]);
    if (!target || target->domain != desc->domain) { return 0; }
  }
  return 1;
}

SUNErrCode SUNPrecision_Register(SUNContext sunctx,
                                 const SUNPrecisionDescriptor* desc)
{
  if (!sunctx) { return SUN_ERR_SUNCTX_CORRUPT; }

  SUNErrCode err;
  const char* msg;
  const SUNPrecisionDescriptor* existing =
    desc ? SUNPrecision_GetDescriptor(sunctx, desc->id) : NULL;
  if (!desc)
  {
    err = SUN_ERR_ARG_CORRUPT;
    msg = "precision descriptor is NULL";
  }
  else if (existing)
  {
    if (sunPrecisionEqual(existing, desc)) { return SUN_SUCCESS; }
    err = SUN_ERR_ARG_INCOMPATIBLE;
    msg = "precision ID already has a different descriptor";
  }
  else if (desc->id < SUN_PRECISION_USER_MIN)
  {
    err = SUN_ERR_ARG_OUTOFRANGE;
    msg = "precision ID is reserved";
  }
  else if (!sunPrecisionValid(sunctx, desc))
  {
    err = SUN_ERR_ARG_INCOMPATIBLE;
    msg = "invalid precision descriptor metadata";
  }
  else
  {
    size_t len                               = strlen(desc->name);
    struct SUNPrecisionRegistryEntry_* entry = NULL;
    if (len < SIZE_MAX - sizeof(*entry))
    {
      entry = malloc(sizeof(*entry) + len + 1);
    }
    if (entry)
    {
      /* The caller may discard the descriptor and name after registration.
         Keep both in one entry so their addresses survive later registrations. */
      memcpy(entry->name, desc->name, len + 1);
      entry->desc                = *desc;
      entry->desc.name           = entry->name;
      entry->next                = sunctx->precision_registry;
      sunctx->precision_registry = entry;
      return SUN_SUCCESS;
    }
    err = SUN_ERR_MALLOC_FAIL;
    msg = "could not allocate precision registry entry";
  }

  SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, msg, err, sunctx);
  return err;
}

void sunPrecisionRegistry_Destroy(SUNContext sunctx)
{
  while (sunctx->precision_registry)
  {
    struct SUNPrecisionRegistryEntry_* entry = sunctx->precision_registry;
    sunctx->precision_registry               = entry->next;
    free(entry);
  }
}
