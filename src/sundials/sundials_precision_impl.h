/* -----------------------------------------------------------------------------
 * SUNDIALS Copyright Start
 * Copyright (c) 2025-2026, Lawrence Livermore National Security,
 * University of Maryland Baltimore County, and the SUNDIALS contributors.
 * All rights reserved.
 *
 * See the top-level LICENSE and NOTICE files for details.
 *
 * SPDX-License-Identifier: BSD-3-Clause
 * SUNDIALS Copyright End
 * ---------------------------------------------------------------------------*/

#ifndef SUNDIALS_PRECISION_IMPL_H
#define SUNDIALS_PRECISION_IMPL_H

#include <sundials/priv/sundials_errors_impl.h>
#include <sundials/sundials_matrix.h>
#include <sundials/sundials_nvector_senswrapper.h>

/* This checks scalar-domain compatibility, not the presence of an operand. */
static inline sunbooleantype sunVectorSupportsScalar(N_Vector v)
{
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  if (!v) { return SUNTRUE; }

  /* SensWrapper has no precision op and delegates to its wrapped vectors. */
  if (v->ops->nvdestroy == N_VDestroy_SensWrapper)
  {
    for (int i = 0; i < NV_NVECS_SW(v); i++)
    {
      if (!sunVectorSupportsScalar(NV_VEC_SW(v, i))) { return SUNFALSE; }
    }
  }

  if (v->ops->nvgetprecision)
  {
    SUNPrecision precision = v->ops->nvgetprecision(v);
    if (precision == SUN_PRECISION_WORKING) { return SUNTRUE; }
    const SUNPrecisionDescriptor* desc = SUNPrecision_GetDescriptor(v->sunctx,
                                                                    precision);
    if (desc && desc->domain == SUN_PRECISION_DOMAIN_COMPLEX)
    {
      return SUNFALSE;
    }
  }
#else
  (void)v;
#endif
  return SUNTRUE;
}

/* Direct solvers use working-storage kernels until Phase 5. */
static inline sunbooleantype sunVectorHasWorkingStorage(N_Vector v)
{
  return v && (!v->ops->nvgetprecision ||
               v->ops->nvgetprecision(v) == SUN_PRECISION_WORKING);
}

static inline sunbooleantype sunMatrixHasWorkingStorage(SUNMatrix A)
{
  return A && (!A->ops->getprecision ||
               A->ops->getprecision(A) == SUN_PRECISION_WORKING);
}

/* Format checks protect the kernel even when optional checks are disabled. */
#define SUNRequireFormat(condition, message, result)             \
  do {                                                           \
    if (SUNHintFalse(!(condition)))                              \
    {                                                            \
      SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, message, \
                          SUN_ERR_ARG_INCOMPATIBLE, SUNCTX_);    \
      return result;                                             \
    }                                                            \
  }                                                              \
  while (0)

#endif
