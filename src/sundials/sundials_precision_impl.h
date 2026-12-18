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
  if (v->ops->nvhascomplexdata) { return !v->ops->nvhascomplexdata(v); }

  if (v->ops->nvgetprecision)
  {
    SUNPrecision precision = v->ops->nvgetprecision(v);
    if (precision == SUN_PRECISION_WORKING) { return SUNTRUE; }
    /* Without nvhascomplexdata, a composite format cannot tell us whether
       all of its children are real. */
    if (precision == SUN_PRECISION_COMPOSITE) { return SUNFALSE; }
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

/* All ranks must agree before the solver clones its workspace. Otherwise
   one rank can reject the vector while another waits inside N_VClone. */
static inline sunbooleantype sunVectorSupportsScalarOnAllRanks(N_Vector v)
{
#if SUNDIALS_MPI_ENABLED && defined(SUNDIALS_SCALAR_TYPE_REAL)
  if (v && (v->ops->nvgetprecision || v->ops->nvhascomplexdata))
  {
    SUNComm comm = N_VGetCommunicator(v);
    if (comm != SUN_COMM_NULL)
    {
      int local = sunVectorSupportsScalar(v);
      int agreed, is_inter;
      if (MPI_Comm_test_inter(comm, &is_inter) != MPI_SUCCESS ||
          MPI_Allreduce(&local, &agreed, 1, MPI_INT, MPI_MIN, comm) != MPI_SUCCESS)
      {
        return SUNFALSE;
      }
      if (!is_inter) { return agreed; }
      /* On an intercommunicator, the first reduction gives each group the
         other group's answer. Send it back so both can check both answers. */
      int local_group;
      return MPI_Allreduce(&agreed, &local_group, 1, MPI_INT, MPI_MIN, comm) ==
               MPI_SUCCESS && agreed && local_group;
    }
  }
#endif
  return sunVectorSupportsScalar(v);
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
