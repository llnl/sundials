/* -----------------------------------------------------------------
 * Programmer(s): Cody J. Balos @ LLNL
 * -----------------------------------------------------------------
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

/* C-only consumer used to verify static linkage against the C++ Serial
 * implementation. */

#include <stdio.h>

#include <nvector/nvector_serial.h>
#include <sundials/sundials_nvector.h>

int main(void)
{
  SUNContext sunctx = NULL;
  if (SUNContext_Create(SUN_COMM_NULL, &sunctx) != SUN_SUCCESS)
  {
    fprintf(stderr, "Failed to create SUNContext\n");
    return 1;
  }

  N_Vector x = N_VNew_Serial(4, sunctx);
  if (!x)
  {
    fprintf(stderr, "Failed to create Serial vector\n");
    SUNContext_Free(&sunctx);
    return 2;
  }

  N_VConst(SUN_RCONST(1.0), x);

  sunrealtype dot = SUN_RCONST(0.0);
  if (N_VDotProdReal(x, x, &dot) != SUN_SUCCESS || dot != SUN_RCONST(4.0))
  {
    fprintf(stderr, "Unexpected Serial result\n");
    N_VDestroy(x);
    SUNContext_Free(&sunctx);
    return 3;
  }

  N_VDestroy(x);
  if (SUNContext_Free(&sunctx) != SUN_SUCCESS)
  {
    fprintf(stderr, "Failed to free SUNContext\n");
    return 4;
  }

  return 0;
}