/* -----------------------------------------------------------------------------
 * Programmer(s): Tejaswi Suresh
 * -----------------------------------------------------------------------------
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
 * -----------------------------------------------------------------------------
 * Unit test for fixed point iteration with Anderson acceleration and a limit of
 * one iteration, based on https://github.com/LLNL/sundials/issues/1081. The
 * acceleration depth is limited to zero, so for every orthogonalization method
 * KINSol should behave as fixed point iteration without acceleration.
 * ---------------------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>

#include "kinsol/kinsol.h"
#include "nvector/nvector_serial.h"

/* Fixed point function g(x) = 0.5x^2 + 0.25 */
static int gfun(N_Vector x, N_Vector g, void* user_data)
{
  sunrealtype* x_data = N_VGetArrayPointer(x);
  if (!x_data) { return -1; }
  sunrealtype* g_data = N_VGetArrayPointer(g);
  if (!g_data) { return -1; }

  const sunrealtype xv = x_data[0];
  g_data[0]            = SUN_RCONST(0.5) * xv * xv + SUN_RCONST(0.25);

  return 0;
}

/* Solve with at most one iteration and return the KINSol return value, the
 * final value of x, and the number of nonlinear iterations. Returns nonzero if
 * a setup function fails. */
static int solve_one_iteration(SUNContext sunctx, long int maa, int orth,
                               int* flag, sunrealtype* x_out, long int* nni)
{
  int fails = 0;

  N_Vector x = N_VNew_Serial(1, sunctx);
  if (!x)
  {
    printf("ERROR: N_VNew_Serial returned NULL\n");
    return 1;
  }

  N_Vector scale = N_VClone(x);
  if (!scale)
  {
    printf("ERROR: N_VClone returned NULL\n");
    N_VDestroy(x);
    return 1;
  }
  N_VConst(SUN_RCONST(1.0), scale);

  void* kmem = KINCreate(sunctx);
  if (!kmem)
  {
    printf("ERROR: KINCreate returned NULL\n");
    N_VDestroy(scale);
    N_VDestroy(x);
    return 1;
  }

  int retval = KINInit(kmem, gfun, x);
  if (retval)
  {
    printf("ERROR: KINInit returned %i\n", retval);
    fails++;
  }

  if (!fails)
  {
    retval = KINSetMAA(kmem, maa);
    if (retval)
    {
      printf("ERROR: KINSetMAA returned %i\n", retval);
      fails++;
    }
  }

  if (!fails)
  {
    retval = KINSetOrthAA(kmem, orth);
    if (retval)
    {
      printf("ERROR: KINSetOrthAA returned %i\n", retval);
      fails++;
    }
  }

  if (!fails)
  {
    retval = KINSetNumMaxIters(kmem, 1);
    if (retval)
    {
      printf("ERROR: KINSetNumMaxIters returned %i\n", retval);
      fails++;
    }
  }

  if (!fails)
  {
    sunrealtype* x_data = N_VGetArrayPointer(x);
    x_data[0]           = SUN_RCONST(0.1);

    *flag  = KINSol(kmem, x, KIN_FP, scale, scale);
    *x_out = x_data[0];

    retval = KINGetNumNonlinSolvIters(kmem, nni);
    if (retval)
    {
      printf("ERROR: KINGetNumNonlinSolvIters returned %i\n", retval);
      fails++;
    }
  }

  KINFree(&kmem);
  N_VDestroy(scale);
  N_VDestroy(x);

  return fails;
}

int main(int argc, char* argv[])
{
  SUNContext sunctx = NULL;
  int retval        = SUNContext_Create(SUN_COMM_NULL, &sunctx);
  if (retval)
  {
    printf("ERROR: SUNContext_Create returned %i\n", retval);
    return 1;
  }

  /* Reference: fixed point iteration without acceleration */
  int ref_flag      = 0;
  sunrealtype ref_x = SUN_RCONST(0.0);
  long int ref_nni  = 0;
  int fails = solve_one_iteration(sunctx, 0, KIN_ORTH_MGS, &ref_flag, &ref_x,
                                  &ref_nni);
  if (fails)
  {
    SUNContext_Free(&sunctx);
    return 1;
  }
  if (ref_flag != KIN_MAXITER_REACHED)
  {
    printf("FAIL: maa = 0: KINSol returned %i, expected %i\n", ref_flag,
           KIN_MAXITER_REACHED);
    fails++;
  }

  const int orths[] = {KIN_ORTH_MGS, KIN_ORTH_ICWY, KIN_ORTH_CGS2,
                       KIN_ORTH_DCGS2};

  for (long int maa = 1; maa <= 2; maa++)
  {
    for (int i = 0; i < 4; i++)
    {
      int flag      = 0;
      sunrealtype x = SUN_RCONST(0.0);
      long int nni  = 0;
      if (solve_one_iteration(sunctx, maa, orths[i], &flag, &x, &nni))
      {
        fails++;
        continue;
      }
      if (flag != ref_flag || x != ref_x || nni != ref_nni)
      {
        printf("FAIL: maa = %ld, orth = %i: flag = %i, x = %g, nni = %ld; "
               "expected flag = %i, x = %g, nni = %ld\n",
               maa, orths[i], flag, (double)x, nni, ref_flag, (double)ref_x,
               ref_nni);
        fails++;
      }
    }
  }

  SUNContext_Free(&sunctx);

  if (fails)
  {
    printf("FAIL: %i failures\n", fails);
    return 1;
  }

  printf("SUCCESS\n");
  return 0;
}
