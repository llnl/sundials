/* -----------------------------------------------------------------------------
 * Programmer(s): Sankur Kundu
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
 * Unit test for calling IDARootInit before a continuation call to IDASolve.
 *
 * The problem is y' = 1, y(0) = 0, so y(t) = t, with root functions
 * g_i(t, y) = y - c_i. Each case integrates to t = 2 and then changes the
 * root functions with IDARootInit before integrating on to t = 3. The search
 * for roots after the change must use the new root functions only, so a root
 * is returned exactly when one of the new g_i has a zero in (2, 3].
 * ---------------------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>

#include "idas/idas.h"
#include "nvector/nvector_serial.h"
#include "sundials/sundials_math.h"
#include "sundials/sundials_matrix.h"
#include "sundials/sundials_nvector.h"
#include "sunlinsol/sunlinsol_dense.h"
#include "sunmatrix/sunmatrix_dense.h"

#if defined(SUNDIALS_EXTENDED_PRECISION)
#define GSYM "Lg"
#else
#define GSYM "g"
#endif

#define ZERO  SUN_RCONST(0.0)
#define ONE   SUN_RCONST(1.0)
#define TWO   SUN_RCONST(2.0)
#define HALF  SUN_RCONST(0.5)
#define THREE SUN_RCONST(3.0)

/* Root function constants c_0 and c_1 */
static sunrealtype c[2];

static int dae_res(sunrealtype t, N_Vector y, N_Vector yp, N_Vector res,
                   void* user_data)
{
  sunrealtype* yp_data  = N_VGetArrayPointer(yp);
  sunrealtype* res_data = N_VGetArrayPointer(res);
  res_data[0]           = yp_data[0] - ONE;
  return 0;
}

static int g1(sunrealtype t, N_Vector y, N_Vector yp, sunrealtype* gout,
              void* user_data)
{
  sunrealtype* y_data = N_VGetArrayPointer(y);
  gout[0]             = y_data[0] - c[0];
  return 0;
}

static int g2(sunrealtype t, N_Vector y, N_Vector yp, sunrealtype* gout,
              void* user_data)
{
  sunrealtype* y_data = N_VGetArrayPointer(y);
  gout[0]             = y_data[0] - c[0];
  gout[1]             = y_data[0] - c[1];
  return 0;
}

/* Integrate to t = 2 with nrt_before root functions (no root is reached),
   change to nrt_after root functions with constants c0_new and c1_new, and
   integrate to t = 3. If mid_step_root is nonzero, c_0 is instead placed
   halfway between t = 2 and min(tn, 3), where tn > 2 is the current internal
   time, so the new root lies in the part of the last step that has not been
   returned yet, and is the expected return time. Returns 0 if the result matches the expected
   flag and time. */
static int run_case(const char* name, SUNContext sunctx, int nrt_before,
                    int nrt_after, sunrealtype c0_new, sunrealtype c1_new,
                    int mid_step_root, int expected_flag, sunrealtype expected_t)
{
  N_Vector y         = NULL;
  N_Vector yp        = NULL;
  SUNMatrix A        = NULL;
  SUNLinearSolver LS = NULL;
  void* mem          = NULL;
  sunrealtype tret   = ZERO;
  sunrealtype tcur   = ZERO;
  sunrealtype tol    = SUN_RCONST(1.0e4) * SUN_UNIT_ROUNDOFF;
  int flag           = 0;
  int fails          = 0;

  y = N_VNew_Serial(1, sunctx);
  if (!y) { return 1; }
  N_VConst(ZERO, y);
  yp = N_VNew_Serial(1, sunctx);
  if (!yp) { return 1; }
  N_VConst(ONE, yp);

  mem = IDACreate(sunctx);
  if (!mem) { return 1; }
  if (IDAInit(mem, dae_res, ZERO, y, yp)) { return 1; }
  if (IDASStolerances(mem, SUN_RCONST(1.0e-6), SUN_RCONST(1.0e-10)))
  {
    return 1;
  }
  A = SUNDenseMatrix(1, 1, sunctx);
  if (!A) { return 1; }
  LS = SUNLinSol_Dense(y, A, sunctx);
  if (!LS) { return 1; }
  if (IDASetLinearSolver(mem, LS, A)) { return 1; }

  /* Root functions with no zero on [0, 2] */
  c[0] = SUN_RCONST(100.0);
  c[1] = SUN_RCONST(200.0);
  if (nrt_before > 0)
  {
    flag = IDARootInit(mem, nrt_before, (nrt_before == 1) ? g1 : g2);
    if (flag) { return 1; }
  }

  flag = IDASolve(mem, TWO, &tret, y, yp, IDA_NORMAL);
  if (flag != IDA_SUCCESS)
  {
    printf("%s: unexpected flag %d at t = 2\n", name, flag);
    return 1;
  }

  /* Change the root functions before the continuation call */
  c[0] = c0_new;
  c[1] = c1_new;
  if (mid_step_root)
  {
    flag = IDAGetCurrentTime(mem, &tcur);
    if (flag) { return 1; }
    if (tcur <= TWO)
    {
      printf("%s: skipped, the integrator did not step past t = 2\n", name);
      goto cleanup;
    }
    c[0]       = TWO + HALF * (SUNMIN(tcur, THREE) - TWO);
    expected_t = c[0];
  }
  flag = IDARootInit(mem, nrt_after, (nrt_after == 1) ? g1 : g2);
  if (flag) { return 1; }

  flag = IDASolve(mem, THREE, &tret, y, yp, IDA_NORMAL);

  if (flag != expected_flag || SUNRabs(tret - expected_t) > tol)
  {
    printf("%s: FAILED, flag = %d, t = %" GSYM " (expected %d, %" GSYM ")\n",
           name, flag, tret, expected_flag, expected_t);
    fails++;
  }
  else { printf("%s: passed\n", name); }

cleanup:
  IDAFree(&mem);
  SUNLinSolFree(LS);
  SUNMatDestroy(A);
  N_VDestroy(yp);
  N_VDestroy(y);
  return fails;
}

int main(int argc, char* argv[])
{
  SUNContext sunctx = NULL;
  int fails         = 0;

  if (SUNContext_Create(SUN_COMM_NULL, &sunctx)) { return 1; }

  /* Same number of root functions, sign of g changed: there is no root */
  fails += run_case("no root after change", sunctx, 1, 1, SUN_RCONST(-100.0),
                    ZERO, 0, IDA_SUCCESS, THREE);

  /* Same number of root functions, new root at t = 2.5 */
  fails += run_case("new root", sunctx, 1, 1, SUN_RCONST(2.5), ZERO, 0,
                    IDA_ROOT_RETURN, SUN_RCONST(2.5));

  /* One to two root functions, root of the second one at t = 2.25 */
  fails += run_case("one to two root functions", sunctx, 1, 2, SUN_RCONST(-100.0),
                    SUN_RCONST(2.25), 0, IDA_ROOT_RETURN, SUN_RCONST(2.25));

  /* No root functions before the change, root at t = 2.5 */
  fails += run_case("no root functions before", sunctx, 0, 1, SUN_RCONST(2.5),
                    ZERO, 0, IDA_ROOT_RETURN, SUN_RCONST(2.5));

  /* Root between the last return time and the current internal time */
  fails += run_case("root in the last step", sunctx, 1, 1, ZERO, ZERO, 1,
                    IDA_ROOT_RETURN, ZERO);

  SUNContext_Free(&sunctx);

  if (fails) { printf("FAILED: %d of 5 cases\n", fails); }
  else { printf("SUCCESS\n"); }

  return fails;
}
