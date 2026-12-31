/* -----------------------------------------------------------------------------
 * Programmer(s): Spilios Dimakopoulos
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
 * Unit test for the check that tout was reached in CV_NORMAL mode. CVode must
 * not return CV_SUCCESS while the internal time is still short of tout.
 * ---------------------------------------------------------------------------*/

#include <stdio.h>

#include "cvodes/cvodes.h"
#include "nvector/nvector_serial.h"
#include "sundials/sundials_math.h"
#include "sunlinsol/sunlinsol_dense.h"
#include "sunmatrix/sunmatrix_dense.h"

#if defined(SUNDIALS_EXTENDED_PRECISION)
#define GSYM "Lg"
#else
#define GSYM "g"
#endif

#define ZERO SUN_RCONST(0.0)
#define ONE  SUN_RCONST(1.0)

/* y' = 1e10 */
static int constant_rhs(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  N_VConst(SUN_RCONST(1.0e10), ydot);
  return 0;
}

/* y' = t / tau^2, y(tau) = 0.5 */
static int ramp_rhs(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  sunrealtype tau = *((sunrealtype*)user_data);
  N_VConst((t / tau) / tau, ydot);
  return 0;
}

static int zero_jac(sunrealtype t, N_Vector y, N_Vector f, SUNMatrix J,
                    void* user_data, N_Vector tmp1, N_Vector tmp2, N_Vector tmp3)
{
  return SUNMatZero(J);
}

static void* setup(CVRhsFn rhs, sunrealtype rtol, sunrealtype atol, N_Vector y,
                   SUNMatrix A, SUNLinearSolver LS, sunrealtype* tau,
                   SUNContext sunctx)
{
  void* cvode_mem = CVodeCreate(CV_BDF, sunctx);
  if (!cvode_mem) { return NULL; }

  N_VConst(ZERO, y);
  if (CVodeInit(cvode_mem, rhs, ZERO, y) ||
      CVodeSStolerances(cvode_mem, rtol, atol) ||
      CVodeSetUserData(cvode_mem, tau) ||
      CVodeSetLinearSolver(cvode_mem, LS, A) ||
      CVodeSetJacFn(cvode_mem, zero_jac))
  {
    CVodeFree(&cvode_mem);
  }
  return cvode_mem;
}

/* The tolerance is so small that the step size underflows to zero */
static int test_zero_step(N_Vector y, SUNMatrix A, SUNLinearSolver LS,
                          SUNContext sunctx)
{
  int i, flag, errors = 0;
  long int nst;
  sunrealtype tret, tcur;
  void* cvode_mem = setup(constant_rhs, SUN_RCONST(1.0e-4),
                          SUN_RCONST(10.0) * SUN_SMALL_REAL, y, A, LS, NULL,
                          sunctx);
  if (!cvode_mem) { return 1; }

  /* The second call checks the tests done before taking a step */
  for (i = 1; i <= 2; i++)
  {
    tret = -ONE;
    flag = CVode(cvode_mem, ONE, y, &tret, CV_NORMAL);
    if (CVodeGetCurrentTime(cvode_mem, &tcur)) { return 1; }
    if (CVodeGetNumSteps(cvode_mem, &nst)) { return 1; }
    printf("zero step, call %d: flag = %d, tret = %" GSYM ", tcur = %" GSYM
           ", steps = %ld\n",
           i, flag, tret, tcur, nst);
    if (flag != CV_ERR_FAILURE || tret != tcur || nst != 0)
    {
      fprintf(stderr, "ERROR: expected CV_ERR_FAILURE at the current time\n");
      errors++;
    }
  }

  CVodeFree(&cvode_mem);
  return errors;
}

/* The interval is so short that a product of two times underflows. Integrate
   to tau, then to 2 tau. */
static int test_short_interval(sunrealtype tau, N_Vector y, SUNMatrix A,
                               SUNLinearSolver LS, SUNContext sunctx)
{
  int i, flag, errors = 0;
  sunrealtype tret, tcur, tout, exact, err;
  void* cvode_mem = setup(ramp_rhs, SUN_RCONST(1.0e-4), SUN_RCONST(1.0e-5), y,
                          A, LS, &tau, sunctx);
  if (!cvode_mem) { return 1; }

  for (i = 1; i <= 2; i++)
  {
    tout  = i * tau;
    exact = SUN_RCONST(0.5) * i * i;
    tret  = ZERO;
    flag  = CVode(cvode_mem, tout, y, &tret, CV_NORMAL);
    if (CVodeGetCurrentTime(cvode_mem, &tcur)) { return 1; }
    err = SUNRabs(NV_Ith_S(y, 0) - exact);
    printf("short interval: tout = %" GSYM ", flag = %d, tret = %" GSYM
           ", tcur = %" GSYM ", error = %" GSYM "\n",
           tout, flag, tret, tcur, err);
    if (flag != CV_SUCCESS || tret != tout || !(tcur / tout >= ONE) ||
        !(err < SUN_RCONST(1.0e-2)))
    {
      fprintf(stderr, "ERROR: wrong solution at tout\n");
      errors++;
    }
  }

  CVodeFree(&cvode_mem);
  return errors;
}

int main(int argc, char* argv[])
{
  int errors         = 0;
  SUNContext sunctx  = NULL;
  N_Vector y         = NULL;
  SUNMatrix A        = NULL;
  SUNLinearSolver LS = NULL;
  sunrealtype tau    = SUN_RCONST(1.0e-6) * SUNRsqrt(SUN_SMALL_REAL);

  if (SUNContext_Create(SUN_COMM_NULL, &sunctx)) { return 1; }

  y = N_VNew_Serial(1, sunctx);
  if (!y) { return 1; }

  A = SUNDenseMatrix(1, 1, sunctx);
  if (!A) { return 1; }

  LS = SUNLinSol_Dense(y, A, sunctx);
  if (!LS) { return 1; }

  errors += test_zero_step(y, A, LS, sunctx);
  errors += test_short_interval(tau, y, A, LS, sunctx);
  errors += test_short_interval(-tau, y, A, LS, sunctx);

  SUNLinSolFree(LS);
  SUNMatDestroy(A);
  N_VDestroy(y);
  SUNContext_Free(&sunctx);

  if (errors) { printf("FAILED with %d errors\n", errors); }
  else { printf("SUCCESS\n"); }
  return errors ? 1 : 0;
}
