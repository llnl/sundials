/* -----------------------------------------------------------------------------
 * Programmer(s): Chaitanya Deshpande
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
 * Test that the reduced-degree implicit stage predictors (variable order and
 * cutoff order) are exact when used with the Lagrange interpolation module.
 *
 * The problem y' = 1, y(0) = 0 has the linear solution y(t) = t, which every
 * DIRK method integrates exactly. Any Lagrange interpolant of degree >= 1
 * built from the stored (t,y) history therefore reproduces y(t) = t exactly,
 * so the predicted stage solution must equal the stage time. The stage
 * predictor function is used to inspect the predicted value.
 * ---------------------------------------------------------------------------*/

#include <arkode/arkode_arkstep.h>
#include <nvector/nvector_serial.h>
#include <stdio.h>
#include <stdlib.h>
#include <sundials/sundials_math.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunmatrix/sunmatrix_dense.h>

#define HSTEP SUN_RCONST(0.1)

typedef struct
{
  sunrealtype max_err; /* largest predictor error seen */
  long int npredict;   /* number of predictor calls checked */
} UserData;

static int f(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  N_VConst(SUN_RCONST(1.0), ydot);
  return 0;
}

static int J(sunrealtype t, N_Vector y, N_Vector fy, SUNMatrix Jac,
             void* user_data, N_Vector tmp1, N_Vector tmp2, N_Vector tmp3)
{
  SM_ELEMENT_D(Jac, 0, 0) = SUN_RCONST(0.0);
  return 0;
}

/* zpred should equal the stage time since y(t) = t. The first step has no
 * solution history, so the predictor is the trivial one there. */
static int predict(sunrealtype t, N_Vector zpred, void* user_data)
{
  UserData* udata = (UserData*)user_data;
  if (t <= HSTEP * (SUN_RCONST(1.0) + SUN_RCONST(1.0e-8))) { return 0; }
  sunrealtype err = SUNRabs(NV_Ith_S(zpred, 0) - t);
  if (err > udata->max_err) { udata->max_err = err; }
  udata->npredict++;
  return 0;
}

static int run_test(SUNContext ctx, int predictor, int degree)
{
  int retval;
  UserData udata = {SUN_RCONST(0.0), 0};
  sunrealtype t  = SUN_RCONST(0.0);
  sunrealtype tol;

  N_Vector y = N_VNew_Serial(1, ctx);
  N_VConst(SUN_RCONST(0.0), y);
  SUNMatrix A        = SUNDenseMatrix(1, 1, ctx);
  SUNLinearSolver LS = SUNLinSol_Dense(y, A, ctx);

  void* arkode_mem = ARKStepCreate(NULL, f, SUN_RCONST(0.0), y, ctx);
  if (arkode_mem == NULL) { return 1; }

  retval = ARKodeSetInterpolantType(arkode_mem, ARK_INTERP_LAGRANGE);
  if (retval) { return 1; }
  retval = ARKodeSetInterpolantDegree(arkode_mem, degree);
  if (retval) { return 1; }
  retval = ARKodeSetLinearSolver(arkode_mem, LS, A);
  if (retval) { return 1; }
  retval = ARKodeSetJacFn(arkode_mem, J);
  if (retval) { return 1; }
  retval = ARKodeSetUserData(arkode_mem, &udata);
  if (retval) { return 1; }
  retval = ARKodeSetOrder(arkode_mem, 3);
  if (retval) { return 1; }
  retval = ARKodeSetFixedStep(arkode_mem, HSTEP);
  if (retval) { return 1; }
  retval = ARKodeSetPredictorMethod(arkode_mem, predictor);
  if (retval) { return 1; }
  retval = ARKodeSetStagePredictFn(arkode_mem, predict);
  if (retval) { return 1; }

  /* take enough steps to fill the interpolation history */
  retval = ARKodeSetStopTime(arkode_mem, SUN_RCONST(1.0));
  if (retval) { return 1; }
  retval = ARKodeEvolve(arkode_mem, SUN_RCONST(1.0), y, &t, ARK_NORMAL);
  if (retval < 0) { return 1; }

  tol = SUN_RCONST(1.0e4) * SUN_UNIT_ROUNDOFF;
  printf("predictor %d, degree %d: %ld predictions, max error = " SUN_FORMAT_G
         "\n",
         predictor, degree, udata.npredict, udata.max_err);

  ARKodeFree(&arkode_mem);
  SUNLinSolFree(LS);
  SUNMatDestroy(A);
  N_VDestroy(y);

  if (udata.npredict == 0 || udata.max_err > tol)
  {
    printf("  FAIL: predicted stage solution is not exact\n");
    return 1;
  }
  return 0;
}

int main(void)
{
  int fails = 0;
  SUNContext ctx;
  if (SUNContext_Create(SUN_COMM_NULL, &ctx)) { return 1; }

  for (int degree = 1; degree <= ARK_INTERP_MAX_DEGREE; degree++)
  {
    fails += run_test(ctx, 1, degree); /* maximum order */
    fails += run_test(ctx, 2, degree); /* variable order */
    fails += run_test(ctx, 3, degree); /* cutoff order */
  }

  SUNContext_Free(&ctx);

  if (fails) { printf("FAIL: %d test(s) failed\n", fails); }
  else { printf("SUCCESS\n"); }
  return (fails) ? 1 : 0;
}
