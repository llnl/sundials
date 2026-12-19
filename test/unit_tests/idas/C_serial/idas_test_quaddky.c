/* SPDX-License-Identifier: BSD-3-Clause */

#include <stdio.h>

#include "idas/idas.h"
#include "nvector/nvector_serial.h"
#include "sundials/sundials_math.h"
#include "sunlinsol/sunlinsol_dense.h"
#include "sunmatrix/sunmatrix_dense.h"

#define ZERO SUN_RCONST(0.0)
#define ONE  SUN_RCONST(1.0)

static int residual(sunrealtype t, N_Vector y, N_Vector yp, N_Vector res,
                    void* user_data)
{
  N_VScale(ONE, yp, res);
  return 0;
}

static int integrand(sunrealtype t, N_Vector y, N_Vector yp, N_Vector qdot,
                     void* user_data)
{
  N_VConst(ONE, qdot);
  return 0;
}

static int check_interval(SUNContext ctx, sunrealtype t0, sunrealtype direction)
{
  int result          = 1;
  N_Vector y          = NULL;
  N_Vector yp         = NULL;
  N_Vector q          = NULL;
  SUNMatrix matrix    = NULL;
  SUNLinearSolver ls  = NULL;
  void* mem           = NULL;
  sunrealtype tret    = ZERO;
  sunrealtype tn      = ZERO;
  sunrealtype hlast   = ZERO;
  sunrealtype tstart  = ZERO;

  y = N_VNew_Serial(1, ctx);
  if (!y) { goto cleanup; }
  yp = N_VClone(y);
  q  = N_VClone(y);
  if (!yp || !q) { goto cleanup; }

  N_VConst(SUN_RCONST(3.0), y);
  N_VConst(ZERO, yp);
  N_VConst(ZERO, q);

  matrix = SUNDenseMatrix(1, 1, ctx);
  if (!matrix) { goto cleanup; }
  ls  = SUNLinSol_Dense(y, matrix, ctx);
  mem = IDACreate(ctx);
  if (!ls || !mem) { goto cleanup; }

  if (IDAInit(mem, residual, t0, y, yp) ||
      IDASStolerances(mem, SUN_RCONST(1.0e-5), SUN_RCONST(1.0e-8)) ||
      IDASetLinearSolver(mem, ls, matrix) || IDAQuadInit(mem, integrand, q) ||
      IDASetInitStep(mem, direction * SUN_RCONST(0.125)))
  {
    fprintf(stderr, "Could not initialize the quadrature interval test\n");
    goto cleanup;
  }

  if (IDASolve(mem, t0 + direction * SUN_RCONST(0.5), &tret, y, yp,
               IDA_ONE_STEP) != IDA_SUCCESS ||
      IDAGetCurrentTime(mem, &tn) || IDAGetLastStep(mem, &hlast) ||
      hlast * direction <= ZERO)
  {
    fprintf(stderr, "Could not take an integration step in the test direction\n");
    goto cleanup;
  }

  tstart = tn - hlast;
  if (IDAGetDky(mem, tstart, 0, y))
  {
    fprintf(stderr, "State dense output rejected the start of the last step\n");
    goto cleanup;
  }
  if (IDAGetQuadDky(mem, tstart, 0, q))
  {
    fprintf(stderr, "Quadrature dense output rejected the step start for direction %g\n",
            (double)direction);
    goto cleanup;
  }
  if (SUNRabs(NV_Ith_S(q, 0)) > SUN_RCONST(1.0e-6))
  {
    fprintf(stderr, "Incorrect initial quadrature value\n");
    goto cleanup;
  }
  if (IDAGetQuadDky(mem, tn, 0, q) ||
      SUNRabs(NV_Ith_S(q, 0) - hlast) > SUN_RCONST(1.0e-6))
  {
    fprintf(stderr, "Incorrect quadrature value at the step end\n");
    goto cleanup;
  }

  result = 0;

cleanup:
  if (mem) { IDAFree(&mem); }
  if (ls) { SUNLinSolFree(ls); }
  if (matrix) { SUNMatDestroy(matrix); }
  if (q) { N_VDestroy(q); }
  if (yp) { N_VDestroy(yp); }
  if (y) { N_VDestroy(y); }
  return result;
}

int main(void)
{
  SUNContext ctx = NULL;
  if (SUNContext_Create(SUN_COMM_NULL, &ctx)) { return 1; }

  const int forward = check_interval(ctx, SUN_RCONST(-3.0), ONE);
  const int reverse = check_interval(ctx, SUN_RCONST(3.0), -ONE);

  SUNContext_Free(&ctx);
  return forward || reverse;
}
