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
 * Unit test for the projection frequency and for the update of the Nordsieck
 * array after a projection.
 *
 * Frequency: with CVodeSetProjFrequency(mem, k) the steps 1, 1 + k, 1 + 2k, ...
 * must be projected. Neither a projection that fails once with a recoverable
 * error nor a projected step that fails the error test until CVode returns may
 * change the schedule: when CVode is called again, that step must be projected.
 * The same steps must be projected after CVodeReInit.
 *
 * History: the correction from a projection changes the solution at the current
 * time only. The polynomial stored in the Nordsieck array must keep its values
 * at the previous q times. The test solves y' = y, z' = 0, z(0) = 0, projects z
 * onto 1 in one step of order q, and evaluates the polynomial of z at the
 * current and previous times. That step has half the proposed size.
 * ---------------------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>

#include "cvodes/cvodes.h"
#include "cvodes/cvodes_diag.h"
#include "nvector/nvector_serial.h"
#include "sundials/sundials_math.h"

#if defined(SUNDIALS_EXTENDED_PRECISION)
#define GSYM "Lg"
#else
#define GSYM "g"
#endif

#if defined(SUNDIALS_SINGLE_PRECISION)
#define RTOL SUN_RCONST(1.0e-5)
#define ATOL SUN_RCONST(1.0e-7)
#define TOL  SUN_RCONST(1.0e-3)
#else
#define RTOL SUN_RCONST(1.0e-9)
#define ATOL SUN_RCONST(1.0e-12)
#define TOL  SUN_RCONST(1.0e-10)
#endif

#define ZERO SUN_RCONST(0.0)
#define HALF SUN_RCONST(0.5)
#define ONE  SUN_RCONST(1.0)

#define MAX_ORDER 5
#define MAX_STEPS 1000
#define NUM_STEPS 13

typedef struct
{
  sunrealtype correction;   /* correction added to z                 */
  long int calls;           /* number of projection calls            */
  sunbooleantype fail_proj; /* fail the next projection              */
  sunbooleantype fail_step; /* return an error that is too large     */
} UserData;

static int check_flag(int flag, const char* name)
{
  if (flag >= 0) { return 0; }
  fprintf(stderr, "ERROR: %s returned %d\n", name, flag);
  return 1;
}

static int f(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  NV_Ith_S(ydot, 0) = NV_Ith_S(y, 0);
  NV_Ith_S(ydot, 1) = ZERO;
  return 0;
}

static int f_zero(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  N_VConst(ZERO, ydot);
  return 0;
}

static int proj(sunrealtype t, N_Vector y, N_Vector corr, sunrealtype eps,
                N_Vector err, void* user_data)
{
  UserData* data = (UserData*)user_data;

  data->calls++;
  if (data->fail_proj)
  {
    data->fail_proj = SUNFALSE;
    return 1;
  }

  NV_Ith_S(corr, 0) = ZERO;
  NV_Ith_S(corr, 1) = data->correction;
  if (data->fail_step) { N_VConst(ONE, err); }
  return 0;
}

/* Take NUM_STEPS steps and check which of them are projected */
static int check_schedule(void* cvode_mem, N_Vector y, UserData* data, int freq)
{
  int step, flag;
  int errs      = 0;
  sunrealtype t = ZERO;

  for (step = 1; step <= NUM_STEPS; step++)
  {
    long int expected = ((step - 1) % freq == 0) ? 1 : 0;

    if (step == 1 + freq)
    {
      data->fail_proj = SUNTRUE;
      expected        = 2;
    }

    if (step == 1 + 2 * freq)
    {
      data->fail_step = SUNTRUE;
      flag = CVode(cvode_mem, SUN_RCONST(1000.0), y, &t, CV_ONE_STEP);
      data->fail_step = SUNFALSE;
      if (flag != CV_ERR_FAILURE)
      {
        fprintf(stderr, "ERROR: CVode returned %d, expected CV_ERR_FAILURE\n",
                flag);
        return 1;
      }
    }

    data->calls = 0;

    flag = CVode(cvode_mem, SUN_RCONST(1000.0), y, &t, CV_ONE_STEP);
    if (check_flag(flag, "CVode")) { return 1; }

    if (data->calls != expected)
    {
      fprintf(stderr, "ERROR: frequency %d, step %d: %ld projection calls, expected %ld\n",
              freq, step, data->calls, expected);
      errs++;
    }
  }

  return errs;
}

static int test_frequency(SUNContext sunctx, int freq)
{
  int errs        = 0;
  UserData data   = {ZERO, 0, SUNFALSE, SUNFALSE};
  N_Vector y      = N_VNew_Serial(2, sunctx);
  void* cvode_mem = CVodeCreate(CV_BDF, sunctx);

  if (!y || !cvode_mem) { return 1; }

  N_VConst(ONE, y);

  if (check_flag(CVodeInit(cvode_mem, f_zero, ZERO, y), "CVodeInit") ||
      check_flag(CVodeSStolerances(cvode_mem, RTOL, ATOL),
                 "CVodeSStolerances") ||
      check_flag(CVDiag(cvode_mem), "CVDiag") ||
      check_flag(CVodeSetUserData(cvode_mem, &data), "CVodeSetUserData") ||
      check_flag(CVodeSetInitStep(cvode_mem, ONE), "CVodeSetInitStep") ||
      check_flag(CVodeSetMaxStep(cvode_mem, ONE), "CVodeSetMaxStep") ||
      check_flag(CVodeSetProjFn(cvode_mem, proj), "CVodeSetProjFn") ||
      check_flag(CVodeSetProjFrequency(cvode_mem, freq),
                 "CVodeSetProjFrequency"))
  {
    return 1;
  }

  errs += check_schedule(cvode_mem, y, &data, freq);

  N_VConst(ONE, y);
  if (check_flag(CVodeReInit(cvode_mem, ZERO, y), "CVodeReInit")) { return 1; }

  errs += check_schedule(cvode_mem, y, &data, freq);

  CVodeFree(&cvode_mem);
  N_VDestroy(y);

  return errs;
}

static int test_history(SUNContext sunctx, int q)
{
  int i, k, flag;
  int order       = 0;
  int next_order  = 0;
  int errs        = 0;
  sunrealtype t   = ZERO;
  sunrealtype h   = ZERO;
  UserData data   = {ZERO, 0, SUNFALSE, SUNFALSE};
  N_Vector y      = N_VNew_Serial(2, sunctx);
  N_Vector dky    = N_VNew_Serial(2, sunctx);
  void* cvode_mem = CVodeCreate(CV_BDF, sunctx);
  sunrealtype times[MAX_ORDER + 1]; /* the most recent time is times[0] */
  sunrealtype coef[MAX_ORDER + 1];  /* derivatives of z divided by k!   */

  if (!y || !dky || !cvode_mem) { return 1; }

  NV_Ith_S(y, 0) = ONE;
  NV_Ith_S(y, 1) = ZERO;

  for (i = 0; i <= MAX_ORDER; i++) { times[i] = ZERO; }

  if (check_flag(CVodeInit(cvode_mem, f, ZERO, y), "CVodeInit") ||
      check_flag(CVodeSStolerances(cvode_mem, RTOL, ATOL),
                 "CVodeSStolerances") ||
      check_flag(CVDiag(cvode_mem), "CVDiag") ||
      check_flag(CVodeSetUserData(cvode_mem, &data), "CVodeSetUserData") ||
      check_flag(CVodeSetMaxOrd(cvode_mem, q), "CVodeSetMaxOrd") ||
      check_flag(CVodeSetProjFn(cvode_mem, proj), "CVodeSetProjFn") ||
      check_flag(CVodeSetProjErrEst(cvode_mem, SUNFALSE), "CVodeSetProjErrEst"))
  {
    return 1;
  }

  /* Integrate with a zero correction until the next step also has order q */
  for (i = 0; i < MAX_STEPS; i++)
  {
    flag = CVode(cvode_mem, SUN_RCONST(1000.0), y, &t, CV_ONE_STEP);
    if (check_flag(flag, "CVode")) { return 1; }

    for (k = MAX_ORDER; k > 0; k--) { times[k] = times[k - 1]; }
    times[0] = t;

    CVodeGetLastOrder(cvode_mem, &order);
    CVodeGetCurrentOrder(cvode_mem, &next_order);
    if (i >= q && order == q && next_order == q) { break; }
  }

  if (order != q || next_order != q)
  {
    fprintf(stderr, "ERROR: order %d not reached\n", q);
    return 1;
  }

  /* Take one step of half the proposed size with a correction of one */
  data.correction = ONE;
  CVodeGetCurrentStep(cvode_mem, &h);
  if (check_flag(CVodeSetStopTime(cvode_mem, t + HALF * h), "CVodeSetStopTime"))
  {
    return 1;
  }
  flag = CVode(cvode_mem, SUN_RCONST(1000.0), y, &t, CV_ONE_STEP);
  if (check_flag(flag, "CVode")) { return 1; }

  for (k = MAX_ORDER; k > 0; k--) { times[k] = times[k - 1]; }
  times[0] = t;

  CVodeGetLastOrder(cvode_mem, &order);
  if (order != q)
  {
    fprintf(stderr, "ERROR: the projected step has order %d, expected %d\n",
            order, q);
    return 1;
  }

  for (k = 0; k <= q; k++)
  {
    sunrealtype factorial = ONE;
    for (i = 2; i <= k; i++) { factorial *= (sunrealtype)i; }

    flag = CVodeGetDky(cvode_mem, t, k, dky);
    if (check_flag(flag, "CVodeGetDky")) { return 1; }
    coef[k] = NV_Ith_S(dky, 1) / factorial;
  }

  /* z must be one at the current time and zero at the previous q times */
  for (i = 0; i <= q; i++)
  {
    sunrealtype expected = (i == 0) ? ONE : ZERO;
    sunrealtype value    = coef[q];
    for (k = q - 1; k >= 0; k--)
    {
      value = value * (times[i] - times[0]) + coef[k];
    }

    if (!(SUNRabs(value - expected) <= TOL))
    {
      fprintf(stderr,
              "ERROR: order %d, %d steps back: z = %" GSYM ", expected %" GSYM
              "\n",
              q, i, value, expected);
      errs++;
    }
  }

  CVodeFree(&cvode_mem);
  N_VDestroy(y);
  N_VDestroy(dky);

  return errs;
}

int main(int argc, char* argv[])
{
  int q;
  int errs          = 0;
  SUNContext sunctx = NULL;

  if (SUNContext_Create(SUN_COMM_NULL, &sunctx)) { return 1; }

  errs += test_frequency(sunctx, 1);
  errs += test_frequency(sunctx, 3);
  errs += test_frequency(sunctx, 5);

  for (q = 1; q <= MAX_ORDER; q++) { errs += test_history(sunctx, q); }

  SUNContext_Free(&sunctx);

  if (errs)
  {
    printf("FAIL: %d errors\n", errs);
    return 1;
  }

  printf("SUCCESS\n");
  return 0;
}
