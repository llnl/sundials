/* -----------------------------------------------------------------------------
 * Programmer(s): Daniel R. Reynolds @ UMBC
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
 * Convergence-order test for the ROCK2 and ROCK4 methods in LSRKStep.
 *
 * The problem is the nonlinear, non-autonomous system y' = f(t,y) with
 *
 *   f1 = -(y1 - u1) - (y1 y2 - u1 u2) + sin(3 y2)/2 - sin(3 u2)/2 + u1'
 *   f2 = (y1^2 - u1^2)/2 - (y2 - u2) - (y2^2 - u2^2)/2 + u2'
 *
 * and exact solution y = u(t) = (2 + cos(t), 1 + sin(2t)/2). It is not stiff,
 * but the dominant eigenvalue function returns lambda = -Z/h, so that every
 * step uses the degree whose stability interval first contains h lambda.
 * This forces the stepper to use a chosen tabulated degree (the minimum, an
 * interior one, s = 200 and s = 500), which exercises the order conditions of
 * high-degree methods on a problem with nonzero elementary differentials and
 * explicit time dependence. For each method and degree the test checks:
 *
 *   1. the observed order of fixed-step global errors (q = 2 or 4);
 *   2. the observed order of the local error estimate after one adaptive step
 *      (p + 1 = 2 or 4);
 *   3. the observed order when LSRKStep is the inner stepper of an MRIStep
 *      method of the same order, split as y' = f_slow + f_fast with f_fast
 *      the first two terms of each component; this exercises the forcing and
 *      stage-time logic.
 *
 * The test also checks the stage limit set by LSRKStepSetMaxNumStages: a limit
 * below the smallest tabulated degree is an input error, a limit above the
 * largest tabulated degree uses at most that degree, and a fixed step that
 * would need more stages than the limit fails with ARK_MAX_STAGE_LIMIT_FAIL.
 * Finally, it checks that the method setters reject a method of the other
 * family (STS vs. SSP) and leave the current method in place, and that
 * switching from a ROCK method to an SSP method clears the ROCK settings.
 *
 * An observed order is the least-squares slope of log(error) against log(h)
 * over the NUM_FIT smallest step sizes whose errors lie above a roundoff
 * floor (FLOOR_FACTOR * s * uround per step), and it must be at least the
 * expected order minus ORDER_TOL. If too few errors lie above the floor (as
 * may happen in reduced precision), the case is skipped.
 * ---------------------------------------------------------------------------*/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "arkode/arkode_lsrkstep.h"
#include "arkode/arkode_lsrkstep_impl.h"
#include "arkode/arkode_mristep.h"
#include "nvector/nvector_serial.h"
#include "sundials/sundials_math.h"

/* Precision specific math function macros */
#if defined(SUNDIALS_DOUBLE_PRECISION)
#define SIN(x) (sin((x)))
#define COS(x) (cos((x)))
#define LOG(x) (log((x)))
#elif defined(SUNDIALS_SINGLE_PRECISION)
#define SIN(x) (sinf((x)))
#define COS(x) (cosf((x)))
#define LOG(x) (logf((x)))
#elif defined(SUNDIALS_EXTENDED_PRECISION)
#define SIN(x) (sinl((x)))
#define COS(x) (cosl((x)))
#define LOG(x) (logl((x)))
#endif

#define ZERO SUN_RCONST(0.0)
#define HALF SUN_RCONST(0.5)
#define ONE  SUN_RCONST(1.0)
#define TWO  SUN_RCONST(2.0)

#define T0 ZERO
#define TF ONE

/* step sizes H0 / 2^i, i = 0, ..., NUM_H - 1, and NUM_H_EMB for the local
   error estimate: for the lowest ROCK4 degree its O(h^5) term is large, so
   the estimate reaches its asymptotic O(h^4) regime only for h < 0.01 */
#define H0        SUN_RCONST(0.2)
#define NUM_H     5
#define NUM_H_EMB 8
#define NUM_FIT   4

/* the inner MRI step size is the outer one divided by INNER_RATIO */
#define INNER_RATIO SUN_RCONST(4.0)

#define ORDER_TOL    SUN_RCONST(0.2)
#define FLOOR_FACTOR SUN_RCONST(10.0)

/* -----------------------------------------------------------------------------
 * Problem definition
 * ---------------------------------------------------------------------------*/

/* user data: lambda = -Z/h for the dominant eigenvalue function */
typedef struct
{
  sunrealtype Z, h;
} dom_eig_data;

static void exact(sunrealtype t, sunrealtype* u, sunrealtype* up)
{
  u[0]  = TWO + COS(t);
  u[1]  = ONE + HALF * SIN(TWO * t);
  up[0] = -SIN(t);
  up[1] = COS(TWO * t);
}

static int f_fast(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  const sunrealtype* Y = N_VGetArrayPointer(y);
  sunrealtype* dY      = N_VGetArrayPointer(ydot);
  sunrealtype u[2], up[2];
  exact(t, u, up);
  dY[0] = -(Y[0] - u[0]) - (Y[0] * Y[1] - u[0] * u[1]);
  dY[1] = HALF * (Y[0] * Y[0] - u[0] * u[0]) - (Y[1] - u[1]);
  return 0;
}

static int f_slow(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  const sunrealtype* Y = N_VGetArrayPointer(y);
  sunrealtype* dY      = N_VGetArrayPointer(ydot);
  sunrealtype u[2], up[2];
  exact(t, u, up);
  dY[0] = HALF * (SIN(3 * Y[1]) - SIN(3 * u[1])) + up[0];
  dY[1] = -HALF * (Y[1] * Y[1] - u[1] * u[1]) + up[1];
  return 0;
}

static int f_full(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  sunrealtype* dY = N_VGetArrayPointer(ydot);
  sunrealtype slow[2];
  N_Vector tmp = N_VClone(y);
  if (tmp == NULL) { return -1; }
  f_slow(t, y, tmp, user_data);
  slow[0] = NV_Ith_S(tmp, 0);
  slow[1] = NV_Ith_S(tmp, 1);
  N_VDestroy(tmp);
  f_fast(t, y, ydot, user_data);
  dY[0] += slow[0];
  dY[1] += slow[1];
  return 0;
}

static int dom_eig(sunrealtype t, N_Vector y, N_Vector fn, sunrealtype* lambdaR,
                   sunrealtype* lambdaI, void* user_data, N_Vector temp1,
                   N_Vector temp2, N_Vector temp3)
{
  const dom_eig_data* data = (const dom_eig_data*)user_data;
  *lambdaR                 = -data->Z / data->h;
  *lambdaI                 = ZERO;
  return 0;
}

static sunrealtype max_error(sunrealtype t, N_Vector y)
{
  sunrealtype u[2], up[2];
  exact(t, u, up);
  return SUNMAX(SUNRabs(NV_Ith_S(y, 0) - u[0]), SUNRabs(NV_Ith_S(y, 1) - u[1]));
}

/* -----------------------------------------------------------------------------
 * Integrator setup and runs
 * ---------------------------------------------------------------------------*/

/* Creates an LSRKStep ROCK integrator whose dominant eigenvalue function
   forces the degree selected by data->Z for steps of size data->h. */
static void* create_lsrk(SUNContext ctx, ARKRhsFn f, N_Vector y,
                         ARKODE_LSRKMethodType method, dom_eig_data* data)
{
  void* mem = LSRKStepCreateSTS(f, T0, y, ctx);
  if (mem == NULL) { return NULL; }
  int flag = LSRKStepSetSTSMethod(mem, method);
  flag |= LSRKStepSetDomEigFn(mem, dom_eig);
  flag |= LSRKStepSetDomEigSafetyFactor(mem, ONE);
  flag |= LSRKStepSetMaxNumStages(mem, 500);
  flag |= ARKodeSetUserData(mem, data);
  flag |= ARKodeSetMaxNumSteps(mem, 100000);
  if (flag)
  {
    ARKodeFree(&mem);
    return NULL;
  }
  return mem;
}

static void set_exact(sunrealtype t, N_Vector y)
{
  sunrealtype u[2], up[2];
  exact(t, u, up);
  NV_Ith_S(y, 0) = u[0];
  NV_Ith_S(y, 1) = u[1];
}

/* fixed-step global error at TF; returns a negative value on failure */
static sunrealtype run_fixed(SUNContext ctx, ARKODE_LSRKMethodType method,
                             sunrealtype Z, sunrealtype h, int* stages)
{
  dom_eig_data data = {Z, h};
  N_Vector y        = N_VNew_Serial(2, ctx);
  if (y == NULL) { return -ONE; }
  set_exact(T0, y);
  void* mem       = create_lsrk(ctx, f_full, y, method, &data);
  sunrealtype err = -ONE;
  sunrealtype t;
  if (mem != NULL && ARKodeSetFixedStep(mem, h) == ARK_SUCCESS &&
      ARKodeEvolve(mem, TF, y, &t, ARK_NORMAL) == ARK_SUCCESS &&
      LSRKStepGetMaxNumStages(mem, stages) == ARK_SUCCESS)
  {
    err = max_error(t, y);
  }
  ARKodeFree(&mem);
  N_VDestroy(y);
  return err;
}

/* local error estimate from one adaptive step of size h from T0 */
static sunrealtype run_embedding(SUNContext ctx, ARKODE_LSRKMethodType method,
                                 sunrealtype Z, sunrealtype h, int* stages)
{
  dom_eig_data data = {Z, h};
  N_Vector y        = N_VNew_Serial(2, ctx);
  N_Vector ele      = N_VNew_Serial(2, ctx);
  if (y == NULL || ele == NULL)
  {
    N_VDestroy(y);
    N_VDestroy(ele);
    return -ONE;
  }
  set_exact(T0, y);
  void* mem       = create_lsrk(ctx, f_full, y, method, &data);
  sunrealtype err = -ONE;
  sunrealtype t, hlast;
  long int nsteps;
  /* loose tolerances, so that the first step of size h is accepted */
  if (mem != NULL && ARKodeSStolerances(mem, ONE, ONE) == ARK_SUCCESS &&
      ARKodeSetInitStep(mem, h) == ARK_SUCCESS &&
      ARKodeEvolve(mem, TF, y, &t, ARK_ONE_STEP) == ARK_SUCCESS &&
      ARKodeGetNumSteps(mem, &nsteps) == ARK_SUCCESS && nsteps == 1 &&
      ARKodeGetLastStep(mem, &hlast) == ARK_SUCCESS && hlast == h &&
      ARKodeGetEstLocalErrors(mem, ele) == ARK_SUCCESS &&
      LSRKStepGetMaxNumStages(mem, stages) == ARK_SUCCESS)
  {
    err = N_VMaxNorm(ele);
  }
  ARKodeFree(&mem);
  N_VDestroy(y);
  N_VDestroy(ele);
  return err;
}

/* fixed-step global error at TF for MRIStep with a ROCK inner stepper */
static sunrealtype run_mri(SUNContext ctx, ARKODE_LSRKMethodType method,
                           ARKODE_MRITableID mri_method, sunrealtype Z,
                           sunrealtype H, int* stages)
{
  const sunrealtype h_inner   = H / INNER_RATIO;
  dom_eig_data data           = {Z, h_inner};
  N_Vector y                  = N_VNew_Serial(2, ctx);
  MRIStepInnerStepper stepper = NULL;
  MRIStepCoupling coupling    = NULL;
  void* outer_mem             = NULL;
  sunrealtype err             = -ONE;
  sunrealtype t;
  if (y == NULL) { return -ONE; }
  set_exact(T0, y);

  void* inner_mem = create_lsrk(ctx, f_fast, y, method, &data);
  if (inner_mem == NULL || ARKodeSetFixedStep(inner_mem, h_inner) ||
      ARKodeCreateMRIStepInnerStepper(inner_mem, &stepper))
  {
    goto cleanup;
  }
  outer_mem = MRIStepCreate(f_slow, NULL, T0, y, stepper, ctx);
  coupling  = MRIStepCoupling_LoadTable(mri_method);
  if (outer_mem == NULL || coupling == NULL ||
      MRIStepSetCoupling(outer_mem, coupling) ||
      ARKodeSetFixedStep(outer_mem, H) || ARKodeSetMaxNumSteps(outer_mem, 100000))
  {
    goto cleanup;
  }
  if (ARKodeEvolve(outer_mem, TF, y, &t, ARK_NORMAL) == ARK_SUCCESS &&
      LSRKStepGetMaxNumStages(inner_mem, stages) == ARK_SUCCESS)
  {
    err = max_error(t, y);
  }

cleanup:
  MRIStepCoupling_Free(coupling);
  ARKodeFree(&outer_mem);
  MRIStepInnerStepper_Free(&stepper);
  ARKodeFree(&inner_mem);
  N_VDestroy(y);
  return err;
}

/* -----------------------------------------------------------------------------
 * Order checks
 * ---------------------------------------------------------------------------*/

typedef enum
{
  RUN_FIXED,
  RUN_EMBEDDING,
  RUN_MRI
} run_type;

/* Runs one convergence study; returns 1 on failure and 0 otherwise. */
static int check_order(SUNContext ctx, ARKODE_LSRKMethodType method,
                       ARKODE_MRITableID mri_method, run_type type,
                       sunrealtype Z, int s, int expected, const char* label)
{
  const int num_h = (type == RUN_EMBEDDING) ? NUM_H_EMB : NUM_H;
  sunrealtype h[NUM_H_EMB], err[NUM_H_EMB], floor[NUM_H_EMB];

  printf("  %s, s = %i:\n", label, s);
  for (int i = 0; i < num_h; i++)
  {
    int stages = 0;
    h[i]       = H0 / SUNRpowerI(TWO, i);
    /* roundoff accumulates over the steps of a global error */
    floor[i] = FLOOR_FACTOR * s * SUN_UNIT_ROUNDOFF *
               ((type == RUN_EMBEDDING) ? ONE : SUNRceil((TF - T0) / h[i]));
    switch (type)
    {
    case RUN_FIXED: err[i] = run_fixed(ctx, method, Z, h[i], &stages); break;
    case RUN_EMBEDDING:
      err[i] = run_embedding(ctx, method, Z, h[i], &stages);
      break;
    case RUN_MRI:
      err[i] = run_mri(ctx, method, mri_method, Z, h[i], &stages);
      break;
    }
    if (err[i] < ZERO)
    {
      printf("    h = %.4e: integration failed\n", (double)h[i]);
      return 1;
    }
    /* inner MRI steps end at the MRI stage times, so some are shorter than
       h / INNER_RATIO and use lower degrees */
    if ((type == RUN_MRI) ? (stages > s) : (stages != s))
    {
      printf("    h = %.4e: used at most %i stages, expected %s%i\n",
             (double)h[i], stages, (type == RUN_MRI) ? "at most " : "", s);
      return 1;
    }
    printf("    h = %.4e  error = %.4e", (double)h[i], (double)err[i]);
    if (i > 0 && err[i] > ZERO)
    {
      printf("  ratio order = %.3f",
             (double)(LOG(err[i - 1] / err[i]) / LOG(TWO)));
    }
    printf("\n");
  }

  /* least-squares slope over the NUM_FIT smallest step sizes with errors
     above the floor */
  sunrealtype sx = ZERO, sy = ZERO, sxx = ZERO, sxy = ZERO;
  int npts = 0;
  for (int i = num_h - 1; i >= 0 && npts < NUM_FIT; i--)
  {
    if (err[i] <= floor[i]) { continue; }
    const sunrealtype x = LOG(h[i]);
    const sunrealtype y = LOG(err[i]);
    sx += x;
    sy += y;
    sxx += x * x;
    sxy += x * y;
    npts++;
  }
  if (npts < 3)
  {
    printf("    skipped: errors are at the roundoff floor\n");
    return 0;
  }
  const sunrealtype order = (npts * sxy - sx * sy) / (npts * sxx - sx * sx);
  const int fail          = order < expected - ORDER_TOL;
  printf("    observed order %.3f, expected %i: %s\n", (double)order, expected,
         fail ? "FAILED" : "PASSED");
  return fail;
}

static int check_method(SUNContext ctx, ARKODE_LSRKMethodType method,
                        ARKODE_MRITableID mri_method, const char* name)
{
  /* read the tabulated degrees and stability intervals */
  N_Vector y = N_VNew_Serial(2, ctx);
  if (y == NULL) { return 1; }
  set_exact(T0, y);
  dom_eig_data data = {ONE, ONE};
  void* mem         = create_lsrk(ctx, f_full, y, method, &data);
  if (mem == NULL)
  {
    N_VDestroy(y);
    return 1;
  }
  const ARKodeLSRKStepMem step_mem = (ARKodeLSRKStepMem)((ARKodeMem)mem)->step_mem;
  const int q           = step_mem->rock->order;
  const int ndeg        = step_mem->rock->num_degrees;
  const int* degrees    = step_mem->rock->degrees;
  const sunrealtype* ls = step_mem->rock->ls;

  /* target degrees: the minimum, an interior one, s = 200 and s = 500 */
  const int targets[4] = {degrees[0], degrees[ndeg / 4], 200, 500};
  int fails            = 0;
  printf("%s:\n", name);
  for (int k = 0; k < 4; k++)
  {
    int idx = 0;
    while (idx < ndeg && degrees[idx] != targets[k]) { idx++; }
    if (idx == ndeg)
    {
      printf("  degree %i is not tabulated\n", targets[k]);
      fails++;
      continue;
    }

    /* h |lambda| = Z lies between l_s of the previous degree and this one */
    const sunrealtype Z = (idx == 0) ? HALF * ls[0]
                                     : HALF * (ls[idx - 1] + ls[idx]);
    fails += check_order(ctx, method, mri_method, RUN_FIXED, Z, targets[k], q,
                         "fixed step");
    fails += check_order(ctx, method, mri_method, RUN_EMBEDDING, Z, targets[k],
                         q, "embedding");
    fails += check_order(ctx, method, mri_method, RUN_MRI, Z, targets[k], q,
                         "MRI inner stepper");
  }

  ARKodeFree(&mem);
  N_VDestroy(y);
  return fails;
}

/* One fixed step of size h with h |lambda| = Z and the given stage limit;
   returns the ARKodeEvolve flag and the number of stages used. */
static int run_stage_limit(SUNContext ctx, ARKODE_LSRKMethodType method,
                           int stage_limit, sunrealtype Z, int* stages)
{
  const sunrealtype h = SUN_RCONST(0.01);
  dom_eig_data data   = {Z, h};
  N_Vector y          = N_VNew_Serial(2, ctx);
  if (y == NULL) { return ARK_MEM_FAIL; }
  set_exact(T0, y);
  int flag  = ARK_MEM_FAIL;
  void* mem = create_lsrk(ctx, f_full, y, method, &data);
  *stages   = 0;
  if (mem != NULL)
  {
    sunrealtype t;
    flag = LSRKStepSetMaxNumStages(mem, stage_limit);
    if (flag == ARK_SUCCESS) { flag = ARKodeSetFixedStep(mem, h); }
    if (flag == ARK_SUCCESS)
    {
      flag = ARKodeEvolve(mem, T0 + h, y, &t, ARK_NORMAL);
    }
    if (flag == ARK_SUCCESS) { flag = LSRKStepGetMaxNumStages(mem, stages); }
  }
  ARKodeFree(&mem);
  N_VDestroy(y);
  return flag;
}

/* Checks the handling of the stage limit; returns the number of failures. */
static int check_stage_limits(SUNContext ctx, ARKODE_LSRKMethodType method,
                              const char* name)
{
  /* read the tabulated degrees and stability intervals */
  N_Vector y = N_VNew_Serial(2, ctx);
  if (y == NULL) { return 1; }
  set_exact(T0, y);
  dom_eig_data data = {ONE, ONE};
  void* mem         = create_lsrk(ctx, f_full, y, method, &data);
  if (mem == NULL)
  {
    N_VDestroy(y);
    return 1;
  }
  const ARKodeLSRKStepMem step_mem = (ARKodeLSRKStepMem)((ARKodeMem)mem)->step_mem;
  const int ndeg         = step_mem->rock->num_degrees;
  const int* degrees     = step_mem->rock->degrees;
  const sunrealtype* ls  = step_mem->rock->ls;
  const int smin         = degrees[0];
  const int smax         = degrees[ndeg - 1];
  const sunrealtype Zmax = HALF * (ls[ndeg - 2] + ls[ndeg - 1]);
  const sunrealtype Zmid = HALF * (ls[2] + ls[3]);
  const int slow         = degrees[2];

  int fails = 0;
  int stages;
  int flag;
  printf("%s stage limits:\n", name);

  /* a limit below the smallest degree is an input error (reported on stderr) */
  flag = run_stage_limit(ctx, method, smin - 1, ONE, &stages);
  printf("  limit %i: flag = %i (expected %i)\n", smin - 1, flag, ARK_ILL_INPUT);
  if (flag != ARK_ILL_INPUT) { fails++; }

  /* a limit above the largest degree uses at most that degree */
  flag = run_stage_limit(ctx, method, 2 * smax, Zmax, &stages);
  printf("  limit %i: flag = %i, stages = %i (expected %i, %i)\n", 2 * smax,
         flag, stages, ARK_SUCCESS, smax);
  if (flag != ARK_SUCCESS || stages != smax) { fails++; }

  /* a fixed step that needs more stages than the limit fails (reported on
     stderr) */
  flag = run_stage_limit(ctx, method, slow, Zmid, &stages);
  printf("  limit %i: flag = %i (expected %i)\n", slow, flag,
         ARK_MAX_STAGE_LIMIT_FAIL);
  if (flag != ARK_MAX_STAGE_LIMIT_FAIL) { fails++; }

  ARKodeFree(&mem);
  N_VDestroy(y);
  return fails;
}

/* Takes one fixed step of size 0.01 from T0 with the method currently set in
   mem; returns the ARKodeEvolve flag and the largest number of STS stages
   used (SSP methods do not update this count). */
static int run_one_step(void* mem, N_Vector y, int* stages)
{
  const sunrealtype h = SUN_RCONST(0.01);
  sunrealtype t;
  *stages  = 0;
  int flag = ARKodeSetFixedStep(mem, h);
  if (flag == ARK_SUCCESS)
  {
    flag = ARKodeEvolve(mem, T0 + h, y, &t, ARK_NORMAL);
  }
  if (flag == ARK_SUCCESS) { flag = LSRKStepGetMaxNumStages(mem, stages); }
  return flag;
}

/* Checks LSRKStepSetSTSMethod and LSRKStepSetSSPMethod on an integrator that
   uses the given ROCK method; returns the number of failures. */
static int check_method_setters(SUNContext ctx, ARKODE_LSRKMethodType method,
                                const char* name)
{
  const sunrealtype h = SUN_RCONST(0.01);
  dom_eig_data data   = {ONE, h};
  N_Vector y          = N_VNew_Serial(2, ctx);
  if (y == NULL) { return 1; }

  int fails = 0;
  int stages;
  int flag;
  printf("%s method setters:\n", name);

  /* methods of the other family are rejected (reported on stderr), and the
     ROCK method is still used */
  set_exact(T0, y);
  void* mem = create_lsrk(ctx, f_full, y, method, &data);
  if (mem == NULL)
  {
    N_VDestroy(y);
    return 1;
  }
  const int flag_sts = LSRKStepSetSTSMethod(mem, ARKODE_LSRK_SSP_S_2);
  const int flag_ssp = LSRKStepSetSSPMethod(mem, ARKODE_LSRK_ROCK_2);
  flag               = run_one_step(mem, y, &stages);
  printf("  SetSTSMethod(SSP_S_2) = %i, SetSSPMethod(ROCK_2) = %i (expected "
         "%i, %i)\n",
         flag_sts, flag_ssp, ARK_ILL_INPUT, ARK_ILL_INPUT);
  printf("  then one step: flag = %i, stages = %i (expected %i, %s stages)\n",
         flag, stages, ARK_SUCCESS, name);
  if (flag_sts != ARK_ILL_INPUT || flag_ssp != ARK_ILL_INPUT) { fails++; }
  if (flag != ARK_SUCCESS ||
      stages < ((ARKodeLSRKStepMem)((ARKodeMem)mem)->step_mem)->rock->degrees[0])
  {
    fails++;
  }
  ARKodeFree(&mem);

  /* switching to an SSP method clears the ROCK settings, so a stage limit
     below the smallest ROCK degree is not an error */
  set_exact(T0, y);
  mem = create_lsrk(ctx, f_full, y, method, &data);
  if (mem == NULL)
  {
    N_VDestroy(y);
    return fails + 1;
  }
  flag = LSRKStepSetSSPMethod(mem, ARKODE_LSRK_SSP_S_2);
  if (flag == ARK_SUCCESS) { flag = LSRKStepSetMaxNumStages(mem, 2); }
  if (flag == ARK_SUCCESS) { flag = run_one_step(mem, y, &stages); }
  printf("  SSP_S_2 with stage limit 2: flag = %i (expected %i)\n", flag,
         ARK_SUCCESS);
  if (flag != ARK_SUCCESS) { fails++; }
  ARKodeFree(&mem);

  N_VDestroy(y);
  return fails;
}

int main(void)
{
  SUNContext ctx = NULL;
  if (SUNContext_Create(SUN_COMM_NULL, &ctx)) { return 1; }

  int fails = check_method(ctx, ARKODE_LSRK_ROCK_2, ARKODE_MRI_GARK_ERK22a,
                           "ROCK2");
  fails += check_method(ctx, ARKODE_LSRK_ROCK_4, ARKODE_MRI_GARK_ERK45a, "ROCK4");
  fails += check_stage_limits(ctx, ARKODE_LSRK_ROCK_2, "ROCK2");
  fails += check_stage_limits(ctx, ARKODE_LSRK_ROCK_4, "ROCK4");
  fails += check_method_setters(ctx, ARKODE_LSRK_ROCK_2, "ROCK2");
  fails += check_method_setters(ctx, ARKODE_LSRK_ROCK_4, "ROCK4");

  SUNContext_Free(&ctx);

  if (fails) { printf("FAILED with %i failures\n", fails); }
  else { printf("SUCCESS\n"); }
  return fails ? 1 : 0;
}
