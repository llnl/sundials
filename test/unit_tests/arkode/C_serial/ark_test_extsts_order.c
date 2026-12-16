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
 * Convergence-order test for ExtSTS methods (MRIStepCreateExtSTS) with each
 * LSRKStep STS method as the inner method.
 *
 * The test simulates the 1D advection-diffusion-reaction problem
 *
 *    u_t = d u_xx - c u_x - k u^2 + s(x,t)
 *
 * for t in [0, 1], x in [0, 1), with periodic boundary conditions,
 * d = 0.01, c = 1 and k = 1. The spatial derivatives are computed using
 * second-order centered differences on N = 32 uniform cells, x_i = i/N.
 * The source s is computed from the discretized equations, so that
 *
 *    u_i(t) = 1 + sin(2 pi x_i - t)/2 + sin(t)/5
 *
 * solves the semi-discrete system exactly; the errors are therefore purely
 * temporal. Diffusion is the STS (fast) term; advection and the source are
 * explicit slow terms, and the reaction is either an implicit slow term
 * (IMEX-MRI-GARK4) or explicit (MRI-GARK-ERK45a).
 *
 * Each ExtSTS inner solve is a single STS step. Since RKC, RKL and ROCK2 are
 * second order, the ExtSTS method is second order with them, but fourth order
 * with ROCK4 and a fourth-order MRI coupling. The test checks both: the
 * observed order is at least 4 - ORDER_TOL with ROCK4, and within ORDER_TOL
 * of 2 with the others.
 *
 * The diffusion spectral radius is 4 d N^2, about 41, so h lambda stays
 * moderate. On stiffer problems the ROCK4 finishing procedure amplifies
 * polynomial forcing terms of degree two and higher by a factor that grows
 * like |h lambda|, so fourth order is then observed only for small step
 * sizes.
 * ---------------------------------------------------------------------------*/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "arkode/arkode_lsrkstep.h"
#include "arkode/arkode_mristep.h"
#include "nvector/nvector_serial.h"
#include "sundials/sundials_math.h"
#include "sunlinsol/sunlinsol_dense.h"
#include "sunmatrix/sunmatrix_dense.h"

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
#define PI   SUN_RCONST(3.141592653589793238462643383279502884)

/* problem parameters */
#define NCELLS 32
#define DIFF   SUN_RCONST(0.01) /* d */
#define ADV    SUN_RCONST(1.0)  /* c */
#define RXN    SUN_RCONST(1.0)  /* k */
#define T0     ZERO
#define TF     ONE

/* step sizes H0 / 2^i, i = 0, ..., NUM_H - 1; the observed order is the
   least-squares slope over the last NUM_FIT of them */
#define H0        SUN_RCONST(0.1)
#define NUM_H     5
#define NUM_FIT   4
#define ORDER_TOL SUN_RCONST(0.25)

/* user data: whether the reaction is treated implicitly */
typedef struct
{
  sunbooleantype implicit_rxn;
} UserData;

/* -----------------------------------------------------------------------------
 * Problem definition
 * ---------------------------------------------------------------------------*/

static const sunrealtype dx = ONE / NCELLS;

static sunrealtype exact(sunrealtype t, int i)
{
  return ONE + HALF * SIN(TWO * PI * i * dx - t) + SIN(t) / 5;
}

static sunrealtype exact_dt(sunrealtype t, int i)
{
  return -HALF * COS(TWO * PI * i * dx - t) + COS(t) / 5;
}

/* periodic centered second and first differences of an array */
static sunrealtype lap(const sunrealtype* u, int i)
{
  const int il = (i + NCELLS - 1) % NCELLS;
  const int ir = (i + 1) % NCELLS;
  return (u[il] - TWO * u[i] + u[ir]) / (dx * dx);
}

static sunrealtype grad(const sunrealtype* u, int i)
{
  const int il = (i + NCELLS - 1) % NCELLS;
  const int ir = (i + 1) % NCELLS;
  return (u[ir] - u[il]) / (TWO * dx);
}

/* fast STS term: diffusion */
static int f_diff(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  const sunrealtype* u = N_VGetArrayPointer(y);
  sunrealtype* du      = N_VGetArrayPointer(ydot);
  for (int i = 0; i < NCELLS; i++) { du[i] = DIFF * lap(u, i); }
  return 0;
}

/* explicit slow term: advection, source, and (if explicit) reaction */
static int f_expl(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  const UserData* udata = (const UserData*)user_data;
  const sunrealtype* u  = N_VGetArrayPointer(y);
  sunrealtype* du       = N_VGetArrayPointer(ydot);
  sunrealtype ue[NCELLS];
  for (int i = 0; i < NCELLS; i++) { ue[i] = exact(t, i); }
  for (int i = 0; i < NCELLS; i++)
  {
    const sunrealtype source = exact_dt(t, i) - DIFF * lap(ue, i) +
                               ADV * grad(ue, i) + RXN * ue[i] * ue[i];
    du[i] = -ADV * grad(u, i) + source;
    if (!udata->implicit_rxn) { du[i] -= RXN * u[i] * u[i]; }
  }
  return 0;
}

/* implicit slow term: reaction */
static int f_impl(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  const sunrealtype* u = N_VGetArrayPointer(y);
  sunrealtype* du      = N_VGetArrayPointer(ydot);
  for (int i = 0; i < NCELLS; i++) { du[i] = -RXN * u[i] * u[i]; }
  return 0;
}

static int J_impl(sunrealtype t, N_Vector y, N_Vector fy, SUNMatrix J,
                  void* user_data, N_Vector tmp1, N_Vector tmp2, N_Vector tmp3)
{
  const sunrealtype* u = N_VGetArrayPointer(y);
  SUNMatZero(J);
  for (int i = 0; i < NCELLS; i++)
  {
    SM_ELEMENT_D(J, i, i) = -TWO * RXN * u[i];
  }
  return 0;
}

/* dominant eigenvalue of the diffusion term */
static int dom_eig(sunrealtype t, N_Vector y, N_Vector fn, sunrealtype* lambdaR,
                   sunrealtype* lambdaI, void* user_data, N_Vector temp1,
                   N_Vector temp2, N_Vector temp3)
{
  *lambdaR = -SUN_RCONST(4.0) * DIFF / (dx * dx);
  *lambdaI = ZERO;
  return 0;
}

/* -----------------------------------------------------------------------------
 * Convergence study
 * ---------------------------------------------------------------------------*/

/* max-norm error at TF for one fixed step size; negative on failure */
static sunrealtype run(SUNContext ctx, ARKODE_LSRKMethodType sts_method,
                       ARKODE_MRITableID mri_method,
                       sunbooleantype implicit_rxn, sunrealtype H)
{
  UserData udata     = {implicit_rxn};
  N_Vector y         = N_VNew_Serial(NCELLS, ctx);
  SUNMatrix A        = NULL;
  SUNLinearSolver LS = NULL;
  MRIStepCoupling C  = NULL;
  void* arkode_mem   = NULL;
  void* sts_mem      = NULL;
  sunrealtype err    = -ONE;
  sunrealtype t;
  if (y == NULL) { return -ONE; }
  for (int i = 0; i < NCELLS; i++) { NV_Ith_S(y, i) = exact(T0, i); }

  arkode_mem = MRIStepCreateExtSTS(f_diff, f_expl, implicit_rxn ? f_impl : NULL,
                                   T0, y, ctx);
  if (arkode_mem == NULL) { goto cleanup; }
  if (MRIStepGetSTS(arkode_mem, &sts_mem) ||
      LSRKStepSetSTSMethod(sts_mem, sts_method) ||
      LSRKStepSetDomEigFn(sts_mem, dom_eig) ||
      ARKodeSetUserData(arkode_mem, &udata))
  {
    goto cleanup;
  }

  C = MRIStepCoupling_LoadTable(mri_method);
  if (C == NULL || MRIStepSetCoupling(arkode_mem, C)) { goto cleanup; }

  /* tight tolerances so that the implicit solves do not limit the accuracy */
  if (ARKodeSetFixedStep(arkode_mem, H) ||
      ARKodeSStolerances(arkode_mem, SUN_RCONST(1.0e-10), SUN_RCONST(1.0e-10)) ||
      ARKodeSetMaxNumSteps(arkode_mem, 100000))
  {
    goto cleanup;
  }
  if (implicit_rxn)
  {
    /* with fixed steps a failed implicit solve is fatal, so update the
       Jacobian at every step and allow more Newton iterations */
    A  = SUNDenseMatrix(NCELLS, NCELLS, ctx);
    LS = SUNLinSol_Dense(y, A, ctx);
    if (A == NULL || LS == NULL || ARKodeSetLinearSolver(arkode_mem, LS, A) ||
        ARKodeSetJacFn(arkode_mem, J_impl) ||
        ARKodeSetLSetupFrequency(arkode_mem, 1) ||
        ARKodeSetMaxNonlinIters(arkode_mem, 10))
    {
      goto cleanup;
    }
  }

  if (ARKodeEvolve(arkode_mem, TF, y, &t, ARK_NORMAL) == ARK_SUCCESS)
  {
    err = ZERO;
    for (int i = 0; i < NCELLS; i++)
    {
      err = SUNMAX(err, SUNRabs(NV_Ith_S(y, i) - exact(t, i)));
    }
  }

cleanup:
  MRIStepCoupling_Free(C);
  ARKodeFree(&arkode_mem);
  SUNLinSolFree(LS);
  SUNMatDestroy(A);
  N_VDestroy(y);
  return err;
}

/* Runs one convergence study: integrates with the step sizes H0 / 2^i,
   i = 0, ..., NUM_H - 1, estimates the order of convergence, and compares it
   with the expected order. Returns 1 on failure and 0 otherwise. */
static int check_order(SUNContext ctx, ARKODE_LSRKMethodType sts_method,
                       const char* sts_name, ARKODE_MRITableID mri_method,
                       const char* mri_name, sunbooleantype implicit_rxn,
                       int expected)
{
  sunrealtype h[NUM_H], err[NUM_H];
  printf("%s with %s:\n", sts_name, mri_name);

  /* errors for successively halved step sizes; any failed run fails the
     test, since all of these step sizes are expected to be stable */
  for (int i = 0; i < NUM_H; i++)
  {
    h[i]   = H0 / SUNRpowerI(TWO, i);
    err[i] = run(ctx, sts_method, mri_method, implicit_rxn, h[i]);
    if (err[i] <= ZERO)
    {
      printf("  H = %.4e: integration failed\n", (double)h[i]);
      return 1;
    }
    printf("  H = %.4e  error = %.4e", (double)h[i], (double)err[i]);

    /* order estimate from this and the previous step size (printed for
       information only) */
    if (i > 0)
    {
      printf("  ratio order = %.3f",
             (double)(LOG(err[i - 1] / err[i]) / LOG(TWO)));
    }
    printf("\n");
  }

  /* The observed order is the slope of the least-squares line through
     (log h, log err) for the NUM_FIT smallest step sizes; the largest step
     size is omitted, since it may not yet be in the asymptotic regime. The
     sums below give the slope of the normal equations,
     (n sum xy - sum x sum y) / (n sum xx - (sum x)^2), n = NUM_FIT. */
  sunrealtype sx = ZERO, sy = ZERO, sxx = ZERO, sxy = ZERO;
  for (int i = NUM_H - NUM_FIT; i < NUM_H; i++)
  {
    const sunrealtype x = LOG(h[i]);
    const sunrealtype y = LOG(err[i]);
    sx += x;
    sy += y;
    sxx += x * x;
    sxy += x * y;
  }
  const sunrealtype order = (NUM_FIT * sxy - sx * sy) / (NUM_FIT * sxx - sx * sx);

  /* Fourth order (ROCK4) is a lower bound: a higher observed order only means
     that the error constant of the leading term is small. Second order is
     checked from both sides: the upper bound confirms that the ExtSTS order
     is limited by the second-order inner method, i.e., that this problem
     detects the inner method's order. */
  const int fail = (expected == 4) ? (order < expected - ORDER_TOL)
                                   : (order > expected + ORDER_TOL ||
                                      order < expected - ORDER_TOL);
  printf("  observed order %.3f, expected %i: %s\n", (double)order, expected,
         fail ? "FAILED" : "PASSED");
  return fail;
}

int main(void)
{
  SUNContext ctx = NULL;
  if (SUNContext_Create(SUN_COMM_NULL, &ctx)) { return 1; }

  /* the STS methods tested as the inner (fast) method */
  const ARKODE_LSRKMethodType sts_methods[4] = {ARKODE_LSRK_RKC_2,
                                                ARKODE_LSRK_RKL_2,
                                                ARKODE_LSRK_ROCK_2,
                                                ARKODE_LSRK_ROCK_4};
  const char* sts_names[4] = {"RKC2", "RKL2", "ROCK2", "ROCK4"};

  /* Each STS method is paired with two fourth-order MRI couplings: an
     IMEX coupling with an implicit reaction, and an explicit coupling with
     an explicit reaction. Since each inner solve is a single STS step, the
     ExtSTS method has the smaller of the two orders: 4 with ROCK4 and 2
     with the second-order methods. */
  int fails = 0;
  for (int k = 0; k < 4; k++)
  {
    const int expected = (sts_methods[k] == ARKODE_LSRK_ROCK_4) ? 4 : 2;
    fails += check_order(ctx, sts_methods[k], sts_names[k], ARKODE_IMEX_MRI_GARK4,
                         "IMEX-MRI-GARK4", SUNTRUE, expected);
    fails += check_order(ctx, sts_methods[k], sts_names[k],
                         ARKODE_MRI_GARK_ERK45a, "MRI-GARK-ERK45a", SUNFALSE,
                         expected);
  }

  SUNContext_Free(&ctx);

  if (fails) { printf("FAILED with %i failures\n", fails); }
  else { printf("SUCCESS\n"); }
  return fails ? 1 : 0;
}
