/* -----------------------------------------------------------------------------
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
 * Unit test checking that every SPRK table attains its stated order on a
 * problem with a time-dependent force (the forced pendulum)
 *
 *   q' = p,  p' = -sin(q) + cos(2 t + 0.7) / 2,  q(0) = 1.1,  p(0) = 0.3
 *
 * integrated with fixed steps to t = 1 and compared against a high-precision
 * reference solution. Also checks conservation order for the unforced pendulum
 * by measuring the maximum drift in H = p^2 / 2 + 1 - cos(q) through t = 4.
 * Conservation order refers to how this drift decreases with step size, not
 * exact energy preservation by the numerical method.
 * Run with the argument 1 to use compensated summation.
 * ---------------------------------------------------------------------------*/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "arkode/arkode_sprkstep.h"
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

/* y = [p, q] */

static int prerhs_count = 0;

static int prerhs(sunrealtype t, N_Vector y, void* user_data)
{
  (void)t;
  (void)y;
  (void)user_data;
  prerhs_count++;
  return 0;
}

/* f1 = -dV/dq updates momentum. The time-dependent term makes the solution
 * sensitive to the stage times used for force evaluations. User data selects
 * the unforced problem for which the Hamiltonian is constant. */
static int force(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  sunrealtype* yd = N_VGetArrayPointer(y);
  sunrealtype* fd = N_VGetArrayPointer(ydot);
  fd[0]           = -SIN(yd[1]);
  if (!*(int*)user_data)
  {
    fd[0] += COS(SUN_RCONST(2.0) * t + SUN_RCONST(0.7)) / SUN_RCONST(2.0);
  }
  return 0;
}

/* f2 = dT/dp updates position using the momentum from the force update. */
static int velocity(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  N_VGetArrayPointer(ydot)[1] = N_VGetArrayPointer(y)[0];
  return 0;
}

/* High-precision endpoint of the forced problem. These values are used only
 * for solution order; conservation order needs no reference trajectory. */
static const sunrealtype p_ref = SUN_RCONST(-0.656465425242605803434809263702);
static const sunrealtype q_ref = SUN_RCONST(0.992883271983054701278917902443);

/* Run each refinement from the same initial state with fresh solver memory.
 * Return endpoint solution error for the forced problem, or maximum absolute
 * Hamiltonian drift at step endpoints for the unforced problem. */
static int solve(ARKODE_SPRKMethodID id, sunrealtype h, int compensated,
                 int conservation, SUNContext ctx, sunrealtype* err)
{
  int flag            = 0;
  sunrealtype tret    = SUN_RCONST(0.0);
  void* arkode_mem    = NULL;
  ARKodeSPRKTable tab = NULL;
  sunrealtype tf      = conservation ? SUN_RCONST(4.0) : SUN_RCONST(1.0);
  sunrealtype energy0;
  N_Vector y = N_VNew_Serial(2, ctx);
  if (!y) { return 1; }
  prerhs_count = 0;

  N_VGetArrayPointer(y)[0] = SUN_RCONST(0.3);
  N_VGetArrayPointer(y)[1] = SUN_RCONST(1.1);
  energy0 = SUN_RCONST(0.3) * SUN_RCONST(0.3) / 2 + 1 - COS(SUN_RCONST(1.1));
  *err    = SUN_RCONST(0.0);

  arkode_mem = SPRKStepCreate(force, velocity, SUN_RCONST(0.0), y, ctx);
  if (!arkode_mem)
  {
    N_VDestroy(y);
    return 1;
  }

  tab = ARKodeSPRKTable_Load(id);
  if (!tab)
  {
    ARKodeFree(&arkode_mem);
    N_VDestroy(y);
    return 1;
  }

  flag = SPRKStepSetMethod(arkode_mem, tab);
  if (!flag) { flag = ARKodeSetUserData(arkode_mem, &conservation); }
  if (!flag && compensated) { flag = ARKodeSetPreRhsFn(arkode_mem, prerhs); }
  if (!flag) { flag = ARKodeSetFixedStep(arkode_mem, h); }
  /* Stop at the test endpoint rather than measuring an interpolated state. */
  if (!flag) { flag = ARKodeSetStopTime(arkode_mem, tf); }
  if (!flag) { flag = ARKodeSetMaxNumSteps(arkode_mem, 100000); }
  if (!flag) { flag = ARKodeSetUseCompensatedSums(arkode_mem, compensated); }
  if (!flag)
  {
    if (conservation)
    {
      /* Energy error can oscillate and nearly vanish at the final time.
       * Sample every completed step, without interpolation, to capture the
       * maximum drift over the interval instead of endpoint cancellation. */
      while (tret < tf)
      {
        flag = ARKodeEvolve(arkode_mem, tf, y, &tret, ARK_ONE_STEP);
        if (flag < 0) { break; }
        sunrealtype* yd = N_VGetArrayPointer(y);
        sunrealtype drift = SUNRabs(yd[0] * yd[0] / 2 + 1 - COS(yd[1]) - energy0);
        if (!isfinite(drift))
        {
          flag = -1;
          break;
        }
        if (drift > *err) { *err = drift; }
      }
    }
    else
    {
      flag = ARKodeEvolve(arkode_mem, tf, y, &tret, ARK_NORMAL);
      /* Measure both components so an accurate position alone cannot hide
       * an incorrect momentum update (or vice versa). */
      *err = SUNRabs(N_VGetArrayPointer(y)[0] - p_ref) +
             SUNRabs(N_VGetArrayPointer(y)[1] - q_ref);
    }
  }

  if (flag >= 0 && compensated && prerhs_count == 0) { flag = -1; }

  ARKodeSPRKTable_Free(tab);
  ARKodeFree(&arkode_mem);
  N_VDestroy(y);

  return (flag < 0) ? 1 : 0;
}

int main(int argc, char* argv[])
{
  int fails       = 0;
  int compensated = (argc > 1) ? atoi(argv[1]) : 0;
  SUNContext ctx  = NULL;

  /* Method, stated order, and coarse step count for the forced solve to t = 1.
   * Higher-order methods use fewer steps so truncation error remains measurable;
   * lower-order methods use smaller steps to approach their asymptotic order. */
  struct
  {
    ARKODE_SPRKMethodID id;
    const char* name;
    int q;
    int n0;
  } tests[] =
    {{ARKODE_SPRK_EULER_1_1, "ARKODE_SPRK_EULER_1_1", 1, 64},
     {ARKODE_SPRK_LEAPFROG_2_2, "ARKODE_SPRK_LEAPFROG_2_2", 2, 32},
     {ARKODE_SPRK_PSEUDO_LEAPFROG_2_2, "ARKODE_SPRK_PSEUDO_LEAPFROG_2_2", 2, 32},
     {ARKODE_SPRK_MCLACHLAN_2_2, "ARKODE_SPRK_MCLACHLAN_2_2", 2, 32},
     {ARKODE_SPRK_RUTH_3_3, "ARKODE_SPRK_RUTH_3_3", 3, 16},
     {ARKODE_SPRK_MCLACHLAN_3_3, "ARKODE_SPRK_MCLACHLAN_3_3", 3, 16},
     {ARKODE_SPRK_CANDY_ROZMUS_4_4, "ARKODE_SPRK_CANDY_ROZMUS_4_4", 4, 8},
     {ARKODE_SPRK_MCLACHLAN_4_4, "ARKODE_SPRK_MCLACHLAN_4_4", 4, 8},
     {ARKODE_SPRK_MCLACHLAN_5_6, "ARKODE_SPRK_MCLACHLAN_5_6", 5, 4},
     {ARKODE_SPRK_YOSHIDA_6_8, "ARKODE_SPRK_YOSHIDA_6_8", 6, 4},
     {ARKODE_SPRK_SUZUKI_UMENO_8_16, "ARKODE_SPRK_SUZUKI_UMENO_8_16", 8, 2},
     {ARKODE_SPRK_SOFRONIOU_10_36, "ARKODE_SPRK_SOFRONIOU_10_36", 10, 1}};

  const int ntests = (int)(sizeof(tests) / sizeof(tests[0]));

  if (SUNContext_Create(SUN_COMM_NULL, &ctx)) { return 1; }

  /* Check solution and conservation order independently for every table,
   * using the same compensated-summation setting for both refinements. */
  for (int conservation = 0; conservation <= 1; conservation++)
  {
    printf("SPRK %s order test, compensated sums = %d\n",
           conservation ? "conservation" : "time-dependent solution",
           compensated);
    for (int i = 0; i < ntests; i++)
    {
      sunrealtype h = SUN_RCONST(1.0) / tests[i].n0;
      sunrealtype e0, e1;
      /* Energy drift is smaller than solution error for this problem. Double
       * the coarse step where possible to keep it above roundoff, capped at 1. */
      if (conservation && tests[i].n0 > 1) { h *= 2; }

      if (solve(tests[i].id, h, compensated, conservation, ctx, &e0) ||
          solve(tests[i].id, h / 2, compensated, conservation, ctx, &e1))
      {
        printf("  %s: solver failure\n", tests[i].name);
        fails++;
        continue;
      }

      /* Once the fine-grid error approaches roundoff, its ratio with the
       * coarse-grid error no longer reliably measures truncation-error order. */
      if (e1 < SUN_RCONST(1.0e3) * SUN_UNIT_ROUNDOFF)
      {
        printf("  %s: error " SUN_FORMAT_G " at roundoff, order not checked\n",
               tests[i].name, e1);
        continue;
      }

      /* For e(h) ~ C h^q, halving h gives log2(e(h) / e(h/2)) ~ q.
       * Allow half an order for finite-step effects, but reject nonfinite
       * estimates and lower orders with a nonzero test exit status. */
      sunrealtype order = LOG(e0 / e1) / LOG(SUN_RCONST(2.0));
      int ok = (order > tests[i].q - SUN_RCONST(0.5)) && isfinite(order);
      printf("  %s: expected order %d, observed " SUN_FORMAT_G "%s\n",
             tests[i].name, tests[i].q, order, ok ? "" : " FAIL");
      if (!ok) { fails++; }
    }
  }

  SUNContext_Free(&ctx);

  if (fails) { printf("FAIL: %d order check(s) failed\n", fails); }
  else { printf("SUCCESS\n"); }

  return fails ? 1 : 0;
}
