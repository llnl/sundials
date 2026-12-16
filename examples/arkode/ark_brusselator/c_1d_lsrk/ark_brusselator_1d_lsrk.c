/*-----------------------------------------------------------------
 * Programmer(s): Daniel R. Reynolds @ UMBC
 *---------------------------------------------------------------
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
 *---------------------------------------------------------------
 * Example problem:
 *
 * The following test simulates a 1D reaction-diffusion Brusselator
 * problem, a one-dimensional version of the test used by Abdulle
 * for the ROCK4 method,
 *    u_t = 1 + u^2 v - 4.4 u + alpha u_xx + F(x,t)
 *    v_t = 3.4 u - u^2 v + alpha v_xx
 * for x in [0, 1) with periodic boundary conditions and t in
 * [0, 1.5], with alpha = 0.1 and initial conditions
 *    u(x,0) = 22 x (1-x)^(3/2),  v(x,0) = 27 x (1-x)^(3/2).
 * The source F(x,t) = 5 for |x - 0.3| <= 0.1 and t >= 1.1, and is
 * zero otherwise.
 *
 * The problem is discretized in space with second-order centered
 * differences on N uniform cells, and is integrated in time with
 * one of the super-time-stepping methods in LSRKStep: RKC, RKL,
 * ROCK2 or ROCK4. Since the source switches on at t = 1.1, the
 * integration stops at that time, turns the source on and resets
 * the integrator, so that no step crosses the discontinuity.
 *
 * The dominant eigenvalue of the Jacobian is either bounded with
 * Gershgorin's theorem in a user-supplied function (default), or
 * estimated with the power iteration module.
 *
 * Usage: ark_brusselator_1d_lsrk method rtol [N] [dee]
 *    method: rkc, rkl, rock2 or rock4
 *    rtol:   relative tolerance (the absolute tolerance is equal)
 *    N:      number of spatial cells (default 128)
 *    dee:    1 to use the power iteration estimator (default 0)
 *
 * Solution values at x = 0.3 and x = 0.7 are printed at regular
 * output times, and run statistics are printed at the end.
 *-----------------------------------------------------------------*/

/* Header files */
#include <arkode/arkode_lsrkstep.h> /* prototypes for LSRKStep fcts., consts */
#include <math.h>
#include <nvector/nvector_serial.h> /* serial N_Vector types, fcts., macros */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sundials/sundials_math.h>  /* def. of SUNRsqrt, etc. */
#include <sundials/sundials_types.h> /* definition of type sunrealtype */
#include <sundomeigest/sundomeigest_power.h> /* access to Power Iteration module */

#if defined(SUNDIALS_EXTENDED_PRECISION)
#define GSYM "Lg"
#define ESYM "Le"
#define FSYM "Lf"
#else
#define GSYM "g"
#define ESYM "e"
#define FSYM "f"
#endif

#if defined(SUNDIALS_DOUBLE_PRECISION)
#define SIN(x) (sin((x)))
#elif defined(SUNDIALS_SINGLE_PRECISION)
#define SIN(x) (sinf((x)))
#elif defined(SUNDIALS_EXTENDED_PRECISION)
#define SIN(x) (sinl((x)))
#endif

#define ZERO SUN_RCONST(0.0)
#define ONE  SUN_RCONST(1.0)
#define TWO  SUN_RCONST(2.0)

/* user data structure */
typedef struct
{
  sunindextype N;        /* number of spatial cells           */
  sunrealtype dx;        /* cell width                        */
  sunrealtype alpha;     /* diffusion coefficient             */
  sunbooleantype source; /* SUNTRUE once the source is active */
} UserData;

/* User-supplied functions called by the solver */
static int f(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data);
static int dom_eig(sunrealtype t, N_Vector y, N_Vector fn, sunrealtype* lambdaR,
                   sunrealtype* lambdaI, void* user_data, N_Vector temp1,
                   N_Vector temp2, N_Vector temp3);

/* Private functions */
static void print_output(sunrealtype t, N_Vector y, UserData* udata);
static int check_flag(void* flagvalue, const char* funcname, int opt);

/* Main Program */
int main(int argc, char* argv[])
{
  /* general problem parameters */
  const sunrealtype T0 = SUN_RCONST(0.0); /* initial time           */
  const sunrealtype Tsource =
    SUN_RCONST(1.1); /* source switch-on time (an output time) */
  const sunrealtype Tf    = SUN_RCONST(1.5); /* final time             */
  const sunrealtype dTout = SUN_RCONST(0.1); /* time between outputs   */
  const int Nt            = 15;              /* number of output times */

  /* general problem variables */
  int flag;                      /* reusable error-checking flag */
  N_Vector y             = NULL; /* empty vector for storing solution */
  void* arkode_mem       = NULL; /* empty ARKODE memory structure */
  SUNDomEigEstimator DEE = NULL; /* power iteration estimator (optional) */
  UserData udata;
  sunrealtype t, tout;
  ARKODE_LSRKMethodType method;

  /* Parse the command line */
  if (argc < 3)
  {
    fprintf(stderr,
            "Usage: %s method rtol [N] [dee]\n"
            "   method: rkc, rkl, rock2 or rock4\n"
            "   rtol:   relative tolerance (atol = rtol)\n"
            "   N:      number of spatial cells (default 128)\n"
            "   dee:    1 to use power iteration (default 0)\n",
            argv[0]);
    return 1;
  }
  if (strcmp(argv[1], "rkc") == 0) { method = ARKODE_LSRK_RKC_2; }
  else if (strcmp(argv[1], "rkl") == 0) { method = ARKODE_LSRK_RKL_2; }
  else if (strcmp(argv[1], "rock2") == 0) { method = ARKODE_LSRK_ROCK_2; }
  else if (strcmp(argv[1], "rock4") == 0) { method = ARKODE_LSRK_ROCK_4; }
  else
  {
    fprintf(stderr, "Unknown method '%s'\n", argv[1]);
    return 1;
  }
  const sunrealtype reltol = (sunrealtype)atof(argv[2]);
  const sunrealtype abstol = reltol;
  udata.N                  = (argc > 3) ? (sunindextype)atol(argv[3]) : 128;
  const int use_dee        = (argc > 4) ? atoi(argv[4]) : 0;
  if (reltol <= ZERO || udata.N < 3)
  {
    fprintf(stderr, "Invalid rtol or N\n");
    return 1;
  }
  udata.dx     = ONE / (sunrealtype)udata.N;
  udata.alpha  = SUN_RCONST(0.1);
  udata.source = SUNFALSE;

  /* Create the SUNDIALS context object for this simulation */
  SUNContext ctx;
  flag = SUNContext_Create(SUN_COMM_NULL, &ctx);
  if (check_flag(&flag, "SUNContext_Create", 1)) { return 1; }

  /* Initial problem output */
  printf("\n1D Brusselator reaction-diffusion test problem:\n");
  printf("    method = %s,  N = %ld,  alpha = %" GSYM "\n", argv[1],
         (long int)udata.N, udata.alpha);
  printf("    reltol = %.1" ESYM ",  abstol = %.1" ESYM "\n", reltol, abstol);
  printf("    dominant eigenvalue: %s\n\n",
         use_dee ? "power iteration" : "Gershgorin bound");

  /* Create serial vector for the solution, interleaving u and v */
  y = N_VNew_Serial(2 * udata.N, ctx);
  if (check_flag((void*)y, "N_VNew_Serial", 0)) { return 1; }

  /* Set initial conditions u = 22 x (1-x)^(3/2), v = 27 x (1-x)^(3/2) */
  sunrealtype* ydata = N_VGetArrayPointer(y);
  for (sunindextype i = 0; i < udata.N; i++)
  {
    const sunrealtype x    = (sunrealtype)i * udata.dx;
    const sunrealtype bump = x * (ONE - x) * SUNRsqrt(ONE - x);
    ydata[2 * i]           = SUN_RCONST(22.0) * bump;
    ydata[2 * i + 1]       = SUN_RCONST(27.0) * bump;
  }

  /* Create the LSRKStep super-time-stepping integrator */
  arkode_mem = LSRKStepCreateSTS(f, T0, y, ctx);
  if (check_flag((void*)arkode_mem, "LSRKStepCreateSTS", 0)) { return 1; }

  flag = LSRKStepSetSTSMethod(arkode_mem, method);
  if (check_flag(&flag, "LSRKStepSetSTSMethod", 1)) { return 1; }

  flag = ARKodeSetUserData(arkode_mem, (void*)&udata);
  if (check_flag(&flag, "ARKodeSetUserData", 1)) { return 1; }

  flag = ARKodeSStolerances(arkode_mem, reltol, abstol);
  if (check_flag(&flag, "ARKodeSStolerances", 1)) { return 1; }

  flag = ARKodeSetMaxNumSteps(arkode_mem, 100000);
  if (check_flag(&flag, "ARKodeSetMaxNumSteps", 1)) { return 1; }

  flag = LSRKStepSetMaxNumStages(arkode_mem, 500);
  if (check_flag(&flag, "LSRKStepSetMaxNumStages", 1)) { return 1; }

  if (use_dee)
  {
    /* power iteration, started from a fixed (reproducible) vector */
    N_Vector q = N_VClone(y);
    if (check_flag((void*)q, "N_VClone", 0)) { return 1; }
    sunrealtype* qdata = N_VGetArrayPointer(q);
    for (sunindextype i = 0; i < 2 * udata.N; i++)
    {
      qdata[i] = SIN((sunrealtype)(i + 1));
    }
    DEE = SUNDomEigEstimator_Power(q, 100, SUN_RCONST(5.0e-3), ctx);
    N_VDestroy(q);
    if (check_flag((void*)DEE, "SUNDomEigEstimator_Power", 0)) { return 1; }

    flag = LSRKStepSetDomEigEstimator(arkode_mem, DEE);
    if (check_flag(&flag, "LSRKStepSetDomEigEstimator", 1)) { return 1; }
  }
  else
  {
    flag = LSRKStepSetDomEigFn(arkode_mem, dom_eig);
    if (check_flag(&flag, "LSRKStepSetDomEigFn", 1)) { return 1; }
  }

  /* Main time-stepping loop: the stop time is set to each output time, so
     that the integrator reaches t = Tsource exactly before the source is
     switched on */
  t = T0;
  printf("        t        u(0.3)      v(0.3)      u(0.7)      v(0.7)\n");
  printf("   -------------------------------------------------------\n");
  print_output(t, y, &udata);
  for (int iout = 0; iout < Nt; iout++)
  {
    tout = SUNMIN(T0 + (iout + 1) * dTout, Tf);
    flag = ARKodeSetStopTime(arkode_mem, tout);
    if (check_flag(&flag, "ARKodeSetStopTime", 1)) { break; }

    flag = ARKodeEvolve(arkode_mem, tout, y, &t, ARK_NORMAL);
    if (check_flag(&flag, "ARKodeEvolve", 1)) { break; }
    print_output(t, y, &udata);

    /* switch on the source; the right-hand side changes discontinuously, so
       restart the integrator */
    if (!udata.source && t > Tsource - SUN_RCONST(0.5) * dTout)
    {
      udata.source = SUNTRUE;
      flag         = ARKodeReset(arkode_mem, t, y);
      if (check_flag(&flag, "ARKodeReset", 1)) { break; }
    }
  }
  printf("   -------------------------------------------------------\n");

  /* Print final statistics */
  printf("\nFinal Statistics:\n");
  flag = ARKodePrintAllStats(arkode_mem, stdout, SUN_OUTPUTFORMAT_TABLE);
  check_flag(&flag, "ARKodePrintAllStats", 1);

  /* Clean up and return */
  N_VDestroy(y);
  ARKodeFree(&arkode_mem);
  SUNDomEigEstimator_Destroy(&DEE);
  SUNContext_Free(&ctx);

  return (flag < 0) ? 1 : 0;
}

/*-------------------------------
 * Functions called by the solver
 *-------------------------------*/

/* f routine to compute the ODE RHS function f(t,y) */
static int f(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  UserData* udata          = (UserData*)user_data;
  const sunindextype N     = udata->N;
  const sunrealtype c      = udata->alpha / (udata->dx * udata->dx);
  const sunrealtype* Ydata = N_VGetArrayPointer(y);
  sunrealtype* dYdata      = N_VGetArrayPointer(ydot);

  for (sunindextype i = 0; i < N; i++)
  {
    /* periodic neighbors */
    const sunindextype il = (i == 0) ? N - 1 : i - 1;
    const sunindextype ir = (i == N - 1) ? 0 : i + 1;
    const sunrealtype u   = Ydata[2 * i];
    const sunrealtype v   = Ydata[2 * i + 1];
    const sunrealtype x   = (sunrealtype)i * udata->dx;

    dYdata[2 * i] = ONE + u * u * v - SUN_RCONST(4.4) * u +
                    c * (Ydata[2 * il] - TWO * u + Ydata[2 * ir]);
    dYdata[2 * i + 1] = SUN_RCONST(3.4) * u - u * u * v +
                        c * (Ydata[2 * il + 1] - TWO * v + Ydata[2 * ir + 1]);

    if (udata->source && SUNRabs(x - SUN_RCONST(0.3)) <= SUN_RCONST(0.1))
    {
      dYdata[2 * i] += SUN_RCONST(5.0);
    }
  }

  return 0;
}

/* Gershgorin bound on the dominant eigenvalue of the Jacobian. Each row of
   the Jacobian has a diagonal entry -2 alpha/dx^2 + r and off-diagonal
   entries of total magnitude 2 alpha/dx^2 + |o|, where (r, o) are the
   diagonal and off-diagonal entries of the 2x2 reaction Jacobian, so every
   eigenvalue has real part at least -(4 alpha/dx^2 + max(|o| - r)). */
static int dom_eig(sunrealtype t, N_Vector y, N_Vector fn, sunrealtype* lambdaR,
                   sunrealtype* lambdaI, void* user_data, N_Vector temp1,
                   N_Vector temp2, N_Vector temp3)
{
  UserData* udata          = (UserData*)user_data;
  const sunrealtype* Ydata = N_VGetArrayPointer(y);
  sunrealtype c_rxn        = ZERO;

  for (sunindextype i = 0; i < udata->N; i++)
  {
    const sunrealtype u = Ydata[2 * i];
    const sunrealtype v = Ydata[2 * i + 1];
    /* reaction Jacobian [[2uv - 4.4, u^2], [3.4 - 2uv, -u^2]] */
    const sunrealtype ru = -(TWO * u * v - SUN_RCONST(4.4)) + u * u;
    const sunrealtype rv = u * u + SUNRabs(SUN_RCONST(3.4) - TWO * u * v);
    c_rxn                = SUNMAX(c_rxn, SUNMAX(ru, rv));
  }

  *lambdaR = -(SUN_RCONST(4.0) * udata->alpha / (udata->dx * udata->dx) + c_rxn);
  *lambdaI = ZERO;
  return 0;
}

/*-------------------------------
 * Private helper functions
 *-------------------------------*/

/* print u and v at the cells nearest x = 0.3 and x = 0.7 */
static void print_output(sunrealtype t, N_Vector y, UserData* udata)
{
  const sunrealtype* Ydata = N_VGetArrayPointer(y);
  const sunindextype i3 =
    (sunindextype)(SUN_RCONST(0.3) * udata->N + SUN_RCONST(0.5));
  const sunindextype i7 =
    (sunindextype)(SUN_RCONST(0.7) * udata->N + SUN_RCONST(0.5));
  printf("  %10.6" FSYM "  %10.6" FSYM "  %10.6" FSYM "  %10.6" FSYM
         "  %10.6" FSYM "\n",
         t, Ydata[2 * i3], Ydata[2 * i3 + 1], Ydata[2 * i7], Ydata[2 * i7 + 1]);
}

/* Check function return value...
    opt == 0 means SUNDIALS function allocates memory so check if
             returned NULL pointer
    opt == 1 means SUNDIALS function returns a flag so check if
             flag >= 0 */
static int check_flag(void* flagvalue, const char* funcname, int opt)
{
  if (opt == 0 && flagvalue == NULL)
  {
    fprintf(stderr, "\nSUNDIALS_ERROR: %s() failed - returned NULL pointer\n\n",
            funcname);
    return 1;
  }
  else if (opt == 1 && *((int*)flagvalue) < 0)
  {
    fprintf(stderr, "\nSUNDIALS_ERROR: %s() failed with flag = %d\n\n",
            funcname, *((int*)flagvalue));
    return 1;
  }
  return 0;
}

/*---- end of file ----*/
