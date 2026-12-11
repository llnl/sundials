/*
 * SUNDIALS Copyright Start
 * Copyright (c) 2025-2026, Lawrence Livermore National Security,
 * University of Maryland Baltimore County, and the SUNDIALS contributors.
 * All rights reserved.
 *
 * See the top-level LICENSE and NOTICE files for details.
 *
 * SPDX-License-Identifier: BSD-3-Clause
 * SUNDIALS Copyright End
 */

#if defined(__APPLE__) && !defined(_DARWIN_C_SOURCE)
#define _DARWIN_C_SOURCE
#elif !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif

#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(_WIN32)
#include <windows.h>
#endif

#include <arkode/arkode_arkstep.h>
#include <nvector/nvector_serial.h>
#include <sundials/sundials_math.h>

static void usage(FILE* stream, const char* program)
{
  fprintf(stream,
          "Usage: %s [length [steps [repeats]]]\n"
          "  length   serial vector length (>= 3, default 4096)\n"
          "  steps    timed fixed steps per run (1-1000000, default 1024)\n"
          "  repeats  independent runs (>= 1, default 5)\n"
          "Reports mean wall seconds per timed ARKodeEvolve call.\n"
          "Try lengths 32, 4096, and 262144 for small to large vectors.\n"
          "Tune steps and repeats for at least 0.1 s of total timed work.\n",
          program);
}

static long parse_count(const char* text, long min, long max)
{
  char* end;
  if (*text < '0' || *text > '9') { return 0; }
  errno      = 0;
  long value = strtol(text, &end, 10);
  return (!errno && !*end && value >= min && value <= max) ? value : 0;
}

static double wall_seconds(void)
{
#if defined(_WIN32)
  LARGE_INTEGER ticks, frequency;
  if (!QueryPerformanceCounter(&ticks) || !QueryPerformanceFrequency(&frequency))
  {
    return -1.0;
  }
  return (double)ticks.QuadPart / (double)frequency.QuadPart;
#else
  struct timespec now;
#if defined(__APPLE__)
  const clockid_t clock_id = CLOCK_UPTIME_RAW;
#else
  const clockid_t clock_id = CLOCK_MONOTONIC;
#endif
  if (clock_gettime(clock_id, &now) != 0) { return -1.0; }
  return (double)now.tv_sec + 1e-9 * (double)now.tv_nsec;
#endif
}

static int rhs(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  (void)user_data;
  const sunindextype n   = N_VGetLength(y);
  const sunscalartype* u = N_VGetArrayPointer(y);
  sunscalartype* du      = N_VGetArrayPointer(ydot);
  const sunrealtype f    = SUN_RCONST(0.125) / (SUN_RCONST(1.0) + t);

  /* Periodic diffusion with linear damping and a time-dependent source. */
  for (sunindextype i = 0; i < n; ++i)
  {
    const sunindextype left  = i == 0 ? n - 1 : i - 1;
    const sunindextype right = i == n - 1 ? 0 : i + 1;
    du[i] = SUN_RCONST(0.25) * (u[left] + u[right]) - SUN_RCONST(0.625) * u[i] +
            f;
  }
  return 0;
}

static int run(SUNContext ctx, N_Vector y, long steps, double* elapsed,
               long* rhs_calls, long double* real_sum, long double* imag_sum)
{
  const sunindextype n = N_VGetLength(y);
  sunscalartype* u     = N_VGetArrayPointer(y);
  for (sunindextype i = 0; i < n; ++i)
  {
    const sunrealtype real = SUN_RCONST(0.5) + SUN_RCONST(0.03125) * (i % 17);
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    u[i] = SUN_COMPLEX(real, SUN_RCONST(0.015625) * (i % 13));
#else
    u[i] = real;
#endif
  }

  void* solver = ARKStepCreate(rhs, NULL, SUN_RCONST(0.0), y, ctx);
  if (!solver) { return 1; }

  int status            = 1;
  const sunrealtype h   = SUN_RCONST(0.015625);
  const sunrealtype end = (sunrealtype)(steps + 1) * h;
  sunrealtype t, internal_t;
  long warm_rhs, total_rhs, total_steps, attempts;
  if (ARKStepSetTableNum(solver, ARKODE_DIRK_NONE, ARKODE_ARK436L2SA_ERK_6_3_4) ||
      ARKodeSetInterpolantType(solver, ARK_INTERP_NONE) ||
      ARKodeSetFixedStep(solver, h) || ARKodeSetMaxNumSteps(solver, steps))
  {
    goto cleanup;
  }

  /* The first step performs deferred solver setup and is not timed. */
  if (ARKodeEvolve(solver, h, y, &t, ARK_ONE_STEP) || t != h ||
      ARKodeGetNumRhsEvals(solver, 0, &warm_rhs))
  {
    goto cleanup;
  }

  const double start = wall_seconds();
  const int flag     = ARKodeEvolve(solver, end, y, &t, ARK_NORMAL);
  const double stop  = wall_seconds();

  if (flag || start < 0.0 || stop < start || t != end ||
      ARKodeGetCurrentTime(solver, &internal_t) || internal_t != end ||
      ARKodeGetNumSteps(solver, &total_steps) || total_steps != steps + 1 ||
      ARKodeGetNumStepAttempts(solver, &attempts) || attempts != total_steps ||
      ARKodeGetNumRhsEvals(solver, 0, &total_rhs) || total_rhs <= warm_rhs)
  {
    goto cleanup;
  }

  *elapsed   = stop - start;
  *rhs_calls = total_rhs - warm_rhs;
  *real_sum  = 0.0L;
  *imag_sum  = 0.0L;
  for (sunindextype i = 0; i < n; ++i)
  {
    const long double re = SUN_REAL(u[i]);
    const long double im = SUN_IMAG(u[i]);
    if (!isfinite(re) || !isfinite(im)) { goto cleanup; }
    const int weight = 1 + (int)(i % 7);
    *real_sum += weight * re;
    *imag_sum += weight * im;
  }
  *real_sum /= n;
  *imag_sum /= n;
  status = 0;

cleanup:
  ARKodeFree(&solver);
  return status;
}

int main(int argc, char* argv[])
{
  if (argc == 2 && (!strcmp(argv[1], "--help") || !strcmp(argv[1], "-h")))
  {
    usage(stdout, argv[0]);
    return EXIT_SUCCESS;
  }

  const long length  = argc > 1 ? parse_count(argv[1], 3, INT_MAX) : 4096;
  const long steps   = argc > 2 ? parse_count(argv[2], 1, 1000000) : 1024;
  const long repeats = argc > 3 ? parse_count(argv[3], 1, INT_MAX) : 5;
  if (argc > 4 || !length || !steps || !repeats ||
      (uintmax_t)length > SIZE_MAX / sizeof(sunscalartype))
  {
    usage(stderr, argv[0]);
    return EXIT_FAILURE;
  }

  SUNContext ctx = NULL;
  if (SUNContext_Create(SUN_COMM_NULL, &ctx)) { return EXIT_FAILURE; }
  N_Vector y                = N_VNew_Serial((sunindextype)length, ctx);
  int status                = EXIT_FAILURE;
  double total              = 0.0;
  long expected_rhs         = 0;
  long double expected_real = 0.0L, expected_imag = 0.0L;
  if (!y)
  {
    fprintf(stderr, "Could not allocate the serial working vector.\n");
    goto cleanup;
  }

  for (long i = 0; i < repeats; ++i)
  {
    double elapsed;
    long rhs_calls;
    long double real_sum, imag_sum;
    if (run(ctx, y, steps, &elapsed, &rhs_calls, &real_sum, &imag_sum))
    {
      fprintf(stderr,
              "ARKStep run %ld failed (setup, timing, or step check).\n", i + 1);
      goto cleanup;
    }
    if (i == 0)
    {
      expected_rhs  = rhs_calls;
      expected_real = real_sum;
      expected_imag = imag_sum;
    }
    else if (rhs_calls != expected_rhs || real_sum != expected_real ||
             imag_sum != expected_imag)
    {
      fprintf(stderr, "ARKStep run %ld did not reproduce the first run.\n",
              i + 1);
      goto cleanup;
    }
    total += elapsed;
  }

  if (total <= 0.0)
  {
    fprintf(stderr,
            "Elapsed time is below timer resolution; increase steps.\n");
    goto cleanup;
  }
  printf("seconds=%.9e check=%ld:%ld:%ld:%.9Le:%.9Le\n", total / (double)repeats,
         length, steps, expected_rhs, expected_real, expected_imag);
  status = EXIT_SUCCESS;

cleanup:
  N_VDestroy(y);
  SUNContext_Free(&ctx);
  return status;
}
