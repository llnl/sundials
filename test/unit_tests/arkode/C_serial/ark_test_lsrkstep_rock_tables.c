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
 * Integrity test for the generated ROCK2 and ROCK4 coefficient tables used by
 * LSRKStep. For every tabulated degree s, at working precision, the stability
 * function R (and the embedded Rtilde) is evaluated from the tables attached to
 * an LSRKStep instance, independently of the stepper's own evaluation, and
 * the following are checked:
 *
 *   1. order: the Taylor coefficients of R at 0 are 1/m! for m <= q, and
 *      those of Rtilde are 1/m! for m <= p;
 *   2. damping: |R(-l_s)| = eta, |R| <= eta on [-l_s, z_eta], where z_eta is
 *      the rightmost eta-crossing, and |R| <= 1 on [z_eta, 0];
 *   3. ellipse: |R| <= 1 on the boundary of the tabulated stability ellipse;
 *   4. ROCK4 embedding: Rtilde(-l_s) = 0, |Rtilde| <= 0.96 on [-l_s, z*], where
 *      z* is the rightmost critical point of R, and |Rtilde| <= 1 on [z*, 0].
 *
 * This catches corrupted or truncated tables without requiring the Python
 * generator (scripts/generate_lsrk_rock_tables.py) in CI.
 * ---------------------------------------------------------------------------*/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "arkode/arkode_lsrkstep.h"
#include "arkode/arkode_lsrkstep_impl.h"
#include "nvector/nvector_serial.h"
#include "sundials/sundials_math.h"

#define ZERO SUN_RCONST(0.0)
#define HALF SUN_RCONST(0.5)
#define ONE  SUN_RCONST(1.0)

/* damping parameter and embedding bound used by the generator */
#define ETA             SUN_RCONST(0.95)
#define EMBEDDING_BOUND SUN_RCONST(0.96)

/* the sample points need not be computed in working precision */
#define PI 3.141592653589793

/* sample points per stage on [-l_s, 0] and on the ellipse boundary; the
   checks are upper bounds, so sparser sampling can only miss violations */
#define SAMPLES_PER_STAGE 8

/* Tolerances are TOL_FACTOR * s^2 * unit roundoff, since evaluating R near
   z = -l_s is ill-conditioned (|R'| grows like s^2 there). In double
   precision the observed errors are at most about 1.1 * s^2 * uround (the
   largest are printed for reference). */
#define TOL_FACTOR SUN_RCONST(10.0)

/* Truncated Taylor series in z have RVAL_LEN coefficients, enough for the
   order conditions through q = 4 plus one more term. */
#define RVAL_LEN 6

/* An "rval" holds a value of the stability function R, or of a stage
   polynomial, either at a single point z (a complex value, len = 1) or as a
   truncated real Taylor series in z about 0 (len = RVAL_LEN, imaginary parts
   zero). Multiplication by z is then a complex product or a shift of the
   coefficients, respectively, so that apply_method computes both forms with
   the same code. */
typedef struct
{
  int len;
  sunrealtype re[RVAL_LEN];
  sunrealtype im[RVAL_LEN];
} rval;

typedef struct
{
  sunbooleantype series;
  sunrealtype zr, zi;
} rval_mode;

static rval rval_one(const rval_mode* mode)
{
  rval x;
  x.len = mode->series ? RVAL_LEN : 1;
  for (int m = 0; m < RVAL_LEN; m++) { x.re[m] = x.im[m] = ZERO; }
  x.re[0] = ONE;
  return x;
}

/* returns a*x + y */
static rval rval_axpy(sunrealtype a, const rval* x, const rval* y)
{
  rval r = *y;
  for (int m = 0; m < x->len; m++)
  {
    r.re[m] += a * x->re[m];
    r.im[m] += a * x->im[m];
  }
  return r;
}

/* sets out = z*x (out must not alias x) */
static void rval_mulz_into(const rval_mode* mode, const rval* x, rval* out)
{
  out->len = x->len;
  if (mode->series)
  {
    for (int m = RVAL_LEN - 1; m > 0; m--)
    {
      out->re[m] = x->re[m - 1];
      out->im[m] = ZERO;
    }
    out->re[0] = out->im[0] = ZERO;
  }
  else
  {
    out->re[0] = mode->zr * x->re[0] - mode->zi * x->im[0];
    out->im[0] = mode->zr * x->im[0] + mode->zi * x->re[0];
  }
}

/* returns z*x */
static rval rval_mulz(const rval_mode* mode, const rval* x)
{
  rval r;
  rval_mulz_into(mode, x, &r);
  return r;
}

static sunrealtype rval_abs(const rval* x)
{
  return SUNRsqrt(x->re[0] * x->re[0] + x->im[0] * x->im[0]);
}

/* Applies one step of the tabulated method with index idx to y' = lambda y,
   y(0) = 1, returning R and the embedded Rtilde. */
static void apply_method(ARKodeLSRKStepMem step_mem, int idx,
                         const rval_mode* mode, rval* R, rval* Rtilde)
{
  const int q             = step_mem->rock->order;
  const int n             = step_mem->rock->degrees[idx] - q;
  const sunrealtype* recf = step_mem->rock->recf +
                            step_mem->rock->rec_offset[idx];
  const sunrealtype* fin = step_mem->rock->fin + idx * step_mem->rock->fin_stride;
  const rval one = rval_one(mode);
  rval tmp       = rval_mulz(mode, &one);

  /* recurrence ARKODE_ROCK_recurrence for the stages z_j (here z denotes
     h lambda, not a stage): z_1 = 1, z_2 = 1 + mu_2 z,
     z_j = mu_j z z_{j-1} + (1 + kappa_j) z_{j-1} - kappa_j z_{j-2},
     j = 3, ..., n+1; this is the O(s) part, so it rotates three buffers in
     place rather than copying rvals */
  rval buf[3];
  rval* zm2 = &buf[0];
  rval* zm1 = &buf[1];
  rval* zj  = &buf[2];
  *zm2      = one;
  *zm1      = rval_axpy(recf[0], &tmp, &one);
  for (int j = 3; j <= n + 1; j++)
  {
    const sunrealtype mu    = recf[2 * j - 5];
    const sunrealtype kappa = recf[2 * j - 4];
    rval_mulz_into(mode, zm1, zj);
    for (int m = 0; m < zj->len; m++)
    {
      zj->re[m] = mu * zj->re[m] + (ONE + kappa) * zm1->re[m] -
                  kappa * zm2->re[m];
      zj->im[m] = mu * zj->im[m] + (ONE + kappa) * zm1->im[m] -
                  kappa * zm2->im[m];
    }
    rval* oldest = zm2;
    zm2          = zm1;
    zm1          = zj;
    zj           = oldest;
  }
  const rval Y = *zm1; /* z_{s-k+1} */

  if (q == 2)
  {
    /* fin = {sigma, c = tau/sigma - sigma} (ARKODE_ROCK2_finish), with
       Y = z_{s-1}, G = z_s, Ka = zY, Kb = zG: G = Y + sigma Ka,
       y = G + (sigma + c) Kb - c Ka, ytilde = y - c (Kb - Ka) */
    const sunrealtype sigma = fin[0];
    const sunrealtype c     = fin[1];
    const rval Ka           = rval_mulz(mode, &Y);
    const rval G            = rval_axpy(sigma, &Ka, &Y);
    const rval Kb           = rval_mulz(mode, &G);
    *R                      = rval_axpy(sigma + c, &Kb, &G);
    *R                      = rval_axpy(-c, &Ka, R);
    *Rtilde                 = rval_axpy(-c, &Kb, R);
    *Rtilde                 = rval_axpy(c, &Ka, Rtilde);
    return;
  }

  /* fin = {a21, a31, a32, a41, a42, a43, b1..b4, btilde1..btilde5}:
     four-stage finishing procedure ARKODE_ROCK4_finish from Y = z_{s-3},
     with FSAL embedding (K5 = z R) */
  const sunrealtype* A      = fin;
  const sunrealtype* b      = fin + 6;
  const sunrealtype* btilde = fin + 10;
  rval K[5];
  K[0]    = rval_mulz(mode, &Y);
  tmp     = rval_axpy(A[0], &K[0], &Y);
  K[1]    = rval_mulz(mode, &tmp);
  tmp     = rval_axpy(A[1], &K[0], &Y);
  tmp     = rval_axpy(A[2], &K[1], &tmp);
  K[2]    = rval_mulz(mode, &tmp);
  tmp     = rval_axpy(A[3], &K[0], &Y);
  tmp     = rval_axpy(A[4], &K[1], &tmp);
  tmp     = rval_axpy(A[5], &K[2], &tmp);
  K[3]    = rval_mulz(mode, &tmp);
  *R      = Y;
  *Rtilde = Y;
  for (int i = 0; i < 4; i++)
  {
    *R      = rval_axpy(b[i], &K[i], R);
    *Rtilde = rval_axpy(btilde[i], &K[i], Rtilde);
  }
  K[4]    = rval_mulz(mode, R);
  *Rtilde = rval_axpy(btilde[4], &K[4], Rtilde);
}

/* largest observed violations, relative to s^2 * unit roundoff */
typedef struct
{
  sunrealtype order, damping, crossing, ellipse, embedding;
} worst_errors;

static void record(sunrealtype* worst, sunrealtype value, int s)
{
  const sunrealtype scaled = value / ((sunrealtype)s * s * SUN_UNIT_ROUNDOFF);
  if (scaled > *worst) { *worst = scaled; }
}

/* Checks one tabulated degree; returns the number of failed checks. */
static int check_degree(ARKodeLSRKStepMem step_mem, int idx, worst_errors* worst)
{
  const int q           = step_mem->rock->order;
  const int p           = q - 1;
  const int s           = step_mem->rock->degrees[idx];
  const sunrealtype ls  = step_mem->rock->ls[idx];
  const sunrealtype b   = step_mem->rock->ellipse_b[idx];
  const sunrealtype tol = TOL_FACTOR * s * s * SUN_UNIT_ROUNDOFF;
  const int nsamples    = SAMPLES_PER_STAGE * s;
  int fails             = 0;
  rval_mode mode        = {SUNTRUE, ZERO, ZERO};
  rval R, Rtilde;

  /* 1. order conditions */
  apply_method(step_mem, idx, &mode, &R, &Rtilde);
  sunrealtype factorial = ONE;
  for (int m = 0; m <= q; m++)
  {
    if (m > 0) { factorial *= m; }
    const sunrealtype errR      = SUNRabs(R.re[m] * factorial - ONE);
    const sunrealtype errRtilde = SUNRabs(Rtilde.re[m] * factorial - ONE);
    record(&worst->order, errR, s);
    if (m <= p) { record(&worst->order, errRtilde, s); }
    if (errR > tol || (m <= p && errRtilde > tol))
    {
      fprintf(stderr, "  s = %i: order condition %i fails (R %g, Rtilde %g)\n",
              s, m, (double)errR, (double)errRtilde);
      fails++;
    }
  }

  /* 2 and 4. sample [-l_s, 0] at points z_i = -l_s (1 + cos(theta_i)) / 2,
     equidistributed in theta, from z = -l_s (i = 0) to z = 0 (i = nsamples),
     which resolves every lobe */
  sunrealtype* absR = (sunrealtype*)malloc((nsamples + 1) * sizeof(sunrealtype));
  sunrealtype* absRtilde =
    (sunrealtype*)malloc((nsamples + 1) * sizeof(sunrealtype));
  if (absR == NULL || absRtilde == NULL)
  {
    free(absR);
    free(absRtilde);
    fprintf(stderr, "  s = %i: allocation failure\n", s);
    return 1;
  }
  mode.series = SUNFALSE;
  for (int i = 0; i <= nsamples; i++)
  {
    const double theta = PI * i / nsamples;
    mode.zr            = -HALF * ls * (ONE + (sunrealtype)cos(theta));
    mode.zi            = ZERO;
    apply_method(step_mem, idx, &mode, &R, &Rtilde);
    absR[i]      = rval_abs(&R);
    absRtilde[i] = rval_abs(&Rtilde);
  }

  /* the left endpoint is the leftmost eta-crossing */
  record(&worst->crossing, SUNRabs(absR[0] - ETA), s);
  if (SUNRabs(absR[0] - ETA) > tol)
  {
    fprintf(stderr, "  s = %i: |R(-l_s)| = %g, expected eta\n", s,
            (double)absR[0]);
    fails++;
  }

  /* rightmost eta-crossing and rightmost critical point of |R| */
  int i_eta = nsamples;
  while (i_eta > 0 && absR[i_eta] > ETA) { i_eta--; }
  int i_crit = i_eta;
  while (i_crit > 0 && absR[i_crit - 1] <= absR[i_crit]) { i_crit--; }
  while (i_crit > 0 && absR[i_crit - 1] >= absR[i_crit]) { i_crit--; }

  for (int i = 0; i <= nsamples; i++)
  {
    const sunrealtype bound = (i <= i_eta) ? ETA : ONE;
    record(&worst->damping, absR[i] - bound, s);
    if (absR[i] > bound + tol)
    {
      fprintf(stderr, "  s = %i: |R| = %g exceeds %g at sample %i\n", s,
              (double)absR[i], (double)bound, i);
      fails++;
      break;
    }
  }

  if (q == 4)
  {
    record(&worst->embedding, absRtilde[0], s);
    if (absRtilde[0] > tol)
    {
      fprintf(stderr, "  s = %i: |Rtilde(-l_s)| = %g, expected 0\n", s,
              (double)absRtilde[0]);
      fails++;
    }
    for (int i = 0; i <= nsamples; i++)
    {
      const sunrealtype bound = (i <= i_crit) ? EMBEDDING_BOUND : ONE;
      record(&worst->embedding, absRtilde[i] - bound, s);
      if (absRtilde[i] > bound + tol)
      {
        fprintf(stderr, "  s = %i: |Rtilde| = %g exceeds %g at sample %i\n", s,
                (double)absRtilde[i], (double)bound, i);
        fails++;
        break;
      }
    }
  }
  free(absR);
  free(absRtilde);

  /* 3. stability ellipse: center -l_s/2, semi-axes l_s/2 and b */
  for (int i = 0; i < nsamples; i++)
  {
    const double phi = 2.0 * PI * i / nsamples;
    mode.zr          = -HALF * ls + HALF * ls * (sunrealtype)cos(phi);
    mode.zi          = b * (sunrealtype)sin(phi);
    apply_method(step_mem, idx, &mode, &R, &Rtilde);
    const sunrealtype absval = rval_abs(&R);
    record(&worst->ellipse, absval - ONE, s);
    if (absval > ONE + tol)
    {
      fprintf(stderr, "  s = %i: |R| = %g on the stability ellipse\n", s,
              (double)absval);
      fails++;
      break;
    }
  }

  return fails;
}

/* the right-hand side is never called */
static int f(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  N_VScale(-ONE, y, ydot);
  return 0;
}

/* Checks every tabulated degree of one ROCK method; returns the number of
   failed checks. */
static int check_method(SUNContext ctx, ARKODE_LSRKMethodType method,
                        const char* name)
{
  /* The tables are reached through an LSRKStep instance, so that the test
     uses the same tables that LSRKStepSetSTSMethod attaches to the stepper.
     The instance only needs a (scalar) problem to be created; it never takes
     a step. */
  N_Vector y = N_VNew_Serial(1, ctx);
  if (y == NULL) { return 1; }
  N_VConst(ONE, y);

  void* arkode_mem = LSRKStepCreateSTS(f, ZERO, y, ctx);
  if (arkode_mem == NULL || LSRKStepSetSTSMethod(arkode_mem, method))
  {
    fprintf(stderr, "%s: could not create the stepper\n", name);
    N_VDestroy(y);
    return 1;
  }
  ARKodeLSRKStepMem step_mem =
    (ARKodeLSRKStepMem)((ARKodeMem)arkode_mem)->step_mem;

  /* check each degree, collecting the largest scaled violation of each
     check over all degrees (reported even when every check passes, to show
     the margin to the tolerance) */
  int fails          = 0;
  worst_errors worst = {ZERO, ZERO, ZERO, ZERO, ZERO};
  for (int idx = 0; idx < step_mem->rock->num_degrees; idx++)
  {
    fails += check_degree(step_mem, idx, &worst);
  }

  /* summary: the range of tabulated degrees, the largest violations in
     units of s^2 * uround (the tolerance is TOL_FACTOR of these units), and
     the result */
  printf("%s: %i degrees, s = %i to %i\n", name, step_mem->rock->num_degrees,
         step_mem->rock->degrees[0],
         step_mem->rock->degrees[step_mem->rock->num_degrees - 1]);
  printf("  largest violations / (s^2 * uround): order %.2g, damping %.2g, "
         "crossing %.2g, ellipse %.2g, embedding %.2g\n",
         (double)worst.order, (double)worst.damping, (double)worst.crossing,
         (double)worst.ellipse, (double)worst.embedding);
  printf("  %s\n", fails ? "FAILED" : "PASSED");

  ARKodeFree(&arkode_mem);
  N_VDestroy(y);
  return fails;
}

int main(void)
{
  SUNContext ctx = NULL;
  if (SUNContext_Create(SUN_COMM_NULL, &ctx)) { return 1; }

  /* check the tables of both ROCK methods; the test fails if any check of
     any degree fails */
  int fails = check_method(ctx, ARKODE_LSRK_ROCK_2, "ROCK2");
  fails += check_method(ctx, ARKODE_LSRK_ROCK_4, "ROCK4");

  SUNContext_Free(&ctx);

  if (fails) { printf("FAILED with %i failures\n", fails); }
  else { printf("SUCCESS\n"); }
  return fails ? 1 : 0;
}
