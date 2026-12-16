#!/usr/bin/env python3
# -----------------------------------------------------------------------------
# Programmer(s): Daniel R. Reynolds @ UMBC
# -----------------------------------------------------------------------------
# SUNDIALS Copyright Start
# Copyright (c) 2025-2026, Lawrence Livermore National Security,
# University of Maryland Baltimore County, and the SUNDIALS contributors.
# Copyright (c) 2013-2025, Lawrence Livermore National Security
# and Southern Methodist University.
# Copyright (c) 2002-2013, Lawrence Livermore National Security.
# All rights reserved.
#
# See the top-level LICENSE and NOTICE files for details.
#
# SPDX-License-Identifier: BSD-3-Clause
# SUNDIALS Copyright End
# -----------------------------------------------------------------------------

"""Generate the ROCK2/ROCK4 coefficient tables used by ARKODE's LSRKStep module.

Provenance
----------
The tables are computed from scratch by this script, following the
construction published in

  [AM01] A. Abdulle and A. A. Medovikov, Second order Chebyshev methods based
         on orthogonal polynomials, Numer. Math. 90 (2001), pp. 1-18.
  [A02]  A. Abdulle, Fourth order Chebyshev methods with recurrence relation,
         SIAM J. Sci. Comput. 23(6) (2002), pp. 2041-2054.

No code or data from the authors' reference Fortran implementations is used.
See ROCK_DESIGN.md (Sections 2-4) for the full description.

Method family
-------------
For order k (2 or 4) and degree s, the stability polynomial is

  R(x) = w(x) P_n(x) / (w(a) P_n(a)),   n = s - k,

where w(x) = prod ((x - alpha_i)^2 + beta_i^2) has k complex zeros and P_n is
orthogonal on [-1, 1] with respect to w(x)^2 / sqrt(1 - x^2). With
z = (x - a) d, the order conditions R^(j)(a) = d^j (j <= k) give
Rhat(z) = R(a + z/d) = exp(z) + O(z^(k+1)).

The order conditions are equivalent to conditions on the logarithmic
derivative h = Rt'/Rt (Rt = w P_n): d = h(a) and h^(m)(a) = 0 for m = 1..k-1.
For k = 2, a is the local maximum of h to the right of the real zeros, so each
(alpha, beta) defines a unique candidate polynomial; for k = 4 there are six
unknowns (two zeros of w, a, d) and four conditions. Either way, two degrees
of freedom remain. They are chosen by maximizing the damped stability length

  l_s = max { L : |Rhat(z)| <= eta for all z in [-L, z*] },

subject to every interior lobe of |Rhat| being at most eta (z* is the
rightmost local extremum of Rhat on the negative real axis). This replaces the
heuristic iteration of [AM01, Sec. 3] (adapted in [A02]), whose fixed point
depends on an unpublished stopping tolerance, and whose published tables
exceed eta.

Algorithm
---------
Stage A (double precision, numpy/scipy): for each degree, locate the
  constrained maximizer with SLSQP, using fixed starting points (no warm
  start, so each degree's result does not depend on which other degrees are
  generated) and a small margin below eta in the lobe constraints.
  ROCK2 variables: u = (1 - alpha) s^2, v = beta s^2.
  ROCK4 variables: q = ((1 - alpha_1) s^2, beta_1 s^2, (1 - alpha_2) s^2,
  beta_2 s^2, (a - 1) s^2), with the equality constraints h' = h'' = h''' = 0
  at x = a (a is a triple zero of h', so it is an optimization variable
  rather than the result of a root-finding step).
Stage B (high precision, mpmath): treat the Stage A values as exact (for
  ROCK4, all but (u1, v1, t), which Newton's method recomputes so that the
  order conditions hold), and compute the recurrence of P_n (discretized
  Stieltjes procedure with Gauss-Chebyshev quadrature, exact for all inner
  products needed), a and d, the method coefficients, and l_s. The order
  conditions hold to working precision; only the optimality of l_s is limited
  by Stage A, which is immaterial.
Stage C (checks): see "Self-checks" below; any failure aborts the run.

Generated coefficients
----------------------
The stages are written as in the ARKODE documentation (z_1 = y_n, ..., z_s;
the papers use g_0 = y_n, ..., g_{s-1}), and the recurrence coefficients are
indexed by the stage they produce.
Recurrence (stages j = 2..n+1, n = s - k, z_1 = y_n):
  z_2 = z_1 + h mu_2 f(z_1)
  z_j = (1 + kappa_j) z_{j-1} - kappa_j z_{j-2} + h mu_j f(z_{j-1})
ROCK2 finishing procedure [AM01, Eq. (27)], with c = tau/sigma - sigma:
  z_s     = z_{s-1} + h sigma f(z_{s-1})
  y_{n+1} = z_s + h sigma f(z_s) + h c (f(z_s) - f(z_{s-1}))
  local error estimate: h c (f(z_s) - f(z_{s-1}))
ROCK4 finishing procedure [A02, Sec. 3]: the 4-stage explicit method W
  (a21, a31, a32, a41, a42, a43; b1..b4) applied from z_{s-3}, solving the
  8 order-4 conditions of the composite method WP with c3 = w/3, c4 = 2w/3,
  where w = 1 - c_{s-4}. Elementary weights of P are propagated through the
  recurrence (B-series), so no Butcher matrix of P is formed. The order-3
  embedding Wbar adds the stage K5 = f(y_{n+1}) (FSAL) with weights
  bbar1..bbar5 from the 4 order-3 conditions of WbarP and wbar_5(-l_s) = 0
  [A02, Eqs. (3.14)-(3.15)]; local error estimate
  h sum_i (bbar_i - b_i) K_i + h bbar5 K5.

Self-checks
-----------
Checks 1-4 use the emitted (rounded) coefficients.
1. Order conditions. ROCK2: Taylor coefficients Rhat^(j)(0) = 1, j <= 2.
   ROCK4: all 8 order-4 conditions of WP and the 4 order-3 conditions of
   WbarP; and the stability polynomial of W equals w(a + z/d)/w(a).
2. ROCK2: stage abscissae c_{s-2} + 2 sigma = 1 (for ROCK4 this is the
   order-1 condition). ROCK4: |a_ij|, |b_i| < 1, as intended by [A02].
3. All lobes of |Rhat| on [-l_s, z*] are <= eta (evaluated in high precision
   at the critical points), and |Rhat(-l_s)| = eta.
4. Embedding. ROCK2: tau > sigma^2, so |Rbar| <= eta [AM01, Lemma 3].
   ROCK4: wbar_5(-l_s) = 0, |Rbar| <= EMBEDDING_BOUND = 0.96 on [-l_s, z*],
   and |Rbar| < 1 on [z*, 0). [A02] states that Rbar is bounded by eta, but
   its embedding conditions give |Rbar| slightly above eta near z = -8 (up
   to 0.9552 here; the reference Fortran tables behave the same way).
5. Optional (--precision-check): repeating Stage B with 20 more digits
   changes no emitted digit.
6. Optional (--validate-paper, ROCK2 only): with the published (alpha, beta)
   of [AM01, Table 2], Stage B reproduces the published a_s and l_s of
   [AM01, Tables 1-2]. ([A02] does not publish the zeros of w.)

Usage
-----
  python3 scripts/generate_lsrk_rock_tables.py --method rock2
  python3 scripts/generate_lsrk_rock_tables.py --method rock2 --max-degree 64 \
      --output /tmp/rock2_test.def
  python3 scripts/generate_lsrk_rock_tables.py --method rock2 --validate-paper
  python3 scripts/generate_lsrk_rock_tables.py --method rock4 --precision-check

Requirements: Python 3.9+, numpy, scipy, and mpmath (developer-only
dependencies; the script never runs during a SUNDIALS build).

Runtime (one core, default degree set up to s = 500, with --precision-check):
about 2 minutes for ROCK2 and 8 minutes for ROCK4. Stage B scales roughly
as s^2 at the default precision; ROCK4's Stage A dominates for large s.
"""

from __future__ import annotations

import argparse
import math
import os
import subprocess
import sys
import time
import warnings
from dataclasses import dataclass, field
from decimal import Decimal

import mpmath
import numpy as np
from mpmath import mp, mpf
from scipy.linalg import eigvalsh_tridiagonal
from scipy.optimize import fsolve, minimize

ETA_DEFAULT = 0.95  # damping used by both papers and the shipped tables
DENSE_MAX = 64  # every degree up to this value is tabulated
SPARSE_PERCENT = 108  # above DENSE_MAX, s_{i+1} = ceil(1.08 s_i)
MAX_DEGREE_DEFAULT = 500
DPS_DEFAULT = 60  # mpmath working precision (decimal digits)
DIGITS_DEFAULT = 36  # significant digits emitted in the tables
LOBE_MARGIN = 1.0e-9  # Stage A enforces max lobe <= eta - LOBE_MARGIN
ELLIPSE_SAFETY = 0.99  # safety factor applied to the computed ellipse half-height

# Stage A starting points in the scaled variables (u, v) = ((1-alpha) s^2, beta s^2);
# the optimum is near (3.0, 3.37) for all but the smallest degrees.
ROCK2_STARTS = ((3.0, 3.37), (2.5, 3.0), (3.5, 3.8), (2.0, 2.5))

MIN_DEGREE = {"rock2": 3, "rock4": 5}
ORDER = {"rock2": 2, "rock4": 4}

# [AM01, Tables 1-2]: s -> (alpha_s, beta_s, a_s, l_s)
AM01_TABLES = {
    5: ("0.876008", "0.138447", "1.009632", "19.063"),
    10: ("0.968456", "3.399721e-2", "1.001578", "79.5131"),
    20: ("0.992172", "8.455313e-3", "1.000433", "321.5129"),
    50: ("0.998801", "1.342920e-3", "1.000114", "2023.4864"),
    100: ("0.999704", "3.355449e-4", "1.000032", "8098.4966"),
}


# =============================================================================
# Degree set
# =============================================================================


def degree_set(s_min: int, s_max: int) -> list[int]:
    """Every degree in [s_min, DENSE_MAX], then s_{i+1} = ceil(1.08 s_i) up to
    s_max (always included). Integer arithmetic avoids rounding surprises."""
    degrees = list(range(s_min, min(DENSE_MAX, s_max) + 1))
    s = DENSE_MAX
    while s < s_max:
        s = min((SPARSE_PERCENT * s + 99) // 100, s_max)
        degrees.append(s)
    return degrees


# =============================================================================
# Stage A: double-precision model of the polynomial family
# =============================================================================


def _bisect(f, lo, hi, max_iter=200):
    """Vectorized bisection for roots of f bracketed by [lo, hi]."""
    lo = np.atleast_1d(np.asarray(lo, dtype=float)).copy()
    hi = np.atleast_1d(np.asarray(hi, dtype=float)).copy()
    flo = f(lo)
    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        fmid = f(mid)
        same = np.sign(fmid) == np.sign(flo)
        lo = np.where(same, mid, lo)
        flo = np.where(same, fmid, flo)
        hi = np.where(same, hi, mid)
        if np.all(hi - lo <= 4.0e-16 * np.maximum(1.0, np.abs(lo))):
            break
    return 0.5 * (lo + hi)


class DoubleFamily:
    """Rt(x) = w(x) P_n(x) in double precision, represented by its zeros.

    The ROCK2 tables were generated with the dense symmetric eigensolver; the
    O(n^2) tridiagonal solver (used for ROCK4) is faster but rounds
    differently, and Stage A results feed Stage B as exact values, so ROCK2
    keeps the dense solver to remain reproducible."""

    def __init__(self, pairs, n, tridiagonal=False):
        self.pairs = [(float(al), float(be)) for al, be in pairs]
        self.tridiagonal = tridiagonal
        self.zeros = self._zeros_of_Pn(n)
        self.cplx = np.array([al + 1j * be for al, be in self.pairs])

    def _zeros_of_Pn(self, n):
        # Orthonormal recurrence by discretized Stieltjes with M-point
        # Gauss-Chebyshev quadrature (exact: deg(w^2 p q) <= 2n + 2k - 1 < 2M).
        M = n + 2 * len(self.pairs) + 4
        x = np.cos((2.0 * np.arange(1, M + 1) - 1.0) * np.pi / (2.0 * M))
        w = np.ones(M)
        for al, be in self.pairs:
            w *= (x - al) ** 2 + be**2
        wq = w * w
        A = np.zeros(n)
        b = np.zeros(n)
        p_prev = np.zeros(M)
        p = np.ones(M) / math.sqrt(wq.sum())
        b_prev = 0.0
        for j in range(n):
            A[j] = np.sum(wq * x * p * p)
            v = (x - A[j]) * p - b_prev * p_prev
            b[j] = math.sqrt(np.sum(wq * v * v))
            p_prev, p, b_prev = p, v / b[j], b[j]
        if self.tridiagonal:
            return eigvalsh_tridiagonal(A, b[:-1])
        J = np.diag(A) + np.diag(b[:-1], 1) + np.diag(b[:-1], -1)
        return np.linalg.eigvalsh(J)

    def logabs(self, x):
        x = np.atleast_1d(x)
        v = np.sum(np.log(np.abs(x[:, None] - self.zeros[None, :])), axis=1)
        for al, be in self.pairs:
            v += np.log((x - al) ** 2 + be**2)
        return v

    def h(self, x):
        """Logarithmic derivative Rt'/Rt."""
        x = np.atleast_1d(x)
        v = np.sum(1.0 / (x[:, None] - self.zeros[None, :]), axis=1)
        for al, be in self.pairs:
            v += 2.0 * (x - al) / ((x - al) ** 2 + be**2)
        return v

    def dh(self, x):
        x = np.atleast_1d(x)
        v = -np.sum(1.0 / (x[:, None] - self.zeros[None, :]) ** 2, axis=1)
        for al, be in self.pairs:
            q = (x - al) ** 2 + be**2
            v += 2.0 * (be**2 - (x - al) ** 2) / q**2
        return v

    def hm(self, x, m):
        """m-th derivative of the logarithmic derivative h = Rt'/Rt."""
        x = np.atleast_1d(np.asarray(x, dtype=float))
        f = (-1) ** m * math.factorial(m)
        v = f * np.sum(1.0 / (x[:, None] - self.zeros[None, :]) ** (m + 1), axis=1)
        v += 2.0 * np.real(
            f * np.sum(1.0 / (x[:, None] - self.cplx[None, :]) ** (m + 1), axis=1)
        )
        return v


@dataclass
class DoubleAnalysis:
    a: float
    d: float
    crit: np.ndarray  # critical points of R left of a (lobes), excluding xi2
    lobes: np.ndarray  # |R| at crit
    xe: float  # left eta-crossing
    L: float  # damped stability length d (a - xe)
    eqs: np.ndarray = None  # ROCK4: scaled order-condition residuals


def analyze_double(pairs, s, eta):
    """Analyze the candidate polynomial defined by `pairs`; None if the
    structure required by [AM01, hypothesis (H)] is absent."""
    k = 2 * len(pairs)
    F = DoubleFamily(pairs, s - k)
    gmax = F.zeros[-1]
    # Right of the largest real zero, h has a local minimum (the dip below
    # zero that creates xi1 < xi2) followed by the local maximum at x = a.
    # For small n the real zeros sit far left of 1, so scan up to x = 2 + 2 max(beta).
    x_far = 2.0 + 2.0 * max(be for _, be in F.pairs)
    xs = gmax + np.geomspace(1.0e-12, x_far - gmax, 4000)
    dh = F.dh(xs)
    flips = np.nonzero(np.sign(dh[:-1]) != np.sign(dh[1:]))[0]
    mins = [i for i in flips if dh[i] < 0.0 < dh[i + 1]]
    if not mins:
        return None
    xmin = _bisect(F.dh, xs[mins[0]], xs[mins[0] + 1])[0]
    maxs = [i for i in flips if dh[i] > 0.0 > dh[i + 1] and xs[i] > xmin]
    if not maxs or F.h(xmin)[0] >= 0.0:
        return None
    a = _bisect(F.dh, xs[maxs[0]], xs[maxs[0] + 1])[0]
    d = F.h(a)[0]
    if d <= 0.0:
        return None
    # critical points: one root of h between consecutive real zeros, plus xi1
    tiny = 1.0e-15
    crit = []
    if len(F.zeros) > 1:
        crit.append(_bisect(F.h, F.zeros[:-1] + tiny, F.zeros[1:] - tiny))
    crit.append(_bisect(F.h, gmax + tiny, xmin))
    crit = np.concatenate(crit)
    log_ra = F.logabs(a)[0]
    lobes = np.exp(F.logabs(crit) - log_ra)
    # left eta-crossing: |R| grows monotonically to the left of the smallest zero
    g1 = F.zeros[0]
    span = 1.0
    while np.exp(F.logabs(g1 - span)[0] - log_ra) < eta:
        span *= 2.0
    xe = _bisect(lambda x: F.logabs(x) - log_ra - math.log(eta), g1 - span, g1 - tiny)[
        0
    ]
    return DoubleAnalysis(a, d, crit, lobes, xe, d * (a - xe))


def optimize_rock2(s, eta):
    """Stage A for ROCK2: maximize l_s over (alpha, beta) subject to all lobes
    <= eta - LOBE_MARGIN. Returns (alpha, beta, analysis).

    The starting points are fixed (not warm-started from other degrees), so
    the result for a given s does not depend on which other degrees are
    generated in the same run."""
    cache = {}

    def pairs_of(q):
        return [(1.0 - q[0] / s**2, q[1] / s**2)]

    def evaluate(q):
        key = (float(q[0]), float(q[1]))
        if key not in cache:
            cache[key] = analyze_double(pairs_of(q), s, eta)
        return cache[key]

    def objective(q):
        r = evaluate(q)
        return -r.L / s**2 if r is not None else 0.0

    def constraints(q):
        r = evaluate(q)
        if r is None:
            return -np.ones(max(s - 2, 1))
        return 100.0 * (eta - LOBE_MARGIN - r.lobes)

    best = None
    for start in ROCK2_STARTS:
        res = minimize(
            objective,
            start,
            method="SLSQP",
            constraints=[{"type": "ineq", "fun": constraints}],
            options={"ftol": 1.0e-15, "maxiter": 300, "eps": 1.0e-8},
        )
        r = evaluate(res.x)
        if r is not None and r.lobes.max() <= eta - 0.5 * LOBE_MARGIN:
            if best is None or r.L > best[2].L:
                best = (*pairs_of(res.x)[0], r)
            if res.success:
                break
    if best is None:
        raise RuntimeError(f"Stage A failed to find a feasible ROCK2 polynomial, s={s}")
    return best


# =============================================================================
# Stage B: high-precision construction
# =============================================================================


class Series:
    """Truncated Taylor series c_0 + c_1 t + ... + c_K t^K (mpmath scalars)."""

    def __init__(self, c):
        self.c = list(c)

    @staticmethod
    def const(v, K):
        return Series([v] + [mpf(0)] * K)

    @staticmethod
    def var(K):
        c = [mpf(0)] * (K + 1)
        if K >= 1:
            c[1] = mpf(1)
        return Series(c)

    def __add__(self, o):
        if isinstance(o, Series):
            return Series([x + y for x, y in zip(self.c, o.c)])
        return Series([self.c[0] + o] + self.c[1:])

    __radd__ = __add__

    def __sub__(self, o):
        if isinstance(o, Series):
            return Series([x - y for x, y in zip(self.c, o.c)])
        return Series([self.c[0] - o] + self.c[1:])

    def __rsub__(self, o):
        return Series([o - self.c[0]] + [-x for x in self.c[1:]])

    def __mul__(self, o):
        if isinstance(o, Series):
            K = len(self.c)
            return Series(
                [
                    mp.fsum(self.c[i] * o.c[j - i] for i in range(j + 1))
                    for j in range(K)
                ]
            )
        return Series([x * o for x in self.c])

    __rmul__ = __mul__


@dataclass
class Rock2Degree:
    s: int
    alpha: mpf
    beta: mpf
    a: mpf = None
    d: mpf = None
    mu: list = field(default_factory=list)  # 1-based: mu[1..n]
    kappa: list = field(default_factory=list)  # 1-based: kappa[2..n]
    sigma: mpf = None
    tau: mpf = None
    corr: mpf = None  # tau/sigma - sigma
    ls: mpf = None
    ellipse_b: float = None
    max_lobe: mpf = None
    order_err: mpf = None


def stieltjes_monic(pairs, n):
    """Monic recurrence P_j = (x - A_j) P_{j-1} - B_j P_{j-2}, j = 1..n, for the
    weight w(x)^2/sqrt(1-x^2), by the discretized Stieltjes procedure with
    M-point Gauss-Chebyshev quadrature (exact for every inner product used)."""
    M = n + 2 * len(pairs) + 4
    nodes = [mp.cos((2 * m - 1) * mp.pi / (2 * M)) for m in range(1, M + 1)]
    wq = []
    for x in nodes:
        wx = mpf(1)
        for al, be in pairs:
            wx *= (x - al) ** 2 + be**2
        wq.append(wx * wx)
    A = [None] * (n + 1)
    B = [None] * (n + 1)
    p_prev = [mpf(0)] * M
    p = [mpf(1)] * M
    norm_prev = None
    for j in range(1, n + 1):
        wp2 = [wq[m] * p[m] * p[m] for m in range(M)]
        norm = mp.fsum(wp2)
        A[j] = mp.fsum(wp2[m] * nodes[m] for m in range(M)) / norm
        B[j] = norm / norm_prev if j > 1 else mpf(0)
        p_new = [(nodes[m] - A[j]) * p[m] - B[j] * p_prev[m] for m in range(M)]
        p_prev, p, norm_prev = p, p_new, norm
    return A, B


def rtilde_series(A, B, pairs, x, K):
    """Taylor series of Rt = w P_n about x, truncated at order K."""
    n = len(A) - 1
    pm1 = Series.const(mpf(0), K)
    p = Series.const(mpf(1), K)
    t = Series.var(K)
    for j in range(1, n + 1):
        p, pm1 = (x - A[j] + t) * p - B[j] * pm1, p
    w = Series.const(mpf(1), K)
    for al, be in pairs:
        w = w * ((x - al + t) * (x - al + t) + be**2)
    return w * p


def solve_a(A, B, pairs, a0):
    """Newton for F(x) = Rt''Rt - Rt'^2 = 0 (local max of h = Rt'/Rt)."""
    a = mpf(a0)
    tol = mpf(10) ** (-(mp.dps - 8))
    for _ in range(60):
        c = rtilde_series(A, B, pairs, a, 3).c
        R0, R1, R2, R3 = c[0], c[1], 2 * c[2], 6 * c[3]
        F = R2 * R0 - R1 * R1
        dF = R3 * R0 - R1 * R2
        step = F / dF
        a -= step
        if abs(step) <= tol * abs(a):
            break
    else:
        raise RuntimeError("Newton iteration for a did not converge")
    c = rtilde_series(A, B, pairs, a, 1).c
    return a, c[1] / c[0]


def solve_left_crossing(A, B, pairs, a, eta, x0):
    """Newton for log|Rt(x)| - log Rt(a) = log(eta), left of the real zeros."""
    log_target = mp.log(abs(rtilde_series(A, B, pairs, a, 0).c[0])) + mp.log(eta)
    x = mpf(x0)
    tol = mpf(10) ** (-(mp.dps - 8))
    for _ in range(60):
        c = rtilde_series(A, B, pairs, x, 1).c
        step = (mp.log(abs(c[0])) - log_target) / (c[1] / c[0])
        x -= step
        if abs(step) <= tol:
            break
    else:
        raise RuntimeError(
            "Newton iteration for the left eta-crossing did not converge"
        )
    return x


def rock2_stability(deg, z):
    """Stability function of the ROCK2 step for scalar z (mpf/mpc/Series)."""
    n = deg.s - 2
    gm2 = 1
    gm1 = 1 + deg.mu[1] * z
    for j in range(2, n + 1):
        g = deg.mu[j] * z * gm1 + (1 + deg.kappa[j]) * gm1 - deg.kappa[j] * gm2
        gm2, gm1 = gm1, g
    Ka = z * gm1
    g1 = gm1 + deg.sigma * Ka
    Kb = z * g1
    return g1 + deg.sigma * Kb + deg.corr * (Kb - Ka)


def recurrence_coefficients(A, B, a, d):
    """mu_j (j = 1..n) and kappa_j (j = 2..n) of the normalized recurrence
    Phat_j = (mu_j z - nu_j) Phat_{j-1} - kappa_j Phat_{j-2} (1-based lists)."""
    n = len(A) - 1
    pv = [mpf(1), a - A[1]]  # P_j(a), j = 0..n
    for j in range(2, n + 1):
        pv.append((a - A[j]) * pv[j - 1] - B[j] * pv[j - 2])
    mu = [None] * (n + 1)
    kappa = [None] * (n + 1)
    mu[1] = 1 / (d * pv[1])
    for j in range(2, n + 1):
        mu[j] = pv[j - 1] / (d * pv[j])
        kappa[j] = B[j] * pv[j - 2] / pv[j]
    return mu, kappa


def build_rock2_degree(s, alpha, beta, analysis, eta):
    """Stage B for one ROCK2 degree, given exact (alpha, beta)."""
    n = s - 2
    deg = Rock2Degree(s=s, alpha=mpf(alpha), beta=mpf(beta))
    pairs = [(deg.alpha, deg.beta)]
    A, B = stieltjes_monic(pairs, n)
    deg.a, deg.d = solve_a(A, B, pairs, analysis.a)
    deg.mu, deg.kappa = recurrence_coefficients(A, B, deg.a, deg.d)
    wa = (deg.a - deg.alpha) ** 2 + deg.beta**2
    deg.sigma = (deg.a - deg.alpha) / (deg.d * wa)
    deg.tau = 1 / (deg.d**2 * wa)
    deg.corr = deg.tau / deg.sigma - deg.sigma
    xe = solve_left_crossing(A, B, pairs, deg.a, mpf(eta), analysis.xe)
    deg.ls = deg.d * (deg.a - xe)
    return deg


# =============================================================================
# Stage C: checks, ellipse fit, and rounding
# =============================================================================


def round_sig(v, digits):
    """Round an mpf to `digits` significant decimal digits (returns mpf)."""
    return mpf(mpmath.nstr(v, digits, min_fixed=0, max_fixed=0, strip_zeros=False))


def rounded_copy(deg, digits):
    r = Rock2Degree(s=deg.s, alpha=deg.alpha, beta=deg.beta, a=deg.a, d=deg.d)
    r.mu = [None] + [round_sig(v, digits) for v in deg.mu[1:]]
    r.kappa = [None, None] + [round_sig(v, digits) for v in deg.kappa[2:]]
    r.sigma = round_sig(deg.sigma, digits)
    r.tau = deg.tau
    r.corr = round_sig(deg.corr, digits)
    r.ls = round_sig(deg.ls, digits)
    return r


def check_rock2_degree(deg, analysis, eta, digits):
    """Self-checks 1-4 on the emitted (rounded) coefficients. Raises on failure."""
    s, n = deg.s, deg.s - 2
    emitted = rounded_copy(deg, digits)
    tol = mpf(10) ** (-(digits - 6))
    # 1. order conditions from the Taylor series of the emitted method
    R = rock2_stability(emitted, Series.var(3)).c
    errs = [abs(R[0] - 1), abs(R[1] - 1), abs(2 * R[2] - 1)]
    deg.order_err = max(errs)
    if deg.order_err > tol:
        raise RuntimeError(f"s={s}: order conditions violated ({deg.order_err})")
    # 2. abscissae
    c_prev, c = mpf(0), emitted.mu[1]
    for j in range(2, n + 1):
        c_prev, c = (
            c,
            emitted.mu[j] + (1 + emitted.kappa[j]) * c - emitted.kappa[j] * c_prev,
        )
    if abs(c + 2 * emitted.sigma - 1) > tol:
        raise RuntimeError(f"s={s}: stage abscissae inconsistent")
    # 3. lobes, evaluated in high precision at the critical points
    zc = [(mpf(x) - deg.a) * deg.d for x in analysis.crit]
    deg.max_lobe = max(abs(rock2_stability(emitted, z)) for z in zc)
    if deg.max_lobe > eta:
        raise RuntimeError(f"s={s}: lobe {deg.max_lobe} exceeds eta")
    if abs(abs(rock2_stability(emitted, -emitted.ls)) - eta) > mpf(10) ** (
        -(digits - 10)
    ):
        raise RuntimeError(f"s={s}: |R(-l_s)| != eta")
    # 4. embedding bounded by eta [AM01, Lemma 3]
    if not deg.tau > deg.sigma**2:
        raise RuntimeError(f"s={s}: tau <= sigma^2, embedding not guaranteed bounded")


def rock2_stability_complex(mu, kappa, sigma, corr, z):
    """Vectorized double-complex ROCK2 stability function."""
    n = len(mu) - 1
    gm2 = np.ones_like(z)
    gm1 = 1.0 + mu[1] * z
    for j in range(2, n + 1):
        g = mu[j] * z * gm1 + (1.0 + kappa[j]) * gm1 - kappa[j] * gm2
        gm2, gm1 = gm1, g
    Ka = z * gm1
    g1 = gm1 + sigma * Ka
    Kb = z * g1
    return g1 + sigma * Kb + corr * (Kb - Ka)


def ellipse_half_height(stability, s, ls):
    """Largest b (times ELLIPSE_SAFETY) such that |Rhat| <= 1 on the boundary
    of the ellipse centered at -l_s/2 with semi-axes (l_s/2, b). By the maximum
    modulus principle the boundary suffices. Double precision is adequate:
    b only feeds the optional ellipse approximation of the stability region.
    `stability` evaluates Rhat on a complex numpy array."""
    ls = float(ls)
    theta = np.linspace(0.0, np.pi, 64 * s + 1)[1:]  # upper half, z != 0

    def inside(b):
        z = -0.5 * ls + 0.5 * ls * np.cos(theta) + 1j * b * np.sin(theta)
        return np.max(np.abs(stability(z))) <= 1.0

    lo, hi = 0.0, 0.5 * ls
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if inside(mid):
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1.0e-6 * hi:
            break
    return ELLIPSE_SAFETY * lo


def rock2_ellipse(deg):
    mu = [0.0] + [float(v) for v in deg.mu[1:]]
    kappa = [0.0, 0.0] + [float(v) for v in deg.kappa[2:]]
    sigma, corr = float(deg.sigma), float(deg.corr)
    return ellipse_half_height(
        lambda z: rock2_stability_complex(mu, kappa, sigma, corr, z), deg.s, deg.ls
    )


# =============================================================================
# ROCK4 (order 4): Stage A, Stage B, and checks
# =============================================================================

# Stage A works in the scaled variables
#   q = (u1, v1, u2, v2, t)
#     = ((1 - alpha_1) s^2, beta_1 s^2, (1 - alpha_2) s^2, beta_2 s^2, (a - 1) s^2),
# where alpha_i +/- i beta_i are the zeros of w. The optimum approaches
# (15.24, 7.46, 2.83, 20.28, -1.09) as s grows; the second start is a fallback
# for the smallest degrees.
ROCK4_STARTS = ((15.25, 7.46, 2.83, 20.28, -1.093), (14.0, 7.5, 1.7, 20.0, 0.0))
ROCK4_EQ_TOL = 1.0e-10  # Stage A tolerance on the scaled order conditions
# Bound enforced on the embedded stability polynomial |Rbar| on [-l_s, z*].
# [A02] states that Rbar is bounded by eta, but with its embedding conditions
# (3.14)-(3.15) Rbar exceeds eta slightly near z = -8 (by up to 0.0052 for
# these tables, and similarly for the reference Fortran tables); the
# embedding only drives error estimation, so stability with margin is required.
EMBEDDING_BOUND = 0.96
# Stage B holds (u2, v2) at their Stage A values and solves the order
# conditions for (u1, v1, t).
ROCK4_SOLVED = (0, 1, 4)
# Starting guess for the W coefficients (a21, a32, a42, a43, b1, b2, b3, b4);
# the order conditions with c3 = w/3, c4 = 2w/3 have a single real root in
# [-1, 1]^8 (checked by multistart for several degrees), which this reaches.
ROCK4_W_START = (-0.12, -0.28, -0.01, 0.48, 0.76, -0.34, -0.36, 0.61)

# Rooted trees up to order 4, as sorted tuples of subtrees, and their densities.
T1 = ()
T2 = (T1,)
T3A = (T2,)  # [[.]]
T3B = (T1, T1)  # [., .]
T4A = (T3A,)  # [[[.]]]
T4B = (T3B,)  # [[., .]]
T4C = (T1, T2)  # [., [.]]
T4D = (T1, T1, T1)  # [., ., .]
TREES4 = (T1, T2, T3A, T3B, T4A, T4B, T4C, T4D)
TREES3 = TREES4[:4]
GAMMA = {T1: 1, T2: 2, T3A: 6, T3B: 3, T4A: 24, T4B: 12, T4C: 8, T4D: 4}


def rock4_pairs(q, s):
    return [(1 - q[0] / s**2, q[1] / s**2), (1 - q[2] / s**2, q[3] / s**2)]


def analyze_rock4_double(q, s, eta):
    """Analyze the ROCK4 candidate polynomial for Stage A variables q; None if
    the expected structure (s - 3 critical points left of a) is absent."""
    F = DoubleFamily(rock4_pairs(q, s), s - 4, tridiagonal=True)
    a = 1.0 + q[4] / s**2
    gmax = F.zeros[-1]
    if a <= gmax:
        return None
    d = F.hm(a, 0)[0]
    if d <= 0.0:
        return None
    # order conditions Rhat = exp(z) + O(z^5)  <=>  h'(a) = h''(a) = h'''(a) = 0
    eqs = np.array([F.hm(a, m)[0] / d ** (m + 1) for m in (1, 2, 3)])
    # critical points of Rt left of a: one root of h between consecutive real
    # zeros, plus every root of h between the largest real zero and a
    tiny = 1.0e-15
    xs = gmax + np.geomspace(1.0e-13, a - gmax, 3000)[:-1]
    hv = F.hm(xs, 0)
    flips = np.nonzero(np.sign(hv[:-1]) != np.sign(hv[1:]))[0]
    crit = []
    if len(F.zeros) > 1:
        crit.append(
            _bisect(lambda x: F.hm(x, 0), F.zeros[:-1] + tiny, F.zeros[1:] - tiny)
        )
    if len(flips):
        crit.append(_bisect(lambda x: F.hm(x, 0), xs[flips], xs[flips + 1]))
    if not crit:
        return None
    crit = np.concatenate(crit)
    if len(crit) != s - 3:
        return None
    log_ra = F.logabs(a)[0]
    lobes = np.exp(F.logabs(crit) - log_ra)
    g1 = F.zeros[0]
    span = 1.0
    while np.exp(F.logabs(g1 - span)[0] - log_ra) < eta:
        span *= 2.0
    xe = _bisect(lambda x: F.logabs(x) - log_ra - math.log(eta), g1 - span, g1 - tiny)[
        0
    ]
    return DoubleAnalysis(a, d, crit, lobes, xe, d * (a - xe), eqs)


def optimize_rock4(s, eta):
    """Stage A for ROCK4: maximize l_s over q subject to the order conditions
    and all lobes <= eta - LOBE_MARGIN. Returns (q, analysis). The starting
    points are fixed, so results do not depend on the other degrees."""
    cache = {}

    def evaluate(q):
        key = tuple(float(v) for v in q)
        if key not in cache:
            cache[key] = analyze_rock4_double(key, s, eta)
        return cache[key]

    def objective(q):
        r = evaluate(q)
        return -r.L / s**2 if r is not None else 0.0

    def equalities(q):
        r = evaluate(q)
        return 1.0e3 * r.eqs if r is not None else np.ones(3)

    def inequalities(q):
        r = evaluate(q)
        if r is None:
            return -np.ones(s - 3)
        return 100.0 * (eta - LOBE_MARGIN - r.lobes)

    for start in ROCK4_STARTS:
        res = minimize(
            objective,
            start,
            method="SLSQP",
            constraints=[
                {"type": "eq", "fun": equalities},
                {"type": "ineq", "fun": inequalities},
            ],
            options={"ftol": 1.0e-15, "maxiter": 500, "eps": 1.0e-8},
        )
        r = evaluate(res.x)
        # SLSQP usually stops on its line search here; acceptance is decided
        # by feasibility (optimality was confirmed by multistart tests).
        if (
            r is not None
            and np.max(np.abs(r.eqs)) <= ROCK4_EQ_TOL
            and r.lobes.max() <= eta - 0.5 * LOBE_MARGIN
        ):
            return tuple(float(v) for v in res.x), r
    raise RuntimeError(f"Stage A failed to find a feasible ROCK4 polynomial, s={s}")


def chord_newton(F, x0, what):
    """Solve F(x) = 0 (F returns a list of mpf) from an accurate starting point
    by the chord method, with a forward-difference Jacobian at x0."""
    x = [mpf(v) for v in x0]
    r = F(x)
    J = mp.matrix(len(r), len(x))
    for k in range(len(x)):
        step = mpf(10) ** (-(mp.dps // 2)) * max(1, abs(x[k]))
        xp = list(x)
        xp[k] += step
        rp = F(xp)
        for i in range(len(r)):
            J[i, k] = (rp[i] - r[i]) / step
    tol = mpf(10) ** (-(mp.dps - 12))
    for _ in range(40):
        if max(abs(v) for v in r) <= tol:
            return x
        dx = mp.lu_solve(J, mp.matrix(r))
        x = [x[k] - dx[k] for k in range(len(x))]
        r = F(x)
    raise RuntimeError(f"chord Newton iteration for {what} did not converge")


def rock4_order_residual(A, B, pairs, a):
    """Scaled ROCK4 order conditions Rt^(j)(a)/Rt(a) = d^j, j = 2..4, with
    d = Rt'(a)/Rt(a); returns (residuals, d)."""
    c = rtilde_series(A, B, pairs, a, 4).c
    r = [cj / c[0] for cj in c]
    d = r[1]
    return [2 * r[2] / d**2 - 1, 6 * r[3] / d**3 - 1, 24 * r[4] / d**4 - 1], d


def solve_rock4_polynomial(s, q):
    """Stage B polynomial for ROCK4: hold the Stage A variables not in
    ROCK4_SOLVED fixed (as exact values) and solve the order conditions for
    the others. Returns (q, pairs, A, B, a, d)."""
    q = [mpf(v) for v in q]
    cache = {}

    def unpack(x):
        qq = list(q)
        for i, v in zip(ROCK4_SOLVED, x):
            qq[i] = v
        pairs = rock4_pairs(qq, s)
        key = tuple(qq[:4])
        if key not in cache:  # the recurrence does not depend on a
            cache.clear()
            cache[key] = stieltjes_monic(pairs, s - 4)
        A, B = cache[key]
        return qq, pairs, A, B, 1 + qq[4] / s**2

    def F(x):
        _, pairs, A, B, a = unpack(x)
        return rock4_order_residual(A, B, pairs, a)[0]

    x = chord_newton(F, [q[i] for i in ROCK4_SOLVED], "the ROCK4 polynomial")
    qq, pairs, A, B, a = unpack(x)
    d = rock4_order_residual(A, B, pairs, a)[1]
    return qq, pairs, A, B, a, d


def _f_weights(e):
    """Elementary weights of h f(Y) for a stage value Y with weights e."""
    out = {}
    for t in TREES4:
        v = 1
        for child in t:
            v = v * e[child]
        out[t] = v
    return out


def p_method_weights(mu, kappa):
    """Elementary weights (trees up to order 4) of the output g_n of the
    recurrence method P, propagated through the three-term recurrence."""
    n = len(mu) - 1
    em2 = {t: 0 for t in TREES4}
    em1 = {t: mu[1] * f for t, f in _f_weights(em2).items()}
    for j in range(2, n + 1):
        F = _f_weights(em1)
        e = {
            t: mu[j] * F[t] + (1 + kappa[j]) * em1[t] - kappa[j] * em2[t]
            for t in TREES4
        }
        em2, em1 = em1, e
    return em1


def w_matrix(wa):
    """Strictly lower triangle of W from (a21, a31, a32, a41, a42, a43)."""
    return [[], [wa[0]], [wa[1], wa[2]], [wa[3], wa[4], wa[5]]]


def wp_weights(eY, wa, wb):
    """Elementary weights for W applied after P: returns the weights of h f at
    W's four stages, and the weights of the composite output y_{n+1}."""
    Am = w_matrix(wa)
    stage_f = []
    for i in range(4):
        e = {
            t: eY[t] + sum((Am[i][j] * stage_f[j][t] for j in range(i)), 0)
            for t in TREES4
        }
        stage_f.append(_f_weights(e))
    y1 = {t: eY[t] + sum(wb[i] * stage_f[i][t] for i in range(4)) for t in TREES4}
    return stage_f, y1


def _w_from_unknowns(x, w):
    """(a21, a32, a42, a43, b1..b4) -> full W, with c3 = w/3 and c4 = 2w/3 [A02]."""
    a21, a32, a42, a43 = x[:4]
    return [a21, w / 3 - a32, a32, 2 * w / 3 - a42 - a43, a42, a43], list(x[4:8])


def _w_residual(x, eY, w):
    wa, wb = _w_from_unknowns(x, w)
    y1 = wp_weights(eY, wa, wb)[1]
    return [GAMMA[t] * y1[t] - 1 for t in TREES4]


def solve_w_method(eY):
    """The 8 order-4 conditions of the composite WP for W's 10 coefficients,
    with c3 = w/3, c4 = 2w/3 (w = 1 - c_{s-4}): double-precision solve from
    ROCK4_W_START, then chord Newton in working precision."""
    w = 1 - eY[T1]
    eYf = {t: float(v) for t, v in eY.items()}
    with warnings.catch_warnings():
        # fsolve warns when xtol is below what double precision can resolve;
        # convergence is judged by the residual below instead
        warnings.simplefilter("ignore", RuntimeWarning)
        x = fsolve(lambda v: _w_residual(v, eYf, float(w)), ROCK4_W_START, xtol=1.0e-14)
    if max(abs(v) for v in _w_residual(x, eYf, float(w))) > 1.0e-12:
        raise RuntimeError("double-precision solve for the W coefficients failed")
    x = chord_newton(lambda v: _w_residual(v, eY, w), x, "the W coefficients")
    return _w_from_unknowns(x, w)


def w_stage_values(wa, wb, z):
    """Values at z of the stability polynomials of W's stages 1-4 and of its
    output (which is also stage 5 of the embedded method Wbar)."""
    Am = w_matrix(wa)
    Y = []
    for i in range(4):
        Y.append(1 + z * sum((Am[i][j] * Y[j] for j in range(i)), 0))
    Y.append(1 + z * sum(wb[i] * Y[i] for i in range(4)))
    return Y


def solve_embedding(eY, wa, wb, ls):
    """Weights bbar_1..bbar_5 of the embedded method Wbar [A02, Eqs. (3.14)-(3.15)]:
    the 4 order-3 conditions of the composite WbarP, and wbar_5(-l_s) = 0."""
    stage_f, y1 = wp_weights(eY, wa, wb)
    F = stage_f + [_f_weights(y1)]
    M = mp.matrix(5, 5)
    rhs = mp.matrix(5, 1)
    for row, t in enumerate(TREES3):
        for i in range(5):
            M[row, i] = F[i][t]
        rhs[row] = mpf(1) / GAMMA[t] - eY[t]
    Y = w_stage_values(wa, wb, -ls)
    for i in range(5):
        M[4, i] = -ls * Y[i]
    rhs[4] = -1
    return list(mp.lu_solve(M, rhs))


@dataclass
class Rock4Degree:
    s: int
    q: list = None  # Stage A/B variables (u1, v1, u2, v2, t)
    a: mpf = None
    d: mpf = None
    mu: list = field(default_factory=list)  # 1-based: mu[1..n]
    kappa: list = field(default_factory=list)  # 1-based: kappa[2..n]
    wa: list = None  # a21, a31, a32, a41, a42, a43
    wb: list = None  # b1..b4
    wbb: list = None  # bbar1..bbar5
    pairs: list = None  # zeros alpha_i +/- i beta_i of w, as (alpha_i, beta_i)
    ls: mpf = None
    ellipse_b: float = None
    max_lobe: mpf = None
    max_emb: float = None
    order_err: mpf = None
    max_coef: mpf = None


def build_rock4_degree(s, q, analysis, eta):
    """Stage B for one ROCK4 degree, from the Stage A variables q."""
    deg = Rock4Degree(s=s)
    deg.q, pairs, A, B, deg.a, deg.d = solve_rock4_polynomial(s, q)
    deg.mu, deg.kappa = recurrence_coefficients(A, B, deg.a, deg.d)
    xe = solve_left_crossing(A, B, pairs, deg.a, mpf(eta), analysis.xe)
    deg.ls = deg.d * (deg.a - xe)
    eY = p_method_weights(deg.mu, deg.kappa)
    deg.wa, deg.wb = solve_w_method(eY)
    deg.wbb = solve_embedding(eY, deg.wa, deg.wb, deg.ls)
    deg.pairs = pairs
    return deg


def p_stability(mu, kappa, z):
    """Phat_n(z) from the recurrence (scalar, Series, or numpy array z)."""
    gm2 = 1
    gm1 = 1 + mu[1] * z
    for j in range(2, len(mu)):
        gm2, gm1 = gm1, mu[j] * z * gm1 + (1 + kappa[j]) * gm1 - kappa[j] * gm2
    return gm1


def rock4_stability(deg, z, embedded=False):
    """Stability function of the ROCK4 step (or of its embedding)."""
    Y = w_stage_values(deg.wa, deg.wb, z)
    if embedded:
        phi = 1 + z * sum(deg.wbb[i] * Y[i] for i in range(5))
    else:
        phi = Y[4]
    return p_stability(deg.mu, deg.kappa, z) * phi


def rounded_copy_rock4(deg, digits):
    r = Rock4Degree(s=deg.s, q=deg.q, a=deg.a, d=deg.d)
    r.mu = [None] + [round_sig(v, digits) for v in deg.mu[1:]]
    r.kappa = [None, None] + [round_sig(v, digits) for v in deg.kappa[2:]]
    r.wa = [round_sig(v, digits) for v in deg.wa]
    r.wb = [round_sig(v, digits) for v in deg.wb]
    r.wbb = [round_sig(v, digits) for v in deg.wbb]
    r.ls = round_sig(deg.ls, digits)
    return r


def float_copy_rock4(deg):
    r = Rock4Degree(s=deg.s)
    r.mu = [0.0] + [float(v) for v in deg.mu[1:]]
    r.kappa = [0.0, 0.0] + [float(v) for v in deg.kappa[2:]]
    r.wa = [float(v) for v in deg.wa]
    r.wb = [float(v) for v in deg.wb]
    r.wbb = [float(v) for v in deg.wbb]
    r.ls = float(deg.ls)
    return r


def check_rock4_degree(deg, analysis, eta, digits):
    """ROCK4 self-checks on the emitted (rounded) coefficients. Raises on failure."""
    s = deg.s
    em = rounded_copy_rock4(deg, digits)
    tol = mpf(10) ** (-(digits - 6))
    # 1. all order-4 conditions of WP, and order-3 conditions of WbarP
    eY = p_method_weights(em.mu, em.kappa)
    stage_f, y1 = wp_weights(eY, em.wa, em.wb)
    F = stage_f + [_f_weights(y1)]
    errs = [abs(GAMMA[t] * y1[t] - 1) for t in TREES4]
    for t in TREES3:
        ybar = eY[t] + sum(em.wbb[i] * F[i][t] for i in range(5))
        errs.append(abs(GAMMA[t] * ybar - 1))
    deg.order_err = max(errs)
    if deg.order_err > tol:
        raise RuntimeError(f"s={s}: order conditions violated ({deg.order_err})")
    # 2. phi_W == what_4 = w(a + z/d)/w(a), coefficient by coefficient
    phi = w_stage_values(em.wa, em.wb, Series.var(4))[4].c
    wz = Series.const(mpf(1), 4)
    for al, be in deg.pairs:
        x = Series.var(4) * (1 / deg.d) + (deg.a - al)
        wz = wz * (x * x + be**2)
    what = [c / wz.c[0] for c in wz.c]
    if max(abs(u - v) for u, v in zip(phi, what)) > tol:
        raise RuntimeError(f"s={s}: stability polynomial of W differs from w_4")
    # 3. coefficient bound of [A02]: |a_ij|, |b_i| < 1
    deg.max_coef = max(abs(v) for v in em.wa + em.wb)
    if deg.max_coef >= 1:
        raise RuntimeError(f"s={s}: W coefficient of magnitude {deg.max_coef} >= 1")
    # 4. lobes of Rhat, in high precision at the critical points, and the
    #    left eta-crossing
    zc = [(mpf(x) - deg.a) * deg.d for x in analysis.crit]
    deg.max_lobe = max(abs(rock4_stability(em, z)) for z in zc)
    if deg.max_lobe > eta:
        raise RuntimeError(f"s={s}: lobe {deg.max_lobe} exceeds eta")
    if abs(abs(rock4_stability(em, -em.ls)) - eta) > mpf(10) ** (-(digits - 10)):
        raise RuntimeError(f"s={s}: |R(-l_s)| != eta")
    # 5. embedding: wbar_5(-l_s) = 0, and |Rbar| <= EMBEDDING_BOUND on
    #    [-l_s, z*], where z* is the rightmost critical point of Rhat; sampled
    #    in double precision at points equidistributed in arccos, which
    #    resolves every lobe
    if abs(rock4_stability(em, -em.ls, embedded=True)) > tol:
        raise RuntimeError(f"s={s}: embedded stability polynomial nonzero at -l_s")
    fl = float_copy_rock4(em)
    zstar = float(zc[-1])
    theta = np.linspace(0.0, np.pi, 200 * s + 1)
    z = -0.5 * fl.ls * (1.0 + np.cos(theta))
    z = z[z <= zstar]
    deg.max_emb = float(np.max(np.abs(rock4_stability(fl, z, embedded=True))))
    if deg.max_emb > EMBEDDING_BOUND:
        raise RuntimeError(
            f"s={s}: embedded |Rbar| = {deg.max_emb} exceeds {EMBEDDING_BOUND}"
        )
    # ... and |Rbar| < 1 on [z*, 0): sampled on [z*, -1e-3]; closer to the
    # origin, Rbar = exp(z) + O(z^4) < 1
    z = np.linspace(zstar, -1.0e-3, 4000)
    if np.max(np.abs(rock4_stability(fl, z, embedded=True))) >= 1.0:
        raise RuntimeError(f"s={s}: embedded |Rbar| >= 1 on [z*, 0)")


def rock4_ellipse(deg):
    fl = float_copy_rock4(deg)
    return ellipse_half_height(lambda z: rock4_stability(fl, z), deg.s, deg.ls)


# =============================================================================
# Output
# =============================================================================


def c_literal(v, digits):
    return (
        "SUN_RCONST("
        + mpmath.nstr(v, digits, min_fixed=0, max_fixed=0, strip_zeros=False)
        + ")"
    )


def git_hash():
    try:
        out = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=os.path.dirname(os.path.abspath(__file__)),
            capture_output=True,
            text=True,
            check=True,
        )
        return out.stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


DEF_HEADER = """\
/*---------------------------------------------------------------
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
 * {title}
 *
 * GENERATED FILE -- DO NOT EDIT. Regenerate with
 *   {command}
 * generator revision {rev}, eta = {eta}, mpmath dps = {dps},
 * {digits} significant digits.
 *--------------------------------------------------------------*/
"""


def finishing_rows(method, deg, D):
    """C initializer rows of the per-degree finishing coefficients."""
    if method == "rock2":
        vals = [deg.sigma, deg.corr]
        return [f"  {{{', '.join(c_literal(v, D) for v in vals)}}}, /* s = {deg.s} */"]
    rows = [f"  {{ /* s = {deg.s} */"]
    for group in (deg.wa, deg.wb, deg.wbb):
        rows.append("    " + ", ".join(c_literal(v, D) for v in group) + ",")
    rows.append("  },")
    return rows


FINISHING_LAYOUT = {
    "rock2": (2, "sigma, tau/sigma - sigma"),
    "rock4": (
        15,
        "a21, a31, a32, a41, a42, a43 | b1, b2, b3, b4 | btilde1, ..., btilde5",
    ),
}


def write_def(path, method, degrees, args):
    k = ORDER[method]
    P = method.upper()
    nrec = [2 * (d.s - k) - 1 for d in degrees]
    total = sum(nrec)
    nd = len(degrees)
    D = args.digits
    nfin, fin_comment = FINISHING_LAYOUT[method]
    lines = [
        DEF_HEADER.format(
            title=f"{P} coefficient tables for ARKODE's LSRKStep module.",
            command="python3 scripts/generate_lsrk_rock_tables.py "
            + " ".join(args.argv),
            rev=git_hash(),
            eta=args.eta,
            dps=args.dps,
            digits=D,
        ),
        "/* clang-format off */",
        "",
        f"#define {P}_NUM_DEGREES {nd}",
        f"#define {P}_RECF_LENGTH {total}",
        f"#define {P}_FIN_STRIDE {nfin}",
        "",
        "/* tabulated degrees (number of stages s), ascending */",
        f"static const int {method}_degrees[{P}_NUM_DEGREES] = {{",
    ]
    for i in range(0, nd, 10):
        lines.append("  " + ", ".join(str(d.s) for d in degrees[i : i + 10]) + ",")
    lines += [
        "};",
        "",
        "/* damped real stability interval length l_s: |R(z)| <= eta on [-l_s, z*] */",
    ]
    lines.append(f"static const sunrealtype {method}_ls[{P}_NUM_DEGREES] = {{")
    lines += [f"  {c_literal(d.ls, D)}, /* s = {d.s} */" for d in degrees]
    lines += [
        "};",
        "",
        "/* ellipse half-heights b_s (Section 5.4 of ROCK_DESIGN.md) */",
    ]
    lines.append(f"static const sunrealtype {method}_ellipse_b[{P}_NUM_DEGREES] = {{")
    lines += [f"  SUN_RCONST({d.ellipse_b:.6e}), /* s = {d.s} */" for d in degrees]
    lines += ["};", "", f"/* offsets of each degree's block in {method}_recf */"]
    lines.append(f"static const int {method}_rec_offset[{P}_NUM_DEGREES] = {{")
    offsets, off = [], 0
    for m in nrec:
        offsets.append(off)
        off += m
    for i in range(0, nd, 10):
        lines.append("  " + ", ".join(str(o) for o in offsets[i : i + 10]) + ",")
    lines += [
        "};",
        "",
        f"/* recurrence coefficients, per degree: mu_2, then (mu_j, kappa_j) for j = 3..s-{k - 1} */",
        f"static const sunrealtype {method}_recf[{P}_RECF_LENGTH] = {{",
    ]
    for d in degrees:
        lines.append(f"  /* s = {d.s} */")
        lines.append(f"  {c_literal(d.mu[1], D)},")
        for j in range(2, d.s - k + 1):
            lines.append(f"  {c_literal(d.mu[j], D)}, {c_literal(d.kappa[j], D)},")
    lines += [
        "};",
        "",
        f"/* finishing coefficients, per degree: {fin_comment} */",
        f"static const sunrealtype {method}_fin[{P}_NUM_DEGREES][{P}_FIN_STRIDE] = {{",
    ]
    for d in degrees:
        lines += finishing_rows(method, d, D)
    lines += [
        "};",
        "",
        "/* table descriptor used by LSRKStep */",
        f"static const ARKodeROCKTable {method}_table = {{",
        f"  .order       = {k},",
        f"  .num_degrees = {P}_NUM_DEGREES,",
        f"  .fin_stride  = {P}_FIN_STRIDE,",
        f"  .degrees     = {method}_degrees,",
        f"  .ls          = {method}_ls,",
        f"  .ellipse_b   = {method}_ellipse_b,",
        f"  .rec_offset  = {method}_rec_offset,",
        f"  .recf        = {method}_recf,",
        f"  .fin         = &{method}_fin[0][0],",
        "};",
        "",
        "/* clang-format on */",
        "",
    ]
    with open(path, "w") as fh:
        fh.write("\n".join(lines))


# =============================================================================
# Drivers
# =============================================================================


def generate_rock2(args):
    degrees = args.degrees or degree_set(MIN_DEGREE["rock2"], args.max_degree)
    results = []
    print(
        f"{'s':>5} {'l_s':>16} {'l_s/s^2':>9} {'max lobe':>11} {'order err':>9} {'b_s':>10} {'time':>6}"
    )
    for s in degrees:
        t0 = time.time()
        alpha, beta, analysis = optimize_rock2(s, args.eta)
        deg = build_rock2_degree(s, alpha, beta, analysis, args.eta)
        check_rock2_degree(deg, analysis, args.eta, args.digits)
        deg.ellipse_b = rock2_ellipse(deg)
        if args.precision_check:
            precision_check(deg, alpha, beta, analysis, args)
        results.append(deg)
        print(
            f"{s:5d} {mpmath.nstr(deg.ls, 14):>16} {float(deg.ls) / s**2:9.6f} "
            f"{float(deg.max_lobe):11.9f} {float(deg.order_err):9.1e} "
            f"{deg.ellipse_b:10.4e} {time.time() - t0:6.1f}",
            flush=True,
        )
    return results


def generate_rock4(args):
    degrees = args.degrees or degree_set(MIN_DEGREE["rock4"], args.max_degree)
    results = []
    print(
        f"{'s':>5} {'l_s':>16} {'l_s/s^2':>9} {'max lobe':>11} {'max emb':>8} "
        f"{'order err':>9} {'max|W|':>7} {'b_s':>10} {'time':>6}"
    )
    for s in degrees:
        t0 = time.time()
        q, analysis = optimize_rock4(s, args.eta)
        deg = build_rock4_degree(s, q, analysis, args.eta)
        check_rock4_degree(deg, analysis, args.eta, args.digits)
        deg.ellipse_b = rock4_ellipse(deg)
        if args.precision_check:
            precision_check_rock4(deg, q, analysis, args)
        results.append(deg)
        print(
            f"{s:5d} {mpmath.nstr(deg.ls, 14):>16} {float(deg.ls) / s**2:9.6f} "
            f"{float(deg.max_lobe):11.9f} {deg.max_emb:8.5f} "
            f"{float(deg.order_err):9.1e} {float(deg.max_coef):7.4f} "
            f"{deg.ellipse_b:10.4e} {time.time() - t0:6.1f}",
            flush=True,
        )
    return results


def compare_literals(s, pairs, digits):
    for lo_v, hi_v in pairs:
        if c_literal(lo_v, digits) != c_literal(hi_v, digits):
            raise RuntimeError(f"s={s}: precision check failed ({lo_v} vs {hi_v})")


def precision_check_rock4(deg, q, analysis, args):
    """Self-check 5 for ROCK4: Stage B at dps + 20 changes no emitted digit."""
    with mp.workdps(args.dps + 20):
        hi = build_rock4_degree(deg.s, q, analysis, args.eta)
    pairs = [(deg.ls, hi.ls)] + list(
        zip(deg.wa + deg.wb + deg.wbb, hi.wa + hi.wb + hi.wbb)
    )
    pairs += list(zip(deg.mu[1:], hi.mu[1:])) + list(zip(deg.kappa[2:], hi.kappa[2:]))
    compare_literals(deg.s, pairs, args.digits)


def precision_check(deg, alpha, beta, analysis, args):
    """Self-check 5: Stage B at dps + 20 must not change any emitted digit."""
    with mp.workdps(args.dps + 20):
        hi = build_rock2_degree(deg.s, alpha, beta, analysis, args.eta)
    D = args.digits
    pairs = [(deg.ls, hi.ls), (deg.sigma, hi.sigma), (deg.corr, hi.corr)]
    pairs += list(zip(deg.mu[1:], hi.mu[1:])) + list(zip(deg.kappa[2:], hi.kappa[2:]))
    compare_literals(deg.s, pairs, D)


def half_ulp(text):
    """Half a unit in the last printed place of a decimal string."""
    return mpf(5) * mpf(10) ** (Decimal(text).as_tuple().exponent - 1)


def validate_paper(args):
    """Self-check 6: reproduce [AM01, Tables 1-2] from the published (alpha, beta).

    The published inputs carry only 6-7 significant digits, so each input is
    perturbed by half a unit in its last printed place; the published a_s and
    l_s must lie within the resulting range of Stage B outputs, widened by one
    unit in the last printed place of those outputs (the published values
    appear to be truncated in some cases, e.g. l_5 = 19.063 vs 19.0638)."""
    print("Stage B with the published (alpha_s, beta_s) of [AM01, Table 2]:")
    print(
        f"{'s':>4} {'a range (ours)':>24} {'a (paper)':>10}  {'(1+a)d range (ours)':>28} {'l_s (paper)':>11}  ok"
    )
    all_ok = True
    for s, (al, be, a_paper, l_paper) in AM01_TABLES.items():
        a_vals, l_vals = [], []
        for dal in (-1, 1):
            for dbe in (-1, 1):
                pairs = [(mpf(al) + dal * half_ulp(al), mpf(be) + dbe * half_ulp(be))]
                A, B = stieltjes_monic(pairs, s - 2)
                a, d = solve_a(A, B, pairs, mpf(a_paper))
                a_vals.append(a)
                l_vals.append((1 + a) * d)
        a_lo, a_hi = min(a_vals) - 2 * half_ulp(a_paper), max(a_vals) + 2 * half_ulp(
            a_paper
        )
        l_lo, l_hi = min(l_vals) - 2 * half_ulp(l_paper), max(l_vals) + 2 * half_ulp(
            l_paper
        )
        ok = a_lo <= mpf(a_paper) <= a_hi and l_lo <= mpf(l_paper) <= l_hi
        all_ok = all_ok and ok
        print(
            f"{s:4d} [{mpmath.nstr(min(a_vals), 8)}, {mpmath.nstr(max(a_vals), 8)}] {a_paper:>10}  "
            f"[{mpmath.nstr(min(l_vals), 10)}, {mpmath.nstr(max(l_vals), 10)}] {l_paper:>11}  "
            f"{'yes' if ok else 'NO'}"
        )
    print("validation", "PASSED" if all_ok else "FAILED")
    return all_ok


def parse_args(argv):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--method", choices=["rock2", "rock4"], required=True)
    p.add_argument("--max-degree", type=int, default=MAX_DEGREE_DEFAULT)
    p.add_argument(
        "--degrees",
        type=lambda v: [int(x) for x in v.split(",")],
        help="comma-separated explicit degree list (testing); overrides --max-degree",
    )
    p.add_argument(
        "--eta", type=float, default=ETA_DEFAULT, help="damping (shipped tables: 0.95)"
    )
    p.add_argument("--dps", type=int, default=DPS_DEFAULT)
    p.add_argument("--digits", type=int, default=DIGITS_DEFAULT)
    p.add_argument(
        "--output",
        help="output .def file (default: src/arkode/arkode_lsrkstep_<method>.def)",
    )
    p.add_argument(
        "--no-write",
        action="store_true",
        help="run all stages and checks, write nothing",
    )
    p.add_argument(
        "--precision-check", action="store_true", help="self-check 5 (slower)"
    )
    p.add_argument(
        "--validate-paper", action="store_true", help="self-check 6, then exit"
    )
    args = p.parse_args(argv)
    args.argv = argv
    if args.digits > args.dps - 15:
        p.error("--digits must be at least 15 below --dps")
    if args.degrees and min(args.degrees) < MIN_DEGREE[args.method]:
        p.error(f"degrees for {args.method} must be >= {MIN_DEGREE[args.method]}")
    if args.max_degree < MIN_DEGREE[args.method]:
        p.error(f"--max-degree must be >= {MIN_DEGREE[args.method]}")
    return args


def main(argv):
    args = parse_args(argv)
    mp.dps = args.dps
    if args.validate_paper:
        if args.method != "rock2":
            sys.exit(
                "--validate-paper is available only for rock2: [A02] does not "
                "publish the zeros of w"
            )
        return 0 if validate_paper(args) else 1
    degrees = generate_rock2(args) if args.method == "rock2" else generate_rock4(args)
    if not args.no_write:
        repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        path = args.output or os.path.join(
            repo, "src", "arkode", f"arkode_lsrkstep_{args.method}.def"
        )
        write_def(path, args.method, degrees, args)
        print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
