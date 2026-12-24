/* -----------------------------------------------------------------
 * Programmer(s): Scott D. Cohen, Alan C. Hindmarsh, Radu Serban,
 *                Aaron Collier and Mustafa Aggul @ LLNL
 * -----------------------------------------------------------------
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
 * -----------------------------------------------------------------
 * Working-precision Serial NVECTOR kernels.
 * -----------------------------------------------------------------*/

#include <sundials/sundials_config.h>

/* Use C complex arithmetic and the same math functions as the C kernels. */
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
#define SUN_CREAL(z) (__real__(z))
#define SUN_CIMAG(z) (__imag__(z))
#if defined(SUNDIALS_SINGLE_PRECISION)
#define SUNCCONJ(z) (__builtin_conjf(z))
#define SUNCabs(z)  (__builtin_cabsf(z))
#elif defined(SUNDIALS_DOUBLE_PRECISION)
#define SUNCCONJ(z) (__builtin_conj(z))
#define SUNCabs(z)  (__builtin_cabs(z))
#else
#define SUNCCONJ(z) (__builtin_conjl(z))
#define SUNCabs(z)  (__builtin_cabsl(z))
#endif
#endif

#include <cstdint>
#include <tuple>

#include <nvector/nvector_serial_deprecated.h>
#include <sundials/priv/sundials_context_impl.h>
#include <sundials/priv/sundials_errors_impl.h>
#include <sundials/sundials_math.h>
#include "nvector_serial_impl.h"
#include "nvector_serial_formats.hpp"

#define ZERO   SUN_RCONST(0.0)
#define HALF   SUN_RCONST(0.5)
#define ONE    SUN_RCONST(1.0)
#define ONEPT5 SUN_RCONST(1.5)

namespace {
template<typename Scalar>
struct SerialKernels
{
  static sunindextype Length(N_Vector v)
  {
    return NV_CONTENT_S(v)->length;
  }

  static Scalar* Data(N_Vector v)
  {
    return static_cast<Scalar*>(NV_CONTENT_S(v)->data);
  }

  static void nvLinearSum_Serial(Scalar a, N_Vector x, Scalar b, N_Vector y,
                                 N_Vector z)
  {
    sunindextype i, N;
    Scalar c, *xd, *yd, *zd;
    N_Vector v1, v2;
    sunbooleantype test;

    xd = yd = zd = NULL;

    if (((SUN_REAL(b) == ONE) && (SUN_IMAG(b) == ZERO)) && (z == y))
    { /* BLAS usage: axpy y <- ax+y */
      Vaxpy_Serial(a, x, y);
      return;
    }

    if (((SUN_REAL(a) == ONE) && (SUN_IMAG(a) == ZERO)) && (z == x))
    { /* BLAS usage: axpy x <- by+x */
      Vaxpy_Serial(b, y, x);
      return;
    }

    /* Case: a == b == 1.0 */

    if (((SUN_REAL(a) == ONE) && (SUN_IMAG(a) == ZERO)) &&
        ((SUN_REAL(b) == ONE) && (SUN_IMAG(b) == ZERO)))
    {
      VSum_Serial(x, y, z);
      return;
    }

    /* Cases: (1) a == 1.0, b = -1.0, (2) a == -1.0, b == 1.0 */

    if ((test = (((SUN_REAL(a) == ONE) && (SUN_IMAG(a) == ZERO)) &&
                 ((SUN_REAL(b) == -ONE) && (SUN_IMAG(b) == ZERO)))) ||
        (((SUN_REAL(a) == -ONE) && (SUN_IMAG(a) == ZERO)) &&
         ((SUN_REAL(b) == ONE) && (SUN_IMAG(b) == ZERO))))
    {
      v1 = test ? y : x;
      v2 = test ? x : y;
      VDiff_Serial(v2, v1, z);
      return;
    }

    /* Cases: (1) a == 1.0, b == other or 0.0, (2) a == other or 0.0, b == 1.0 */
    /* if a or b is 0.0, then user should have called N_VScale */

    if ((test = ((SUN_REAL(a) == ONE) && (SUN_IMAG(a) == ZERO))) ||
        ((SUN_REAL(b) == ONE) && (SUN_IMAG(b) == ZERO)))
    {
      c  = test ? b : a;
      v1 = test ? y : x;
      v2 = test ? x : y;
      VLin1_Serial(c, v1, v2, z);
      return;
    }

    /* Cases: (1) a == -1.0, b != 1.0, (2) a != 1.0, b == -1.0 */

    if ((test = ((SUN_REAL(a) == -ONE) && (SUN_IMAG(a) == ZERO))) ||
        ((SUN_REAL(b) == -ONE) && (SUN_IMAG(b) == ZERO)))
    {
      c  = test ? b : a;
      v1 = test ? y : x;
      v2 = test ? x : y;
      VLin2_Serial(c, v1, v2, z);
      return;
    }

    /* Case: a == b */
    /* catches case both a and b are 0.0 - user should have called N_VConst */

    if (a == b)
    {
      VScaleSum_Serial(a, x, y, z);
      return;
    }

    /* Case: a == -b */

    if (a == -b)
    {
      VScaleDiff_Serial(a, x, y, z);
      return;
    }

    /* Do all cases not handled above:
       (1) a == other, b == 0.0 - user should have called N_VScale
       (2) a == 0.0, b == other - user should have called N_VScale
       (3) a,b == other, a !=b, a != -b */

    N  = Length(x);
    xd = Data(x);
    yd = Data(y);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = (a * xd[i]) + (b * yd[i]); }

    return;
  }

  static void nvConst_Serial(Scalar c, N_Vector z)
  {
    sunindextype i, N;
    Scalar* zd;

    zd = NULL;

    N  = Length(z);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = c; }

    return;
  }

  static void nvProd_Serial(N_Vector x, N_Vector y, N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *yd, *zd;

    xd = yd = zd = NULL;

    N  = Length(x);
    xd = Data(x);
    yd = Data(y);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = xd[i] * yd[i]; }

    return;
  }

  static void nvDiv_Serial(N_Vector x, N_Vector y, N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *yd, *zd;

    xd = yd = zd = NULL;

    N  = Length(x);
    xd = Data(x);
    yd = Data(y);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = xd[i] / yd[i]; }

    return;
  }

  static void nvScale_Serial(Scalar c, N_Vector x, N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *zd;

    xd = zd = NULL;

    if (z == x)
    { /* BLAS usage: scale x <- cx */
      VScaleBy_Serial(c, x);
      return;
    }

    if ((SUN_REAL(c) == ONE) && (SUN_IMAG(c) == ZERO)) { VCopy_Serial(x, z); }
    else if ((SUN_REAL(c) == -ONE) && (SUN_IMAG(c) == ZERO))
    {
      VNeg_Serial(x, z);
    }
    else
    {
      N  = Length(x);
      xd = Data(x);
      zd = Data(z);
      for (i = 0; i < N; i++) { zd[i] = c * xd[i]; }
    }

    return;
  }

  static void nvAbs_Serial(N_Vector x, N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *zd;

    xd = zd = NULL;

    N  = Length(x);
    xd = Data(x);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = SUNabs(xd[i]); }

    return;
  }

  static void nvInv_Serial(N_Vector x, N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *zd;

    xd = zd = NULL;

    N  = Length(x);
    xd = Data(x);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = (Scalar)ONE / xd[i]; }

    return;
  }

  static void nvAddConst_Serial(N_Vector x, Scalar b, N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *zd;

    xd = zd = NULL;

    N  = Length(x);
    xd = Data(x);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = xd[i] + b; }

    return;
  }

  static sunrealtype nvDotProdReal_Serial(N_Vector x, N_Vector y)
  {
    sunindextype i, N;
    Scalar sum, *xd, *yd;

    sum = ZERO;
    xd = yd = NULL;

    N  = Length(x);
    xd = Data(x);
    yd = Data(y);

    for (i = 0; i < N; i++) { sum += SUNCONJ(xd[i]) * yd[i]; }

    return SUN_REAL(sum);
  }

  static SUNErrCode nvDotProd_Serial(N_Vector x, N_Vector y, Scalar* result)
  {
    sunindextype i, N;
    Scalar sum, *xd, *yd;

    sum = ZERO;
    xd = yd = NULL;

    N  = Length(x);
    xd = Data(x);
    yd = Data(y);

    for (i = 0; i < N; i++) { sum += SUNCONJ(xd[i]) * yd[i]; }

    *result = sum;

    return SUN_SUCCESS;
  }

  static sunrealtype nvMaxNorm_Serial(N_Vector x)
  {
    sunindextype i, N;
    sunrealtype max;
    Scalar* xd;

    max = ZERO;
    xd  = NULL;

    N  = Length(x);
    xd = Data(x);

    for (i = 0; i < N; i++)
    {
      if (SUNabs(xd[i]) > max) { max = SUNabs(xd[i]); }
    }

    return max;
  }

  static sunrealtype nvWrmsNorm_Serial(N_Vector x, N_Vector w)
  {
    SUNFunctionBegin(x->sunctx);
    sunrealtype norm = nvWSqrSumLocal_Serial(x, w);
    SUNCheckLastErrNoRet();
    norm = SUNRsqrt(norm / Length(x));
    return norm;
  }

  static sunrealtype nvWSqrSumLocal_Serial(N_Vector x, N_Vector w)
  {
    sunindextype i, N;
    sunrealtype sum;
    Scalar prodi, *xd, *wd;

    sum = ZERO;
    xd = wd = NULL;

    N  = Length(x);
    xd = Data(x);
    wd = Data(w);

    for (i = 0; i < N; i++)
    {
      prodi = xd[i] * wd[i];
      sum += SUNSQR(SUNabs(prodi));
    }

    return sum;
  }

  static sunrealtype nvWrmsNormMask_Serial(N_Vector x, N_Vector w,
                                           N_Vector id)
  {
    SUNFunctionBegin(x->sunctx);
    sunrealtype norm = nvWSqrSumMaskLocal_Serial(x, w, id);
    SUNCheckLastErrNoRet();
    norm = SUNRsqrt(norm / Length(x));
    return norm;
  }

  static sunrealtype nvWSqrSumMaskLocal_Serial(N_Vector x, N_Vector w,
                                               N_Vector id)
  {
    sunindextype i, N;
    Scalar prodi, *xd, *wd, *idd;
    sunrealtype sum;

    sum = ZERO;
    xd = wd = idd = NULL;

    N   = Length(x);
    xd  = Data(x);
    wd  = Data(w);
    idd = Data(id);

    for (i = 0; i < N; i++)
    {
      if (SUN_REAL(idd[i]) > ZERO)
      {
        prodi = xd[i] * wd[i];
        sum += SUNSQR(SUNabs(prodi));
      }
    }

    return sum;
  }

  static sunrealtype nvMin_Serial(N_Vector x)
  {
    sunindextype i, N;
    sunrealtype min;
    Scalar* xd;

    xd = NULL;

    N  = Length(x);
    xd = Data(x);

    min = SUN_REAL(xd[0]);

    for (i = 1; i < N; i++)
    {
      if (SUN_REAL(xd[i]) < min) { min = SUN_REAL(xd[i]); }
    }

    return SUN_REAL(min);
  }

  static sunrealtype nvWL2Norm_Serial(N_Vector x, N_Vector w)
  {
    sunindextype i, N;
    Scalar prodi, *xd, *wd;
    sunrealtype sum;

    sum = ZERO;
    xd = wd = NULL;

    N  = Length(x);
    xd = Data(x);
    wd = Data(w);

    for (i = 0; i < N; i++)
    {
      prodi = xd[i] * wd[i];
      sum += SUNSQR(SUNabs(prodi));
    }

    return SUNRsqrt(sum);
  }

  static sunrealtype nvL1Norm_Serial(N_Vector x)
  {
    sunindextype i, N;
    sunrealtype sum;
    Scalar* xd;

    sum = ZERO;
    xd  = NULL;

    N  = Length(x);
    xd = Data(x);

    for (i = 0; i < N; i++) { sum += SUNabs(xd[i]); }

    return sum;
  }

  static void nvCompare_Serial(sunrealtype c, N_Vector x, N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *zd;

    xd = zd = NULL;

    N  = Length(x);
    xd = Data(x);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = (SUNabs(xd[i]) >= c) ? ONE : ZERO; }

    return;
  }

  static sunbooleantype nvInvTest_Serial(N_Vector x, N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *zd;
    sunbooleantype no_zero_found;

    xd = zd = NULL;

    N  = Length(x);
    xd = Data(x);
    zd = Data(z);

    no_zero_found = SUNTRUE;
    for (i = 0; i < N; i++)
    {
      if (xd[i] == ZERO) { no_zero_found = SUNFALSE; }
      else { zd[i] = ONE / xd[i]; }
    }

    return no_zero_found;
  }

  static sunbooleantype nvConstrMask_Serial(N_Vector c, N_Vector x,
                                            N_Vector m)
  {
    sunindextype i, N;
    Scalar temp;
    Scalar *cd, *xd, *md;

    cd = xd = md = NULL;

    N  = Length(x);
    xd = Data(x);
    cd = Data(c);
    md = Data(m);

    temp = ZERO;

    for (i = 0; i < N; i++)
    {
      md[i] = ZERO;

      /* Continue if no constraints were set for the variable */
      if (cd[i] == ZERO) { continue; }

      /* Check if a set constraint has been violated */
      sunrealtype tq = SUN_REAL(xd[i] * cd[i]);
      if ((SUNRabs(SUN_REAL(cd[i])) > ONEPT5 && tq <= ZERO) ||
          (SUNRabs(SUN_REAL(cd[i])) > HALF && tq < ZERO))
      {
        temp = md[i] = ONE;
      }
    }

    /* Return false if any constraint was violated */
    return (temp == ONE) ? SUNFALSE : SUNTRUE;
  }

  static sunrealtype nvMinQuotient_Serial(N_Vector num, N_Vector denom)
  {
    sunbooleantype notEvenOnce;
    sunindextype i, N;
    Scalar *nd, *dd;
    sunrealtype min;

    nd = dd = NULL;

    N  = Length(num);
    nd = Data(num);
    dd = Data(denom);

    notEvenOnce = SUNTRUE;
    min         = SUN_BIG_REAL;

    for (i = 0; i < N; i++)
    {
      if (SUN_REAL(dd[i]) == ZERO) { continue; }
      else
      {
        if (!notEvenOnce) { min = SUNMIN(min, SUN_REAL(nd[i] / dd[i])); }
        else
        {
          min         = SUN_REAL(nd[i] / dd[i]);
          notEvenOnce = SUNFALSE;
        }
      }
    }

    return (min);
  }

  /*
   * -----------------------------------------------------------------
   * fused vector operations
   * -----------------------------------------------------------------
   */

  static SUNErrCode nvLinearCombination_Serial(int nvec, Scalar* c, N_Vector* X,
                                               N_Vector z)
  {
    SUNFunctionBegin(X[0]->sunctx);

    int i;
    sunindextype j, N;
    Scalar* zd = NULL;
    Scalar* xd = NULL;

    /* invalid number of vectors */
    SUNAssert(nvec >= 1, SUN_ERR_ARG_OUTOFRANGE);

    /* should have called N_VScale */
    if (nvec == 1)
    {
      nvScale_Serial(c[0], X[0], z);
      SUNCheckLastErr();
      return SUN_SUCCESS;
    }

    /* should have called N_VLinearSum */
    if (nvec == 2)
    {
      nvLinearSum_Serial(c[0], X[0], c[1], X[1], z);
      SUNCheckLastErr();
      return SUN_SUCCESS;
    }

    /* get vector length and data array */
    N  = Length(z);
    zd = Data(z);

    /*
     * X[0] += c[i]*X[i], i = 1,...,nvec-1
     */
    if ((X[0] == z) && ((SUN_REAL(c[0]) == ONE) && (SUN_IMAG(c[0]) == ZERO)))
    {
      for (i = 1; i < nvec; i++)
      {
        xd = Data(X[i]);
        for (j = 0; j < N; j++) { zd[j] += c[i] * xd[j]; }
      }
      return SUN_SUCCESS;
    }

    /*
     * X[0] = c[0] * X[0] + sum{ c[i] * X[i] }, i = 1,...,nvec-1
     */
    if (X[0] == z)
    {
      for (j = 0; j < N; j++) { zd[j] *= c[0]; }
      for (i = 1; i < nvec; i++)
      {
        xd = Data(X[i]);
        for (j = 0; j < N; j++) { zd[j] += c[i] * xd[j]; }
      }
      return SUN_SUCCESS;
    }

    /*
     * z = sum{ c[i] * X[i] }, i = 0,...,nvec-1
     */
    xd = Data(X[0]);
    for (j = 0; j < N; j++) { zd[j] = c[0] * xd[j]; }
    for (i = 1; i < nvec; i++)
    {
      xd = Data(X[i]);
      for (j = 0; j < N; j++) { zd[j] += c[i] * xd[j]; }
    }
    return SUN_SUCCESS;
  }

  static SUNErrCode nvScaleAddMulti_Serial(int nvec, Scalar* a, N_Vector x,
                                           N_Vector* Y, N_Vector* Z)
  {
    SUNFunctionBegin(x->sunctx);
    int i;
    sunindextype j, N;
    Scalar* xd = NULL;
    Scalar* yd = NULL;
    Scalar* zd = NULL;

    /* invalid number of vectors */
    SUNAssert(nvec >= 1, SUN_ERR_ARG_OUTOFRANGE);

    /* should have called N_VLinearSum */
    if (nvec == 1)
    {
      nvLinearSum_Serial(a[0], x, (Scalar)ONE, Y[0], Z[0]);
      SUNCheckLastErr();
      return SUN_SUCCESS;
    }

    /* get vector length and data array */
    N  = Length(x);
    xd = Data(x);

    /*
     * Y[i][j] += a[i] * x[j]
     */
    if (Y == Z)
    {
      for (i = 0; i < nvec; i++)
      {
        yd = Data(Y[i]);
        for (j = 0; j < N; j++) { yd[j] += a[i] * xd[j]; }
      }
      return SUN_SUCCESS;
    }

    /*
     * Z[i][j] = Y[i][j] + a[i] * x[j]
     */
    for (i = 0; i < nvec; i++)
    {
      yd = Data(Y[i]);
      zd = Data(Z[i]);
      for (j = 0; j < N; j++) { zd[j] = a[i] * xd[j] + yd[j]; }
    }
    return SUN_SUCCESS;
  }

  static SUNErrCode nvDotProdMulti_Serial(int nvec, N_Vector x, N_Vector* Y,
                                          Scalar* dotprods)
  {
    SUNFunctionBegin(x->sunctx);
    int i;
    sunindextype j, N;
    Scalar* xd = NULL;
    Scalar* yd = NULL;

    /* invalid number of vectors */
    SUNAssert(nvec >= 1, SUN_ERR_ARG_OUTOFRANGE);

    /* Multi-dot conjugates Y[0], so call the scalar dot with Y[0] first. */
    if (nvec == 1)
    {
      SUNCheckCall(nvDotProd_Serial(Y[0], x, &dotprods[0]));
      SUNCheckLastErr();
      return SUN_SUCCESS;
    }

    /* get vector length and data array */
    N  = Length(x);
    xd = Data(x);

    /* compute multiple dot products */
    for (i = 0; i < nvec; i++)
    {
      yd          = Data(Y[i]);
      dotprods[i] = (Scalar)ZERO;
      // Preserve the legacy multi-dot operand order and double-precision conj.
      for (j = 0; j < N; j++)
      {
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
        dotprods[i] += __builtin_conj(yd[j]) * xd[j];
#else
        dotprods[i] += static_cast<double>(yd[j]) * xd[j];
#endif
      }
    }

    return SUN_SUCCESS;
  }

  /*
   * -----------------------------------------------------------------
   * vector array operations
   * -----------------------------------------------------------------
   */

  static SUNErrCode nvLinearSumVectorArray_Serial(int nvec, Scalar a, N_Vector* X,
                                                  Scalar b, N_Vector* Y,
                                                  N_Vector* Z)
  {
    SUNFunctionBegin(X[0]->sunctx);
    int i;
    sunindextype j, N;
    Scalar* xd = NULL;
    Scalar* yd = NULL;
    Scalar* zd = NULL;
    Scalar c;
    N_Vector* V1;
    N_Vector* V2;
    sunbooleantype test;

    /* invalid number of vectors */
    SUNAssert(nvec >= 1, SUN_ERR_ARG_OUTOFRANGE);

    /* should have called N_VLinearSum */
    if (nvec == 1)
    {
      nvLinearSum_Serial(a, X[0], b, Y[0], Z[0]);
      SUNCheckLastErr();
      return SUN_SUCCESS;
    }

    /* BLAS usage: axpy y <- ax+y */
    if (((SUN_REAL(b) == ONE) && (SUN_IMAG(b) == ZERO)) && (Z == Y))
    {
      VaxpyVectorArray_Serial(nvec, a, X, Y);
      return SUN_SUCCESS;
    }

    /* BLAS usage: axpy x <- by+x */
    if (((SUN_REAL(a) == ONE) && (SUN_IMAG(a) == ZERO)) && (Z == X))
    {
      VaxpyVectorArray_Serial(nvec, b, Y, X);
      return SUN_SUCCESS;
    }

    /* Case: a == b == 1.0 */
    if (((SUN_REAL(a) == ONE) && (SUN_IMAG(a) == ZERO)) &&
        ((SUN_REAL(b) == ONE) && (SUN_IMAG(b) == ZERO)))
    {
      VSumVectorArray_Serial(nvec, X, Y, Z);
      return SUN_SUCCESS;
    }

    /* Cases:                    */
    /*   (1) a == 1.0, b = -1.0, */
    /*   (2) a == -1.0, b == 1.0 */
    if ((test = (((SUN_REAL(a) == ONE) && (SUN_IMAG(a) == ZERO)) &&
                 ((SUN_REAL(b) == -ONE) && (SUN_IMAG(b) == ZERO)))) ||
        (((SUN_REAL(a) == -ONE) && (SUN_IMAG(a) == ZERO)) &&
         ((SUN_REAL(b) == ONE) && (SUN_IMAG(b) == ZERO))))
    {
      V1 = test ? Y : X;
      V2 = test ? X : Y;
      VDiffVectorArray_Serial(nvec, V2, V1, Z);
      return SUN_SUCCESS;
    }

    /* Cases:                                                  */
    /*   (1) a == 1.0, b == other or 0.0,                      */
    /*   (2) a == other or 0.0, b == 1.0                       */
    /* if a or b is 0.0, then user should have called N_VScale */
    if ((test = ((SUN_REAL(a) == ONE) && (SUN_IMAG(a) == ZERO))) ||
        ((SUN_REAL(b) == ONE) && (SUN_IMAG(b) == ZERO)))
    {
      c  = test ? b : a;
      V1 = test ? Y : X;
      V2 = test ? X : Y;
      VLin1VectorArray_Serial(nvec, c, V1, V2, Z);
      return SUN_SUCCESS;
    }

    /* Cases:                     */
    /*   (1) a == -1.0, b != 1.0, */
    /*   (2) a != 1.0, b == -1.0  */
    if ((test = ((SUN_REAL(a) == -ONE) && (SUN_IMAG(a) == ZERO))) ||
        ((SUN_REAL(b) == -ONE) && (SUN_IMAG(b) == ZERO)))
    {
      c  = test ? b : a;
      V1 = test ? Y : X;
      V2 = test ? X : Y;
      VLin2VectorArray_Serial(nvec, c, V1, V2, Z);
      return SUN_SUCCESS;
    }

    /* Case: a == b                                                         */
    /* catches case both a and b are 0.0 - user should have called N_VConst */
    if (a == b)
    {
      VScaleSumVectorArray_Serial(nvec, a, X, Y, Z);
      return SUN_SUCCESS;
    }

    /* Case: a == -b */
    if (a == -b)
    {
      VScaleDiffVectorArray_Serial(nvec, a, X, Y, Z);
      return SUN_SUCCESS;
    }

    /* Do all cases not handled above:                               */
    /*   (1) a == other, b == 0.0 - user should have called N_VScale */
    /*   (2) a == 0.0, b == other - user should have called N_VScale */
    /*   (3) a,b == other, a !=b, a != -b                            */

    /* get vector length */
    N = Length(Z[0]);

    /* compute linear sum for each vector pair in vector arrays */
    for (i = 0; i < nvec; i++)
    {
      xd = Data(X[i]);
      yd = Data(Y[i]);
      zd = Data(Z[i]);
      for (j = 0; j < N; j++) { zd[j] = a * xd[j] + b * yd[j]; }
    }

    return SUN_SUCCESS;
  }

  static SUNErrCode nvScaleVectorArray_Serial(int nvec, Scalar* c, N_Vector* X,
                                              N_Vector* Z)
  {
    SUNFunctionBegin(X[0]->sunctx);
    int i;
    sunindextype j, N;
    Scalar* xd = NULL;
    Scalar* zd = NULL;

    /* invalid number of vectors */
    SUNAssert(nvec >= 1, SUN_ERR_ARG_OUTOFRANGE);

    /* should have called N_VScale */
    if (nvec == 1)
    {
      nvScale_Serial(c[0], X[0], Z[0]);
      SUNCheckLastErr();
      return SUN_SUCCESS;
    }

    /* get vector length */
    N = Length(Z[0]);

    /*
     * X[i] *= c[i]
     */
    if (X == Z)
    {
      for (i = 0; i < nvec; i++)
      {
        xd = Data(X[i]);
        for (j = 0; j < N; j++) { xd[j] *= c[i]; }
      }
      return SUN_SUCCESS;
    }

    /*
     * Z[i] = c[i] * X[i]
     */
    for (i = 0; i < nvec; i++)
    {
      xd = Data(X[i]);
      zd = Data(Z[i]);
      for (j = 0; j < N; j++) { zd[j] = c[i] * xd[j]; }
    }
    return SUN_SUCCESS;
  }

  static SUNErrCode nvConstVectorArray_Serial(int nvec, Scalar c,
                                              N_Vector* Z)
  {
    SUNFunctionBegin(Z[0]->sunctx);
    int i;
    sunindextype j, N;
    Scalar* zd = NULL;

    /* invalid number of vectors */
    SUNAssert(nvec >= 1, SUN_ERR_ARG_OUTOFRANGE);

    /* should have called N_VConst */
    if (nvec == 1)
    {
      nvConst_Serial(c, Z[0]);
      SUNCheckLastErr();
      return SUN_SUCCESS;
    }

    /* get vector length */
    N = Length(Z[0]);

    /* set each vector in the vector array to a constant */
    for (i = 0; i < nvec; i++)
    {
      zd = Data(Z[i]);
      for (j = 0; j < N; j++) { zd[j] = c; }
    }

    return SUN_SUCCESS;
  }

  static SUNErrCode nvWrmsNormVectorArray_Serial(int nvec, N_Vector* X,
                                                 N_Vector* W,
                                                 sunrealtype* nrm)
  {
    SUNFunctionBegin(X[0]->sunctx);
    int i;
    sunindextype j, N;
    Scalar* wd = NULL;
    Scalar* xd = NULL;

    /* invalid number of vectors */
    SUNAssert(nvec >= 1, SUN_ERR_ARG_OUTOFRANGE);

    /* should have called N_VWrmsNorm */
    if (nvec == 1)
    {
      nrm[0] = nvWrmsNorm_Serial(X[0], W[0]);
      SUNCheckLastErr();
      return SUN_SUCCESS;
    }

    /* get vector length */
    N = Length(X[0]);

    /* compute the WRMS norm for each vector in the vector array */
    for (i = 0; i < nvec; i++)
    {
      xd     = Data(X[i]);
      wd     = Data(W[i]);
      nrm[i] = ZERO;
      for (j = 0; j < N; j++) { nrm[i] += SUNSQR(SUNabs(xd[j] * wd[j])); }
      nrm[i] = SUNRsqrt(nrm[i] / N);
    }

    return SUN_SUCCESS;
  }

  static SUNErrCode nvWrmsNormMaskVectorArray_Serial(int nvec, N_Vector* X,
                                                     N_Vector* W, N_Vector id,
                                                     sunrealtype* nrm)
  {
    SUNFunctionBegin(X[0]->sunctx);
    int i;
    sunindextype j, N;
    Scalar* wd  = NULL;
    Scalar* xd  = NULL;
    Scalar* idd = NULL;

    /* invalid number of vectors */
    SUNAssert(nvec >= 1, SUN_ERR_ARG_OUTOFRANGE);

    /* should have called N_VWrmsNorm */
    if (nvec == 1)
    {
      nrm[0] = nvWrmsNormMask_Serial(X[0], W[0], id);
      SUNCheckLastErr();
      return SUN_SUCCESS;
    }

    /* get vector length and mask data array */
    N   = Length(X[0]);
    idd = Data(id);

    /* compute the WRMS norm for each vector in the vector array */
    for (i = 0; i < nvec; i++)
    {
      xd     = Data(X[i]);
      wd     = Data(W[i]);
      nrm[i] = ZERO;
      for (j = 0; j < N; j++)
      {
        if (SUN_REAL(idd[j]) > ZERO)
        {
          nrm[i] += SUNSQR(SUNabs(xd[j] * wd[j]));
        }
      }
      nrm[i] = SUNRsqrt(nrm[i] / N);
    }

    return SUN_SUCCESS;
  }

  static SUNErrCode nvScaleAddMultiVectorArray_Serial(int nvec, int nsum,
                                                      Scalar* a, N_Vector* X,
                                                      N_Vector** Y,
                                                      N_Vector** Z)
  {
    SUNFunctionBegin(X[0]->sunctx);
    int i, j;
    sunindextype k, N;
    Scalar* xd = NULL;
    Scalar* yd = NULL;
    Scalar* zd = NULL;

    /* invalid number of vectors */
    SUNAssert(nvec >= 1 && nsum >= 1, SUN_ERR_ARG_OUTOFRANGE);

    /* ---------------------------
     * Special cases for nvec == 1
     * --------------------------- */

    if (nvec == 1)
    {
      /* should have called N_VLinearSum */
      if (nsum == 1)
      {
        nvLinearSum_Serial(a[0], X[0], (Scalar)ONE, Y[0][0], Z[0][0]);
        SUNCheckLastErr();
        return SUN_SUCCESS;
      }

      /* The former temporary vector lists were always distinct. */
      N  = Length(X[0]);
      xd = Data(X[0]);
      for (j = 0; j < nsum; j++)
      {
        yd = Data(Y[j][0]);
        zd = Data(Z[j][0]);
        for (k = 0; k < N; k++) { zd[k] = a[j] * xd[k] + yd[k]; }
      }
      return SUN_SUCCESS;
    }

    /* --------------------------
     * Special cases for nvec > 1
     * -------------------------- */

    /* should have called N_VLinearSumVectorArray */
    if (nsum == 1)
    {
      SUNCheckCall(nvLinearSumVectorArray_Serial(nvec, a[0], X, ONE, Y[0], Z[0]));
      return SUN_SUCCESS;
    }

    /* ----------------------------
     * Compute multiple linear sums
     * ---------------------------- */

    /* get vector length */
    N = Length(X[0]);

    /*
     * Y[i][j] += a[i] * x[j]
     */
    if (Y == Z)
    {
      for (i = 0; i < nvec; i++)
      {
        xd = Data(X[i]);
        for (j = 0; j < nsum; j++)
        {
          yd = Data(Y[j][i]);
          for (k = 0; k < N; k++) { yd[k] += a[j] * xd[k]; }
        }
      }
      return SUN_SUCCESS;
    }

    /*
     * Z[i][j] = Y[i][j] + a[i] * x[j]
     */
    for (i = 0; i < nvec; i++)
    {
      xd = Data(X[i]);
      for (j = 0; j < nsum; j++)
      {
        yd = Data(Y[j][i]);
        zd = Data(Z[j][i]);
        for (k = 0; k < N; k++) { zd[k] = a[j] * xd[k] + yd[k]; }
      }
    }
    return SUN_SUCCESS;
  }

  static SUNErrCode nvLinearCombinationVectorArray_Serial(int nvec, int nsum,
                                                          Scalar* c, N_Vector** X,
                                                          N_Vector* Z)
  {
    SUNFunctionBegin(X[0][0]->sunctx);
    int i;          /* vector arrays index in summation [0,nsum) */
    int j;          /* vector index in vector array     [0,nvec) */
    sunindextype k; /* element index in vector          [0,N)    */
    sunindextype N;
    Scalar* zd = NULL;
    Scalar* xd = NULL;

    /* invalid number of vectors */
    SUNAssert(nvec >= 1 && nsum >= 1, SUN_ERR_ARG_OUTOFRANGE);

    /* ---------------------------
     * Special cases for nvec == 1
     * --------------------------- */

    if (nvec == 1)
    {
      /* should have called N_VScale */
      if (nsum == 1)
      {
        nvScale_Serial(c[0], X[0][0], Z[0]);
        SUNCheckLastErr();
        return SUN_SUCCESS;
      }

      /* should have called N_VLinearSum */
      if (nsum == 2)
      {
        nvLinearSum_Serial(c[0], X[0][0], c[1], X[1][0], Z[0]);
        SUNCheckLastErr();
        return SUN_SUCCESS;
      }

      /* Follow the single-vector alias shortcut without flattening X. */
      N  = Length(Z[0]);
      zd = Data(Z[0]);
      if (X[0][0] != Z[0])
      {
        xd = Data(X[0][0]);
        for (k = 0; k < N; k++) { zd[k] = c[0] * xd[k]; }
      }
      else if (SUN_REAL(c[0]) != ONE || SUN_IMAG(c[0]) != ZERO)
      {
        for (k = 0; k < N; k++) { zd[k] *= c[0]; }
      }
      for (i = 1; i < nsum; i++)
      {
        xd = Data(X[i][0]);
        for (k = 0; k < N; k++) { zd[k] += c[i] * xd[k]; }
      }
      return SUN_SUCCESS;
    }

    /* --------------------------
     * Special cases for nvec > 1
     * -------------------------- */

    if (nsum == 1)
    {
      const Scalar coeff = c[0];
      N                  = Length(Z[0]);
      if (X[0] == Z)
      {
        for (j = 0; j < nvec; j++)
        {
          xd = Data(X[0][j]);
          for (k = 0; k < N; k++) { xd[k] *= coeff; }
        }
      }
      else
      {
        for (j = 0; j < nvec; j++)
        {
          xd = Data(X[0][j]);
          zd = Data(Z[j]);
          for (k = 0; k < N; k++) { zd[k] = coeff * xd[k]; }
        }
      }
      return SUN_SUCCESS;
    }

    /* should have called N_VLinearSumVectorArray */
    if (nsum == 2)
    {
      SUNCheckCall(nvLinearSumVectorArray_Serial(nvec, c[0], X[0], c[1], X[1], Z));
      return SUN_SUCCESS;
    }

    /* --------------------------
     * Compute linear combination
     * -------------------------- */

    /* get vector length */
    N = Length(Z[0]);

    /*
     * X[0][j] += c[i]*X[i][j], i = 1,...,nvec-1
     */
    if ((X[0] == Z) && ((SUN_REAL(c[0]) == ONE) && SUN_IMAG(c[0]) == ZERO))
    {
      for (j = 0; j < nvec; j++)
      {
        zd = Data(Z[j]);
        for (i = 1; i < nsum; i++)
        {
          xd = Data(X[i][j]);
          for (k = 0; k < N; k++) { zd[k] += c[i] * xd[k]; }
        }
      }
      return SUN_SUCCESS;
    }

    /*
     * X[0][j] = c[0] * X[0][j] + sum{ c[i] * X[i][j] }, i = 1,...,nvec-1
     */
    if (X[0] == Z)
    {
      for (j = 0; j < nvec; j++)
      {
        zd = Data(Z[j]);
        for (k = 0; k < N; k++) { zd[k] *= c[0]; }
        for (i = 1; i < nsum; i++)
        {
          xd = Data(X[i][j]);
          for (k = 0; k < N; k++) { zd[k] += c[i] * xd[k]; }
        }
      }
      return SUN_SUCCESS;
    }

    /*
     * Z[j] = sum{ c[i] * X[i][j] }, i = 0,...,nvec-1
     */
    for (j = 0; j < nvec; j++)
    {
      xd = Data(X[0][j]);
      zd = Data(Z[j]);
      for (k = 0; k < N; k++) { zd[k] = c[0] * xd[k]; }
      for (i = 1; i < nsum; i++)
      {
        xd = Data(X[i][j]);
        for (k = 0; k < N; k++) { zd[k] += c[i] * xd[k]; }
      }
    }
    return SUN_SUCCESS;
  }

private:
  /*
   * -----------------------------------------------------------------
   * private functions for special cases of vector operations
   * -----------------------------------------------------------------
   */

  static void VCopy_Serial(N_Vector x, N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *zd;

    xd = zd = NULL;

    N  = Length(x);
    xd = Data(x);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = xd[i]; }

    return;
  }

  static void VSum_Serial(N_Vector x, N_Vector y, N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *yd, *zd;

    xd = yd = zd = NULL;

    N  = Length(x);
    xd = Data(x);
    yd = Data(y);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = xd[i] + yd[i]; }

    return;
  }

  static void VDiff_Serial(N_Vector x, N_Vector y, N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *yd, *zd;

    xd = yd = zd = NULL;

    N  = Length(x);
    xd = Data(x);
    yd = Data(y);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = xd[i] - yd[i]; }

    return;
  }

  static void VNeg_Serial(N_Vector x, N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *zd;

    xd = zd = NULL;

    N  = Length(x);
    xd = Data(x);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = -xd[i]; }

    return;
  }

  static void VScaleSum_Serial(Scalar c, N_Vector x, N_Vector y, N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *yd, *zd;

    xd = yd = zd = NULL;

    N  = Length(x);
    xd = Data(x);
    yd = Data(y);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = c * (xd[i] + yd[i]); }

    return;
  }

  static void VScaleDiff_Serial(Scalar c, N_Vector x, N_Vector y,
                                N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *yd, *zd;

    xd = yd = zd = NULL;

    N  = Length(x);
    xd = Data(x);
    yd = Data(y);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = c * (xd[i] - yd[i]); }

    return;
  }

  static void VLin1_Serial(Scalar a, N_Vector x, N_Vector y, N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *yd, *zd;

    xd = yd = zd = NULL;

    N  = Length(x);
    xd = Data(x);
    yd = Data(y);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = (a * xd[i]) + yd[i]; }

    return;
  }

  static void VLin2_Serial(Scalar a, N_Vector x, N_Vector y, N_Vector z)
  {
    sunindextype i, N;
    Scalar *xd, *yd, *zd;

    xd = yd = zd = NULL;

    N  = Length(x);
    xd = Data(x);
    yd = Data(y);
    zd = Data(z);

    for (i = 0; i < N; i++) { zd[i] = (a * xd[i]) - yd[i]; }

    return;
  }

  static void Vaxpy_Serial(Scalar a, N_Vector x, N_Vector y)
  {
    sunindextype i, N;
    Scalar *xd, *yd;

    xd = yd = NULL;

    N  = Length(x);
    xd = Data(x);
    yd = Data(y);

    if ((SUN_REAL(a) == ONE) && (SUN_IMAG(a) == ZERO))
    {
      for (i = 0; i < N; i++) { yd[i] += xd[i]; }
      return;
    }

    if ((SUN_REAL(a) == -ONE) && (SUN_IMAG(a) == ZERO))
    {
      for (i = 0; i < N; i++) { yd[i] -= xd[i]; }
      return;
    }

    for (i = 0; i < N; i++) { yd[i] += a * xd[i]; }

    return;
  }

  static void VScaleBy_Serial(Scalar a, N_Vector x)
  {
    sunindextype i, N;
    Scalar* xd;

    xd = NULL;

    N  = Length(x);
    xd = Data(x);

    for (i = 0; i < N; i++) { xd[i] *= a; }

    return;
  }

  /*
   * -----------------------------------------------------------------
   * private functions for special cases of vector array operations
   * -----------------------------------------------------------------
   */

  static void VSumVectorArray_Serial(int nvec, N_Vector* X, N_Vector* Y,
                                     N_Vector* Z)
  {
    int i;
    sunindextype j, N;
    Scalar* xd = NULL;
    Scalar* yd = NULL;
    Scalar* zd = NULL;

    N = Length(X[0]);

    for (i = 0; i < nvec; i++)
    {
      xd = Data(X[i]);
      yd = Data(Y[i]);
      zd = Data(Z[i]);
      for (j = 0; j < N; j++) { zd[j] = xd[j] + yd[j]; }
    }
  }

  static void VDiffVectorArray_Serial(int nvec, N_Vector* X, N_Vector* Y,
                                      N_Vector* Z)
  {
    int i;
    sunindextype j, N;
    Scalar* xd = NULL;
    Scalar* yd = NULL;
    Scalar* zd = NULL;

    N = Length(X[0]);

    for (i = 0; i < nvec; i++)
    {
      xd = Data(X[i]);
      yd = Data(Y[i]);
      zd = Data(Z[i]);
      for (j = 0; j < N; j++) { zd[j] = xd[j] - yd[j]; }
    }
  }

  static void VScaleSumVectorArray_Serial(int nvec, Scalar c, N_Vector* X,
                                          N_Vector* Y, N_Vector* Z)
  {
    int i;
    sunindextype j, N;
    Scalar* xd = NULL;
    Scalar* yd = NULL;
    Scalar* zd = NULL;

    N = Length(X[0]);

    for (i = 0; i < nvec; i++)
    {
      xd = Data(X[i]);
      yd = Data(Y[i]);
      zd = Data(Z[i]);
      for (j = 0; j < N; j++) { zd[j] = c * (xd[j] + yd[j]); }
    }
  }

  static void VScaleDiffVectorArray_Serial(int nvec, Scalar c, N_Vector* X,
                                           N_Vector* Y, N_Vector* Z)
  {
    int i;
    sunindextype j, N;
    Scalar* xd = NULL;
    Scalar* yd = NULL;
    Scalar* zd = NULL;

    N = Length(X[0]);

    for (i = 0; i < nvec; i++)
    {
      xd = Data(X[i]);
      yd = Data(Y[i]);
      zd = Data(Z[i]);
      for (j = 0; j < N; j++) { zd[j] = c * (xd[j] - yd[j]); }
    }
  }

  static void VLin1VectorArray_Serial(int nvec, Scalar a, N_Vector* X,
                                      N_Vector* Y, N_Vector* Z)
  {
    int i;
    sunindextype j, N;
    Scalar* xd = NULL;
    Scalar* yd = NULL;
    Scalar* zd = NULL;

    N = Length(X[0]);

    for (i = 0; i < nvec; i++)
    {
      xd = Data(X[i]);
      yd = Data(Y[i]);
      zd = Data(Z[i]);
      for (j = 0; j < N; j++) { zd[j] = (a * xd[j]) + yd[j]; }
    }
  }

  static void VLin2VectorArray_Serial(int nvec, Scalar a, N_Vector* X,
                                      N_Vector* Y, N_Vector* Z)
  {
    int i;
    sunindextype j, N;
    Scalar* xd = NULL;
    Scalar* yd = NULL;
    Scalar* zd = NULL;

    N = Length(X[0]);

    for (i = 0; i < nvec; i++)
    {
      xd = Data(X[i]);
      yd = Data(Y[i]);
      zd = Data(Z[i]);
      for (j = 0; j < N; j++) { zd[j] = (a * xd[j]) - yd[j]; }
    }
  }

  static void VaxpyVectorArray_Serial(int nvec, Scalar a, N_Vector* X,
                                      N_Vector* Y)
  {
    int i;
    sunindextype j, N;
    Scalar* xd = NULL;
    Scalar* yd = NULL;

    N = Length(X[0]);

    if ((SUN_REAL(a) == ONE) && (SUN_IMAG(a) == ZERO))
    {
      for (i = 0; i < nvec; i++)
      {
        xd = Data(X[i]);
        yd = Data(Y[i]);
        for (j = 0; j < N; j++) { yd[j] += xd[j]; }
      }
      return;
    }

    if ((SUN_REAL(a) == -ONE) && (SUN_IMAG(a) == ZERO))
    {
      for (i = 0; i < nvec; i++)
      {
        xd = Data(X[i]);
        yd = Data(Y[i]);
        for (j = 0; j < N; j++) { yd[j] -= xd[j]; }
      }
      return;
    }

    for (i = 0; i < nvec; i++)
    {
      xd = Data(X[i]);
      yd = Data(Y[i]);
      for (j = 0; j < N; j++) { yd[j] += a * xd[j]; }
    }
  }
};

using WorkingKernels = SerialKernels<SerialScalar>;
} // namespace

#ifdef SUNDIALS_SERIAL_MULTI_FORMAT
namespace serial = sundials::serial;
namespace sp     = sundials::precision;

SUNErrCode serial::Convert(N_Vector source, N_Vector dest)
{
  if (!serial::IsSerial(source) || !serial::IsSerial(dest))
  {
    return SUN_ERR_ARG_INCOMPATIBLE;
  }
  const auto* src = NV_CONTENT_S(source);
  const auto* dst = NV_CONTENT_S(dest);
  if (src->length != dst->length) { return SUN_ERR_ARG_INCOMPATIBLE; }
  if (src->length > 0 && (!src->data || !dst->data))
  {
    return SUN_ERR_ARG_CORRUPT;
  }

  const auto convertFrom = [&](auto from)
  {
    using From           = serial::Storage<from.value>;
    const auto convertTo = [&](auto to) -> SUNErrCode
    {
      using To = serial::Storage<to.value>;
      if constexpr (From::complex && !To::complex)
      {
        return SUN_ERR_ARG_INCOMPATIBLE;
      }
      else if (src->length == 0) { return SUN_SUCCESS; }
      else if constexpr (from.value == to.value)
      {
        std::memmove(dst->data, src->data, src->length * From::Traits::bytes);
        return SUN_SUCCESS;
      }
      else
      {
        // Width/domain-changing transfers must not overwrite unread input.
        const auto a = reinterpret_cast<std::uintptr_t>(src->data);
        const auto b = reinterpret_cast<std::uintptr_t>(dst->data);
        if (a <= b ? b - a < src->length * From::Traits::bytes
                   : a - b < dst->length * To::Traits::bytes)
        {
          return SUN_ERR_ARG_INCOMPATIBLE;
        }
        for (sunindextype i = 0; i < src->length; ++i)
        {
          To::Traits::store(To::Address(dest, i), From::Load(source, i));
        }
        return SUN_SUCCESS;
      }
    };
    return sp::dispatch<serial::Formats>(dst->precision, convertTo);
  };
  return sp::dispatch<serial::Formats>(src->precision, convertFrom);
}

namespace {
#define SERIAL_CALL(R, F, P, A, RED, NC)   \
  struct F##Call                           \
  {                                        \
    template<class K, class... Args>       \
    auto operator()(K, Args... args) const \
    {                                      \
      return K::F(args...);                \
    }                                      \
  };
SERIAL_KERNELS(SERIAL_CALL)
#undef SERIAL_CALL

// The reduction attribute of a kernel row (see nvector_serial_impl.h).
#define SERIAL_REDUCTION_NONE    serial::Reduction::None
#define SERIAL_REDUCTION_REAL    serial::Reduction::Real
#define SERIAL_REDUCTION_COMPLEX serial::Reduction::Complex
#define SERIAL_REDUCTION_SCALAR  serial::ScalarReduction<SerialScalar>
#define SERIAL_REDUCTION(RED)    SERIAL_REDUCTION_##RED

// The I-th argument by value. Avoids std::tie: at -O0 libc++ emits its tuple
// constructors out of line with terminate landing pads, which would pull the
// C++ EH runtime into static C/Fortran links.
template<std::size_t I, class T, class... Rest>
auto Arg(T first, Rest... rest)
{
  if constexpr (I == 0) { return first; }
  else { return Arg<I - 1>(rest...); }
}

// The leading Counts arguments are the row's declared counts.
template<bool IsCount, class T>
auto AsOperand(T arg)
{
  if constexpr (IsCount)
  {
    static_assert(std::is_same_v<T, int>, "Serial counts are int");
    return serial::Count{arg};
  }
  else { return arg; }
}

template<int Counts, class... Args, std::size_t... I>
bool CheckOperands(serial::Operands& operands, std::index_sequence<I...>,
                   Args... args)
{
  return operands.CheckAll(AsOperand<(I < Counts)>(args)...);
}

template<class R, serial::Reduction Red, int Counts, bool NativeComplex = false,
         class F, class... Args>
R DispatchSerial(bool fallback, const char* name, F op, Args... args)
{
  static_assert(Counts >= 0 && Counts <= 2 &&
                static_cast<std::size_t>(Counts) <= sizeof...(Args));
  // A kernel returning a real value is a real reduction; catch a row whose
  // declared attribute says otherwise.
  static_assert(!std::is_same_v<R, sunrealtype> || Red == serial::Reduction::Real,
                "A Serial kernel returning sunrealtype must be declared REAL");
  if constexpr (NativeComplex)
  {
    if constexpr (Counts > 0)
    {
      const int nvec = Arg<0>(args...);
      if (nvec < 0) { return SUN_ERR_ARG_OUTOFRANGE; }
      if constexpr (std::is_same_v<F, nvLinearCombination_SerialCall>)
      {
        if (!nvec) { return SUN_ERR_ARG_OUTOFRANGE; }
      }
      else if constexpr (std::is_same_v<F, nvScaleAddMultiVectorArray_SerialCall> ||
                         std::is_same_v<F, nvLinearCombinationVectorArray_SerialCall>)
      {
        const int nsum = Arg<1>(args...);
        if (nsum < 0) { return SUN_ERR_ARG_OUTOFRANGE; }
        if (!nvec) { return SUN_SUCCESS; }
        if (!nsum)
        {
          return std::is_same_v<F, nvScaleAddMultiVectorArray_SerialCall>
                   ? SUN_SUCCESS
                   : SUN_ERR_ARG_OUTOFRANGE;
        }
      }
      else if (!nvec) { return SUN_SUCCESS; }
    }
  }
  else if constexpr (std::is_same_v<F, nvDotProdMulti_SerialCall>)
  {
    if (fallback && Arg<0>(args...) == 0) { return SUN_SUCCESS; }
  }
  serial::Operands operands;
  if (!CheckOperands<Counts>(operands, std::index_sequence_for<Args...>{},
                             args...))
  {
    const auto code = operands.scalar_pointers_valid &&
                          (!NativeComplex || operands.vector_pointers_valid)
                        ? SUN_ERR_ARG_INCOMPATIBLE
                        : SUN_ERR_ARG_CORRUPT;
    serial::Reject(operands.first, name,
                   "Invalid Serial operand, length, count, or pointer", code);
    if constexpr (std::is_same_v<R, SUNErrCode>) { return code; }
    else if constexpr (std::is_same_v<R, sunrealtype>)
    {
      return std::numeric_limits<sunrealtype>::quiet_NaN();
    }
    else if constexpr (!std::is_void_v<R>) { return SUNFALSE; }
    else { return; }
  }
  if constexpr (!NativeComplex)
  {
    // The guarded fallbacks (installed when fused ops are disabled) still
    // take the working kernels when every operand is WORKING; the operand
    // check above already rejected anything they would have to preflight.
    if (operands.uniform == SUN_PRECISION_WORKING &&
        NV_CONTENT_S(operands.first)->length != 0)
    {
      return op(WorkingKernels{}, args...);
    }
  }
  operands.reduction = Red;
  const auto run     = [&](auto kernels) { return op(kernels, args...); };
  return serial::RunFormat<R, Red>(operands, run);
}

template<class T>
T NativeArgument(T value)
{
  return value;
}

suncomplextype NativeArgument(SUNComplexCoefficient value)
{
  return serial::CoefficientParts(value);
}

template<serial::Reduction Red, int Counts, class F, class... Args>
SUNErrCode DispatchComplex(const char* name, F op, Args... args)
{
  return DispatchSerial<SUNErrCode, Red, Counts, true>(false, name, op,
                                                       NativeArgument(args)...);
}
} // namespace

#define SERIAL_ARGS(...) __VA_ARGS__
#define SERIAL_COMPLEX_FORWARD(F, P, A, RED, NC)                        \
  extern "C" SUNErrCode F##Complex_Serial P                             \
  {                                                                     \
    return DispatchComplex<SERIAL_REDUCTION(RED), NC>(__func__,         \
                                                      F##_SerialCall{}, \
                                                      SERIAL_ARGS A);   \
  }
SERIAL_COMPLEX_KERNELS(SERIAL_COMPLEX_FORWARD)
#undef SERIAL_COMPLEX_FORWARD
#define SERIAL_FORWARD(R, F, P, A, RED, NC)                             \
  extern "C" R F P                                                      \
  {                                                                     \
    return DispatchSerial<R, SERIAL_REDUCTION(RED), NC>(false, #F,      \
                                                        F##Call{},      \
                                                        SERIAL_ARGS A); \
  }
#define SERIAL_FALLBACK(R, F, P, A, RED, NC)                            \
  extern "C" R F##Fallback P                                            \
  {                                                                     \
    return DispatchSerial<R, SERIAL_REDUCTION(RED), NC>(true, #F,       \
                                                        F##Call{},      \
                                                        SERIAL_ARGS A); \
  }
SERIAL_OPTIONAL_KERNELS(SERIAL_FALLBACK)
#undef SERIAL_FALLBACK
#else
#define SERIAL_FORWARD(R, F, P, A, RED, NC) \
  extern "C" R F P { return WorkingKernels::F A; }
#endif
SERIAL_KERNELS(SERIAL_FORWARD)
#undef SERIAL_FORWARD
#undef SERIAL_ARGS
#undef SERIAL_REDUCTION
#undef SERIAL_REDUCTION_NONE
#undef SERIAL_REDUCTION_REAL
#undef SERIAL_REDUCTION_COMPLEX
#undef SERIAL_REDUCTION_SCALAR

/* Deprecated concrete exports whose signatures are shared by C and C++. */

void N_VAbs_Serial(N_Vector x, N_Vector z) { nvAbs_Serial(x, z); }

void N_VCompare_Serial(sunrealtype c, N_Vector x, N_Vector z)
{
  nvCompare_Serial(c, x, z);
}

sunbooleantype N_VConstrMask_Serial(N_Vector c, N_Vector x, N_Vector m)
{
  return nvConstrMask_Serial(c, x, m);
}

void N_VDiv_Serial(N_Vector x, N_Vector y, N_Vector z) { nvDiv_Serial(x, y, z); }

sunrealtype N_VDotProdReal_Serial(N_Vector x, N_Vector y)
{
  return nvDotProdReal_Serial(x, y);
}

sunbooleantype N_VInvTest_Serial(N_Vector x, N_Vector z)
{
  return nvInvTest_Serial(x, z);
}

void N_VInv_Serial(N_Vector x, N_Vector z) { nvInv_Serial(x, z); }

sunrealtype N_VL1Norm_Serial(N_Vector x) { return nvL1Norm_Serial(x); }

sunrealtype N_VMaxNorm_Serial(N_Vector x) { return nvMaxNorm_Serial(x); }

sunrealtype N_VMinQuotient_Serial(N_Vector num, N_Vector denom)
{
  return nvMinQuotient_Serial(num, denom);
}

sunrealtype N_VMin_Serial(N_Vector x) { return nvMin_Serial(x); }

void N_VProd_Serial(N_Vector x, N_Vector y, N_Vector z) { nvProd_Serial(x, y, z); }

sunrealtype N_VWL2Norm_Serial(N_Vector x, N_Vector w)
{
  return nvWL2Norm_Serial(x, w);
}

sunrealtype N_VWSqrSumLocal_Serial(N_Vector x, N_Vector w)
{
  return nvWSqrSumLocal_Serial(x, w);
}

sunrealtype N_VWSqrSumMaskLocal_Serial(N_Vector x, N_Vector w, N_Vector id)
{
  return nvWSqrSumMaskLocal_Serial(x, w, id);
}

SUNErrCode N_VWrmsNormMaskVectorArray_Serial(int nvecs, N_Vector* X, N_Vector* W,
                                            N_Vector id, sunrealtype* nrm)
{
  return nvWrmsNormMaskVectorArray_Serial(nvecs, X, W, id, nrm);
}

sunrealtype N_VWrmsNormMask_Serial(N_Vector x, N_Vector w, N_Vector id)
{
  return nvWrmsNormMask_Serial(x, w, id);
}

SUNErrCode N_VWrmsNormVectorArray_Serial(int nvecs, N_Vector* X, N_Vector* W,
                                        sunrealtype* nrm)
{
  return nvWrmsNormVectorArray_Serial(nvecs, X, W, nrm);
}

sunrealtype N_VWrmsNorm_Serial(N_Vector x, N_Vector w)
{
  return nvWrmsNorm_Serial(x, w);
}
