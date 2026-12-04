/*
 * -----------------------------------------------------------------
 * Programmer(s): Daniel Reynolds @ UMBC
 *                David Gardner @ LLNL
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
 * This is the testing routine to check the SUNMatrix Band module
 * implementation.
 * -----------------------------------------------------------------
 */

#include <nvector/nvector_serial.h>
#include <stdio.h>
#include <stdlib.h>
#include <sundials/sundials_math.h>
#include <sundials/sundials_types.h>
#include <sunmatrix/sunmatrix_band.h>
#include <sunmatrix/sunmatrix_dense.h>

#include "test_sunmatrix.h"

#if defined(SUNDIALS_EXTENDED_PRECISION)
#define GSYM "Lg"
#else
#define GSYM "g"
#endif

/* prototypes for custom tests */
static int Test_SUNMatScaleAdd2(SUNMatrix A, SUNMatrix K);

/* ----------------------------------------------------------------------
 * Main SUNMatrix Testing Routine
 * --------------------------------------------------------------------*/
int main(int argc, char* argv[])
{
  int fails = 0;                   /* counter for test failures  */
  sunindextype cols, uband, lband; /* matrix columns, bandwidths */
  SUNMatrix A, AT, K;              /* test matrices              */
  N_Vector x, y;                   /* test vectors               */
  int print_timing;
  sunindextype i, j, k, kstart, kend, jstart, jend;
  sunscalartype *colj, *xdata, *ydata;
  SUNContext sunctx;

  if (SUNContext_Create(SUN_COMM_NULL, &sunctx))
  {
    printf("ERROR: SUNContext_Create failed\n");
    return (-1);
  }

  /* check input and set vector length */
  if (argc < 5)
  {
    printf("ERROR: FOUR (4) Inputs required: matrix cols, matrux uband, matrix "
           "lband, print timing \n");
    return (-1);
  }

  cols = (sunindextype)atol(argv[1]);
  if (cols <= 0)
  {
    printf("ERROR: number of matrix columns must be a positive integer \n");
    return (-1);
  }

  uband = (sunindextype)atol(argv[2]);
  if ((uband <= 0) || (uband >= cols))
  {
    printf("ERROR: matrix upper bandwidth must be a positive integer, less "
           "than number of columns \n");
    return (-1);
  }

  lband = (sunindextype)atol(argv[3]);
  if ((lband <= 0) || (lband >= cols))
  {
    printf("ERROR: matrix lower bandwidth must be a positive integer, less "
           "than number of columns \n");
    return (-1);
  }

  print_timing = atoi(argv[4]);
  SetTiming(print_timing);

  printf("\nBand matrix test: size %ld, bandwidths %ld %ld\n\n", (long int)cols,
         (long int)uband, (long int)lband);

  /* Initialize vectors and matrices to NULL */
  x = NULL;
  y = NULL;
  A = NULL;
  K = NULL;

  /* Create matrices and vectors */
  A  = SUNBandMatrix(cols, uband, lband, sunctx);
  AT = SUNBandMatrix(cols, lband, uband, sunctx);
  K  = SUNBandMatrix(cols, 0, 0, sunctx);
  x  = N_VNew_Serial(cols, sunctx);
  y  = N_VNew_Serial(cols, sunctx);

  /* Fill matrices */
  xdata = N_VGetArrayPointer(x);
  ydata = N_VGetArrayPointer(y);
  for (j = 0; j < cols; j++)
  {
    /* identity matrix */
    colj    = SUNBandMatrix_Column(K, j);
    colj[0] = SUN_RCONST(1.0);

    /* A matrix */
    colj   = SUNBandMatrix_Column(A, j);
    kstart = (j < uband) ? -j : -uband;
    kend   = (j > cols - 1 - lband) ? cols - 1 - j : lband;
    for (k = kstart; k <= kend; k++)
    {
#ifdef SUNDIALS_SCALAR_TYPE_COMPLEX
      colj[k] = (j - k)*(ONE + I); /* A(i,j) = (j + (j-i)) * (ONE + I) */
#else
      colj[k] = j - k; /* A(i,j) = j + (j-i) */
#endif
    }
  }

  /* Create A^T */
  for (j = 0; j < cols; j++)
  {
    for (i = 0; i < cols; i++)
    {
      if (j - uband <= i && i <= j + lband)
      {
        SM_ELEMENT_B(AT, j, i) = SUNCONJ(SM_ELEMENT_B(A, i, j));
      }
    }
  }

  /* Fill vectors */
  for (i = 0; i < cols; i++)
  {
    /* x vector */
#ifdef SUNDIALS_SCALAR_TYPE_COMPLEX
    xdata[i] = i * (ONE - I);
#else
    xdata[i] = i;
#endif

    /* y vector */
    ydata[i] = SUN_RCONST(0.0);
    jstart   = SUNMAX(0, i - lband);
    jend     = SUNMIN(cols - 1, i + uband);
    for (j = jstart; j <= jend; j++)
    {
#ifdef SUNDIALS_SCALAR_TYPE_COMPLEX
      ydata[i] += SUN_RCONST(2.0) * (j + j - i) * (j);
#else
      ydata[i] += (j + j - i) * (j);
#endif
    }
  }

  /* Run Tests */
  fails += Test_SUNMatGetID(A, SUNMATRIX_BAND, 0);
  fails += Test_SUNMatClone(A, 0);
  fails += Test_SUNMatCopy(A, 0);
  fails += Test_SUNMatZero(A, 0);
  fails += Test_SUNMatScaleAdd(A, K, 0);
  fails += Test_SUNMatScaleAdd2(A, K);
  fails += Test_SUNMatScaleAddI(A, K, 0);
  fails += Test_SUNMatMatvec(A, x, y, 0);

  /* Update vectors for Hermitian transpose product */
  for (i = 0; i < cols; i++)
  {
    /* x vector */
#ifdef SUNDIALS_SCALAR_TYPE_COMPLEX
    xdata[i] = i * SUN_RCONST(2.0);
#else
    xdata[i] = i;
#endif

    /* y vector */
    ydata[i] = SUN_RCONST(0.0);
    jstart   = SUNMAX(0, i - lband);
    jend     = SUNMIN(cols - 1, i + uband);
    for (j = jstart; j <= jend; j++)
    {
#ifdef SUNDIALS_SCALAR_TYPE_COMPLEX
      ydata[i] += (j + j - i) * (j) * (ONE + I);
#else
      ydata[i] += (j + j - i) * (j);
#endif
    }
  }

  fails += Test_SUNMatHermitianTransposeVec(A, AT, x, y, 0);
  fails += Test_SUNMatSpace(A, 0);

  /* Print result */
  if (fails)
  {
    printf("FAIL: SUNMatrix module failed %i tests \n \n", fails);
    printf("\nA =\n");
    SUNBandMatrix_Print(A, stdout);
    printf("\nA^T =\n");
    SUNBandMatrix_Print(AT, stdout);
    printf("\nI =\n");
    SUNBandMatrix_Print(K, stdout);
    printf("\nx =\n");
    N_VPrint_Serial(x);
    printf("\ny =\n");
    N_VPrint_Serial(y);
  }
  else { printf("SUCCESS: SUNMatrix module passed all tests \n \n"); }

  /* Free matrices and vectors */
  SUNMatDestroy(A);
  SUNMatDestroy(AT);
  SUNMatDestroy(K);
  N_VDestroy(x);
  N_VDestroy(y);
  SUNContext_Free(&sunctx);

  return (fails);
}

/* ----------------------------------------------------------------------
 * Extra ScaleAdd test for band matrices:
 *    A should have a wider band than the identity matrix I
 * --------------------------------------------------------------------*/
static int Test_SUNMatScaleAdd2(SUNMatrix A, SUNMatrix K)
{
  int failure;
  SUNMatrix B, C;
  sunrealtype tol = 10 * SUN_UNIT_ROUNDOFF;

  /* create clones for test */
  B = SUNMatClone(A);
  C = SUNMatClone(A);

  failure = SUNMatCopy(A, B);
  if (failure)
  {
    printf(">>> FAILED test -- SUNMatCopy returned %d \n", failure);
    SUNMatDestroy(B);
    SUNMatDestroy(C);
    return (1);
  }
  failure = SUNMatCopy(A, C);
  if (failure)
  {
    printf(">>> FAILED test -- SUNMatCopy returned %d \n", failure);
    SUNMatDestroy(B);
    SUNMatDestroy(C);
    return (1);
  }
  failure = SUNMatScaleAddI(SUN_RCONST(2.0), B);
  if (failure)
  {
    printf(">>> FAILED test -- SUNMatScaleAddI returned %d \n", failure);
    SUNMatDestroy(B);
    SUNMatDestroy(C);
    return (1);
  }
  failure = SUNMatScaleAdd(SUN_RCONST(2.0), C, K);
  if (failure)
  {
    printf(">>> FAILED test -- SUNMatScaleAdd returned %d \n", failure);
    SUNMatDestroy(B);
    SUNMatDestroy(C);
    return (1);
  }
  failure = check_matrix(C, B, tol);
  if (failure)
  {
    printf(">>> FAILED test -- SUNMatScaleAdd2 narrower bandwidth \n");
    SUNMatDestroy(B);
    SUNMatDestroy(C);
    return (1);
  }
  else { printf("    PASSED test -- SUNMatScaleAdd2 narrower bandwidth \n"); }

  SUNMatDestroy(B);
  SUNMatDestroy(C);
  return (0);
}

/* ----------------------------------------------------------------------
 * Implementation-specific 'check' routines
 * --------------------------------------------------------------------*/
int check_matrix(SUNMatrix A, SUNMatrix B, sunrealtype tol)
{
  int failure = 0;
  sunindextype i, j, istart, iend;
  sunscalartype *Acolj, *Bcolj;

  /* check matrix type and dimensions */
  if (SUNMatGetID(A) != SUNMatGetID(B)) { return 1; }
  if (SUNBandMatrix_Columns(A) != SUNBandMatrix_Columns(B)) { return 1; }
  if (SUNBandMatrix_Rows(A) != SUNBandMatrix_Rows(B)) { return 1; }
  if (SUNBandMatrix_LowerBandwidth(A) != SUNBandMatrix_LowerBandwidth(B))
  {
    return 1;
  }
  if (SUNBandMatrix_UpperBandwidth(A) != SUNBandMatrix_UpperBandwidth(B))
  {
    return 1;
  }

  /* check matrix data */
  for (j = 0; j < SUNBandMatrix_Columns(A); j++)
  {
    /* access matrix columns */
    Acolj = SUNBandMatrix_Column(A, j);
    Bcolj = SUNBandMatrix_Column(B, j);

    /* compare entries in this column */
    istart = (j < SUNBandMatrix_UpperBandwidth(A))
               ? -j
               : -SUNBandMatrix_UpperBandwidth(A);
    iend = (j > SUNBandMatrix_Columns(A) - 1 - SUNBandMatrix_LowerBandwidth(A))
             ? SUNBandMatrix_Columns(A) - 1 - j
             : SUNBandMatrix_LowerBandwidth(A);
    for (i = istart; i <= iend; i++)
    {
      failure += SUNCompareTol(Acolj[i], Bcolj[i], tol);
    }
  }

  if (failure > ZERO)
  {
    printf("check_matrix failure, A = \n");
    SUNBandMatrix_Print(A, stdout);
    printf("B = \n");
    SUNBandMatrix_Print(B, stdout);
  }

  if (failure > ZERO) { return (1); }
  else { return (0); }
}

int check_matrix_entry(SUNMatrix A, sunscalartype val, sunrealtype tol)
{
  int failure = 0;
  sunindextype i, j, istart, iend;
  sunscalartype* Acolj;

  /* check matrix data */
  for (j = 0; j < SUNBandMatrix_Columns(A); j++)
  {
    /* access matrix column */
    Acolj = SUNBandMatrix_Column(A, j);

    /* compare entries in this column */
    istart = (j < SUNBandMatrix_UpperBandwidth(A))
               ? -j
               : -SUNBandMatrix_UpperBandwidth(A);
    iend = (j > SUNBandMatrix_Columns(A) - 1 - SUNBandMatrix_LowerBandwidth(A))
             ? SUNBandMatrix_Columns(A) - 1 - j
             : SUNBandMatrix_LowerBandwidth(A);
    for (i = istart; i <= iend; i++)
    {
      if (SUNCompareTol(Acolj[i], val, tol))
      {
        failure++;
#ifdef SUNDIALS_SCALAR_TYPE_COMPLEX
        printf("j = %li, Acolj[%li] = %" GSYM " + %" GSYM "I, val = %" GSYM " + %" GSYM "I\n",
               (long int)j, (long int)i, SUN_REAL(Acolj[i]), SUN_IMAG(Acolj[i]),
               SUN_REAL(val), SUN_IMAG(val));
#else
        printf("j = %li, Acolj[%li] = %" GSYM ", val = %" GSYM "\n",
               (long int)j, (long int)i, Acolj[i], val);
#endif
      }
    }
  }

  if (failure > ZERO) { return (1); }
  else { return (0); }
}

int check_vector(N_Vector x, N_Vector y, sunrealtype tol)
{
  int failure = 0;
  sunscalartype *xdata, *ydata;
  sunindextype xldata, yldata;
  sunindextype i;

  /* get vector data */
  xdata = N_VGetArrayPointer(x);
  ydata = N_VGetArrayPointer(y);

  /* check data lengths */
  xldata = N_VGetLength(x);
  yldata = N_VGetLength(y);

  if (xldata != yldata)
  {
    printf(">>> ERROR: check_vector: Different data array lengths \n");
    return (1);
  }

  /* check vector data */
  for (i = 0; i < xldata; i++)
  {
    failure += SUNCompareTol(xdata[i], ydata[i], tol);
  }

  if (failure > ZERO)
  {
    printf("Check_vector failures:\n");
    for (i = 0; i < xldata; i++)
    {
      if (SUNCompareTol(xdata[i], ydata[i], tol) != 0)
      {
#ifdef SUNDIALS_SCALAR_TYPE_COMPLEX
        printf("  xdata[%ld] = %" GSYM " + %" GSYM "I != %" GSYM " + %" GSYM "I (err = %" GSYM ")\n",
               (long int)i, SUN_REAL(xdata[i]), SUN_IMAG(xdata[i]), SUN_REAL(ydata[i]),
               SUN_IMAG(ydata[i]), SUNabs(xdata[i] - ydata[i]));
#else
        printf("  xdata[%ld] = %" GSYM " != %" GSYM " (err = %" GSYM ")\n",
               (long int)i, xdata[i], ydata[i], SUNRabs(xdata[i] - ydata[i]));
#endif
      }
    }
  }

  if (failure > ZERO) { return (1); }
  else { return (0); }
}

sunbooleantype has_data(SUNMatrix A)
{
  sunscalartype* Adata = SUNBandMatrix_Data(A);
  if (Adata == NULL) { return SUNFALSE; }
  else { return SUNTRUE; }
}

sunbooleantype is_square(SUNMatrix A) { return SUNTRUE; }

void sync_device(SUNMatrix A)
{
  /* not running on GPU, just return */
  return;
}
