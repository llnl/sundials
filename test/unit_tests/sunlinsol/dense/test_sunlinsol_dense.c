/*
 * -----------------------------------------------------------------
 * Programmer(s): Daniel Reynolds, Ashley Crawford @ UMBC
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
 * This is the testing routine to check the SUNLinSol Dense module
 * implementation.
 * -----------------------------------------------------------------
 */

#include <math.h>
#include <nvector/nvector_serial.h>
#include <stdio.h>
#include <stdlib.h>
#include <sundials/sundials_math.h>
#include <sundials/sundials_types.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunmatrix/sunmatrix_dense.h>

#include "test_sunlinsol.h"

#if defined(SUNDIALS_EXTENDED_PRECISION)
#define GSYM "Lg"
#else
#define GSYM "g"
#endif

/* ----------------------------------------------------------------------
 * SUNLinSol_Dense Testing Routine
 * --------------------------------------------------------------------*/
int main(int argc, char* argv[])
{
  int fails = 0;           /* counter for test failures  */
  sunindextype cols, rows; /* matrix columns, rows       */
  SUNLinearSolver LS;      /* solver object              */
  SUNMatrix A, B, I;       /* test matrices              */
  N_Vector x, y, b;        /* test vectors               */
  int print_timing;
  int print_on_fail;
  sunindextype j, k;
  sunrealtype *colj, *xdata, *colIj;
  SUNContext sunctx;

  if (SUNContext_Create(SUN_COMM_NULL, &sunctx))
  {
    printf("ERROR: SUNContext_Create failed\n");
    return (-1);
  }

  /* check input and set matrix dimensions */
  if (argc < 3)
  {
    printf("ERROR: TWO (2) Inputs required: matrix cols, print timing \n");
    return (-1);
  }

  cols = (sunindextype)atol(argv[1]);
  if (cols <= 0)
  {
    printf("ERROR: number of matrix columns must be a positive integer \n");
    return (-1);
  }

  rows = cols;

  print_timing = atoi(argv[2]);
  SetTiming(print_timing);

  print_on_fail = 0;
  if (argc == 4) { print_on_fail = atoi(argv[3]); }

  printf("\nDense linear solver test: size %ld\n\n", (long int)cols);

  /* Create matrices and vectors */
  A = SUNDenseMatrix(rows, cols, sunctx);
  B = SUNDenseMatrix(rows, cols, sunctx);
  I = SUNDenseMatrix(rows, cols, sunctx);
  x = N_VNew_Serial(cols, sunctx);
  y = N_VNew_Serial(cols, sunctx);
  b = N_VNew_Serial(cols, sunctx);

  /* Fill A matrix with uniform random data in [0,1/cols] */
  for (j = 0; j < cols; j++)
  {
    colj = SUNDenseMatrix_Column(A, j);
    for (k = 0; k < rows; k++)
    {
      colj[k] = (sunrealtype)rand() / (sunrealtype)RAND_MAX / cols;
    }
  }

  /* Create anti-identity matrix */
  j = cols - 1;
  for (k = 0; k < rows; k++)
  {
    colj    = SUNDenseMatrix_Column(I, j);
    colj[k] = 1;
    j       = j - 1;
  }

  /* Add anti-identity to ensure the solver needs to do row-swapping */
  for (k = 0; k < rows; k++)
  {
    for (j = 0; j < cols; j++)
    {
      colj    = SUNDenseMatrix_Column(A, j);
      colIj   = SUNDenseMatrix_Column(I, j);
      colj[k] = colj[k] + colIj[k];
    }
  }

  /* Fill x vector with uniform random data in [0,1] */
  xdata = N_VGetArrayPointer(x);
  for (j = 0; j < cols; j++)
  {
    xdata[j] = (sunrealtype)rand() / (sunrealtype)RAND_MAX;
  }

  /* copy A and x into B and y to print in case of solver failure */
  SUNMatCopy(A, B);
  N_VScale(ONE, x, y);

  /* create right-hand side vector for linear solve */
  fails = SUNMatMatvec(A, x, b);
  if (fails)
  {
    printf("FAIL: SUNLinSol SUNMatMatvec failure\n");

    /* Free matrices and vectors */
    SUNMatDestroy(A);
    SUNMatDestroy(B);
    SUNMatDestroy(I);
    N_VDestroy(x);
    N_VDestroy(y);
    N_VDestroy(b);

    return (1);
  }

  /* Create dense linear solver */
  LS = SUNLinSol_Dense(x, A, sunctx);

  /* Run Tests */
  fails += Test_SUNLinSolInitialize(LS, 0);
  fails += Test_SUNLinSolSetup(LS, A, 0);
  fails += Test_SUNLinSolSolve(LS, A, x, b, 100 * SUN_UNIT_ROUNDOFF, SUNTRUE, 0);

  fails += Test_SUNLinSolGetType(LS, SUNLINEARSOLVER_DIRECT, 0);
  fails += Test_SUNLinSolGetID(LS, SUNLINEARSOLVER_DENSE, 0);
  fails += Test_SUNLinSolLastFlag(LS, 0);

  /* Verify LU factors and pivots match SUNDlsMat_denseGETRF reference */
  {
    SUNMatrix Aref = SUNMatClone(B);
    sunindextype* ref_piv =
      (sunindextype*)malloc((size_t)cols * sizeof(sunindextype));
    sunindextype ref_rc;
    sunindextype* ls_piv = ((SUNLinearSolverContent_Dense)(LS->content))->pivots;
    int parity_fails = 0;

    SUNMatCopy(B, Aref);
    ref_rc = SUNDlsMat_denseGETRF(SUNDenseMatrix_Cols(Aref), rows, cols, ref_piv);
    if (ref_rc != 0) { parity_fails++; }
    for (j = 0; j < cols; j++)
    {
      sunrealtype* colA    = SUNDenseMatrix_Column(A, j);
      sunrealtype* colAref = SUNDenseMatrix_Column(Aref, j);
      if (ls_piv[j] != ref_piv[j]) { parity_fails++; }
      for (k = 0; k < rows; k++)
      {
        if (SUNRCompareTol(colA[k], colAref[k], 10 * SUN_UNIT_ROUNDOFF))
        {
          parity_fails++;
        }
      }
    }
    if (parity_fails)
    {
      printf(">>> FAILED test -- SUNLinSolSetup parity vs SUNDlsMat_denseGETRF "
             "(%d mismatches)\n",
             parity_fails);
      fails++;
    }
    else
    {
      printf(
        "    PASSED test -- SUNLinSolSetup parity vs SUNDlsMat_denseGETRF\n");
    }

    /* Zero coefficients must not spread nonfinite multipliers from
       column 0 to other columns, including the last few rows. */
    if (cols >= 96)
    {
      const sunrealtype tiny = SUN_SMALL_REAL / SUN_RCONST(8.0);
      int zero_fails         = 0;

      SUNMatZero(Aref);
      SUNMatScaleAddI(ONE, Aref);
      colj = SUNDenseMatrix_Column(Aref, 0);
      /* When subnormals are available, the reciprocal overflows. Scaling
         equal entries gives Inf and scaling zeros gives NaN. */
      if (tiny != ZERO) { colj[0] = colj[32] = colj[rows - 1] = tiny; }
      colj[33] = colj[rows - 2] = NAN;

      /* The same four-column group must still apply nonzero updates. */
      SM_ELEMENT_D(Aref, 32, 1)       = SUN_RCONST(0.5);
      SM_ELEMENT_D(Aref, rows - 1, 1) = SUN_RCONST(0.5);
      SM_ELEMENT_D(Aref, 1, 35)       = ONE;

      SUNMatCopy(Aref, I);
      ref_rc = SUNDlsMat_denseGETRF(SUNDenseMatrix_Cols(Aref), rows, cols,
                                    ref_piv);
      if (ref_rc != 0 || SUNLinSolSetup(LS, I) != SUN_SUCCESS) { zero_fails++; }
      for (j = 1; j < cols; j++)
      {
        for (k = 0; k < rows; k++)
        {
          if (SM_ELEMENT_D(I, k, j) != SM_ELEMENT_D(Aref, k, j))
          {
            zero_fails++;
          }
        }
      }
      if (zero_fails)
      {
        printf(">>> FAILED test -- SUNLinSolSetup zero coefficients "
               "(%d mismatches)\n",
               zero_fails);
        fails++;
      }
      else { printf("    PASSED test -- SUNLinSolSetup zero coefficients\n"); }
    }

    /* Verify singular matrix detection across panel boundaries */
    {
      sunindextype test_cols[4];
      int ntest = 0;
      int t;
      int sing_fails = 0;

      test_cols[ntest++] = 0;
      if (cols > 32) { test_cols[ntest++] = 31; }
      if (cols > 33) { test_cols[ntest++] = 32; }
      if (cols > 1) { test_cols[ntest++] = cols - 1; }

      for (t = 0; t < ntest; t++)
      {
        sunindextype zcol = test_cols[t];
        int status;
        sunindextype lflag;

        SUNMatCopy(B, Aref);
        colj = SUNDenseMatrix_Column(Aref, zcol);
        for (k = 0; k < rows; k++) { colj[k] = ZERO; }

        status = SUNLinSolSetup(LS, Aref);
        lflag  = SUNLinSolLastFlag(LS);
        if (status != SUNLS_LUFACT_FAIL || lflag != zcol + 1)
        {
          printf(">>> FAILED test -- singular matrix at col %ld: status=%d, "
                 "last_flag=%ld (expected %ld)\n",
                 (long int)zcol, status, (long int)lflag, (long int)(zcol + 1));
          sing_fails++;
        }
      }
      if (sing_fails) { fails++; }
      else { printf("    PASSED test -- SUNLinSolSetup singular detection\n"); }
    }

    free(ref_piv);
    SUNMatDestroy(Aref);
  }

  /* Print result */
  if (fails)
  {
    printf("FAIL: SUNLinSol module failed %i tests \n \n", fails);
    if (print_on_fail)
    {
      printf("\nA (original) =\n");
      SUNDenseMatrix_Print(B, stdout);
      printf("\nA (factored) =\n");
      SUNDenseMatrix_Print(A, stdout);
      printf("\nx (original) =\n");
      N_VPrint(y);
      printf("\nx (computed) =\n");
      N_VPrint(x);
    }
  }
  else { printf("SUCCESS: SUNLinSol module passed all tests \n \n"); }

  /* Free solver, matrix and vectors */
  SUNLinSolFree(LS);
  SUNMatDestroy(A);
  SUNMatDestroy(B);
  SUNMatDestroy(I);
  N_VDestroy(x);
  N_VDestroy(y);
  N_VDestroy(b);
  SUNContext_Free(&sunctx);

  return (fails);
}

/* ----------------------------------------------------------------------
 * Implementation-specific 'check' routines
 * --------------------------------------------------------------------*/
int check_vector(N_Vector X, N_Vector Y, sunrealtype tol)
{
  int failure = 0;
  sunindextype i, local_length;
  sunrealtype *Xdata, *Ydata, maxerr;

  Xdata        = N_VGetArrayPointer(X);
  Ydata        = N_VGetArrayPointer(Y);
  local_length = N_VGetLength(X);

  /* check vector data */
  for (i = 0; i < local_length; i++)
  {
    failure += SUNRCompareTol(Xdata[i], Ydata[i], tol);
  }

  if (failure > ZERO)
  {
    maxerr = ZERO;
    for (i = 0; i < local_length; i++)
    {
      maxerr = SUNMAX(SUNRabs(Xdata[i] - Ydata[i]), maxerr);
    }
    printf("check err failure: maxerr = %" GSYM " (tol = %" GSYM ")\n", maxerr,
           tol);
    return (1);
  }
  else { return (0); }
}

void sync_device(void) {}
