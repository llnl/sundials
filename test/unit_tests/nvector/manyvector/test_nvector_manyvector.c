/* -----------------------------------------------------------------
 * Programmer(s): Daniel R. Reynolds @ UMBC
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
 * This is the testing routine to check the NVECTOR ManyVector
 * (serial) module implementation.
 * -----------------------------------------------------------------*/

#include <nvector/nvector_manyvector.h>
#include <nvector/nvector_serial.h>
#include <stdio.h>
#include <stdlib.h>
#include <sundials/sundials_math.h>
#include <sundials/sundials_types.h>

#include "test_nvector.h"

static int Test_ChildErrorPropagation(N_Vector X);

/* ----------------------------------------------------------------------
 * Main NVector Testing Routine
 * --------------------------------------------------------------------*/
int main(int argc, char* argv[])
{
  int fails = 0;             /* counter for test failures */
  int retval;                /* function return value     */
  sunindextype len1, len2;   /* vector lengths            */
  sunindextype length;       /* overall vector length     */
  N_Vector Xsub[2];          /* subvector pointer array   */
  N_Vector U, V, W, X, Y, Z; /* test vectors              */
  int print_timing;          /* turn timing on/off        */

  Test_Init(SUN_COMM_NULL);

  /* check input and set vector length */
  if (argc < 4)
  {
    printf("ERROR: THREE (3) Inputs required: subvector 1 length, subvector 2 "
           "length, print timing \n");
    Test_Abort(1);
  }

  len1 = (sunindextype)atol(argv[1]);
  if (len1 <= 0)
  {
    printf("ERROR: length of subvector 1 must be a positive integer \n");
    Test_Abort(1);
  }

  len2 = (sunindextype)atol(argv[2]);
  if (len2 <= 0)
  {
    printf("ERROR: length of subvector 2 must be a positive integer \n");
    Test_Abort(1);
  }

  print_timing = atoi(argv[3]);
  SetTiming(print_timing, 0);

  /* overall length */
  length = len1 + len2;

  printf("Testing ManyVector (serial) N_Vector \n");
  printf("Vector lengths: %ld %ld \n", (long int)len1, (long int)len2);

  /* Create subvectors */
  Xsub[0] = N_VNew_Serial(len1, sunctx);
  if (Xsub[0] == NULL)
  {
    printf("FAIL: Unable to create a new serial subvector \n\n");
    Test_Abort(1);
  }
  Xsub[1] = N_VNew_Serial(len2, sunctx);
  if (Xsub[1] == NULL)
  {
    N_VDestroy(Xsub[0]);
    printf("FAIL: Unable to create a new serial subvector \n\n");
    Test_Abort(1);
  }

  /* Create a new ManyVector */
  X = N_VNew_ManyVector(2, Xsub, sunctx);

  /* Check vector ID */
  fails += Test_N_VGetVectorID(X, SUNDIALS_NVEC_MANYVECTOR, 0);

  /* Check vector length */
  fails += Test_N_VGetLength(X, 0);

  /* Check vector communicator */
  fails += Test_N_VGetCommunicator(X, SUN_COMM_NULL, 0);

  /* Test subvector accessors */
  if (N_VGetNumSubvectors_ManyVector(X) != 2)
  {
    printf(">>> FAILED test -- N_VGetNumSubvectors_ManyVector\n");
    fails += 1;
  }
  U = N_VGetSubvector_ManyVector(X, 0);
  if (N_VGetLength(U) != len1)
  {
    printf(">>> FAILED test -- N_VGetSubvector_ManyVector\n");
    fails += 1;
  }
  U = N_VGetSubvector_ManyVector(X, 1);
  if (N_VGetLength(U) != len2)
  {
    printf(">>> FAILED test -- N_VGetSubvector_ManyVector\n");
    fails += 1;
  }

  /* Clone additional vectors for testing */
  W = N_VClone(X);
  if (W == NULL)
  {
    N_VDestroy(X);
    printf("FAIL: Unable to create a new vector\n\n");
    Test_Abort(1);
  }

  Y = N_VClone(X);
  if (Y == NULL)
  {
    N_VDestroy(W);
    N_VDestroy(X);
    printf("FAIL: Unable to create a new vector\n\n");
    Test_Abort(1);
  }

  Z = N_VClone(X);
  if (Z == NULL)
  {
    N_VDestroy(W);
    N_VDestroy(X);
    N_VDestroy(Y);
    printf("FAIL: Unable to create a new vector\n\n");
    Test_Abort(1);
  }

  /* Composite operations must propagate a subvector's missing scalar
   * operation. */
  {
    N_Vector suby                           = N_VGetSubvector_ManyVector(Y, 0);
    SUNErrCode (*saved_dot)(N_Vector, N_Vector,
                            sunscalartype*) = suby->ops->nvdotprod;
    SUNErrCode (*saved_local)(N_Vector, N_Vector,
                              sunscalartype*) = suby->ops->nvdotprodlocal;
    SUNErrCode (*saved_multi)(int, N_Vector, N_Vector*,
                              sunscalartype*) = X->ops->nvdotprodmulti;
    sunscalartype dot, dots[2];
    N_Vector inputs[2] = {Y, Y};
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    N_VConst(ONE + SUN_I, X);
    N_VConst(ONE - SUN_I, Y);
#else
    N_VConst(TWO, X);
    N_VConst(SUN_RCONST(3.0), Y);
#endif
    suby->ops->nvdotprod      = NULL;
    suby->ops->nvdotprodlocal = NULL;
    for (int local = 0; local < 2; local++)
    {
      dot    = -ONE;
      retval = local ? N_VDotProdLocal(X, Y, &dot) : N_VDotProd(X, Y, &dot);
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
      fails += retval != SUN_ERR_NOT_IMPLEMENTED;
      fails += SUNCompare(dot, -ONE);
      fails += SUNContext_GetLastError(sunctx) != SUN_ERR_NOT_IMPLEMENTED;
#else
      fails += retval != SUN_SUCCESS;
      fails += SUNCompare(dot, SUN_RCONST(6.0) * length);
#endif
    }
    /* The multi-dot calls the scalar dot as N_VDotProdLocal(Y[i], X), which
     * dispatches on X's subvector, so remove its dot products as well. */
    N_Vector subx                            = N_VGetSubvector_ManyVector(X, 0);
    SUNErrCode (*saved_xdot)(N_Vector, N_Vector,
                             sunscalartype*) = subx->ops->nvdotprod;
    SUNErrCode (*saved_xlocal)(N_Vector, N_Vector,
                               sunscalartype*) = subx->ops->nvdotprodlocal;
    subx->ops->nvdotprod                       = NULL;
    subx->ops->nvdotprodlocal                  = NULL;
    fails += N_VEnableDotProdMulti_ManyVector(X, SUNTRUE) != SUN_SUCCESS;
    dots[0] = -ONE;
    dots[1] = -TWO;
    retval  = N_VDotProdMulti(2, X, inputs, dots);
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    fails += retval != SUN_ERR_NOT_IMPLEMENTED;
    fails += SUNCompare(dots[0], -ONE) + SUNCompare(dots[1], -TWO);
    fails += SUNContext_GetLastError(sunctx) != SUN_ERR_NOT_IMPLEMENTED;
#else
    fails += retval != SUN_SUCCESS;
    fails += SUNCompare(dots[0], SUN_RCONST(6.0) * length);
    fails += SUNCompare(dots[1], SUN_RCONST(6.0) * length);
#endif
    X->ops->nvdotprodmulti    = saved_multi;
    subx->ops->nvdotprod      = saved_xdot;
    subx->ops->nvdotprodlocal = saved_xlocal;
    suby->ops->nvdotprod      = saved_dot;
    suby->ops->nvdotprodlocal = saved_local;
  }

  /* The composite real dots return a value, so a subvector failure must still
   * reach the caller of the generic N_VDotProdReal/N_VDotProdLocalReal. */
  {
    N_Vector suby = N_VGetSubvector_ManyVector(Y, 0);
    sunrealtype (*saved_real)(N_Vector, N_Vector) = suby->ops->nvdotprodreal;
    sunrealtype (*saved_local_real)(N_Vector,
                                    N_Vector) = suby->ops->nvdotprodlocalreal;
    SUNErrCode (*saved_dot)(N_Vector, N_Vector,
                            sunscalartype*) = suby->ops->nvdotprod;
    SUNErrCode (*saved_local)(N_Vector, N_Vector,
                              sunscalartype*) = suby->ops->nvdotprodlocal;
    sunrealtype dot;

    suby->ops->nvdotprodreal      = NULL;
    suby->ops->nvdotprodlocalreal = NULL;
    suby->ops->nvdotprod          = NULL;
    suby->ops->nvdotprodlocal     = NULL;
    (void)SUNContext_GetLastError(sunctx); /* clear any stale error */
    fails += N_VDotProdReal(X, Y, &dot) == SUN_SUCCESS;
    fails += SUNContext_GetLastError(sunctx) == SUN_SUCCESS;
    fails += N_VDotProdLocalReal(X, Y, &dot) == SUN_SUCCESS;
    fails += SUNContext_GetLastError(sunctx) == SUN_SUCCESS;
    /* An earlier, unhandled error must not hide a later subvector failure. */
    fails += N_VDotProdReal(X, Y, NULL) != SUN_ERR_ARG_CORRUPT;
    fails += N_VDotProdReal(X, Y, &dot) == SUN_SUCCESS;
    fails += SUNContext_GetLastError(sunctx) == SUN_SUCCESS;
    suby->ops->nvdotprodreal      = saved_real;
    suby->ops->nvdotprodlocalreal = saved_local_real;
    suby->ops->nvdotprod          = saved_dot;
    suby->ops->nvdotprodlocal     = saved_local;
    /* A successful call keeps the earlier, unhandled error. */
    fails += N_VDotProdReal(X, Y, NULL) != SUN_ERR_ARG_CORRUPT;
    fails += N_VDotProdReal(X, Y, &dot) != SUN_SUCCESS;
    fails += SUNContext_GetLastError(sunctx) != SUN_ERR_ARG_CORRUPT;
  }

  /* Standard vector operation tests */
  printf("\nTesting standard vector operations:\n\n");

  fails += Test_N_VConst(X, length, 0);
  fails += Test_N_VLinearSum(X, Y, Z, length, 0);
  fails += Test_N_VProd(X, Y, Z, length, 0);
  fails += Test_N_VDiv(X, Y, Z, length, 0);
  fails += Test_N_VScale(X, Z, length, 0);
  fails += Test_N_VAbs(X, Z, length, 0);
  fails += Test_N_VInv(X, Z, length, 0);
  fails += Test_N_VAddConst(X, Z, length, 0);
  fails += Test_N_VDotProdReal(X, Y, length, 0);
  fails += Test_N_VDotProd(X, Y, length, 0);
  fails += Test_N_VMaxNorm(X, length, 0);
  fails += Test_N_VWrmsNorm(X, Y, length, 0);
  fails += Test_N_VWrmsNormMask(X, Y, Z, length, 0);
  fails += Test_N_VMin(X, length, 0);
  fails += Test_N_VWL2Norm(X, Y, length, 0);
  fails += Test_N_VL1Norm(X, length, 0);
  fails += Test_N_VCompare(X, Z, length, 0);
  fails += Test_N_VInvTest(X, Z, length, 0);
  fails += Test_N_VConstrMask(X, Y, Z, length, 0);
  fails += Test_N_VMinQuotient(X, Y, length, 0);

  /* Fused and vector array operations tests (disabled) */
  printf("\nTesting fused and vector array operations (disabled):\n\n");

  /* create vector and disable all fused and vector array operations */
  U      = N_VClone(X);
  retval = N_VEnableFusedOps_ManyVector(U, SUNFALSE);
  if (U == NULL || retval != 0)
  {
    N_VDestroy(W);
    N_VDestroy(X);
    N_VDestroy(Y);
    N_VDestroy(Z);
    printf("FAIL: Unable to create a new vector \n\n");
    Test_Abort(1);
  }

  /* fused operations */
  fails += Test_N_VLinearCombination(U, length, 0);
  fails += Test_N_VScaleAddMulti(U, length, 0);
  fails += Test_N_VDotProdMulti(U, length, 0);

  /* vector array operations */
  fails += Test_N_VLinearSumVectorArray(U, length, 0);
  fails += Test_N_VScaleVectorArray(U, length, 0);
  fails += Test_N_VConstVectorArray(U, length, 0);
  fails += Test_N_VWrmsNormVectorArray(U, length, 0);
  fails += Test_N_VWrmsNormMaskVectorArray(U, length, 0);
  fails += Test_N_VScaleAddMultiVectorArray(U, length, 0);
  fails += Test_N_VLinearCombinationVectorArray(U, length, 0);

  /* Fused and vector array operations tests (enabled) */
  printf("\nTesting fused and vector array operations (enabled):\n\n");

  /* create vector and enable all fused and vector array operations */
  V      = N_VClone(X);
  retval = N_VEnableFusedOps_ManyVector(V, SUNTRUE);
  if (V == NULL || retval != 0)
  {
    N_VDestroy(W);
    N_VDestroy(X);
    N_VDestroy(Y);
    N_VDestroy(Z);
    N_VDestroy(U);
    printf("FAIL: Unable to create a new vector \n\n");
    Test_Abort(1);
  }

  /* fused operations */
  fails += Test_N_VLinearCombination(V, length, 0);
  fails += Test_N_VScaleAddMulti(V, length, 0);
  fails += Test_N_VDotProdMulti(V, length, 0);

  /* vector array operations */
  fails += Test_N_VLinearSumVectorArray(V, length, 0);
  fails += Test_N_VScaleVectorArray(V, length, 0);
  fails += Test_N_VConstVectorArray(V, length, 0);
  fails += Test_N_VWrmsNormVectorArray(V, length, 0);
  fails += Test_N_VWrmsNormMaskVectorArray(V, length, 0);
  fails += Test_N_VScaleAddMultiVectorArray(V, length, 0);
  fails += Test_N_VLinearCombinationVectorArray(V, length, 0);

  /* local reduction operations */
  printf("\nTesting local reduction operations:\n\n");

  fails += Test_N_VDotProdLocalReal(X, Y, length, 0);
  fails += Test_N_VDotProdLocal(X, Y, length, 0);
  fails += Test_N_VMaxNormLocal(X, length, 0);
  fails += Test_N_VMinLocal(X, length, 0);
  fails += Test_N_VL1NormLocal(X, length, 0);
  fails += Test_N_VWSqrSumLocal(X, Y, length, 0);
  fails += Test_N_VWSqrSumMaskLocal(X, Y, Z, length, 0);
  fails += Test_N_VInvTestLocal(X, Z, length, 0);
  fails += Test_N_VConstrMaskLocal(X, Y, Z, length, 0);
  fails += Test_N_VMinQuotientLocal(X, Y, length, 0);

  /* local fused reduction operations */
  printf("\nTesting local fused reduction operations:\n\n");
  fails += Test_N_VDotProdMultiLocal(V, length, 0);

  /* child failures must reach the caller */
  fails += Test_ChildErrorPropagation(V);

  /* XBraid interface operations */
  printf("\nTesting XBraid interface operations:\n\n");

  fails += Test_N_VBufSize(X, length, 0);
  fails += Test_N_VBufPack(X, length, 0);
  fails += Test_N_VBufUnpack(X, length, 0);

  /* Free vectors */
  N_VDestroy(W);
  N_VDestroy(X);
  N_VDestroy(Y);
  N_VDestroy(Z);
  N_VDestroy(U);
  N_VDestroy(V);
  N_VDestroy(Xsub[0]);
  N_VDestroy(Xsub[1]);

  /* Print result */
  if (fails) { printf("FAIL: NVector module failed %i tests \n\n", fails); }
  else { printf("SUCCESS: NVector module passed all tests \n\n"); }

  Test_Finalize();
  return (fails);
}

/* ----------------------------------------------------------------------
 * Check that a failing subvector operation is returned by the ManyVector
 * fused operations (also when error checks are disabled)
 * --------------------------------------------------------------------*/
static SUNErrCode failing_linearcombination(int nvec, sunscalartype* c,
                                            N_Vector* X, N_Vector z)
{
  return SUN_ERR_OP_FAIL;
}

static SUNErrCode failing_scaleaddmulti(int nvec, sunscalartype* a, N_Vector x,
                                        N_Vector* Y, N_Vector* Z)
{
  return SUN_ERR_OP_FAIL;
}

static int Test_ChildErrorPropagation(N_Vector X)
{
  int fails          = 0;
  sunscalartype c[2] = {SUN_RCONST(1.0), SUN_RCONST(2.0)};
  N_Vector Vs[2], Zs[2], child;
  SUNErrCode (*saved_lc)(int, sunscalartype*, N_Vector*, N_Vector);
  SUNErrCode (*saved_sam)(int, sunscalartype*, N_Vector, N_Vector*, N_Vector*);
  int i;

  for (i = 0; i < 2; i++)
  {
    Vs[i] = N_VClone(X);
    Zs[i] = N_VClone(X);
    N_VConst(SUN_RCONST(1.0), Vs[i]);
    N_VConst(SUN_RCONST(0.0), Zs[i]);
  }

  /* fail only in the second subvector */
  child                           = N_VGetSubvector_ManyVector(Zs[0], 1);
  saved_lc                        = child->ops->nvlinearcombination;
  child->ops->nvlinearcombination = failing_linearcombination;
  if (N_VLinearCombination(2, c, Vs, Zs[0]) != SUN_ERR_OP_FAIL)
  {
    printf(">>> FAILED test -- ManyVector N_VLinearCombination dropped a "
           "child error\n");
    fails++;
  }
  child->ops->nvlinearcombination = saved_lc;

  child                       = N_VGetSubvector_ManyVector(Vs[0], 1);
  saved_sam                   = child->ops->nvscaleaddmulti;
  child->ops->nvscaleaddmulti = failing_scaleaddmulti;
  if (N_VScaleAddMulti(2, c, Vs[0], Vs, Zs) != SUN_ERR_OP_FAIL)
  {
    printf(">>> FAILED test -- ManyVector N_VScaleAddMulti dropped a child "
           "error\n");
    fails++;
  }
  child->ops->nvscaleaddmulti = saved_sam;

  /* with the original child operations the calls succeed */
  if (N_VLinearCombination(2, c, Vs, Zs[0]) != SUN_SUCCESS) { fails++; }
  if (N_VScaleAddMulti(2, c, Vs[0], Vs, Zs) != SUN_SUCCESS) { fails++; }

  for (i = 0; i < 2; i++)
  {
    N_VDestroy(Vs[i]);
    N_VDestroy(Zs[i]);
  }

  if (fails == 0)
  {
    printf("PASSED test -- ManyVector child error propagation\n");
  }
  return fails;
}

/* ----------------------------------------------------------------------
 * Implementation specific utility functions for vector tests
 * --------------------------------------------------------------------*/
int check_ans(sunscalartype ans, N_Vector X, sunindextype local_length)
{
  int failure = 0;
  sunindextype i;
  N_Vector Xsub[2];
  sunscalartype *x0, *x1;
  sunindextype x0len, x1len;

  Xsub[0] = N_VGetSubvector_ManyVector(X, 0);
  Xsub[1] = N_VGetSubvector_ManyVector(X, 1);
  x0len   = N_VGetLength(Xsub[0]);
  x1len   = N_VGetLength(Xsub[1]);
  x0      = N_VGetSubvectorArrayPointer_ManyVector(X, 0);
  x1      = N_VGetSubvectorArrayPointer_ManyVector(X, 1);

  /* ensure that local_length = x0len + x1len */
  if (local_length != x0len + x1len) { return (1); }

  /* check vector data */
  for (i = 0; i < x0len; i++) { failure += SUNCompare(x0[i], ans); }
  for (i = 0; i < x1len; i++) { failure += SUNCompare(x1[i], ans); }

  return (failure > SUN_REAL(ZERO)) ? (1) : (0);
}

sunbooleantype has_data(N_Vector X)
{
  /* should not be called in these tests */
  return SUNTRUE;
}

void set_element(N_Vector X, sunindextype i, sunscalartype val)
{
  N_Vector Xsub[2];
  sunindextype x0len;

  Xsub[0] = N_VGetSubvector_ManyVector(X, 0);
  Xsub[1] = N_VGetSubvector_ManyVector(X, 1);
  x0len   = N_VGetLength(Xsub[0]);

  /* set i-th element of data array (in appropriate subvector) */
  if (i < x0len) { N_VGetArrayPointer(Xsub[0])[i] = val; }
  else { N_VGetArrayPointer(Xsub[1])[i - x0len] = val; }
}

void set_element_range(N_Vector X, sunindextype is, sunindextype ie,
                       sunscalartype val)
{
  N_Vector Xsub[2];
  sunindextype x0len, i;

  Xsub[0] = N_VGetSubvector_ManyVector(X, 0);
  Xsub[1] = N_VGetSubvector_ManyVector(X, 1);
  x0len   = N_VGetLength(Xsub[0]);

  /* set i-th element of data array (in appropriate subvector) */
  for (i = is; i < x0len; i++) { N_VGetArrayPointer(Xsub[0])[i] = val; }
  for (i = x0len; i <= ie; i++)
  {
    N_VGetArrayPointer(Xsub[1])[i - x0len] = val;
  }
}

sunscalartype get_element(N_Vector X, sunindextype i)
{
  N_Vector Xsub[2];
  sunindextype x0len;

  Xsub[0] = N_VGetSubvector_ManyVector(X, 0);
  Xsub[1] = N_VGetSubvector_ManyVector(X, 1);
  x0len   = N_VGetLength(Xsub[0]);

  /* get i-th element of data array (from appropriate subvector) */
  if (i < x0len) { return N_VGetArrayPointer(Xsub[0])[i]; }
  else { return N_VGetArrayPointer(Xsub[1])[i - x0len]; }
}

double max_time(N_Vector X, double time)
{
  /* not running in parallel, just return input time */
  return (time);
}

void sync_device(N_Vector x)
{
  /* not running on GPU, just return */
  return;
}
