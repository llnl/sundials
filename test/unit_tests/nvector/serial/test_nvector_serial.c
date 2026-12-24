/* -----------------------------------------------------------------
 * Programmer(s): David J. Gardner @ LLNL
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
 * This is the testing routine to check the NVECTOR Serial module
 * implementation.
 * -----------------------------------------------------------------*/

#include <nvector/nvector_serial.h>
#include <stdio.h>
#include <stdlib.h>
#include <sundials/sundials_math.h>
#include <sundials/sundials_nvector_senswrapper.h>
#include <sundials/sundials_types.h>

#include "test_nvector.h"

static SUNErrCode FailingDotProdLocal(N_Vector x, N_Vector y,
                                     sunscalartype* result)
{
  (void)x;
  (void)y;
  *result += ONE;
  return SUN_ERR_OP_FAIL;
}

/* ----------------------------------------------------------------------
 * Main NVector Testing Routine
 * --------------------------------------------------------------------*/
int main(int argc, char* argv[])
{
  int fails = 0;             /* counter for test failures */
  int retval;                /* function return value     */
  sunindextype length;       /* vector length             */
  N_Vector U, V, W, X, Y, Z; /* test vectors              */
  int print_timing;          /* turn timing on/off        */

  Test_Init(SUN_COMM_NULL);

  /* check input and set vector length */
  if (argc < 3)
  {
    printf("ERROR: TWO (2) Inputs required: vector length, print timing \n");
    Test_Finalize();
    return (-1);
  }

  length = (sunindextype)atol(argv[1]);
  if (length <= 0)
  {
    printf("ERROR: length of vector must be a positive integer \n");
    Test_Finalize();
    return (-1);
  }

  print_timing = atoi(argv[2]);
  SetTiming(print_timing, 0);

  printf("Testing serial N_Vector \n");
  printf("Vector length %ld \n", (long int)length);

  /* Create new vectors */
  W = N_VNewEmpty_Serial(length, sunctx);
  if (W == NULL)
  {
    printf("FAIL: Unable to create a new empty vector \n\n");
    Test_Finalize();
    return (1);
  }

  X = N_VNew_Serial(length, sunctx);
  if (X == NULL)
  {
    N_VDestroy(W);
    printf("FAIL: Unable to create a new vector \n\n");
    Test_Finalize();
    return (1);
  }

  /* Check vector ID */
  fails += Test_N_VGetVectorID(X, SUNDIALS_NVEC_SERIAL, 0);

  /* Check vector length */
  fails += Test_N_VGetLength(X, 0);

  /* Check vector communicator */
  fails += Test_N_VGetCommunicator(X, SUN_COMM_NULL, 0);

  /* Test clone functions */
  fails += Test_N_VCloneEmpty(X, 0);
  fails += Test_N_VClone(X, length, 0);
  fails += Test_N_VCloneEmptyVectorArray(5, X, 0);
  fails += Test_N_VCloneVectorArray(5, X, length, 0);

  /* Test setting/getting array data */
  fails += Test_N_VSetArrayPointer(W, length, 0);
  fails += Test_N_VGetArrayPointer(X, length, 0);

  /* Replacing owned or borrowed data must not transfer ownership of the array. */
  {
    sunscalartype first[2] = {ONE, TWO};
    sunscalartype second[2] = {TWO, ONE};
    N_Vector owned = N_VNew_Serial(2, sunctx);
    N_Vector borrowed = N_VMake_Serial(2, first, sunctx);
    N_Vector empty = N_VNewEmpty_Serial(0, sunctx);
    if (owned == NULL || borrowed == NULL || empty == NULL)
    {
      fails++;
    }
    else
    {
      sunscalartype* data = N_VGetArrayPointer(owned);
      fails += N_VReplaceArrayPointer_Serial(data, owned) != SUN_SUCCESS;
      fails += N_VGetArrayPointer(owned) != data;
      fails += N_VReplaceArrayPointer_Serial(first, owned) != SUN_SUCCESS;
      fails += N_VGetArrayPointer(owned) != first;
      fails += N_VReplaceArrayPointer_Serial(second, owned) != SUN_SUCCESS;
      fails += N_VGetArrayPointer(owned) != second;
      fails += N_VGetOwnData_Serial(owned);
      fails += N_VReplaceArrayPointer_Serial(first, borrowed) != SUN_SUCCESS;
      fails += N_VReplaceArrayPointer_Serial(second, borrowed) != SUN_SUCCESS;
      fails += N_VGetArrayPointer(borrowed) != second;
      fails += N_VGetOwnData_Serial(borrowed);
      fails += N_VReplaceArrayPointer_Serial(NULL, empty) != SUN_SUCCESS;

      /* The raw entry point accepts any storage format and preserves the
       * same ownership rules. */
      fails += N_VReplaceArrayPointerRaw_Serial(first, owned) != SUN_SUCCESS;
      fails += N_VGetArrayPointerRaw(owned) != first;
      fails += N_VGetOwnData_Serial(owned);
      fails += N_VReplaceArrayPointerRaw_Serial(first, owned) != SUN_SUCCESS;
      fails += N_VGetArrayPointerRaw(owned) != first;
      fails += N_VGetOwnData_Serial(owned);
      fails += N_VReplaceArrayPointerRaw_Serial(NULL, empty) != SUN_SUCCESS;
      fails += N_VReplaceArrayPointerRaw_Serial(NULL, owned) !=
               SUN_ERR_ARG_CORRUPT;
      fails += N_VGetArrayPointerRaw(owned) != first;
      (void)SUNContext_GetLastError(sunctx);
    }
    N_VDestroy(owned);
    N_VDestroy(borrowed);
    N_VDestroy(empty);
  }

  /* SensWrapper accessors preserve borrowed identity and array ordering. */
  {
    N_Vector wrapper = N_VNewEmpty_SensWrapper(2, sunctx);
    if (wrapper == NULL) { fails++; }
    else
    {
      fails += N_VSetSubvector_SensWrapper(wrapper, 0, W) != SUN_SUCCESS;
      fails += N_VSetSubvector_SensWrapper(wrapper, 1, X) != SUN_SUCCESS;
      fails += N_VGetSubvector_SensWrapper(wrapper, 0) != W;
      fails += N_VGetSubvector_SensWrapper(wrapper, 1) != X;
      fails += N_VGetSubvectors_SensWrapper(wrapper)[0] != W;
      fails += N_VGetSubvectors_SensWrapper(wrapper)[1] != X;
      fails += N_VSetSubvector_SensWrapper(wrapper, 0, X) != SUN_SUCCESS;
      fails += N_VGetSubvector_SensWrapper(wrapper, 0) != X;
      fails += N_VSetSubvector_SensWrapper(wrapper, 2, W) !=
               SUN_ERR_ARG_OUTOFRANGE;
      fails += N_VGetSubvector_SensWrapper(wrapper, 2) != NULL;
      fails += N_VGetSubvector_SensWrapper(wrapper, -1) != NULL;
      fails += SUNContext_GetLastError(sunctx) != SUN_ERR_ARG_OUTOFRANGE;
      fails += N_VGetSubvector_SensWrapper(NULL, 0) != NULL;
      fails += N_VGetSubvectors_SensWrapper(NULL) != NULL;
      fails += N_VSetSubvector_SensWrapper(NULL, 0, W) != SUN_ERR_ARG_CORRUPT;
      N_VDestroy(wrapper);
      fails += N_VGetArrayPointer(X) == NULL;
    }
    wrapper = N_VNew_SensWrapper(1, X);
    if (wrapper == NULL) { fails++; }
    else
    {
      N_Vector owned = N_VGetSubvector_SensWrapper(wrapper, 0);
      fails += N_VSetSubvector_SensWrapper(wrapper, 0, W) !=
               SUN_ERR_ARG_INCOMPATIBLE;
      fails += N_VGetSubvector_SensWrapper(wrapper, 0) != owned;
      N_VDestroy(wrapper);
      fails += N_VGetArrayPointer(W) == NULL;
    }
  }

  /* Clone additional vectors for testing */
  Y = N_VClone(X);
  if (Y == NULL)
  {
    N_VDestroy(W);
    N_VDestroy(X);
    printf("FAIL: Unable to create a new vector \n\n");
    Test_Finalize();
    return (1);
  }

  Z = N_VClone(X);
  if (Z == NULL)
  {
    N_VDestroy(W);
    N_VDestroy(X);
    N_VDestroy(Y);
    printf("FAIL: Unable to create a new vector \n\n");
    Test_Finalize();
    return (1);
  }

  /* A missing scalar operation is exact for real data, but must not lose
   * imaginary data. */
  {
    SUNErrCode (*saved_y_dot)(N_Vector, N_Vector, sunscalartype*) =
      Y->ops->nvdotprod;
    SUNErrCode (*saved_x_dot)(N_Vector, N_Vector, sunscalartype*) =
      X->ops->nvdotprod;
    SUNErrCode (*saved_multi)(int, N_Vector, N_Vector*, sunscalartype*) =
      X->ops->nvdotprodmulti;
    sunscalartype dot = -ONE, dots[2] = {-ONE, -TWO};
    N_Vector inputs[2] = {Y, Y};
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    N_VConst(ONE + SUN_I, X);
    N_VConst(ONE - SUN_I, Y);
#else
    N_VConst(TWO, X);
    N_VConst(SUN_RCONST(3.0), Y);
#endif
    Y->ops->nvdotprod = NULL;
    retval = N_VDotProd(X, Y, &dot);
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    fails += retval != SUN_ERR_NOT_IMPLEMENTED;
    fails += SUNCompare(dot, -ONE);
    fails += SUNContext_GetLastError(sunctx) != SUN_ERR_NOT_IMPLEMENTED;
#else
    fails += retval != SUN_SUCCESS;
    fails += SUNCompare(dot, SUN_RCONST(6.0) * length);
#endif
    Y->ops->nvdotprod = saved_y_dot;

    X->ops->nvdotprod = NULL;
    X->ops->nvdotprodmulti = NULL;
    retval = N_VDotProdMulti(2, X, inputs, dots);
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    fails += retval != SUN_ERR_NOT_IMPLEMENTED;
    fails += SUNCompare(dots[0], -ONE) + SUNCompare(dots[1], -TWO);
    fails += SUNContext_GetLastError(sunctx) != SUN_ERR_NOT_IMPLEMENTED;
#else
    fails += retval != SUN_SUCCESS;
    fails += SUNCompare(dots[0], SUN_RCONST(6.0) * length);
    fails += SUNCompare(dots[1], SUN_RCONST(6.0) * length);
#endif
    fails += N_VDotProdMulti(0, X, NULL, dots) != SUN_SUCCESS;
    X->ops->nvdotprod = saved_x_dot;
    X->ops->nvdotprodmulti = saved_multi;
  }

  {
    sunrealtype (*global)(N_Vector, N_Vector) = Y->ops->nvdotprodreal;
    sunrealtype (*local)(N_Vector, N_Vector) = Y->ops->nvdotprodlocalreal;
    SUNErrCode (*scalar_global)(N_Vector, N_Vector, sunscalartype*) =
      Y->ops->nvdotprod;
    SUNErrCode (*scalar_local)(N_Vector, N_Vector, sunscalartype*) =
      Y->ops->nvdotprodlocal;
    sunrealtype dot = SUN_RCONST(-1.0);
    sunscalartype scalar_dot = -ONE;

#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    /* conj(1 + i) * (2 + i) = 3 - i, so the real dot is 3 per entry */
    N_VConst(ONE + SUN_I, X);
    N_VConst(TWO + SUN_I, Y);
    const sunrealtype expected = SUN_RCONST(3.0) * length;
#else
    N_VConst(TWO, X);
    N_VConst(SUN_RCONST(3.0), Y);
    const sunrealtype expected = SUN_RCONST(6.0) * length;
#endif

    /* NULL result pointers are rejected */
    fails += N_VDotProdReal(X, Y, NULL) != SUN_ERR_ARG_CORRUPT;
    fails += SUNContext_GetLastError(sunctx) != SUN_ERR_ARG_CORRUPT;
    fails += N_VDotProdLocalReal(X, Y, NULL) != SUN_ERR_ARG_CORRUPT;
    fails += SUNContext_GetLastError(sunctx) != SUN_ERR_ARG_CORRUPT;
    fails += N_VDotProd(X, Y, NULL) != SUN_ERR_ARG_CORRUPT;
    fails += SUNContext_GetLastError(sunctx) != SUN_ERR_ARG_CORRUPT;
    fails += N_VDotProdLocal(X, Y, NULL) != SUN_ERR_ARG_CORRUPT;
    fails += SUNContext_GetLastError(sunctx) != SUN_ERR_ARG_CORRUPT;

    /* Only the scalar slots: the real dots use the real part, exactly */
    Y->ops->nvdotprodreal      = NULL;
    Y->ops->nvdotprodlocalreal = NULL;
    fails += N_VDotProdReal(X, Y, &dot) != SUN_SUCCESS;
    fails += SUNRCompare(dot, expected);
    dot = SUN_RCONST(-1.0);
    fails += N_VDotProdLocalReal(X, Y, &dot) != SUN_SUCCESS;
    fails += SUNRCompare(dot, expected);

    /* No dot slots at all */
    Y->ops->nvdotprod      = NULL;
    Y->ops->nvdotprodlocal = NULL;
    dot                    = SUN_RCONST(-1.0);
    fails += N_VDotProdReal(X, Y, &dot) != SUN_ERR_NOT_IMPLEMENTED;
    fails += dot != SUN_RCONST(-1.0);
    fails += SUNContext_GetLastError(sunctx) != SUN_ERR_NOT_IMPLEMENTED;
    fails += N_VDotProdLocalReal(X, Y, &dot) != SUN_ERR_NOT_IMPLEMENTED;
    fails += dot != SUN_RCONST(-1.0);
    fails += SUNContext_GetLastError(sunctx) != SUN_ERR_NOT_IMPLEMENTED;
    fails += N_VDotProdLocal(X, Y, &scalar_dot) != SUN_ERR_NOT_IMPLEMENTED;
    fails += SUNCompare(scalar_dot, -ONE);
    fails += SUNContext_GetLastError(sunctx) != SUN_ERR_NOT_IMPLEMENTED;

    /* Only the real local slot: exact for real formats, refused otherwise */
    Y->ops->nvdotprodlocalreal = local;
    retval                     = N_VDotProdLocal(X, Y, &scalar_dot);
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    fails += retval != SUN_ERR_NOT_IMPLEMENTED;
    fails += SUNCompare(scalar_dot, -ONE);
    fails += SUNContext_GetLastError(sunctx) != SUN_ERR_NOT_IMPLEMENTED;
#else
    fails += retval != SUN_SUCCESS;
    fails += SUNCompare(scalar_dot, expected);
#endif

    Y->ops->nvdotprodreal  = global;
    Y->ops->nvdotprodlocal = scalar_local;
    Y->ops->nvdotprod      = scalar_global;
  }

  /* Dot capability queries: every slot combination, and the query agrees
   * with what N_VDotProd/N_VDotProdLocal do for same-format operands. A real
   * slot alone is enough only for a real format. */
  {
    sunrealtype (*global)(N_Vector, N_Vector) = Y->ops->nvdotprodreal;
    sunrealtype (*local)(N_Vector, N_Vector) = Y->ops->nvdotprodlocalreal;
    SUNErrCode (*scalar_global)(N_Vector, N_Vector, sunscalartype*) =
      Y->ops->nvdotprod;
    SUNErrCode (*scalar_local)(N_Vector, N_Vector, sunscalartype*) =
      Y->ops->nvdotprodlocal;
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    const sunbooleantype real_slot_suffices = SUNFALSE;
#else
    const sunbooleantype real_slot_suffices = SUNTRUE;
#endif

    fails += N_VSupportsDotProd(NULL) != SUNFALSE;
    fails += N_VSupportsDotProdLocal(NULL) != SUNFALSE;

    for (int has_scalar = 0; has_scalar < 2; has_scalar++)
    {
      for (int has_real = 0; has_real < 2; has_real++)
      {
        sunbooleantype expected = has_scalar || (has_real && real_slot_suffices);
        sunscalartype scalar_dot;
        Y->ops->nvdotprod          = has_scalar ? scalar_global : NULL;
        Y->ops->nvdotprodlocal     = has_scalar ? scalar_local : NULL;
        Y->ops->nvdotprodreal      = has_real ? global : NULL;
        Y->ops->nvdotprodlocalreal = has_real ? local : NULL;

        if (N_VSupportsDotProd(Y) != expected ||
            N_VSupportsDotProdLocal(Y) != expected)
        {
          printf(">>> FAILED test -- N_VSupportsDotProd* (scalar %d, real "
                 "%d)\n",
                 has_scalar, has_real);
          fails++;
        }
        retval = N_VDotProd(X, Y, &scalar_dot);
        fails += (retval == SUN_SUCCESS) != expected;
        retval = N_VDotProdLocal(X, Y, &scalar_dot);
        fails += (retval == SUN_SUCCESS) != expected;
        if (!expected) { (void)SUNContext_GetLastError(sunctx); }
      }
    }

    Y->ops->nvdotprodreal      = global;
    Y->ops->nvdotprodlocalreal = local;
    Y->ops->nvdotprodlocal     = scalar_local;
    Y->ops->nvdotprod          = scalar_global;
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
  U      = N_VNew_Serial(length, sunctx);
  retval = N_VEnableFusedOps_Serial(U, SUNFALSE);
  if (U == NULL || retval != 0)
  {
    N_VDestroy(W);
    N_VDestroy(X);
    N_VDestroy(Y);
    N_VDestroy(Z);
    printf("FAIL: Unable to create a new vector \n\n");
    Test_Finalize();
    return (1);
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
  V      = N_VNew_Serial(length, sunctx);
  retval = N_VEnableFusedOps_Serial(V, SUNTRUE);
  if (V == NULL || retval != 0)
  {
    N_VDestroy(W);
    N_VDestroy(X);
    N_VDestroy(Y);
    N_VDestroy(Z);
    N_VDestroy(U);
    printf("FAIL: Unable to create a new vector \n\n");
    Test_Finalize();
    return (1);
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

  /* Force the scalar local fallback independently of the fused kernel. */
  {
    SUNErrCode (*multilocal)(int, N_Vector, N_Vector*, sunscalartype*) =
      V->ops->nvdotprodmultilocal;
    SUNErrCode (*local)(N_Vector, N_Vector, sunscalartype*) =
      V->ops->nvdotprodlocal;
    N_Vector vectors[3] = {X, Y, Z};
    sunscalartype dotprods[3] = {ZERO, ZERO, ZERO};
    int failure = 0;

    V->ops->nvdotprodmultilocal = NULL;
    fails += Test_N_VDotProdMultiLocal(V, length, 0);

#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    N_VConst(ONE + SUN_I, V);
    N_VConst(ONE - SUN_I, X);
    N_VConst(ONE - SUN_I, Y);
    N_VConst(ONE - SUN_I, Z);
    failure = N_VDotProdMultiLocal(3, V, vectors, dotprods) != SUN_SUCCESS;
    for (int i = 0; i < 3; i++)
    {
      failure |= SUNCompare(dotprods[i], TWO * SUN_I * length);
    }
#endif

    V->ops->nvdotprodlocal = FailingDotProdLocal;
    dotprods[0] = dotprods[1] = dotprods[2] = ZERO;
    failure |= N_VDotProdMultiLocal(3, V, vectors, dotprods) != SUN_ERR_OP_FAIL;
    failure |= SUNCompare(dotprods[0], ONE);
    failure |= SUNCompare(dotprods[1], ZERO);
    failure |= SUNCompare(dotprods[2], ZERO);

    V->ops->nvdotprodlocal = NULL;
    N_VConst(TWO, V);
    N_VConst(ONE, X);
    N_VConst(ONE, Y);
    N_VConst(ONE, Z);
    dotprods[0] = dotprods[1] = dotprods[2] = -ONE;
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    failure |= N_VDotProdMultiLocal(3, V, vectors, dotprods) !=
               SUN_ERR_NOT_IMPLEMENTED;
    for (int i = 0; i < 3; i++)
    {
      failure |= SUNCompare(dotprods[i], -ONE);
    }
    failure |= SUNContext_GetLastError(sunctx) != SUN_ERR_NOT_IMPLEMENTED;
#else
    failure |= N_VDotProdMultiLocal(3, V, vectors, dotprods) != SUN_SUCCESS;
    for (int i = 0; i < 3; i++)
    {
      failure |= SUNCompare(dotprods[i], TWO * length);
    }
#endif
    V->ops->nvdotprodmultilocal = multilocal;
    V->ops->nvdotprodlocal = local;
    if (failure)
    {
      printf(">>> FAILED test -- N_VDotProdMultiLocal scalar fallback\n");
      fails++;
    }
    else { printf("PASSED test -- N_VDotProdMultiLocal scalar fallback\n"); }
  }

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

  /* Print result */
  if (fails) { printf("FAIL: NVector module failed %i tests \n\n", fails); }
  else { printf("SUCCESS: NVector module passed all tests \n\n"); }

  Test_Finalize();
  return (fails);
}

/* ----------------------------------------------------------------------
 * Implementation specific utility functions for vector tests
 * --------------------------------------------------------------------*/
int check_ans(sunscalartype ans, N_Vector X, sunindextype local_length)
{
  int failure = 0;
  sunindextype i;
  sunscalartype* Xdata;

  Xdata = N_VGetArrayPointer(X);

  /* check vector data */
  for (i = 0; i < local_length; i++) { failure += SUNCompare(Xdata[i], ans); }

  return (failure > 0) ? (1) : (0);
}

sunbooleantype has_data(N_Vector X)
{
  /* check if data array is non-null */
  return (N_VGetArrayPointer(X) == NULL) ? SUNFALSE : SUNTRUE;
}

void set_element(N_Vector X, sunindextype i, sunscalartype val)
{
  /* set i-th element of data array */
  set_element_range(X, i, i, val);
}

void set_element_range(N_Vector X, sunindextype is, sunindextype ie,
                       sunscalartype val)
{
  sunindextype i;

  /* set elements [is,ie] of the data array */
  sunscalartype* xd = N_VGetArrayPointer(X);
  for (i = is; i <= ie; i++) { xd[i] = val; }
}

sunscalartype get_element(N_Vector X, sunindextype i)
{
  /* get i-th element of data array */
  return N_VGetArrayPointer(X)[i];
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
