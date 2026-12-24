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
 * This is the testing routine to check the NVECTOR MPIManyVector
 * (parallel, shared communicator) module implementation.
 * -----------------------------------------------------------------*/

#include <mpi.h>
#include <nvector/nvector_mpimanyvector.h>
#include <nvector/nvector_parallel.h>
#include <nvector/nvector_serial.h>
#include <stdio.h>
#include <stdlib.h>
#include <sundials/sundials_math.h>
#include <sundials/sundials_types.h>

#include "test_nvector.h"

#if defined(SUNDIALS_SCALAR_TYPE_REAL)
/* ----------------------------------------------------------------------
 * B2 regression: an MPIManyVector whose distributed child has only the real
 * dot slots (as PETSc, hypre, CUDA, ... children do) must still provide the
 * global scalar dot, the fused multi-dot and the local scalar dot. The child
 * lives on a split communicator; its exact real local dot lets every dot stay
 * on the local path, without a child collective.
 *
 * With no_local_real, the child also lacks the real local dot. The global
 * dot and multi-dot must then use the deferred child-collective fallback,
 * and the local scalar dot is not implemented.
 * --------------------------------------------------------------------*/
static int Test_RealSlotOnlyChild(MPI_Comm comm, int myid, int nprocs,
                                  sunbooleantype no_local_real)
{
  int fails = 0;
  MPI_Comm subcomm;
  int subsize;
  const sunindextype loclen1 = 3, loclen2 = 5;
  N_Vector sub[2] = {NULL, NULL};
  N_Vector X = NULL, Y = NULL, inputs[2];
  sunscalartype dot = -ONE, local_dot = -ONE, dots[2] = {-ONE, -ONE};
  sunrealtype real_dot = -ONE;
  const sunrealtype expected = SUN_RCONST(6.0) * (loclen1 + loclen2) * nprocs;

  if (MPI_Comm_split(comm, myid % 2, myid, &subcomm) != MPI_SUCCESS)
  {
    return 1;
  }
  MPI_Comm_size(subcomm, &subsize);

  sub[0] = N_VNew_Serial(loclen1, sunctx);
  sub[1] = N_VNew_Parallel(subcomm, loclen2, loclen2 * subsize, sunctx);
  if (!sub[0] || !sub[1]) { fails = 1; }
  else
  {
    /* Clones copy the ops table, so the clones lack the scalar slots too. */
    sub[1]->ops->nvdotprod      = NULL;
    sub[1]->ops->nvdotprodlocal = NULL;
    if (no_local_real) { sub[1]->ops->nvdotprodlocalreal = NULL; }
    X = N_VMake_MPIManyVector(comm, 2, sub, sunctx);
    Y = X ? N_VClone(X) : NULL;
    if (!X || !Y) { fails = 1; }
  }

  if (!fails)
  {
    N_VConst(TWO, X);
    N_VConst(SUN_RCONST(3.0), Y);
    inputs[0] = Y;
    inputs[1] = Y;

    fails += N_VDotProdReal(X, Y, &real_dot) != SUN_SUCCESS;
    fails += SUNRCompare(real_dot, expected);
    fails += N_VDotProd(X, Y, &dot) != SUN_SUCCESS;
    fails += SUNCompare(dot, real_dot);
    fails += N_VEnableDotProdMulti_MPIManyVector(X, SUNTRUE) != SUN_SUCCESS;
    fails += N_VDotProdMulti(2, X, inputs, dots) != SUN_SUCCESS;
    fails += SUNCompare(dots[0], real_dot) + SUNCompare(dots[1], real_dot);
    if (no_local_real)
    {
      /* A distributed child without any local dot cannot give a local
         scalar dot without its collective. */
      fails += N_VDotProdLocal(X, Y, &local_dot) != SUN_ERR_NOT_IMPLEMENTED;
      fails += SUNCompare(local_dot, -ONE);
      (void)SUNContext_GetLastError(sunctx);
    }
    else
    {
      /* The distributed child's exact real local dot (real format) serves
         the local scalar dot, so no collective is needed. */
      sunrealtype real_local_dot = -ONE;
      fails += N_VDotProdLocalReal(X, Y, &real_local_dot) != SUN_SUCCESS;
      fails += SUNRCompare(real_local_dot, SUN_RCONST(6.0) * (loclen1 + loclen2));
      fails += N_VDotProdLocal(X, Y, &local_dot) != SUN_SUCCESS;
      fails += SUNCompare(local_dot, real_local_dot);
    }

    if (fails)
    {
      printf(">>> FAILED test -- MPIManyVector real-slot-only child (no local "
             "real dot: %d), Proc %d\n",
             (int)no_local_real, myid);
    }
    else if (myid == 0)
    {
      printf("PASSED test -- MPIManyVector real-slot-only child (no local "
             "real dot: %d)\n",
             (int)no_local_real);
    }
  }

  if (Y) { N_VDestroy(Y); }
  if (X) { N_VDestroy(X); }
  if (sub[1]) { N_VDestroy(sub[1]); }
  if (sub[0]) { N_VDestroy(sub[0]); }
  MPI_Comm_free(&subcomm);
  return fails;
}

/* ----------------------------------------------------------------------
 * A distributed child with only the scalar local dot (no real local dot):
 * the ManyVector real local dot must still use the child's local dot (through
 * N_VDotProdLocalReal's fallback to nvdotprodlocal), so every task adds its
 * own contribution and no child collective is needed.
 * --------------------------------------------------------------------*/
static int Test_ScalarLocalOnlyChild(MPI_Comm comm, int myid)
{
  int fails = 0;
  MPI_Comm subcomm;
  int subsize;
  const sunindextype loclen1 = 3, loclen2 = 5;
  N_Vector sub[2] = {NULL, NULL};
  N_Vector X = NULL, Y = NULL;
  sunrealtype real_local_dot = -ONE;
  sunscalartype local_dot    = -ONE;
  const sunrealtype expected = SUN_RCONST(6.0) * (loclen1 + loclen2);

  if (MPI_Comm_split(comm, myid % 2, myid, &subcomm) != MPI_SUCCESS)
  {
    return 1;
  }
  MPI_Comm_size(subcomm, &subsize);

  sub[0] = N_VNew_Serial(loclen1, sunctx);
  sub[1] = N_VNew_Parallel(subcomm, loclen2, loclen2 * subsize, sunctx);
  if (!sub[0] || !sub[1]) { fails = 1; }
  else
  {
    sub[1]->ops->nvdotprodlocalreal = NULL;
    X = N_VMake_MPIManyVector(comm, 2, sub, sunctx);
    Y = X ? N_VClone(X) : NULL;
    if (!X || !Y) { fails = 1; }
  }

  if (!fails)
  {
    N_VConst(TWO, X);
    N_VConst(SUN_RCONST(3.0), Y);
    fails += N_VDotProdLocalReal(X, Y, &real_local_dot) != SUN_SUCCESS;
    fails += SUNRCompare(real_local_dot, expected);
    fails += N_VDotProdLocal(X, Y, &local_dot) != SUN_SUCCESS;
    fails += SUNCompare(local_dot, real_local_dot);

    if (fails)
    {
      printf(">>> FAILED test -- MPIManyVector scalar-local-only child, Proc "
             "%d\n",
             myid);
    }
    else if (myid == 0)
    {
      printf("PASSED test -- MPIManyVector scalar-local-only child\n");
    }
  }

  if (Y) { N_VDestroy(Y); }
  if (X) { N_VDestroy(X); }
  if (sub[1]) { N_VDestroy(sub[1]); }
  if (sub[0]) { N_VDestroy(sub[0]); }
  MPI_Comm_free(&subcomm);
  return fails;
}
#endif

/* ----------------------------------------------------------------------
 * Main NVector Testing Routine
 * --------------------------------------------------------------------*/
int main(int argc, char* argv[])
{
  int fails     = 0;             /* counter for local test failures  */
  int globfails = 0;             /* counter for global test failures */
  int retval;                    /* function return value            */
  sunindextype loclen1, loclen2; /* local vector lengths             */
  sunindextype globlen;          /* global parallel subvector length */
  sunindextype local_length;     /* overall local vector length      */
  sunindextype global_length;    /* overall global vector length     */
  N_Vector Xsub[2];              /* subvector pointer array          */
  N_Vector U, V, W, X, Y, Z;     /* test vectors                     */
  int print_timing;              /* turn timing on/off               */
  MPI_Comm comm;                 /* shared MPI Communicator          */
  int nprocs, myid;              /* Number of procs, proc id         */

  /* Get processor number and total number of processes */
  retval = MPI_Init(&argc, &argv);
  if (retval != MPI_SUCCESS) { return (1); }

  comm = MPI_COMM_WORLD;
  Test_Init(comm);

  retval = MPI_Comm_size(comm, &nprocs);
  if (retval != MPI_SUCCESS) { Test_AbortMPI(comm, -1); }
  retval = MPI_Comm_rank(comm, &myid);
  if (retval != MPI_SUCCESS) { Test_AbortMPI(comm, -1); }

  /* check inputs */
  if (argc < 4)
  {
    if (myid == 0)
    {
      printf("ERROR: THREE (3) Inputs required: subvector 1 local vector "
             "length, subvector 2 local vector length, print timing \n");
    }
    Test_AbortMPI(comm, -1);
  }

  loclen1 = (sunindextype)atol(argv[1]);
  if (loclen1 < 1)
  {
    if (myid == 0)
    {
      printf("ERROR: local subvector 1 length must be a positive integer \n");
    }
    Test_AbortMPI(comm, -1);
  }

  loclen2 = (sunindextype)atol(argv[2]);
  if (loclen2 < 1)
  {
    if (myid == 0)
    {
      printf("ERROR: local subvector 2 length must be a positive integer \n");
    }
    Test_AbortMPI(comm, -1);
  }

  print_timing = atoi(argv[3]);
  SetTiming(print_timing, myid);

  /* global subvector length */
  globlen = nprocs * loclen2;

  /* overall local length */
  local_length = loclen1 + loclen2;

  /* overall global length */
  global_length = nprocs * (loclen1 + loclen2);

  if (myid == 0)
  {
    printf("Testing the MPIManyVector (parallel, shared comm) N_Vector\n");
    printf("Vector 1 (serial) local length %ld\n", (long int)loclen1);
    printf("Vector 2 (parallel) global length %ld\n", (long int)globlen);
    printf("ManyVector global length %ld\n", (long int)global_length);
    printf("MPI processes %d\n", nprocs);
  }

  /* Create subvectors */
  Xsub[0] = N_VNew_Serial(loclen1, sunctx);
  if (Xsub[0] == NULL)
  {
    printf("FAIL: Unable to create a new serial subvector, Proc %d\n\n", myid);
    Test_AbortMPI(comm, 1);
  }
  Xsub[1] = N_VNew_Parallel(comm, loclen2, globlen, sunctx);
  if (Xsub[1] == NULL)
  {
    N_VDestroy(Xsub[0]);
    printf("FAIL: Unable to create a new parallel subvector, Proc %d\n\n", myid);
    Test_AbortMPI(comm, 1);
  }

  /* Create a new MPIManyVector */
  X = N_VNew_MPIManyVector(2, Xsub, sunctx);
  if (X == NULL)
  {
    N_VDestroy(Xsub[0]);
    N_VDestroy(Xsub[1]);
    printf("FAIL: Unable to create a new MPIManyVector, Proc %d\n\n", myid);
    Test_AbortMPI(comm, 1);
  }

  /* Check vector ID */
  if (Test_N_VGetVectorID(X, SUNDIALS_NVEC_MPIMANYVECTOR, myid))
  {
    printf(">>> FAILED test -- N_VGetVectorID, Proc %d\n\n", myid);
    fails += 1;
  }

  /* Check vector length */
  if (Test_N_VGetLength(X, myid))
  {
    printf(">>> FAILED test -- N_VGetLength, Proc %d\n\n", myid);
    fails += 1;
  }

  /* Check vector communicator */
  if (Test_N_VGetCommunicatorMPI(X, comm, myid))
  {
    printf(">>> FAILED test -- N_VGetCommunicator, Proc %d\n\n", myid);
    fails += 1;
  }

  /* Test subvector accessors */
  if (N_VGetNumSubvectors_MPIManyVector(X) != 2)
  {
    printf(">>> FAILED test -- N_VGetNumSubvectors_MPIManyVector, Proc %d\n\n",
           myid);
    fails += 1;
  }
  U = N_VGetSubvector_MPIManyVector(X, 0);
  if (N_VGetLength(U) != loclen1)
  {
    printf(">>> FAILED test -- N_VGetSubvector_MPIManyVector, Proc %d\n\n", myid);
    fails += 1;
  }
  U = N_VGetSubvector_MPIManyVector(X, 1);
  if (N_VGetLength(U) != globlen)
  {
    printf(">>> FAILED test -- N_VGetSubvector_MPIManyVector, Proc %d\n\n", myid);
    fails += 1;
  }

  /* Clone additional vectors for testing */
  W = N_VClone(X);
  if (W == NULL)
  {
    N_VDestroy(X);
    N_VDestroy(Xsub[0]);
    N_VDestroy(Xsub[1]);
    printf("FAIL: Unable to create a new vector, Proc %d\n\n", myid);
    Test_AbortMPI(comm, 1);
  }

  /* Clone additional vectors for testing */
  Y = N_VClone(X);
  if (Y == NULL)
  {
    N_VDestroy(W);
    N_VDestroy(X);
    N_VDestroy(Xsub[0]);
    N_VDestroy(Xsub[1]);
    printf("FAIL: Unable to create a new vector, Proc %d\n\n", myid);
    Test_AbortMPI(comm, 1);
  }

  Z = N_VClone(X);
  if (Z == NULL)
  {
    N_VDestroy(W);
    N_VDestroy(X);
    N_VDestroy(Y);
    N_VDestroy(Xsub[0]);
    N_VDestroy(Xsub[1]);
    printf("FAIL: Unable to create a new vector, Proc %d\n\n", myid);
    Test_AbortMPI(comm, 1);
  }

  /* Standard vector operation tests */
  if (myid == 0) { printf("\nTesting standard vector operations:\n\n"); }

#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  fails += Test_RealSlotOnlyChild(comm, myid, nprocs, SUNFALSE);
  fails += Test_RealSlotOnlyChild(comm, myid, nprocs, SUNTRUE);
  fails += Test_ScalarLocalOnlyChild(comm, myid);
#endif
  fails += Test_N_VConst(X, local_length, myid);
  fails += Test_N_VLinearSum(X, Y, Z, local_length, myid);
  fails += Test_N_VProd(X, Y, Z, local_length, myid);
  fails += Test_N_VDiv(X, Y, Z, local_length, myid);
  fails += Test_N_VScale(X, Z, local_length, myid);
  fails += Test_N_VAbs(X, Z, local_length, myid);
  fails += Test_N_VInv(X, Z, local_length, myid);
  fails += Test_N_VAddConst(X, Z, local_length, myid);
  fails += Test_N_VDotProdReal(X, Y, local_length, myid);
  fails += Test_N_VDotProd(X, Y, local_length, myid);
  fails += Test_N_VMaxNorm(X, local_length, myid);
  fails += Test_N_VWrmsNorm(X, Y, local_length, myid);
  fails += Test_N_VWrmsNormMask(X, Y, Z, local_length, myid);
  fails += Test_N_VMin(X, local_length, myid);
  fails += Test_N_VWL2Norm(X, Y, local_length, myid);
  fails += Test_N_VL1Norm(X, local_length, myid);
  fails += Test_N_VCompare(X, Z, local_length, myid);
  fails += Test_N_VInvTest(X, Z, local_length, myid);
  fails += Test_N_VConstrMask(X, Y, Z, local_length, myid);
  fails += Test_N_VMinQuotient(X, Y, local_length, myid);

  /* Fused and vector array operations tests (disabled) */
  if (myid == 0)
  {
    printf("\nTesting fused and vector array operations (disabled):\n\n");
  }

  /* create vector and disable all fused and vector array operations */
  U      = N_VClone(X);
  retval = N_VEnableFusedOps_MPIManyVector(U, SUNFALSE);
  if (U == NULL || retval != 0)
  {
    N_VDestroy(W);
    N_VDestroy(X);
    N_VDestroy(Y);
    N_VDestroy(Z);
    N_VDestroy(Xsub[0]);
    N_VDestroy(Xsub[1]);
    printf("FAIL: Unable to create a new vector, Proc %d\n\n", myid);
    Test_AbortMPI(comm, 1);
  }

  /* fused operations */
  fails += Test_N_VLinearCombination(U, local_length, myid);
  fails += Test_N_VScaleAddMulti(U, local_length, myid);
  fails += Test_N_VDotProdMulti(U, local_length, myid);

  /* vector array operations */
  fails += Test_N_VLinearSumVectorArray(U, local_length, myid);
  fails += Test_N_VScaleVectorArray(U, local_length, myid);
  fails += Test_N_VConstVectorArray(U, local_length, myid);
  fails += Test_N_VWrmsNormVectorArray(U, local_length, myid);
  fails += Test_N_VWrmsNormMaskVectorArray(U, local_length, myid);
  fails += Test_N_VScaleAddMultiVectorArray(U, local_length, myid);
  fails += Test_N_VLinearCombinationVectorArray(U, local_length, myid);

  /* Fused and vector array operations tests (enabled) */
  if (myid == 0)
  {
    printf("\nTesting fused and vector array operations (enabled):\n\n");
  }

  /* create vector and enable all fused and vector array operations */
  V      = N_VClone(X);
  retval = N_VEnableFusedOps_MPIManyVector(V, SUNTRUE);
  if (V == NULL || retval != 0)
  {
    N_VDestroy(W);
    N_VDestroy(X);
    N_VDestroy(Y);
    N_VDestroy(Z);
    N_VDestroy(U);
    N_VDestroy(Xsub[0]);
    N_VDestroy(Xsub[1]);
    printf("FAIL: Unable to create a new vector, Proc %d\n\n", myid);
    Test_AbortMPI(comm, 1);
  }

  /* fused operations */
  fails += Test_N_VLinearCombination(V, local_length, myid);
  fails += Test_N_VScaleAddMulti(V, local_length, myid);
  fails += Test_N_VDotProdMulti(V, local_length, myid);

  /* vector array operations */
  fails += Test_N_VLinearSumVectorArray(V, local_length, myid);
  fails += Test_N_VScaleVectorArray(V, local_length, myid);
  fails += Test_N_VConstVectorArray(V, local_length, myid);
  fails += Test_N_VWrmsNormVectorArray(V, local_length, myid);
  fails += Test_N_VWrmsNormMaskVectorArray(V, local_length, myid);
  fails += Test_N_VScaleAddMultiVectorArray(V, local_length, myid);
  fails += Test_N_VLinearCombinationVectorArray(V, local_length, myid);

  /* local reduction operations */
  if (myid == 0) { printf("\nTesting local reduction operations:\n\n"); }

  fails += Test_N_VDotProdLocalReal(X, Y, local_length, myid);
  fails += Test_N_VDotProdLocal(X, Y, local_length, myid);
  fails += Test_N_VMaxNormLocal(X, local_length, myid);
  fails += Test_N_VMinLocal(X, local_length, myid);
  fails += Test_N_VL1NormLocal(X, local_length, myid);
  fails += Test_N_VWSqrSumLocal(X, Y, local_length, myid);
  fails += Test_N_VWSqrSumMaskLocal(X, Y, Z, local_length, myid);
  fails += Test_N_VInvTestLocal(X, Z, local_length, myid);
  fails += Test_N_VConstrMaskLocal(X, Y, Z, local_length, myid);
  fails += Test_N_VMinQuotientLocal(X, Y, local_length, myid);

  /* local fused reduction operations */
  if (myid == 0) { printf("\nTesting local fused reduction operations:\n\n"); }
  fails += Test_N_VDotProdMultiLocal(V, local_length, myid);
  fails += Test_N_VDotProdMultiAllReduce(V, local_length, myid);

  /* XBraid interface operations */
  if (myid == 0) { printf("\nTesting XBraid interface operations:\n\n"); }

  fails += Test_N_VBufSize(X, local_length, myid);
  fails += Test_N_VBufPack(X, local_length, myid);
  fails += Test_N_VBufUnpack(X, local_length, myid);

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
  if (fails)
  {
    printf("FAIL: NVector module failed %i tests, Proc %d \n\n", fails, myid);
  }
  else
  {
    if (myid == 0) { printf("SUCCESS: NVector module passed all tests \n\n"); }
  }

  /* check if any other process failed */
  (void)MPI_Allreduce(&fails, &globfails, 1, MPI_INT, MPI_MAX, comm);

  Test_Finalize();
  MPI_Finalize();
  return (globfails);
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

  Xsub[0] = N_VGetSubvector_MPIManyVector(X, 0);
  Xsub[1] = N_VGetSubvector_MPIManyVector(X, 1);
  x0len   = N_VGetLength(Xsub[0]);
  x1len   = N_VGetLocalLength(Xsub[1]);
  x0      = N_VGetSubvectorArrayPointer_MPIManyVector(X, 0);
  x1      = N_VGetSubvectorArrayPointer_MPIManyVector(X, 1);

  /* ensure that local_length = x0len + x1len */
  if (local_length != x0len + x1len) { return (1); }

  /* check vector data */
  for (i = 0; i < x0len; i++) { failure += SUNCompare(x0[i], ans); }
  for (i = 0; i < x1len; i++) { failure += SUNCompare(x1[i], ans); }

  return (failure > 0) ? (1) : (0);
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

  Xsub[0] = N_VGetSubvector_MPIManyVector(X, 0);
  Xsub[1] = N_VGetSubvector_MPIManyVector(X, 1);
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

  Xsub[0] = N_VGetSubvector_MPIManyVector(X, 0);
  Xsub[1] = N_VGetSubvector_MPIManyVector(X, 1);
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

  Xsub[0] = N_VGetSubvector_MPIManyVector(X, 0);
  Xsub[1] = N_VGetSubvector_MPIManyVector(X, 1);
  x0len   = N_VGetLength(Xsub[0]);

  /* get i-th element of data array (from appropriate subvector) */
  if (i < x0len) { return N_VGetArrayPointer(Xsub[0])[i]; }
  else { return N_VGetArrayPointer(Xsub[1])[i - x0len]; }
}

double max_time(N_Vector X, double time)
{
  double maxt;
  MPI_Comm comm;

  /* get max time across all MPI ranks */
  comm = N_VGetCommunicator(X);
  (void)MPI_Reduce(&time, &maxt, 1, MPI_DOUBLE, MPI_MAX, 0, comm);
  return (maxt);
}

void sync_device(N_Vector x)
{
  /* not running on GPU, just return */
  return;
}
