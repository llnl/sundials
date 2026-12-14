/* -----------------------------------------------------------------
 * SUNDIALS Copyright Start
 * Copyright (c) 2026, Lawrence Livermore National Security,
 * University of Maryland Baltimore County, and the SUNDIALS contributors.
 * All rights reserved.
 *
 * See the top-level LICENSE and NOTICE files for details.
 *
 * SPDX-License-Identifier: BSD-3-Clause
 * SUNDIALS Copyright End
 * -----------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>

#include <nvector/nvector_serial.h>

#if defined(TEST_ARKODE)
#include <arkode/arkode_arkstep.h>
#include <arkode/arkode_erkstep.h>
#elif defined(TEST_CVODE)
#include <cvode/cvode.h>
#elif defined(TEST_CVODES)
#include <cvodes/cvodes.h>
#elif defined(TEST_IDA)
#include <ida/ida.h>
#elif defined(TEST_IDAS)
#include <idas/idas.h>
#elif defined(TEST_KINSOL)
#include <kinsol/kinsol.h>
#else
#define TEST_CORE
#include <sunlinsol/sunlinsol_dense.h>
#include <sunlinsol/sunlinsol_pcg.h>
#include <sunlinsol/sunlinsol_spbcgs.h>
#include <sunlinsol/sunlinsol_spfgmr.h>
#include <sunlinsol/sunlinsol_spgmr.h>
#include <sunlinsol/sunlinsol_sptfqmr.h>
#include <sunmatrix/sunmatrix_dense.h>
#include <sunnonlinsol/sunnonlinsol_auto.h>
#include <sunnonlinsol/sunnonlinsol_fixedpoint.h>
#include <sunnonlinsol/sunnonlinsol_newton.h>

#include "sundials_iterative_impl.h"
#endif

#define CHECK_MSG(condition, message)                              \
  do {                                                             \
    if (!(condition))                                              \
    {                                                              \
      fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, message); \
      exit(EXIT_FAILURE);                                          \
    }                                                              \
  }                                                                \
  while (0)
#define CHECK(condition) CHECK_MSG(condition, #condition)

static SUNPrecision precision;

static void unexpected_use(const char* operation)
{
  fprintf(stderr, "Unexpected use of the template: %s\n", operation);
  exit(EXIT_FAILURE);
}

static SUNPrecision vector_precision(N_Vector v)
{
  (void)v;
  return precision;
}

static N_Vector_ID vector_id(N_Vector v)
{
  (void)v;
  return SUNDIALS_NVEC_CUSTOM;
}

#if defined(TEST_CORE) && defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
static N_Vector clone_template(N_Vector v)
{
  N_Vector clone = N_VNewEmpty_Serial(N_VGetLength(v), v->sunctx);
  CHECK(clone);
  CHECK(N_VCopyOps(v, clone) == SUN_SUCCESS);
  return clone;
}
#else
static N_Vector clone_template(N_Vector v)
{
  (void)v;
  unexpected_use("clone");
  return NULL;
}
#endif

static void reject_scale(sunscalartype c, N_Vector x, N_Vector z)
{
  (void)c;
  (void)x;
  (void)z;
  unexpected_use("scale");
}

#if defined(TEST_CORE) && defined(SUNDIALS_SCALAR_TYPE_REAL)
static SUNErrCode reject_dot(N_Vector x, N_Vector y, sunscalartype* result)
{
  (void)x;
  (void)y;
  (void)result;
  unexpected_use("dot product");
  return SUN_ERR_NOT_IMPLEMENTED;
}
#endif

#if !defined(TEST_CORE)
#if defined(TEST_ARKODE) || defined(TEST_CVODE) || defined(TEST_CVODES)
static int rhs(sunrealtype t, N_Vector y, N_Vector yd, void* user_data)
{
  (void)t;
  (void)y;
  (void)yd;
  (void)user_data;
  unexpected_use("right-hand side");
  return -1;
}
#elif defined(TEST_IDA) || defined(TEST_IDAS)
static int residual(sunrealtype t, N_Vector y, N_Vector yp, N_Vector r,
                    void* user_data)
{
  (void)t;
  (void)y;
  (void)yp;
  (void)r;
  (void)user_data;
  unexpected_use("residual");
  return -1;
}
#else
static int system_fn(N_Vector y, N_Vector f, void* user_data)
{
  (void)y;
  (void)f;
  (void)user_data;
  unexpected_use("system function");
  return -1;
}
#endif

static void test_package(SUNContext ctx, N_Vector working, N_Vector tagged)
{
#if defined(TEST_ARKODE)
  CHECK(ERKStepCreate(rhs, 0, tagged, ctx) == NULL);
  void* mem = ERKStepCreate(rhs, 0, working, ctx);
  CHECK(mem);
  CHECK(ERKStepReInit(mem, rhs, 0, tagged) == ARK_ILL_INPUT);
  ARKodeFree(&mem);
  CHECK(ARKStepCreate(rhs, NULL, 0, tagged, ctx) == NULL);
  mem = ARKStepCreate(rhs, NULL, 0, working, ctx);
  CHECK(mem);
  CHECK(ARKStepReInit(mem, rhs, NULL, 0, tagged) == ARK_ILL_INPUT);
  ARKodeFree(&mem);
#elif defined(TEST_CVODE) || defined(TEST_CVODES)
  void* mem = CVodeCreate(CV_ADAMS, ctx);
  CHECK(mem);
  CHECK(CVodeInit(mem, rhs, 0, tagged) == CV_ILL_INPUT);
  CHECK(CVodeInit(mem, rhs, 0, working) == CV_SUCCESS);
  CVodeFree(&mem);
#elif defined(TEST_IDA) || defined(TEST_IDAS)
  void* mem = IDACreate(ctx);
  CHECK(mem);
  N_Vector (*clone)(N_Vector) = working->ops->nvclone;
  working->ops->nvclone       = clone_template;
  CHECK(IDAInit(mem, residual, 0, tagged, working) == IDA_ILL_INPUT);
  CHECK(IDAInit(mem, residual, 0, working, tagged) == IDA_ILL_INPUT);
  working->ops->nvclone = clone;
  CHECK(IDAInit(mem, residual, 0, working, working) == IDA_SUCCESS);
  IDAFree(&mem);
#else
  void* mem = KINCreate(ctx);
  CHECK(mem);
  CHECK(KINInit(mem, system_fn, tagged) == KIN_ILL_INPUT);
  CHECK(KINInit(mem, system_fn, working) == KIN_SUCCESS);
  KINFree(&mem);
#endif
}
#else
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
static SUNPrecision matrix_precision(SUNMatrix A)
{
  (void)A;
  return SUN_PRECISION_COMPLEX_DOUBLE;
}

static void test_dense(SUNContext ctx, N_Vector working, N_Vector tagged_vector)
{
  SUNMatrix A      = SUNDenseMatrix(2, 2, ctx);
  SUNMatrix tagged = SUNMatNewEmpty(ctx);
  CHECK(A && tagged);
  /* Borrow valid dense backing so removing the guard cannot cause an invalid
     cast or a null dereference in the direct solver. */
  CHECK(SUNMatCopyOps(A, tagged) == SUN_SUCCESS);
  tagged->content           = A->content;
  tagged->ops->getprecision = matrix_precision;

  CHECK(SUNLinSol_Dense(working, tagged, ctx) == NULL);
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(SUNLinSol_Dense(tagged_vector, A, ctx) == NULL);
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
  SUNLinearSolver solver = SUNLinSol_Dense(working, A, ctx);
  CHECK(solver);
  SM_ELEMENT_D(A, 0, 0) = 2;
  SM_ELEMENT_D(A, 1, 0) = 1;
  SM_ELEMENT_D(A, 1, 1) = 2;
  CHECK(SUNLinSolSetup(solver, tagged) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(SM_ELEMENT_D(A, 1, 0) == 1);
  CHECK(SUNLinSolFree(solver) == SUN_SUCCESS);
  SUNMatFreeEmpty(tagged);
  SUNMatDestroy(A);
}

static void test_qr(N_Vector working, N_Vector tagged)
{
  N_Vector v[] = {working, tagged};
  N_Vector vtemp[2];
  sunscalartype hcol[]     = {13};
  sunscalartype* h[]       = {hcol};
  sunscalartype scratch[4] = {0};
  sunrealtype norm         = 17;
  CHECK(SUNModifiedGS(v, h, 1, 1, &norm) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(SUNClassicalGS(v, h, 1, 1, &norm, scratch, vtemp) ==
        SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(norm == 17 && hcol[0] == 13);

  const SUNQRAddFn add[] = {SUNQRAdd_MGS,  SUNQRAdd_ICWY,  SUNQRAdd_ICWY_SB,
                            SUNQRAdd_CGS2, SUNQRAdd_DCGS2, SUNQRAdd_DCGS2_SB};
  /* QRAdd must check its operands before writing to its work vectors. */
  working->ops->nvscale       = reject_scale;
  struct SUNQRData_ workspace = {working, working, scratch};
  for (size_t i = 0; i < sizeof(add) / sizeof(add[0]); ++i)
  {
    sunscalartype R[] = {1, 2, 3, 4};
    v[1]              = working;
    CHECK(add[i](v, R, tagged, 1, 2, &workspace) == SUN_ERR_ARG_INCOMPATIBLE);
    v[1] = tagged;
    CHECK(add[i](v, R, working, 1, 2, &workspace) == SUN_ERR_ARG_INCOMPATIBLE);
    CHECK(R[0] == 1 && R[1] == 2 && R[2] == 3 && R[3] == 4);
  }
}
#endif

static void test_solvers(SUNContext ctx, N_Vector tagged)
{
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
#define CHECK_SOLVER(create, free_solver)      \
  do {                                         \
    void* solver = (create);                   \
    CHECK_MSG(solver != NULL, #create);        \
    CHECK(free_solver(solver) == SUN_SUCCESS); \
  }                                            \
  while (0)
#else
#define CHECK_SOLVER(create, free_solver)                               \
  do {                                                                  \
    CHECK((create) == NULL);                                            \
    CHECK_MSG(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE, \
              #create " must set SUN_ERR_ARG_INCOMPATIBLE");            \
  }                                                                     \
  while (0)
#endif
  CHECK_SOLVER(SUNLinSol_PCG(tagged, SUN_PREC_NONE, 2, ctx), SUNLinSolFree);
  CHECK_SOLVER(SUNLinSol_SPBCGS(tagged, SUN_PREC_NONE, 2, ctx), SUNLinSolFree);
  CHECK_SOLVER(SUNLinSol_SPFGMR(tagged, SUN_PREC_NONE, 2, ctx), SUNLinSolFree);
  CHECK_SOLVER(SUNLinSol_SPGMR(tagged, SUN_PREC_NONE, 2, ctx), SUNLinSolFree);
  CHECK_SOLVER(SUNLinSol_SPTFQMR(tagged, SUN_PREC_NONE, 2, ctx), SUNLinSolFree);
  CHECK_SOLVER(SUNNonlinSol_Newton(tagged, ctx), SUNNonlinSolFree);
  CHECK_SOLVER(SUNNonlinSol_FixedPoint(tagged, 1, ctx), SUNNonlinSolFree);
  CHECK_SOLVER(SUNNonlinSol_Auto(tagged, 1, SUNNONLINSOL_AUTO_NEWTON, ctx),
               SUNNonlinSolFree);
#undef CHECK_SOLVER
}
#endif

int main(void)
{
  SUNContext ctx = NULL;
  CHECK(SUNContext_Create(SUN_COMM_NULL, &ctx) == SUN_SUCCESS);
  CHECK(SUNContext_ClearErrHandlers(ctx) == SUN_SUCCESS);

  sunscalartype data[] = {1, 0};
  N_Vector working     = N_VMake_Serial(2, data, ctx);
  N_Vector tagged      = N_VNewEmpty_Serial(2, ctx);
  CHECK(working && tagged);
  precision = SUN_PRECISION_DOUBLE;
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  precision = SUN_PRECISION_COMPLEX_DOUBLE;
#endif
  /* The mock has valid shape and ops but no numeric storage. */
  tagged->ops->nvgetprecision = vector_precision;
  tagged->ops->nvgetvectorid  = vector_id;
  tagged->ops->nvclone        = clone_template;
  tagged->ops->nvcloneempty   = clone_template;
  tagged->ops->nvscale        = reject_scale;

#if defined(TEST_CORE)
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  tagged->ops->nvdotprod = reject_dot;
#endif
  /* Only construct and free solvers with the template. */
  test_solvers(ctx, tagged);
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  test_dense(ctx, working, tagged);
  test_qr(working, tagged);
#endif
#else
  test_package(ctx, working, tagged);
  /* A different width in the working domain must also be rejected. */
  precision = SUN_PRECISION_WORKING == SUN_PRECISION_SINGLE
                ? SUN_PRECISION_DOUBLE
                : SUN_PRECISION_SINGLE;
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
  precision = SUN_PRECISION_WORKING == SUN_PRECISION_COMPLEX_SINGLE
                ? SUN_PRECISION_COMPLEX_DOUBLE
                : SUN_PRECISION_COMPLEX_SINGLE;
#endif
  test_package(ctx, working, tagged);
#endif

  N_VDestroy(tagged);
  N_VDestroy(working);
  CHECK(SUNContext_Free(&ctx) == SUN_SUCCESS);
  return EXIT_SUCCESS;
}
