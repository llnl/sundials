/* -----------------------------------------------------------------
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
 * -----------------------------------------------------------------*/

/* Private implementation included by nvector_manyvector.c in both builds. */
#ifndef SUNDIALS_NVECTOR_MANYVECTOR_COMPLEX_COEFFICIENTS_H
#define SUNDIALS_NVECTOR_MANYVECTOR_COMPLEX_COEFFICIENTS_H

#include <nvector/nvector_manyvector.h>
#if SUNDIALS_MPI_ENABLED
#include <nvector/nvector_mpimanyvector.h>
#endif

typedef struct
{
  sunindextype count;
  N_Vector* children;
} MVComplexChildren;

static SUNErrCode MVComplexGetChildren(N_Vector v, N_Vector_ID id,
                                       MVComplexChildren* shape)
{
  *shape = (MVComplexChildren){0, NULL};
  if (id == SUNDIALS_NVEC_MANYVECTOR)
  {
    N_VectorContent_ManyVector content = v->content;
    if (!content) { return SUN_ERR_ARG_CORRUPT; }
    *shape = (MVComplexChildren){content->num_subvectors, content->subvec_array};
  }
#if SUNDIALS_MPI_ENABLED
  else if (id == SUNDIALS_NVEC_MPIMANYVECTOR || id == SUNDIALS_NVEC_MPIPLUSX)
  {
    N_VectorContent_MPIManyVector content = v->content;
    if (!content) { return SUN_ERR_ARG_CORRUPT; }
    *shape = (MVComplexChildren){content->num_subvectors, content->subvec_array};
    if (id == SUNDIALS_NVEC_MPIPLUSX && shape->count != 1)
    {
      return SUN_ERR_ARG_INCOMPATIBLE;
    }
  }
#endif
  if (shape->count < 0 ||
      (uintmax_t)shape->count > SIZE_MAX / sizeof(*shape->children))
  {
    return SUN_ERR_ARG_OUTOFRANGE;
  }
  return shape->count && !shape->children ? SUN_ERR_ARG_CORRUPT : SUN_SUCCESS;
}

/* Check the local tree before forwarding, with an optional format check at
   each leaf. */
static SUNErrCode MVCheckPair(N_Vector ref, N_Vector v,
                              SUNErrCode (*check_leaf)(N_Vector, N_Vector))
{
  if (!ref || !v || !ref->ops || !v->ops || !ref->sunctx || !v->sunctx)
  {
    return SUN_ERR_ARG_CORRUPT;
  }
  if (!ref->ops->nvgetvectorid || !v->ops->nvgetvectorid)
  {
    return SUN_ERR_ARG_INCOMPATIBLE;
  }
  N_Vector_ID id = N_VGetVectorID(ref);
  if (id != N_VGetVectorID(v)) { return SUN_ERR_ARG_INCOMPATIBLE; }

  MVComplexChildren a, b;
  SUNErrCode err = MVComplexGetChildren(ref, id, &a);
  if (err == SUN_SUCCESS) { err = MVComplexGetChildren(v, id, &b); }
  if (err != SUN_SUCCESS) { return err; }
  if (a.count != b.count) { return SUN_ERR_ARG_INCOMPATIBLE; }
  if (!ref->ops->nvgetlength || !v->ops->nvgetlength)
  {
    return SUN_ERR_NOT_IMPLEMENTED;
  }
  sunindextype global = N_VGetLength(ref);
  if (global < 0 || global != N_VGetLength(v))
  {
    return SUN_ERR_ARG_INCOMPATIBLE;
  }

  if (id == SUNDIALS_NVEC_MANYVECTOR || id == SUNDIALS_NVEC_MPIMANYVECTOR ||
      id == SUNDIALS_NVEC_MPIPLUSX)
  {
    for (sunindextype i = 0; i < a.count; i++)
    {
      err = MVCheckPair(a.children[i], b.children[i], check_leaf);
      if (err != SUN_SUCCESS) { return err; }
    }
    return SUN_SUCCESS;
  }

  /* As for N_VGetSubvectorLocalLength, a non-distributed child can fall
     back to its global length. Do not use a composite's aggregate getter
     before checking its individual children. */
  if ((!ref->ops->nvgetlocallength && N_VGetCommunicator(ref) != SUN_COMM_NULL) ||
      (!v->ops->nvgetlocallength && N_VGetCommunicator(v) != SUN_COMM_NULL))
  {
    return SUN_ERR_NOT_IMPLEMENTED;
  }
  sunindextype local = ref->ops->nvgetlocallength ? N_VGetLocalLength(ref)
                                                  : global;
  sunindextype other = v->ops->nvgetlocallength ? N_VGetLocalLength(v) : global;
  if (local < 0 || local != other) { return SUN_ERR_ARG_INCOMPATIBLE; }
  return check_leaf ? check_leaf(ref, v) : SUN_SUCCESS;
}

static SUNErrCode MVComplexCheckShape(N_Vector ref, N_Vector v)
{
  return MVCheckPair(ref, v, NULL);
}

static SUNErrCode MVComplexCheckArray(N_Vector ref, int nvec, N_Vector* X)
{
  if (!X) { return SUN_ERR_ARG_CORRUPT; }
  for (int j = 0; j < nvec; j++)
  {
    SUNErrCode err = MVComplexCheckShape(ref, X[j]);
    if (err != SUN_SUCCESS) { return err; }
  }
  return SUN_SUCCESS;
}

/* Defined in nvector_manyvector.c: can a leaf dest hold values from source? */
static SUNErrCode ManyVectorCheckWritable(N_Vector dest, N_Vector source);

/* Output preflight: check that every output leaf can hold the result before
   the first child is written, so an error cannot leave outputs half-written.
   Shape checks alone are not enough (a real leaf cannot take complex data).
   Do not use this for inputs that are only read, such as dot operands. */
static SUNErrCode MVCheckWritable(N_Vector z, N_Vector x)
{
  return MVCheckPair(z, x, ManyVectorCheckWritable);
}

/* Pairs Z[j] with X[j]; a NULL Z (one output) pairs z with every X[j]. */
static SUNErrCode MVCheckWritableArray(int nvec, N_Vector z, N_Vector* Z,
                                       N_Vector* X)
{
  if (!X || (!z && !Z)) { return SUN_ERR_ARG_CORRUPT; }
  for (int j = 0; j < nvec; j++)
  {
    SUNErrCode err = MVCheckWritable(Z ? Z[j] : z, X[j]);
    if (err != SUN_SUCCESS) { return err; }
  }
  return SUN_SUCCESS;
}

static sunbooleantype MVIsComposite(N_Vector v)
{
  if (!v->ops->nvgetvectorid) { return SUNFALSE; }
  N_Vector_ID id = N_VGetVectorID(v);
  return id == SUNDIALS_NVEC_MANYVECTOR || id == SUNDIALS_NVEC_MPIMANYVECTOR ||
         id == SUNDIALS_NVEC_MPIPLUSX;
}

/* Leaf-only output preflight for the real-coefficient fused ops: recurse
   through matching composites and check only that each output leaf can hold
   the source leaf's data. Unlike MVCheckWritable, it does not check lengths
   or require length getters, so leaves such as PETSc, hypre or Trilinos
   vectors (a communicator but no nvgetlocallength) are accepted. */
static SUNErrCode MVCheckWritableLeaves(N_Vector z, N_Vector x)
{
  if (!z || !x || !z->ops || !x->ops || !z->sunctx || !x->sunctx)
  {
    return SUN_ERR_ARG_CORRUPT;
  }
  sunbooleantype z_composite = MVIsComposite(z);
  if (z_composite != MVIsComposite(x)) { return SUN_ERR_ARG_INCOMPATIBLE; }
  if (!z_composite) { return ManyVectorCheckWritable(z, x); }

  N_Vector_ID id = N_VGetVectorID(z);
  if (id != N_VGetVectorID(x)) { return SUN_ERR_ARG_INCOMPATIBLE; }
  MVComplexChildren a, b;
  SUNErrCode err = MVComplexGetChildren(z, id, &a);
  if (err == SUN_SUCCESS) { err = MVComplexGetChildren(x, id, &b); }
  if (err != SUN_SUCCESS) { return err; }
  if (a.count != b.count) { return SUN_ERR_ARG_INCOMPATIBLE; }
  for (sunindextype i = 0; i < a.count; i++)
  {
    err = MVCheckWritableLeaves(a.children[i], b.children[i]);
    if (err != SUN_SUCCESS) { return err; }
  }
  return SUN_SUCCESS;
}

/* MVCheckWritableLeaves for arrays, pairing as in MVCheckWritableArray. */
static SUNErrCode MVCheckWritableLeavesArray(int nvec, N_Vector z, N_Vector* Z,
                                             N_Vector* X)
{
  if (!X || (!z && !Z)) { return SUN_ERR_ARG_CORRUPT; }
  for (int j = 0; j < nvec; j++)
  {
    SUNErrCode err = MVCheckWritableLeaves(Z ? Z[j] : z, X[j]);
    if (err != SUN_SUCCESS) { return err; }
  }
  return SUN_SUCCESS;
}

static SUNErrCode MVComplexCheckCount(int count, size_t element_size)
{
  return count < 0 || (uintmax_t)count > SIZE_MAX / element_size
           ? SUN_ERR_ARG_OUTOFRANGE
           : SUN_SUCCESS;
}

static SUNErrCode MVComplexCheckWorkspace(int nvec, size_t nrows)
{
  return nrows > SIZE_MAX / sizeof(N_Vector) / (size_t)nvec ||
             nrows > SIZE_MAX / sizeof(N_Vector*)
           ? SUN_ERR_ARG_OUTOFRANGE
           : SUN_SUCCESS;
}

/* Allocate private storage for the projected vector pointers. For a 2-D
   operand, rows are separate from the data so either allocation can be freed
   even if the child changes entries in the pointer arrays. */
static SUNErrCode MVComplexAlloc(int nvec, size_t nrows, N_Vector** data,
                                 N_Vector*** rows)
{
  SUNErrCode err = MVComplexCheckWorkspace(nvec, nrows);
  if (err != SUN_SUCCESS) { return err; }
  *data = malloc(nrows * (size_t)nvec * sizeof(**data));
  if (!*data) { return SUN_ERR_MALLOC_FAIL; }
  if (rows)
  {
    *rows = malloc(nrows * sizeof(**rows));
    if (!*rows)
    {
      free(*data);
      return SUN_ERR_MALLOC_FAIL;
    }
  }
  return SUN_SUCCESS;
}

static void MVComplexProject(int nvec, N_Vector* X, sunindextype i, N_Vector* sub)
{
  for (int j = 0; j < nvec; j++) { sub[j] = MANYVECTOR_SUBVEC(X[j], i); }
}

static void MVComplexProjectRows(int nvec, int nsum, N_Vector** X,
                                 sunindextype i, N_Vector* data, N_Vector** rows)
{
  for (int j = 0; j < nsum; j++)
  {
    rows[j] = data + (size_t)j * nvec;
    MVComplexProject(nvec, X[j], i, rows[j]);
  }
}

static SUNErrCode MVComplexLinearSum(SUNComplexCoefficient a, N_Vector x,
                                     SUNComplexCoefficient b, N_Vector y,
                                     N_Vector z)
{
  SUNErrCode err = MVComplexCheckArray(z, 2, (N_Vector[]){x, y});
  if (err == SUN_SUCCESS) { err = MVCheckWritable(z, x); }
  if (err == SUN_SUCCESS) { err = MVCheckWritable(z, y); }
  if (err != SUN_SUCCESS) { return err; }
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(z); i++)
  {
    err = N_VLinearSumComplex(a, MANYVECTOR_SUBVEC(x, i), b,
                              MANYVECTOR_SUBVEC(y, i), MANYVECTOR_SUBVEC(z, i));
    if (err != SUN_SUCCESS) { return err; }
  }
  return SUN_SUCCESS;
}

static SUNErrCode MVComplexScale(SUNComplexCoefficient c, N_Vector x, N_Vector z)
{
  SUNErrCode err = MVCheckWritable(z, x);
  if (err != SUN_SUCCESS) { return err; }
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(z); i++)
  {
    err = N_VScaleComplex(c, MANYVECTOR_SUBVEC(x, i), MANYVECTOR_SUBVEC(z, i));
    if (err != SUN_SUCCESS) { return err; }
  }
  return SUN_SUCCESS;
}

static SUNErrCode MVComplexConst(SUNComplexCoefficient c, N_Vector z)
{
  SUNErrCode err = MVComplexCheckShape(z, z);
  if (err != SUN_SUCCESS) { return err; }
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(z); i++)
  {
    err = N_VConstComplex(c, MANYVECTOR_SUBVEC(z, i));
    if (err != SUN_SUCCESS) { return err; }
  }
  return SUN_SUCCESS;
}

static SUNErrCode MVComplexAddConst(N_Vector x, SUNComplexCoefficient b,
                                    N_Vector z)
{
  SUNErrCode err = MVCheckWritable(z, x);
  if (err != SUN_SUCCESS) { return err; }
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(z); i++)
  {
    err = N_VAddConstComplex(MANYVECTOR_SUBVEC(x, i), b, MANYVECTOR_SUBVEC(z, i));
    if (err != SUN_SUCCESS) { return err; }
  }
  return SUN_SUCCESS;
}

static SUNErrCode MVComplexLinearCombination(int nvec, suncomplextype* c,
                                             N_Vector* X, N_Vector z)
{
  SUNErrCode err = MVComplexCheckCount(nvec, sizeof(*c));
  if (err != SUN_SUCCESS || !nvec) { return SUN_ERR_ARG_OUTOFRANGE; }
  if (!c) { return SUN_ERR_ARG_CORRUPT; }
  err = MVComplexCheckCount(nvec, sizeof(*X));
  if (err == SUN_SUCCESS) { err = MVComplexCheckArray(z, nvec, X); }
  if (err == SUN_SUCCESS) { err = MVCheckWritableArray(nvec, z, NULL, X); }
  if (err != SUN_SUCCESS || !MANYVECTOR_NUM_SUBVECS(z)) { return err; }

  N_Vector* sub;
  err = MVComplexAlloc(nvec, 1, &sub, NULL);
  if (err != SUN_SUCCESS) { return err; }
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(z) && err == SUN_SUCCESS;
       i++)
  {
    MVComplexProject(nvec, X, i, sub);
    err = N_VLinearCombinationComplex(nvec, c, sub, MANYVECTOR_SUBVEC(z, i));
  }
  free(sub);
  return err;
}

static SUNErrCode MVComplexScaleAddMulti(int nvec, suncomplextype* a,
                                         N_Vector x, N_Vector* Y, N_Vector* Z)
{
  SUNErrCode err = MVComplexCheckCount(nvec, sizeof(*a));
  if (err != SUN_SUCCESS || !nvec) { return err; }
  if (!a) { return SUN_ERR_ARG_CORRUPT; }
  err = MVComplexCheckCount(nvec, sizeof(*Z));
  if (err == SUN_SUCCESS) { err = MVComplexCheckArray(x, nvec, Y); }
  if (err == SUN_SUCCESS && Y != Z) { err = MVComplexCheckArray(x, nvec, Z); }
  for (int j = 0; j < nvec && err == SUN_SUCCESS; j++)
  {
    err = MVCheckWritable(Z[j], x);
    if (err == SUN_SUCCESS) { err = MVCheckWritable(Z[j], Y[j]); }
  }
  if (err != SUN_SUCCESS || !MANYVECTOR_NUM_SUBVECS(x)) { return err; }

  N_Vector* sub;
  err = MVComplexAlloc(nvec, Y == Z ? 1 : 2, &sub, NULL);
  if (err != SUN_SUCCESS) { return err; }
  N_Vector* Zsub = Y == Z ? sub : sub + nvec;
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(x) && err == SUN_SUCCESS;
       i++)
  {
    MVComplexProject(nvec, Y, i, sub);
    if (Y != Z) { MVComplexProject(nvec, Z, i, Zsub); }
    err = N_VScaleAddMultiComplex(nvec, a, MANYVECTOR_SUBVEC(x, i), sub, Zsub);
  }
  free(sub);
  return err;
}

static SUNErrCode MVComplexLinearSumVectorArray(int nvec, SUNComplexCoefficient a,
                                                N_Vector* X,
                                                SUNComplexCoefficient b,
                                                N_Vector* Y, N_Vector* Z)
{
  SUNErrCode err = MVComplexCheckCount(nvec, sizeof(*Z));
  if (err != SUN_SUCCESS || !nvec) { return err; }
  if (!Z) { return SUN_ERR_ARG_CORRUPT; }
  N_Vector z = Z[0];
  err        = MVComplexCheckArray(z, nvec, Z);
  if (err == SUN_SUCCESS && X != Z) { err = MVComplexCheckArray(z, nvec, X); }
  if (err == SUN_SUCCESS && Y != Z && Y != X)
  {
    err = MVComplexCheckArray(z, nvec, Y);
  }
  if (err == SUN_SUCCESS) { err = MVCheckWritableArray(nvec, NULL, Z, X); }
  if (err == SUN_SUCCESS) { err = MVCheckWritableArray(nvec, NULL, Z, Y); }
  if (err != SUN_SUCCESS || !MANYVECTOR_NUM_SUBVECS(z)) { return err; }

  size_t rows = 1 + (X != Z) + (Y != Z && Y != X);
  N_Vector* sub;
  err = MVComplexAlloc(nvec, rows, &sub, NULL);
  if (err != SUN_SUCCESS) { return err; }
  N_Vector* Xsub = X == Z ? sub : sub + nvec;
  N_Vector* Ysub = Y == Z ? sub : Y == X ? Xsub : sub + (rows - 1) * nvec;
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(z) && err == SUN_SUCCESS;
       i++)
  {
    MVComplexProject(nvec, Z, i, sub);
    if (X != Z) { MVComplexProject(nvec, X, i, Xsub); }
    if (Y != Z && Y != X) { MVComplexProject(nvec, Y, i, Ysub); }
    err = N_VLinearSumVectorArrayComplex(nvec, a, Xsub, b, Ysub, sub);
  }
  free(sub);
  return err;
}

static SUNErrCode MVComplexScaleVectorArray(int nvec, suncomplextype* c,
                                            N_Vector* X, N_Vector* Z)
{
  SUNErrCode err = MVComplexCheckCount(nvec, sizeof(*c));
  if (err != SUN_SUCCESS || !nvec) { return err; }
  if (!c || !Z) { return SUN_ERR_ARG_CORRUPT; }
  err = MVComplexCheckCount(nvec, sizeof(*Z));
  if (err != SUN_SUCCESS) { return err; }
  N_Vector z = Z[0];
  err        = MVComplexCheckArray(z, nvec, Z);
  if (err == SUN_SUCCESS && X != Z) { err = MVComplexCheckArray(z, nvec, X); }
  if (err == SUN_SUCCESS) { err = MVCheckWritableArray(nvec, NULL, Z, X); }
  if (err != SUN_SUCCESS || !MANYVECTOR_NUM_SUBVECS(z)) { return err; }

  N_Vector* sub;
  err = MVComplexAlloc(nvec, X == Z ? 1 : 2, &sub, NULL);
  if (err != SUN_SUCCESS) { return err; }
  N_Vector* Xsub = X == Z ? sub : sub + nvec;
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(z) && err == SUN_SUCCESS;
       i++)
  {
    MVComplexProject(nvec, Z, i, sub);
    if (X != Z) { MVComplexProject(nvec, X, i, Xsub); }
    err = N_VScaleVectorArrayComplex(nvec, c, Xsub, sub);
  }
  free(sub);
  return err;
}

static SUNErrCode MVComplexConstVectorArray(int nvec, SUNComplexCoefficient c,
                                            N_Vector* Z)
{
  SUNErrCode err = MVComplexCheckCount(nvec, sizeof(*Z));
  if (err != SUN_SUCCESS || !nvec) { return err; }
  if (!Z) { return SUN_ERR_ARG_CORRUPT; }
  N_Vector z = Z[0];
  err        = MVComplexCheckArray(z, nvec, Z);
  if (err != SUN_SUCCESS || !MANYVECTOR_NUM_SUBVECS(z)) { return err; }

  N_Vector* sub;
  err = MVComplexAlloc(nvec, 1, &sub, NULL);
  if (err != SUN_SUCCESS) { return err; }
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(z) && err == SUN_SUCCESS;
       i++)
  {
    MVComplexProject(nvec, Z, i, sub);
    err = N_VConstVectorArrayComplex(nvec, c, sub);
  }
  free(sub);
  return err;
}

static SUNErrCode MVComplexScaleAddMultiVectorArray(int nvec, int nsum,
                                                    suncomplextype* a,
                                                    N_Vector* X, N_Vector** Y,
                                                    N_Vector** Z)
{
  SUNErrCode err = MVComplexCheckCount(nvec, sizeof(*X));
  if (err == SUN_SUCCESS) { err = MVComplexCheckCount(nsum, sizeof(*a)); }
  if (err == SUN_SUCCESS) { err = MVComplexCheckCount(nsum, sizeof(*Z)); }
  if (err != SUN_SUCCESS || !nvec || !nsum) { return err; }
  if (!a || !X || !Y || !Z) { return SUN_ERR_ARG_CORRUPT; }

  /* nsum already fits an array of row pointers, but the combined row
     count includes both operands and one extra row for X. */
  size_t matrices = Y == Z ? 1 : 2;
  if ((uintmax_t)nsum > (SIZE_MAX - 1) / matrices)
  {
    return SUN_ERR_ARG_OUTOFRANGE;
  }
  size_t nrows = (size_t)nsum * matrices + 1;
  err          = MVComplexCheckWorkspace(nvec, nrows);
  if (err != SUN_SUCCESS) { return err; }
  N_Vector x = X[0];
  err        = MVComplexCheckArray(x, nvec, X);
  for (int j = 0; j < nsum && err == SUN_SUCCESS; j++)
  {
    err = MVComplexCheckArray(x, nvec, Y[j]);
    if (err == SUN_SUCCESS && Y != Z)
    {
      err = MVComplexCheckArray(x, nvec, Z[j]);
    }
  }
  for (int j = 0; j < nsum && err == SUN_SUCCESS; j++)
  {
    err = MVCheckWritableArray(nvec, NULL, Z[j], X);
    if (err == SUN_SUCCESS) { err = MVCheckWritableArray(nvec, NULL, Z[j], Y[j]); }
  }
  if (err != SUN_SUCCESS || !MANYVECTOR_NUM_SUBVECS(x)) { return err; }

  N_Vector* sub;
  N_Vector** rows;
  err = MVComplexAlloc(nvec, nrows, &sub, &rows);
  if (err != SUN_SUCCESS) { return err; }
  size_t matrix_size = (size_t)nsum * nvec;
  N_Vector* Xsub     = sub + (nrows - 1) * nvec;
  N_Vector** Zsub    = Y == Z ? rows : rows + nsum;
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(x) && err == SUN_SUCCESS;
       i++)
  {
    MVComplexProject(nvec, X, i, Xsub);
    MVComplexProjectRows(nvec, nsum, Y, i, sub, rows);
    if (Y != Z)
    {
      for (int j = 0; j < nsum; j++)
      {
        if (Y[j] == Z[j]) { Zsub[j] = rows[j]; }
        else
        {
          Zsub[j] = sub + matrix_size + (size_t)j * nvec;
          MVComplexProject(nvec, Z[j], i, Zsub[j]);
        }
      }
    }
    err = N_VScaleAddMultiVectorArrayComplex(nvec, nsum, a, Xsub, rows, Zsub);
  }
  free(rows);
  free(sub);
  return err;
}

static SUNErrCode MVComplexLinearCombinationVectorArray(int nvec, int nsum,
                                                        suncomplextype* c,
                                                        N_Vector** X, N_Vector* Z)
{
  SUNErrCode err = MVComplexCheckCount(nvec, sizeof(*Z));
  if (err == SUN_SUCCESS) { err = MVComplexCheckCount(nsum, sizeof(*c)); }
  if (err == SUN_SUCCESS) { err = MVComplexCheckCount(nsum, sizeof(*X)); }
  if (err != SUN_SUCCESS || !nvec) { return err; }
  if (!nsum) { return SUN_ERR_ARG_OUTOFRANGE; }
  if (!c || !X || !Z) { return SUN_ERR_ARG_CORRUPT; }

  if ((uintmax_t)nsum >= SIZE_MAX) { return SUN_ERR_ARG_OUTOFRANGE; }
  size_t nrows = (size_t)nsum + 1;
  err          = MVComplexCheckWorkspace(nvec, nrows);
  if (err != SUN_SUCCESS) { return err; }
  N_Vector z = Z[0];
  err        = MVComplexCheckArray(z, nvec, Z);
  for (int j = 0; j < nsum && err == SUN_SUCCESS; j++)
  {
    if (X[j] != Z) { err = MVComplexCheckArray(z, nvec, X[j]); }
  }
  for (int j = 0; j < nsum && err == SUN_SUCCESS; j++)
  {
    err = MVCheckWritableArray(nvec, NULL, Z, X[j]);
  }
  if (err != SUN_SUCCESS || !MANYVECTOR_NUM_SUBVECS(z)) { return err; }

  N_Vector* sub;
  N_Vector** rows;
  err = MVComplexAlloc(nvec, nrows, &sub, &rows);
  if (err != SUN_SUCCESS) { return err; }
  N_Vector* Zsub = sub + (size_t)nsum * nvec;
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(z) && err == SUN_SUCCESS;
       i++)
  {
    MVComplexProject(nvec, Z, i, Zsub);
    for (int j = 0; j < nsum; j++)
    {
      if (X[j] == Z) { rows[j] = Zsub; }
      else
      {
        rows[j] = sub + (size_t)j * nvec;
        MVComplexProject(nvec, X[j], i, rows[j]);
      }
    }
    err = N_VLinearCombinationVectorArrayComplex(nvec, nsum, c, rows, Zsub);
  }
  free(rows);
  free(sub);
  return err;
}

static void MVAPPEND(SetComplexCoefficientOps)(N_Vector v)
{
  v->ops->nvlinearsumcomplex                = MVComplexLinearSum;
  v->ops->nvscalecomplex                    = MVComplexScale;
  v->ops->nvconstcomplex                    = MVComplexConst;
  v->ops->nvaddconstcomplex                 = MVComplexAddConst;
  v->ops->nvlinearcombinationcomplex        = MVComplexLinearCombination;
  v->ops->nvscaleaddmulticomplex            = MVComplexScaleAddMulti;
  v->ops->nvlinearsumvectorarraycomplex     = MVComplexLinearSumVectorArray;
  v->ops->nvscalevectorarraycomplex         = MVComplexScaleVectorArray;
  v->ops->nvconstvectorarraycomplex         = MVComplexConstVectorArray;
  v->ops->nvscaleaddmultivectorarraycomplex = MVComplexScaleAddMultiVectorArray;
  v->ops->nvlinearcombinationvectorarraycomplex =
    MVComplexLinearCombinationVectorArray;
}

#endif
