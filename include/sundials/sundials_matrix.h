/* -----------------------------------------------------------------
 * Programmer(s): Daniel Reynolds @ UMBC
 *                David Gardner, Carol Woodward, Slaven Peles,
 *                Cody Balos @ LLNL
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
 * This is the header file for a generic matrix package.
 * It defines the SUNMatrix structure (SUNMatrix_) which
 * contains the following fields:
 *   - an implementation-dependent 'content' field which contains
 *     the description and actual data of the matrix
 *   - an 'ops' filed which contains a structure listing operations
 *     acting on such matrices
 * -----------------------------------------------------------------
 * This header file contains:
 *   - enumeration constants for all SUNDIALS-defined matrix types,
 *     as well as a generic type for user-supplied matrix types,
 *   - type declarations for the SUNMatrix_ and
 *     SUNMatrix_Ops_ structures, as well as references to
 *     pointers to such structures (SUNMatrix), and
 *   - prototypes for the matrix functions which operate on
 *     SUNMatrix objects.
 * -----------------------------------------------------------------
 * At a minimum, a particular implementation of a SUNMatrix must
 * do the following:
 *   - specify the 'content' field of SUNMatrix,
 *   - implement the operations on those SUNMatrix objects,
 *   - provide a constructor routine for new SUNMatrix objects
 *
 * Additionally, a SUNMatrix implementation may provide the following:
 *   - macros to access the underlying SUNMatrix data
 *   - a routine to print the content of a SUNMatrix
 * -----------------------------------------------------------------*/

#ifndef SUNDIALS_SUNDIALS_MATRIX_H
#define SUNDIALS_SUNDIALS_MATRIX_H

#include <sundials/sundials_config.h>
#include <sundials/sundials_context.h>
#include <sundials/sundials_errors.h>
#include <sundials/sundials_nvector.h>
#include <sundials/sundials_precision.h>

#ifdef __cplusplus /* wrapper to enable C++ usage */
extern "C" {
#endif

/* -----------------------------------------------------------------
 * Implemented SUNMatrix types
 * ----------------------------------------------------------------- */

enum SUNMatrix_ID
{
  SUNMATRIX_DENSE,
  SUNMATRIX_MAGMADENSE,
  SUNMATRIX_ONEMKLDENSE,
  SUNMATRIX_BAND,
  SUNMATRIX_SPARSE,
  SUNMATRIX_SLUNRLOC,
  SUNMATRIX_CUSPARSE,
  SUNMATRIX_GINKGO,
  SUNMATRIX_GINKGOBATCH,
  SUNMATRIX_KOKKOSDENSE,
  SUNMATRIX_CUSTOM
};

#ifndef SWIG
typedef enum SUNMatrix_ID SUNMatrix_ID;
#endif

/* -----------------------------------------------------------------
 * Generic definition of SUNMatrix
 * ----------------------------------------------------------------- */

/* Forward reference for pointer to SUNMatrix_Ops object */
typedef SUNDIALS_STRUCT SUNMatrix_Ops_* SUNMatrix_Ops;

/* Forward reference for pointer to SUNMatrix object */
typedef SUNDIALS_STRUCT SUNMatrix_* SUNMatrix;

/* Structure containing function pointers to matrix operations  */
struct SUNMatrix_Ops_
{
  SUNMatrix_ID (*getid)(SUNMatrix);
  SUNMatrix (*clone)(SUNMatrix);
  void (*destroy)(SUNMatrix);
  SUNErrCode (*zero)(SUNMatrix);
  SUNErrCode (*copy)(SUNMatrix, SUNMatrix);
  SUNErrCode (*scaleadd)(sunscalartype, SUNMatrix, SUNMatrix);
  SUNErrCode (*scaleaddi)(sunscalartype, SUNMatrix);
  SUNErrCode (*matvecsetup)(SUNMatrix);
  SUNErrCode (*matvec)(SUNMatrix, N_Vector, N_Vector);
  SUNErrCode (*mathermitiantransposevec)(SUNMatrix, N_Vector, N_Vector);
  SUNPrecision (*getprecision)(SUNMatrix);
  SUNMatrix (*clonewithprecision)(SUNMatrix, SUNPrecision);
  SUNErrCode (*convert)(SUNMatrix source, SUNMatrix destination);
  void* (*getdataraw)(SUNMatrix);
  SUNErrCode (*scaleaddcomplex)(SUNComplexCoefficient, SUNMatrix, SUNMatrix);
  SUNErrCode (*scaleaddicomplex)(SUNComplexCoefficient, SUNMatrix);
};

/* A matrix is a structure with an implementation-dependent
   'content' field, and a pointer to a structure of matrix
   operations corresponding to that implementation.  */
struct SUNMatrix_
{
  void* content;
  SUNMatrix_Ops ops;
  SUNContext sunctx;
};

/* -----------------------------------------------------------------
 * Functions exported by SUNMatrix module
 * ----------------------------------------------------------------- */

SUNDIALS_EXPORT
SUNMatrix SUNMatNewEmpty(SUNContext sunctx);

SUNDIALS_EXPORT
void SUNMatFreeEmpty(SUNMatrix A);

SUNDIALS_EXPORT
SUNErrCode SUNMatCopyOps(SUNMatrix A, SUNMatrix B);

SUNDIALS_EXPORT
SUNMatrix_ID SUNMatGetID(SUNMatrix A);

SUNDIALS_EXPORT
SUNMatrix SUNMatClone(SUNMatrix A);

SUNDIALS_EXPORT
void SUNMatDestroy(SUNMatrix A);

SUNDIALS_EXPORT
SUNErrCode SUNMatZero(SUNMatrix A);

SUNDIALS_EXPORT
SUNErrCode SUNMatCopy(SUNMatrix A, SUNMatrix B);

SUNDIALS_EXPORT
SUNErrCode SUNMatScaleAdd(sunscalartype c, SUNMatrix A, SUNMatrix B);

SUNDIALS_EXPORT
SUNErrCode SUNMatScaleAddI(sunscalartype c, SUNMatrix A);

/* Complex-coefficient variants of SUNMatScaleAdd and SUNMatScaleAddI. A
   dedicated operation takes precedence over the corresponding regular one.
   Complex builds forward c unchanged. In real builds, fallback requires
   all operands to have registered real precision domains and uses only the
   real component of c. Discarding a nonzero imaginary component logs a
   warning when error checks are enabled.
   If no applicable operation exists, returns SUN_ERR_NOT_IMPLEMENTED without
   modifying the matrices. */
SUNDIALS_EXPORT
SUNErrCode SUNMatScaleAddComplex(SUNComplexCoefficient c, SUNMatrix A,
                                 SUNMatrix B);

SUNDIALS_EXPORT
SUNErrCode SUNMatScaleAddIComplex(SUNComplexCoefficient c, SUNMatrix A);

SUNDIALS_EXPORT
SUNErrCode SUNMatMatvecSetup(SUNMatrix A);

SUNDIALS_EXPORT
SUNErrCode SUNMatMatvec(SUNMatrix A, N_Vector x, N_Vector y);

SUNDIALS_EXPORT
SUNErrCode SUNMatHermitianTransposeVec(SUNMatrix A, N_Vector x, N_Vector y);

/* Returns the storage precision, WORKING if the operation is absent, or NONE
   if A or its ops table is NULL. */
SUNDIALS_EXPORT
SUNPrecision SUNMatGetPrecision(SUNMatrix A);

/* Clones the matrix structure without copying its entries. The target must be
   registered in A's context. If the precision clone operation is absent, a
   same-precision request uses the legacy clone. Returns NULL on failure. An
   unregistered target or lack of an applicable clone operation records
   SUN_ERR_ARG_INCOMPATIBLE; a dispatched operation reports its own errors. */
SUNDIALS_EXPORT
SUNMatrix SUNMatCloneWithPrecision(SUNMatrix A, SUNPrecision precision);

/* Converts source entries into destination using the destination's convert
   operation. Without it, returns SUN_ERR_ARG_INCOMPATIBLE (there is no
   SUNMatCopy fallback), as does an unregistered precision. NULL matrices,
   contexts, or ops tables return SUN_ERR_ARG_CORRUPT. Self-conversion returns
   SUN_SUCCESS without dispatch. The backend checks dimensions and storage
   constraints. */
SUNDIALS_EXPORT
SUNErrCode SUNMatConvert(SUNMatrix source, SUNMatrix destination);

/* Returns a borrowed pointer to the backend's storage, or NULL if unavailable.
   The pointer's type, layout, and lifetime depend on the backend. */
SUNDIALS_EXPORT
void* SUNMatGetDataRaw(SUNMatrix A);

#ifdef __cplusplus
}
#endif

#endif /* SUNDIALS_SUNDIALS_MATRIX_H */
