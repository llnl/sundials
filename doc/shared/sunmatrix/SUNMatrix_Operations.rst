..
   Programmer(s): Daniel R. Reynolds @ UMBC
   ----------------------------------------------------------------
   SUNDIALS Copyright Start
   Copyright (c) 2025-2026, Lawrence Livermore National Security,
   University of Maryland Baltimore County, and the SUNDIALS contributors.
   Copyright (c) 2013-2025, Lawrence Livermore National Security
   and Southern Methodist University.
   Copyright (c) 2002-2013, Lawrence Livermore National Security.
   All rights reserved.

   See the top-level LICENSE and NOTICE files for details.

   SPDX-License-Identifier: BSD-3-Clause
   SUNDIALS Copyright End
   ----------------------------------------------------------------

.. _SUNMatrix.Ops:

Description of the SUNMATRIX operations
=======================================

For each of the ``SUNMatrix`` operations, we give the name, usage
of the function, and a description of its mathematical operations
below.


.. c:function:: SUNMatrix_ID SUNMatGetID(SUNMatrix A)

   Returns the type identifier for the matrix *A*.  It is used to determine the
   matrix implementation type (e.g. dense, banded, sparse,...) from the abstract
   ``SUNMatrix`` interface.  This is used to assess compatibility with
   SUNDIALS-provided linear solver implementations.  Returned values
   are given in :numref:`SUNMatrix.Description.matrixIDs`

   Usage:

   .. code-block:: c

      id = SUNMatGetID(A);


.. c:function:: SUNMatrix SUNMatClone(SUNMatrix A)

   Creates a new ``SUNMatrix`` of the same type as an existing
   matrix *A* and sets the *ops* field.  It does not copy the matrix values,
   but rather allocates storage for the new matrix. Returns ``NULL`` if
   the backend clone fails.

   Usage:

   .. code-block:: c

      B = SUNMatClone(A);


.. c:function:: void SUNMatDestroy(SUNMatrix A)

   Destroys the ``SUNMatrix`` *A* and frees memory allocated for its
   internal data.

   Usage:

   .. code-block:: c

      SUNMatDestroy(A);

.. c:function:: SUNErrCode SUNMatZero(SUNMatrix A)

   Zeros all entries of the ``SUNMatrix`` *A*.  The return value
   denotes the success/failure of the operation:

   .. math::
      A_{i,j} = 0, \quad i=1,\ldots,m, \; j=1,\ldots,n.

   Usage:

   .. code-block:: c

      retval = SUNMatZero(A);


.. c:function:: SUNErrCode SUNMatCopy(SUNMatrix A, SUNMatrix B)

   Performs the operation *B \gets A* for all entries of the matrices *A*
   and *B*.  The return value denotes the success/failure of
   the operation:

   .. math::
      B_{i,j} = A_{i,j}, \quad i=1,\ldots,m, \; j=1,\ldots,n.

   Usage:

   .. code-block:: c

      retval = SUNMatCopy(A,B);


.. c:function:: SUNErrCode SUNMatScaleAdd(sunrealtype c, SUNMatrix A, SUNMatrix B)

   Performs the operation *A \gets cA + B*.  The return value
   denotes the success/failure of the operation:

   .. math::
      A_{i,j} = cA_{i,j} + B_{i,j}, \quad i=1,\ldots,m, \; j=1,\ldots,n.

   Usage:

   .. code-block:: c

      retval = SUNMatScaleAdd(c, A, B);


.. c:function:: SUNErrCode SUNMatScaleAddI(sunrealtype c, SUNMatrix A)

   Performs the operation *A \gets cA + I*.  The return value
   denotes the success/failure of the operation:

   .. math::
      A_{i,j} = cA_{i,j} + \delta_{i,j}, \quad i,j=1,\ldots,n.

   Usage:

   .. code-block:: c

      retval = SUNMatScaleAddI(c, A);


.. c:function:: SUNErrCode SUNMatMatvecSetup(SUNMatrix A)

   Performs any setup necessary to perform a matrix-vector product.
   The return value denotes the success/failure of the
   operation. It is useful for SUNMatrix implementations which need to
   prepare the matrix itself, or communication structures before performing
   the matrix-vector product.

   Usage:

   .. code-block:: c

      retval = SUNMatMatvecSetup(A);

.. c:function:: SUNErrCode SUNMatMatvec(SUNMatrix A, N_Vector x, N_Vector y)

   Performs the matrix-vector product :math:`y \gets Ax`.  It should
   only be called with vectors :math:`x` and :math:`y` that are compatible with
   the matrix :math:`A` -- both in storage type and dimensions.  The return
   value denotes the success/failure of the operation:

   .. math::
      y_i = \sum_{j=1}^n A_{i,j} x_j, \quad i=1,\ldots,m.

   Usage:

   .. code-block:: c

      retval = SUNMatMatvec(A, x, y);


.. c:function:: SUNErrCode SUNMatHermitianTransposeVec(SUNMatrix A, N_Vector x, N_Vector y)

   Performs the matrix-vector product :math:`y \gets A^*x` where :math:`*` is the
   Hermitian (conjugate) transpose.   It should only be called with vectors :math:`x`
   and :math:`y` that are compatible with the matrix :math:`A^*` -- both in storage
   type and dimensions.  The return value denotes the success/failure of the operation:

   .. math::
      y_i = \sum_{j=1}^n \bar{A}_{j,i} x_j, \quad i=1,\ldots,m.
      
   where :math:`\bar{c}` denotes the complex conjugate of :math:`c`.  

   Usage:

   .. code-block:: c

      retval = SUNMatHermitianTransposeVec(A, x, y);


.. _SUNMatrix.Ops.Complex:

Complex operations
------------------

These operations are declared in ``sundials/sundials_matrix.h`` and take
:c:type:`SUNComplexCoefficient` by value in both REAL and COMPLEX builds.
The corresponding regular operations are unchanged.

The dedicated slot in *A*'s operation table (``scaleaddcomplex`` or
``scaleaddicomplex``) takes precedence, and its status is returned without
retrying the regular operation. If the dedicated slot is absent, COMPLEX
builds call the regular operation with the coefficient unchanged. REAL builds
use the regular operation only if every matrix operand has a registered
storage format in the real domain. This fallback uses the real part of *c*
and logs a warning when it discards a nonzero imaginary part and
:cmakeop:`SUNDIALS_ENABLE_ERROR_CHECKS` is enabled. The wrapper propagates the
regular operation's status. If that operation is unavailable or a REAL
fallback operand has an unsupported or unregistered domain, the wrapper returns
``SUN_ERR_NOT_IMPLEMENTED`` without modifying either matrix, regardless of
whether error checks are enabled.

The two optional slots are appended to ``SUNMatrix_Ops_``; existing member
offsets are unchanged, but the table is larger. Rebuild custom modules against
the new headers and use :c:func:`SUNMatNewEmpty` to allocate and initialize the
table and :c:func:`SUNMatCopyOps` to copy it when cloning.

.. c:function:: SUNErrCode SUNMatScaleAddComplex(SUNComplexCoefficient c, SUNMatrix A, SUNMatrix B)

   Computes :math:`A \gets cA + B` for matrices of the same dimensions,
   as in :c:func:`SUNMatScaleAdd`.

.. c:function:: SUNErrCode SUNMatScaleAddIComplex(SUNComplexCoefficient c, SUNMatrix A)

   Computes :math:`A \gets cA + I` for a square matrix,
   as in :c:func:`SUNMatScaleAddI`.


.. _SUNMatrix.Ops.Precision:

Storage precision operations
----------------------------

These operations use :c:type:`SUNPrecision` format IDs from the
:ref:`precision format registry <SUNDIALS.SUNContext.PrecisionRegistry>`.
A descriptor does not imply that a matrix backend supports the format.
The new APIs expose scalar data only by pointer and do not change the
by-value scalar ABI. The optional operation slots (``getprecision``,
``clonewithprecision``, ``convert``, and ``getdataraw``) are appended to
``SUNMatrix_Ops_``. Existing members retain their offsets, but the table
size changes. Rebuild custom implementations against the new headers. Use
:c:func:`SUNMatNewEmpty` to allocate a table with the optional slots
initialized to ``NULL`` and :c:func:`SUNMatCopyOps` to copy the full table
in clone routines.

.. c:function:: SUNPrecision SUNMatGetPrecision(SUNMatrix A)

   Returns the matrix's storage format ID. If *A* or its operations table
   is ``NULL``, returns ``SUN_PRECISION_NONE``. Otherwise, if
   ``getprecision`` is absent, returns ``SUN_PRECISION_WORKING``.

.. c:function:: SUNMatrix SUNMatCloneWithPrecision(SUNMatrix A, SUNPrecision precision)

   Clones the matrix structure with the requested storage format and the
   same context, without copying entries. The target format must have a
   descriptor in *A*'s context. If ``clonewithprecision`` is absent, the
   wrapper uses :c:func:`SUNMatClone` only when the target ID matches the
   source storage ID and the legacy clone slot is available.

   Returns ``NULL`` on failure. A matrix without an operations table records
   ``SUN_ERR_ARG_CORRUPT`` if its context is available. An unregistered target or no applicable clone
   operation is reported as ``SUN_ERR_ARG_INCOMPATIBLE``. A dispatched clone
   reports its own errors.

.. c:function:: SUNErrCode SUNMatConvert(SUNMatrix source, SUNMatrix destination)

   Converts entries from *source* into the existing *destination*. The
   wrapper returns ``SUN_ERR_ARG_CORRUPT`` for a missing matrix, context, or
   operations table, and ``SUN_ERR_ARG_INCOMPATIBLE`` for an unregistered
   storage ID. After these checks, converting a matrix to itself returns
   ``SUN_SUCCESS`` without dispatch.

   For distinct matrices, the wrapper calls the destination's ``convert``
   with the source first and returns its status. If that slot is absent, the
   wrapper returns ``SUN_ERR_ARG_INCOMPATIBLE``. The dispatched backend checks
   dimensions and storage compatibility before it modifies the destination,
   even when optional error checks are disabled. The built-in dense, band, and
   sparse matrices convert between compatible matrices in working storage.

.. c:function:: void* SUNMatGetDataRaw(SUNMatrix A)

   Returns a borrowed pointer to the backend's data, or ``NULL`` if *A*,
   its operations table, the ``getdataraw`` slot, or the data is unavailable.
   The pointer type, memory space, layout, and lifetime are backend-specific.
   The built-in dense, band, and sparse matrices return their value arrays
   (not index arrays for sparse matrices).
