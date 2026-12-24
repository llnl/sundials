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

.. _NVectors.Ops:

Description of the NVECTOR operations
=====================================

.. _NVectors.Ops.Standard:

Standard vector operations
--------------------------

The standard vector operations defined by the generic ``N_Vector``
module are defined as follows.  For each of these operations, we give
the name, usage of the function, and a description of its mathematical
operations below.


.. c:function:: N_Vector_ID N_VGetVectorID(N_Vector w)

   Returns the vector type identifier for the vector ``w``.  It is
   used to determine the vector implementation type (e.g. serial,
   parallel, ...) from the abstract ``N_Vector`` interface.  Returned
   values are given in :numref:`NVectors.Description.vectorIDs`.

   Usage:

   .. code-block:: c

      id = N_VGetVectorID(w);


.. c:function:: N_Vector N_VClone(N_Vector w)

   Creates a new ``N_Vector`` of the same type as an existing vector
   *w* and sets the *ops* field.  It does not copy the vector, but
   rather allocates storage for the new vector.

   Usage:

   .. code-block:: c

      v = N_VClone(w);


.. c:function:: N_Vector N_VCloneEmpty(N_Vector w)

   Creates a new ``N_Vector`` of the same type as an existing vector
   *w* and sets the *ops* field.  It does not allocate storage for the
   new vector's data.

   Usage:

   .. code-block:: c

      v = N VCloneEmpty(w);


.. c:function:: void N_VDestroy(N_Vector v)

   Destroys the ``N_Vector`` *v* and frees memory allocated for its
   internal data.

   Usage:

   .. code-block:: c

      N_VDestroy(v);

.. c:function:: sunscalartype* N_VGetArrayPointer(N_Vector v)

   Returns a pointer to a ``sunscalartype`` array from the ``N_Vector``
   *v*.  Note that this assumes that the internal data in the
   ``N_Vector`` is a contiguous array of ``sunscalartype`` and is
   accessible from the CPU.

   Returns ``NULL`` if the pointer is unavailable. For a non-working storage
   format, it reports ``SUN_ERR_ARG_INCOMPATIBLE`` and returns ``NULL``.

   This routine is
   only used in the solver-specific interfaces to the dense and banded
   (serial) linear solvers, and in the interfaces to the banded
   (serial) and band-block-diagonal (parallel) preconditioner modules
   provided with SUNDIALS.

   Usage:

   .. code-block:: c

      vdata = N_VGetArrayPointer(v);


.. c:function:: sunscalartype* N_VGetDeviceArrayPointer(N_Vector v)

   Returns a device pointer to a ``sunscalartype`` array from the ``N_Vector``
   ``v``. Note that this assumes that the internal data in ``N_Vector`` is a
   contiguous array of ``sunscalartype`` and is accessible from the device (e.g.,
   GPU).

   Returns ``NULL`` if the pointer is unavailable. For a non-working storage
   format, it reports ``SUN_ERR_ARG_INCOMPATIBLE`` and returns ``NULL``.

   This operation is *optional* except when using the GPU-enabled direct
   linear solvers.

   Usage:

   .. code-block:: c

      vdata = N_VGetDeviceArrayPointer(v);


.. c:function:: void N_VSetArrayPointer(sunscalartype* vdata, N_Vector v)

   Replaces the data array pointer in an ``N_Vector`` with a given
   array of ``sunscalartype``.  Note that this assumes that the internal
   data in the ``N_Vector`` is a contiguous array of
   ``sunscalartype``. This routine is only used in the interfaces to the
   dense (serial) linear solver, hence need not exist in a
   user-supplied NVECTOR module.

   If the operation is absent, this routine has no effect. For a non-working
   storage format, it reports ``SUN_ERR_ARG_INCOMPATIBLE`` without replacing
   the pointer.

   Usage:

   .. code-block:: c

      N_VSetArrayPointer(vdata,v);


.. c:function:: void N_VSetDeviceArrayPointer(sunscalartype* d_vdata, N_Vector v)

   Replaces the device data array pointer in an ``N_Vector`` with a given
   device-accessible array of ``sunscalartype``. Note that this assumes that the
   internal data in the ``N_Vector`` is a contiguous array of ``sunscalartype``
   and is accessible from the device (e.g., GPU).

   This operation is *optional* and is only meaningful for vector
   implementations that manage data in a device memory space. If the vector
   implementation does not define this operation, this routine has no effect.
   For a non-working storage format, it reports ``SUN_ERR_ARG_INCOMPATIBLE``
   without replacing the pointer.

   .. versionadded:: 7.9.0

   Usage:

   .. code-block:: c

      N_VSetDeviceArrayPointer(d_vdata,v);


.. c:function:: SUNComm N_VGetCommunicator(N_Vector v)

   Returns the :c:type:`SUNComm` (which is just an ``MPI_Comm`` when SUNDIALS is built
   with MPI, otherwise it is an ``int``) associated with the vector (if
   applicable).  For MPI-unaware vector implementations, this should return
   ``SUN_COMM_NULL``.

   Usage:

   .. code-block:: c

      MPI_Comm comm = N_VGetCommunicator(v); // Works if MPI is enabled
      int comm = N_VGetCommunicator(v);      // Works if MPI is disabled
      SUNComm comm = N_VGetCommunicator(v);  // Works with or without MPI


.. c:function:: sunindextype N_VGetLength(N_Vector v)

   Returns the global length (number of "active" entries) in the
   NVECTOR *v*.  This value should be cumulative across all processes
   if the vector is used in a parallel environment.  If *v*
   contains additional storage, e.g., for parallel communication, those
   entries should not be included.

   Usage:

   .. code-block:: c

      global_length = N_VGetLength(v);


.. c:function:: sunindextype N_VGetLocalLength(N_Vector v)

   Returns the local length (number of "active" entries) in the
   NVECTOR *v*.  This value should be the length of the array
   returned by :c:func:`N_VGetArrayPointer` or :c:func:`N_VGetDeviceArrayPointer`.

   Usage:

   .. code-block:: c

      local_length = N_VGetLocalLength(v);


.. c:function:: void N_VLinearSum(sunscalartype a, N_Vector x, sunscalartype b, N_Vector y, N_Vector z)

   Performs the operation *z = ax + by*, where *a* and *b* are
   ``sunscalartype`` scalars and *x* and *y* are of type ``N_Vector``:

   .. math::
      z_i = a x_i + b y_i, \quad i=0,\ldots,n-1.

   The output vector *z* can be the same as either of the input vectors (*x* or *y*).


   Usage:

   .. code-block:: c

      N_VLinearSum(a, x, b, y, z);


.. c:function:: void N_VConst(sunscalartype c, N_Vector z)

   Sets all components of the ``N_Vector`` *z* to ``sunscalartype`` *c*:

   .. math::
      z_i = c, \quad i=0,\ldots,n-1.

   Usage:

   .. code-block:: c

      N_VConst(c, z);


.. c:function:: void N_VProd(N_Vector x, N_Vector y, N_Vector z)

   Sets the ``N_Vector`` *z* to be the component-wise product of the
   ``N_Vector`` inputs *x* and *y*:

   .. math::
      z_i = x_i y_i, \quad i=0,\ldots,n-1.

   Usage:

   .. code-block:: c

      N_VProd(x, y, z);


.. c:function:: void N_VDiv(N_Vector x, N_Vector y, N_Vector z)

   Sets the ``N_Vector`` *z* to be the component-wise ratio of the
   ``N_Vector`` inputs *x* and *y*:

   .. math::
      z_i = \frac{x_i}{y_i}, \quad i=0,\ldots,n-1.

   The :math:`y_i` may not be tested for 0 values. It should only be
   called with a *y* that is guaranteed to have all nonzero components.

   Usage:

   .. code-block:: c

      N_VDiv(x, y, z);


.. c:function:: void N_VScale(sunscalartype c, N_Vector x, N_Vector z)

   Scales the ``N_Vector`` *x* by the ``sunscalartype`` scalar *c* and
   returns the result in *z*:

   .. math::
      z_i = c x_i, \quad i=0,\ldots,n-1.

   Usage:

   .. code-block:: c

      N_VScale(c, x, z);


.. c:function:: void N_VAbs(N_Vector x, N_Vector z)

   Sets the components of the ``N_Vector`` *z* to be the absolute
   values of the components of the ``N_Vector`` *x*:

   .. math::
      z_i = |x_i|, \quad i=0,\ldots,n-1.

   Usage:

   .. code-block:: c

      N_VAbs(x, z);


.. c:function:: void N_VInv(N_Vector x, N_Vector z)

   Sets the components of the ``N_Vector`` *z* to be the inverses of
   the components of the ``N_Vector`` *x*:

   .. math::
      z_i = \frac{1}{x_i}, \quad i=0,\ldots,n-1.

   This routine may not check for division by 0.  It should be called
   only with an *x* which is guaranteed to have all nonzero components.

   Usage:

   .. code-block:: c

      N_VInv(x, z);


.. c:function:: void N_VAddConst(N_Vector x, sunscalartype b, N_Vector z)

   Adds the ``sunscalartype`` scalar *b* to all components of *x* and
   returns the result in the ``N_Vector`` *z*:

   .. math::
      z_i = x_i+b, \quad i=0,\ldots,n-1.

   Usage:

   .. code-block:: c

      N_VAddConst(x, b, z);


.. c:function:: SUNErrCode N_VDotProdReal(N_Vector x, N_Vector y, sunrealtype* result)

   Stores the real part of the Hermitian inner product of *x* and *y* in
   *result* and returns a :c:type:`SUNErrCode`:

   .. math::
      d = \operatorname{Re}\left(\sum_{i=0}^{n-1} \overline{x}_i y_i\right).

   where :math:`\overline{x}_i` is the complex conjugate of :math:`x_i`
   when ``sunscalartype`` is complex-valued. The result type is always
   :c:type:`sunrealtype`, in both real and complex scalar configurations.
   Implementations provide this explicit-real operation through ``nvdotprodreal``.
   Backend-suffixed functions (for example, ``N_VDotProdReal_Serial(x, y)``)
   and this slot still return :c:type:`sunrealtype` directly. The generic wrapper
   returns ``SUN_SUCCESS`` after storing the backend result in *result*. A
   failure that a composite vector reports through the :c:type:`SUNContext`
   during the slot call is returned as the status. If a user error handler
   calls :c:func:`SUNContext_GetLastError`, which clears the last error, such
   a subvector failure can no longer be detected; on a failure, any earlier
   pending error is overwritten.
   If ``nvdotprodreal`` is NULL, the generic wrapper falls back to the
   ``nvdotprod`` slot and stores the real part of its result, which is the
   exact real dot for every format. It stores *result* only on
   ``SUN_SUCCESS`` and propagates any error from that slot. If both slots are
   NULL, it returns ``SUN_ERR_NOT_IMPLEMENTED`` without modifying *result*,
   regardless of whether error checks are enabled. A NULL *result* returns
   ``SUN_ERR_ARG_CORRUPT``. Check the returned status before using *result*.

   Usage:

   .. code-block:: c

      sunrealtype d;
      SUNErrCode retval = N_VDotProdReal(x, y, &d);
      if (retval != SUN_SUCCESS) { return retval; }

   The Python adapter keeps the two-argument ``N_VDotProdReal(x, y)`` interface:
   it returns a Python ``float`` on success and converts a non-success C status
   to an exception, rather than returning the status or an output tuple.

.. c:function:: SUNErrCode N_VDotProd(N_Vector x, N_Vector y, sunscalartype* result)

   Stores the scalar-typed Hermitian inner product in *result* and returns
   a :c:type:`SUNErrCode`. The result is real or complex according to the
   configured :c:type:`sunscalartype`. Implementations provide this operation
   through ``nvdotprod`` in *y*'s operations table. If that slot is ``NULL``,
   the generic implementation falls back to the ``nvdotprodreal`` slot only
   when both vectors have the same recognized real storage format. It stores
   the real result in *result* only on ``SUN_SUCCESS`` and propagates any
   error from that slot, including a failure that a composite vector reports
   through the :c:type:`SUNContext`. Without a matching real format or an
   ``nvdotprodreal`` slot, it returns ``SUN_ERR_NOT_IMPLEMENTED`` without
   modifying *result*, even when error checks are disabled. A NULL *result*
   returns ``SUN_ERR_ARG_CORRUPT``.

   .. math::
      d = \sum_{i=0}^{n-1} \overline{x}_i y_i.

   Conjugation is applied to *x*, as in :c:func:`N_VDotProdReal`. Check the
   returned status before using *result*.

   Usage:

   .. code-block:: c

      sunscalartype d;
      SUNErrCode retval = N_VDotProd(x, y, &d);

   .. note::

      This is a breaking change from the former two-argument, real-returning
      ``N_VDotProd(x, y)``. Use :c:func:`N_VDotProdReal` with a
      :c:type:`sunrealtype` output pointer and check its status for a real result.
      Use :c:func:`N_VDotProdComplex` for a complex result in either scalar build.
      Norm, minimum, and maximum reductions remain real-valued and are not
      converted to scalar-typed output-pointer interfaces.


.. c:function:: sunbooleantype N_VSupportsDotProd(N_Vector v)

   Returns ``SUNTRUE`` if :c:func:`N_VDotProd` can be computed for vectors
   with the operations and storage format of *v*: the ``nvdotprod`` slot is
   set, or the ``nvdotprodreal`` slot is set and *v* stores a recognized real
   format. The real fallback also requires the other operand to have the same
   real format. Returns ``SUNFALSE`` for a NULL vector or operations table.
   This query is not collective, and it uses the same rule as the dispatch in
   :c:func:`N_VDotProd`. Solvers that call :c:func:`N_VDotProd` should use it
   instead of testing the slots directly.

   .. versionadded:: x.y.z


.. c:function:: sunbooleantype N_VSupportsScalar(N_Vector v)

   Returns ``SUNTRUE`` if the data of *v* fits the scalar domain of the build.
   In COMPLEX builds it always returns ``SUNTRUE``. In REAL builds it returns
   ``SUNFALSE`` if *v* may hold complex values: a complex storage format, an
   unregistered format, or a composite vector with such a subvector (or
   without the ``nvhascomplexdata`` operation). It checks the domain only, so
   a NULL vector returns ``SUNTRUE``. This query is not collective: an
   MPIManyVector (and MPIPlusX) agrees the answer across ranks when it is
   constructed. Krylov and fixed-point solver constructors require
   :c:func:`N_VSupportsScalar` and :c:func:`N_VSupportsDotProd` for their
   template vector.

   .. versionadded:: x.y.z


.. c:function:: sunrealtype N_VMaxNorm(N_Vector x)

   Returns the value of the :math:`l_{\infty}` norm of the
   ``N_Vector`` *x*:

   .. math::
      m = \max_{0\le i< n} |x_i|.

   Usage:

   .. code-block:: c

      m = N_VMaxNorm(x);


.. c:function:: sunrealtype N_VWrmsNorm(N_Vector x, N_Vector w)

   Returns the weighted root-mean-square norm of the ``N_Vector`` *x*
   with (positive, real-valued) weight vector *w*:

   .. math::
      m = \sqrt{\left( \sum_{i=0}^{n-1} |x_iw_i|^2 \right) / n}

   where :math:`|x_i|` corresponds to the magnitude of the ``sunscalartype``
   number :math:`x_i`.

   Usage:

   .. code-block:: c

      m = N_VWrmsNorm(x, w);


.. c:function:: sunrealtype N_VWrmsNormMask(N_Vector x, N_Vector w, N_Vector id)

   Returns the weighted root mean square norm of the ``N_Vector`` *x*
   with (positive, real-valued) weight vector *w* built using
   only the elements of *x* corresponding to positive elements of the
   ``N_Vector`` *id*:

   .. math::
      m = \sqrt{\left( \sum_{i=0}^{n-1} |x_i w_i H(id_i) |^2 \right) / n},

   where :math:`H(\alpha)=\begin{cases} 1 & \operatorname{real}(\alpha>0\\ 0 & \operatorname{real}(\alpha) \leq 0\end{cases}`.

   Usage:

   .. code-block:: c

      m = N_VWrmsNormMask(x, w, id);

.. c:function:: sunrealtype N_VMin(N_Vector x)

   Returns the smallest real element of the ``N_Vector`` *x*:

   .. math::
      m = \min_{0\le i< n} \operatorname{real}(x_i).

   Usage:

   .. code-block:: c

      m = N_VMin(x);

.. c:function:: sunrealtype N_VWL2Norm(N_Vector x, N_Vector w)

   Returns the weighted Euclidean :math:`l_2` norm of the ``N_Vector``
   *x* with (positive, real-valued) weight vector *w*:

   .. math::
      m = \sqrt{\sum_{i=0}^{n-1} |x_i|^2 w_i^2}.

   Usage:

   .. code-block:: c

      m = N_VWL2Norm(x, w);

.. c:function:: sunrealtype N_VL1Norm(N_Vector x)

   Returns the :math:`l_1` norm of the ``N_Vector`` *x*:

   .. math::
      m = \sum_{i=0}^{n-1} |x_i|.

   Usage:

   .. code-block:: c

      m = N_VL1Norm(x);


.. c:function:: void N_VCompare(sunrealtype c, N_Vector x, N_Vector z)

   Compares the components of the ``N_Vector`` *x* to the ``sunrealtype``
   scalar *c* and returns an ``N_Vector`` *z* such that for all
   :math:`0\le i< n`,

   .. math::
      z_i = \begin{cases} 1.0 &\quad\text{if}\; |x_i| \ge c,\\
                          0.0 &\quad\text{otherwise}\end{cases}.

   Usage:

   .. code-block:: c

      N_VCompare(c, x, z);

.. c:function:: sunbooleantype N_VInvTest(N_Vector x, N_Vector z)

   Sets the components of the ``N_Vector`` *z* to be the inverses of
   the components of the ``N_Vector`` *x*, with prior testing for
   zero values:

   .. math::
      z_i = \frac{1}{x_i}, \quad i=0,\ldots,n-1.

   This routine returns a boolean assigned to ``SUNTRUE`` if all
   components of *x* are nonzero (successful inversion) and returns
   ``SUNFALSE`` otherwise.

   Usage:

   .. code-block:: c

      t = N_VInvTest(x, z);

.. c:function:: sunbooleantype N_VConstrMask(N_Vector c, N_Vector x, N_Vector m)

   Performs the following constraint tests based on the values in
   :math:`c_i`:

   .. math::
      \begin{array}{rllll}
      \operatorname{real}(x_i) &>& 0 \;&\text{if}\; &\operatorname{real}(c_i) = 2, \\
      \operatorname{real}(x_i) &\ge& 0 \;&\text{if}\; &\operatorname{real}(c_i) = 1, \\
      \operatorname{real}(x_i) &<& 0 \;&\text{if}\; &\operatorname{real}(c_i) = -2, \\
      \operatorname{real}(x_i) &\le& 0 \;&\text{if}\; &\operatorname{real}(c_i) = -1.
      \end{array}

   There is no constraint on :math:`x_i` if :math:`c_i = 0`. This
   routine returns a boolean assigned to ``SUNFALSE`` if any element
   failed the constraint test and assigned to ``SUNTRUE`` if all
   passed. It also sets a mask vector *m*, with elements equal to 1.0
   where the constraint test failed, and 0.0 where the test
   passed. This routine is used only for constraint checking.

   Usage:

   .. code-block:: c

      t = N_VConstrMask(c, x, m);

.. c:function:: sunrealtype N_VMinQuotient(N_Vector num, N_Vector denom)

   This routine returns the minimum real component of the quotients obtained by
   termwise dividing the elements of *n* by the elements in *d*:

   .. math::
      \min_{0\le i< n} \operatorname{real}\left(\frac{\text{num}_i}{\text{denom}_i}\right).

   A zero element in *denom* will be skipped.  If no such quotients
   are found, then the large value ``SUN_BIG_REAL`` (defined in the header
   file ``sundials_types.h``) is returned.

   Usage:

   .. code-block:: c

      minq = N_VMinQuotient(num, denom);


.. _NVectors.Ops.Precision:

Storage precision operations
----------------------------

These operations use :c:type:`SUNPrecision` format IDs from the
:ref:`precision format registry <SUNDIALS.SUNContext.PrecisionRegistry>`.
A descriptor does not imply that a vector backend supports the format.
The new APIs pass scalar data only by pointer, not by value; they do not
change the by-value scalar ABI. The optional operation slots
(``nvgetprecision``, ``nvclonewithprecision``, ``nvconvert``,
``nvgetarraypointerraw``, ``nvgetdevicearraypointerraw``,
``nvsetarraypointerraw``, and ``nvsetdevicearraypointerraw``) are appended
to ``N_Vector_Ops_``. Existing members retain their offsets, but the table
size changes. Rebuild custom implementations against the new headers. Use
:c:func:`N_VNewEmpty` to allocate a table with the optional slots initialized
to ``NULL`` and :c:func:`N_VCopyOps` to copy the full table in clone routines.

Composite backends that report ``SUN_PRECISION_COMPOSITE`` can implement
``nvhascomplexdata`` so real-default solvers can check their templates. The
callback returns whether any local child contains complex data. It must not
enter a collective. Real-default solvers reject composite templates without
this callback.

.. c:function:: SUNPrecision N_VGetPrecision(N_Vector v)

   Returns the vector's storage format ID. If *v*, its operations table, or
   its context is ``NULL``, returns ``SUN_PRECISION_NONE``. Otherwise, if
   ``nvgetprecision`` is absent, returns ``SUN_PRECISION_WORKING``.

.. c:function:: N_Vector N_VCloneWithPrecision(N_Vector v, SUNPrecision precision)

   Allocates a new vector with the requested storage format and the same
   context, without copying the entries. The target format must have a
   descriptor in the source context. If ``nvclonewithprecision`` is absent,
   the wrapper uses :c:func:`N_VClone` only when the target ID matches the
   source storage ID and the legacy clone slot is available.

   Returns ``NULL`` on failure. A ``NULL`` vector or context returns ``NULL``
   directly. A missing operations table is reported as ``SUN_ERR_ARG_CORRUPT``;
   an unregistered target or no applicable clone operation is reported as
   ``SUN_ERR_ARG_INCOMPATIBLE``. A dispatched clone reports its own errors.

.. c:function:: SUNErrCode N_VConvert(N_Vector source, N_Vector destination)

   Converts entries from *source* into the existing *destination*. The
   wrapper returns ``SUN_ERR_ARG_CORRUPT`` for a ``NULL`` vector, operations
   table, or context, and ``SUN_ERR_ARG_INCOMPATIBLE`` if either storage ID
   has no descriptor in its vector's context. After these checks, converting
   a vector to itself returns ``SUN_SUCCESS`` without dispatch.

   For distinct vectors, both must provide global and local length operations
   (otherwise ``SUN_ERR_NOT_IMPLEMENTED``), and both lengths must match
   (otherwise ``SUN_ERR_ARG_INCOMPATIBLE``). The wrapper then calls the
   destination's ``nvconvert`` with the source first and returns its status.
   If that slot is absent, equal storage IDs and the same non-``NULL``
   ``nvscale`` function on both vectors allow :c:func:`N_VScale` with a
   coefficient of one, returning ``SUN_SUCCESS``. Otherwise the wrapper
   returns ``SUN_ERR_ARG_INCOMPATIBLE``.

.. c:function:: void* N_VGetArrayPointerRaw(N_Vector v)
                void* N_VGetDeviceArrayPointerRaw(N_Vector v)

   Returns a borrowed pointer to host or device storage, respectively, or
   ``NULL`` if unavailable. Each getter calls its raw slot if present.
   Otherwise it uses the corresponding legacy getter only for
   ``SUN_PRECISION_WORKING`` storage. A ``NULL`` vector or operations table
   yields ``NULL``. These getters do not convert or move data; use the
   backend's storage layout, memory-space, and lifetime rules.

.. c:function:: SUNErrCode N_VSetArrayPointerRaw(void* data, N_Vector v)
                SUNErrCode N_VSetDeviceArrayPointerRaw(void* data, N_Vector v)

   Sets the host or device storage pointer, respectively, without changing
   the vector's format or converting data. Supply storage appropriate for
   the backend, memory space, and format. Ownership and pointer validity
   requirements are backend-specific.

   A ``NULL`` vector or operations table returns ``SUN_ERR_ARG_CORRUPT``.
   If the corresponding raw setter is present, its status is returned.
   Otherwise, the legacy setter is used only for ``SUN_PRECISION_WORKING``
   storage, in which case the wrapper returns ``SUN_SUCCESS``. If neither
   setter applies, it returns ``SUN_ERR_NOT_IMPLEMENTED``.

.. c:function:: float* N_VGetArrayPointerSingle(N_Vector v)
                double* N_VGetArrayPointerDouble(N_Vector v)
                suncomplexfloat* N_VGetArrayPointerComplexSingle(N_Vector v)
                suncomplexdouble* N_VGetArrayPointerComplexDouble(N_Vector v)
                float* N_VGetDeviceArrayPointerSingle(N_Vector v)
                double* N_VGetDeviceArrayPointerDouble(N_Vector v)
                suncomplexfloat* N_VGetDeviceArrayPointerComplexSingle(N_Vector v)
                suncomplexdouble* N_VGetDeviceArrayPointerComplexDouble(N_Vector v)

   Typed host and device getters require an exact storage ID match:
   ``SUN_PRECISION_SINGLE``, ``SUN_PRECISION_DOUBLE``,
   ``SUN_PRECISION_COMPLEX_SINGLE``, or ``SUN_PRECISION_COMPLEX_DOUBLE``,
   respectively. For an exact match, the corresponding raw getter supplies
   the borrowed pointer, which may still be ``NULL``. A ``NULL`` vector or
   operations table returns ``NULL``; a format mismatch reports
   ``SUN_ERR_ARG_INCOMPATIBLE`` and returns ``NULL``. No conversion occurs.

   In ``<sundials/sundials_nvector.hpp>``, ``sundials::GetArrayPointer<T>``
   and ``sundials::GetDeviceArrayPointer<T>`` have the same behavior and
   support only ``float``, ``double``, ``suncomplexfloat``, and
   ``suncomplexdouble``.

The borrowed-buffer constructors ``N_VMakeWithPrecision_Serial``,
``N_VMakeWithPrecision_Cuda``, ``N_VMakeManagedWithPrecision_Cuda``,
``N_VMakeWithPrecision_Hip``, and ``N_VMakeManagedWithPrecision_Hip`` accept
only ``SUN_PRECISION_WORKING``. CUDA and HIP remain real-only. An unsupported
format reports ``SUN_ERR_ARG_INCOMPATIBLE`` and returns ``NULL``. The caller
retains ownership of the supplied storage: a host buffer for Serial, host
and device buffers for CUDA and HIP Make, or one managed buffer for the
MakeManaged variants. These constructors do not add support for any new
storage formats. Check getter results for ``NULL`` before using them.


.. _NVectors.Ops.Fused:

Fused operations
----------------

The following fused vector operations are *optional*. These
operations are intended to increase data reuse, reduce parallel
communication on distributed memory systems, and lower the number of
kernel launches on systems with accelerators. If a particular NVECTOR
implementation defines one of the fused vector operations as
``NULL``, the NVECTOR interface will call one of the above standard
vector operations as necessary.  As above, for each operation, we give
the name, usage of the function, and a description of its mathematical
operations below.


.. c:function:: SUNErrCode N_VLinearCombination(int nv, sunscalartype* c, N_Vector* X, N_Vector z)

   This routine computes the linear combination of *nv* vectors with :math:`n` elements:

   .. math::
      z_i = \sum_{j=0}^{nv-1} c_j x_{j,i}, \quad i=0,\ldots,n-1,

   where :math:`c` is an array of :math:`nv` scalars, :math:`x_j` is a
   vector in the vector array *X*, and *z* is the output
   vector. If the output vector *z* is one of the vectors in *X*, then
   it *must* be the first vector in the vector array. The operation returns a :c:type:`SUNErrCode`.

   Usage:

   .. code-block:: c

      retval = N_VLinearCombination(nv, c, X, z);


.. c:function:: SUNErrCode N_VScaleAddMulti(int nv, sunscalartype* c, N_Vector x, N_Vector* Y, N_Vector* Z)

   This routine scales and adds one vector to *nv* vectors with :math:`n` elements:

   .. math::
      z_{j,i} = c_j x_i + y_{j,i}, \quad j=0,\ldots,nv-1 \quad i=0,\ldots,n-1,

   where *c* is an array of scalars, *x* is a vector, :math:`y_j` is a
   vector in the vector array *Y*, and :math:`z_j` is an output vector
   in the vector array *Z*. The operation returns a :c:type:`SUNErrCode`.

   Usage:

   .. code-block:: c

      retval = N_VScaleAddMulti(nv, c, x, Y, Z);


.. c:function:: SUNErrCode N_VDotProdMulti(int nv, N_Vector x, N_Vector* Y, sunscalartype* d)

   This routine computes the inner product of *nv* vectors from *Y* with a vector *x*, where
   all vectors have :math:`n` elements:

   .. math::
      d_j = \sum_{i=0}^{n-1} \overline{y}_{j,i} x_i, \quad j=0,\ldots,nv-1,

   where *d* is an array of scalars containing the computed inner
   products, :math:`y_j` is a vector from the vector
   array *Y*, and *x* is a vector. The operation returns a :c:type:`SUNErrCode`.

   Usage:

   .. code-block:: c

      retval = N_VDotProdMulti(nv, x, Y, d);

   .. note::

      The call order for :c:func:`N_VDotProdMulti` is somewhat inconsistent with
      :c:func:`N_VDotProd` when the vectors contain complex numbers, since conjugation
      in :c:func:`N_VDotProdMulti` occurs on the entries of *Y* instead of *x*.


.. _NVectors.Ops.Array:

Vector array operations
-----------------------

The following vector array operations are also *optional*. As with the
fused vector operations, these are intended to increase data reuse,
reduce parallel communication on distributed memory systems, and lower
the number of kernel launches on systems with accelerators. If a
particular NVECTOR implementation defines one of the fused or vector
array operations as ``NULL``, the NVECTOR interface will call one of
the above standard vector operations as necessary.  As above, for each
operation, we give the name, usage of the function, and a description
of its mathematical operations below.


.. c:function:: SUNErrCode N_VLinearSumVectorArray(int nv, sunscalartype a, N_Vector X, sunscalartype b, N_Vector* Y, N_Vector* Z)

   This routine computes the linear sum of two vector arrays of *nv* vectors with :math:`n` elements:

   .. math::
      z_{j,i} = a x_{j,i} + b y_{j,i}, \quad i=0,\ldots,n-1 \quad j=0,\ldots,nv-1,

   where *a* and *b* are scalars, :math:`x_j` and :math:`y_j` are
   vectors in the vector arrays *X* and *Y* respectively, and
   :math:`z_j` is a vector in the output vector array *Z*. The operation returns a :c:type:`SUNErrCode`.

   Usage:

   .. code-block:: c

      retval = N_VLinearSumVectorArray(nv, a, X, b, Y, Z);


.. c:function:: SUNErrCode N_VScaleVectorArray(int nv, sunscalartype* c, N_Vector* X, N_Vector* Z)

   This routine scales each element in a vector of :math:`n` elements
   in a vector array of *nv* vectors by a potentially different constant:

   .. math::
      z_{j,i} = c_j x_{j,i}, \quad i=0,\ldots,n-1 \quad j=0,\ldots,nv-1,

   where *c* is an array of scalars, :math:`x_j` is a vector in the
   vector array *X*, and :math:`z_j` is a vector in the output vector
   array *Z*. The operation returns a :c:type:`SUNErrCode`.

   Usage:

   .. code-block:: c

      retval = N_VScaleVectorArray(nv, c, X, Z);


.. c:function:: SUNErrCode N_VConstVectorArray(int nv, sunscalartype c, N_Vector* Z)

   This routine sets each element in a vector of :math:`n` elements in
   a vector array of *nv* vectors to the same value:

   .. math::
      z_{j,i} = c, \quad i=0,\ldots,n-1 \quad j=0,\ldots,nv-1,

   where *c* is a scalar and :math:`z_j` is a vector in the vector
   array *Z*. The operation returns a :c:type:`SUNErrCode`.

   Usage:

   .. code-block:: c

      retval = N_VConstVectorArray(nv, c, Z);


.. c:function:: SUNErrCode N_VWrmsNormVectorArray(int nv, N_Vector* X, N_Vector* W, sunrealtype* m)

   This routine computes the weighted root mean square norm of each
   vector in a vector array:

   .. math::
      m_j = \left( \frac1n \sum_{i=0}^{n-1} |x_{j,i}|^2 w_{j,i}^2\right)^{1/2}, \quad j=0,\ldots,nv-1,

   where :math:`x_j` is a vector in the vector array *X*, :math:`w_j`
   is a positive weight vector in the vector array *W*, and *m* is the output
   array of scalars containing the computed norms. The operation returns a :c:type:`SUNErrCode`.

   Usage:

   .. code-block:: c

      retval = N_VWrmsNormVectorArray(nv, X, W, m);


.. c:function:: SUNErrCode N_VWrmsNormMaskVectorArray(int nv, N_Vector* X, N_Vector* W, N_Vector id, sunrealtype* m)

   This routine computes the masked weighted root mean square norm of
   each vector in a vector array:

   .. math::
      m_j = \left( \frac1n \sum_{i=0}^{n-1} |x_{j,i}|^2 \left(w_{j,i} H(id_i)\right)^2 \right)^{1/2}, \quad j=0,\ldots,nv-1,

   where :math:`H(id_i)=1` if :math:`\operatorname{real}(id_i) > 0` and is
   zero otherwise, :math:`x_j` is a vector in the vector array *X*, :math:`w_j`
   is a positive weight vector in the vector array *W*, *id* is the mask vector,
   and *m* is the output array of scalars containing the computed
   norms. The operation returns a :c:type:`SUNErrCode`.

   Usage:

   .. code-block:: c

      retval = N_VWrmsNormMaskVectorArray(nv, X, W, id, m);


.. c:function:: SUNErrCode N_VScaleAddMultiVectorArray(int nv, int nsum, sunscalartype* c, N_Vector* X, N_Vector** YY, N_Vector** ZZ)

   This routine scales and adds a vector array of *nv* vectors to
   *nsum* other vector arrays:

   .. math::
      z_{k,j,i} = c_k x_{j,i} + y_{k,j,i}, \quad i=0,\ldots,n-1 \quad j=0,\ldots,nv-1, \quad k=0,\ldots,nsum-1

   where *c* is an array of scalars, :math:`x_j` is a vector in the
   vector array *X*, :math:`y_{k,j}` is a vector in the array of
   vector arrays *YY*, and :math:`z_{k,j}` is an output vector in the
   array of vector arrays *ZZ*. The operation returns a :c:type:`SUNErrCode`.

   Usage:

   .. code-block:: c

      retval = N_VScaleAddMultiVectorArray(nv, nsum, c, x, YY, ZZ);


.. c:function:: SUNErrCode N_VLinearCombinationVectorArray(int nv, int nsum, sunscalartype* c, N_Vector** XX, N_Vector* Z)

   This routine computes the linear combination of *nsum* vector
   arrays containing *nv* vectors:

   .. math::
      z_{j,i} = \sum_{k=0}^{nsum-1} c_k x_{k,j,i}, \quad i=0,\ldots,n-1 \quad j=0,\ldots,nv-1,

   where *c* is an array of scalars, :math:`x_{k,j}` is a vector in
   array of vector arrays *XX*, and :math:`z_{j,i}` is an output
   vector in the vector array *Z*. If the output vector array is one
   of the vector arrays in *XX*, it *must* be the first vector array
   in *XX*. The operation returns a :c:type:`SUNErrCode`.

   Usage:

   .. code-block:: c

      retval = N_VLinearCombinationVectorArray(nv, nsum, c, XX, Z);


.. _NVectors.Ops.Local:

Local reduction operations
--------------------------

The following local reduction operations are also *optional*. As with
the fused and vector array operations, these are intended to reduce
parallel communication on distributed memory systems. If an NVECTOR
implementation defines a local reduction operation as ``NULL``, that
operation is unavailable unless a fallback is documented below. As above,
for each operation, we give
the name, usage of the function, and a description of its mathematical
operations below.


.. c:function:: SUNErrCode N_VDotProdLocalReal(N_Vector x, N_Vector y, sunrealtype* result)

   This routine stores the real part of the MPI task-local portion of the
   Hermitian inner product of *x* and *y* in *result* and returns a
   :c:type:`SUNErrCode`:

   .. math::
      d=\operatorname{Re}\left(\sum_{i=0}^{n_{local}-1} \overline{x}_i y_i\right),

   where :math:`n_{local}` corresponds to the number of components in
   the vector on this MPI task (or :math:`n_{local}=n` for MPI-unaware
   applications). Conjugation is applied to *x*. The result type is always
   :c:type:`sunrealtype`, in both real and complex scalar configurations.
   Implementations provide this explicit-real operation through ``nvdotprodlocalreal``.
   Backend-suffixed functions (for example, ``N_VDotProdLocalReal_Parallel(x, y)``)
   and this slot still return :c:type:`sunrealtype` directly. The generic wrapper
   returns ``SUN_SUCCESS`` after storing the backend result in *result*. A
   failure that a composite vector reports through the :c:type:`SUNContext`
   during the slot call is returned as the status.
   If ``nvdotprodlocalreal`` is NULL, the generic wrapper falls back to the
   ``nvdotprodlocal`` slot and stores the real part of its result, which is
   the exact real local dot for every format. It stores *result* only on
   ``SUN_SUCCESS`` and propagates any error from that slot. If both slots are
   NULL, it returns ``SUN_ERR_NOT_IMPLEMENTED`` without modifying *result*,
   regardless of whether error checks are enabled. A NULL *result* returns
   ``SUN_ERR_ARG_CORRUPT``. Check the returned status before using *result*.

   Usage:

   .. code-block:: c

      sunrealtype d;
      SUNErrCode retval = N_VDotProdLocalReal(x, y, &d);
      if (retval != SUN_SUCCESS) { return retval; }

   The Python adapter keeps the two-argument ``N_VDotProdLocalReal(x, y)``
   interface: it returns a Python ``float`` on success and converts a non-success
   C status to an exception, rather than returning the status or an output tuple.

.. c:function:: SUNErrCode N_VDotProdLocal(N_Vector x, N_Vector y, sunscalartype* result)

   Stores the scalar-typed MPI task-local Hermitian inner product in *result*
   and returns a :c:type:`SUNErrCode`. The result is real or complex according
   to the configured :c:type:`sunscalartype`. Implementations provide this
   operation through ``nvdotprodlocal`` in *y*'s operations table. If that
   slot is ``NULL``, the generic implementation falls back to the
   ``nvdotprodlocalreal`` slot only when both vectors have the same recognized
   real storage format, as in :c:func:`N_VDotProd`. It stores the real result
   in *result* only on ``SUN_SUCCESS`` and propagates any error from that
   slot. Otherwise it returns ``SUN_ERR_NOT_IMPLEMENTED`` without modifying
   *result*. A NULL *result* returns ``SUN_ERR_ARG_CORRUPT``.

   .. math::
      d = \sum_{i=0}^{n_{local}-1} \overline{x}_i y_i.

   Conjugation is applied to *x*. Check the returned status before using
   *result*.

   Usage:

   .. code-block:: c

      sunscalartype d;
      SUNErrCode retval = N_VDotProdLocal(x, y, &d);

   For a real result instead of the former two-argument, real-returning local
   interface, use :c:func:`N_VDotProdLocalReal` with a :c:type:`sunrealtype`
   output pointer and check its status.


.. c:function:: sunbooleantype N_VSupportsDotProdLocal(N_Vector v)

   Returns ``SUNTRUE`` if :c:func:`N_VDotProdLocal` can be computed for
   vectors with the operations and storage format of *v*: the
   ``nvdotprodlocal`` slot is set, or the ``nvdotprodlocalreal`` slot is set
   and *v* stores a recognized real format. This is the same rule as
   :c:func:`N_VSupportsDotProd`, applied to the local slots. Returns
   ``SUNFALSE`` for a NULL vector or operations table. This query is not
   collective.

   .. versionadded:: x.y.z


.. c:function:: sunrealtype N_VMaxNormLocal(N_Vector x)

   This routine computes the MPI task-local portion of the maximum
   norm of the NVECTOR *x*:

   .. math::
      m = \max_{0\le i< n_{local}} | x_i |,

   where :math:`n_{local}` corresponds to the number of components in
   the vector on this MPI task (or :math:`n_{local}=n` for MPI-unaware
   applications).

   Usage:

   .. code-block:: c

      m = N_VMaxNormLocal(x);


.. c:function:: sunrealtype N_VMinLocal(N_Vector x)

   This routine computes the smallest real element of the MPI task-local
   portion of the NVECTOR *x*:

   .. math::
      m = \min_{0\le i< n_{local}} \operatorname{real}(x_i),

   where :math:`n_{local}` corresponds to the number of components in
   the vector on this MPI task (or :math:`n_{local}=n` for MPI-unaware
   applications).

   Usage:

   .. code-block:: c

      m = N_VMinLocal(x);


.. c:function:: sunrealtype N_VL1NormLocal(N_Vector x)

   This routine computes the MPI task-local portion of the :math:`l_1`
   norm of the ``N_Vector`` *x*:

   .. math::
      n = \sum_{i=0}^{n_{local}-1} | x_i |,

   where :math:`n_{local}` corresponds to the number of components in
   the vector on this MPI task (or :math:`n_{local}=n` for MPI-unaware
   applications).

   Usage:

   .. code-block:: c

      n = N_VL1NormLocal(x);


.. c:function:: sunrealtype N_VWSqrSumLocal(N_Vector x, N_Vector w)

   This routine computes the MPI task-local portion of the weighted
   squared sum of the NVECTOR *x* with positive, real-valued weight
   vector *w*:

   .. math::
      s = \sum_{i=0}^{n_{local}-1} |x_i|^2 w_i^2,

   where :math:`n_{local}` corresponds to the number of components in
   the vector on this MPI task (or :math:`n_{local}=n` for MPI-unaware
   applications).

   Usage:

   .. code-block:: c

      s = N_VWSqrSumLocal(x, w);


.. c:function:: sunrealtype N_VWSqrSumMaskLocal(N_Vector x, N_Vector w, N_Vector id)

   This routine computes the MPI task-local portion of the weighted
   squared sum of the NVECTOR *x* with positive weight vector *w* built using
   only the elements of *x* corresponding to positive real elements of the NVECTOR
   *id*:

   .. math::
      m = \sum_{i=0}^{n_{local}-1} |x_i|^2 (w_i H(id_i))^2,

   where

   .. math::
      H(\alpha) = \begin{cases} 1 & \operatorname{real}(\alpha) > 0 \\ 0 & \operatorname{real}(\alpha) \leq 0 \end{cases}

   and :math:`n_{local}` corresponds to the number of components in
   the vector on this MPI task (or :math:`n_{local}=n` for MPI-unaware
   applications).

   Usage:

   .. code-block:: c

      s = N_VWSqrSumMaskLocal(x, w, id);


.. c:function:: sunbooleantype N_VInvTestLocal(N_Vector x)

   This routine sets the MPI task-local components of the
   NVECTOR *z* to be the inverses of the components of the NVECTOR
   *x*, with prior testing for zero values:

   .. math::
      z_i = \frac{1}{x_i}, \: i=0,\ldots,n_{local}-1

   where :math:`n_{local}` corresponds to the number of components in
   the vector on this MPI task (or :math:`n_{local}=n` for MPI-unaware
   applications).  This routine returns a boolean assigned to
   ``SUNTRUE`` if all task-local components of *x* are nonzero
   (successful inversion) and returns ``SUNFALSE`` otherwise.

   Usage:

   .. code-block:: c

      t = N_VInvTestLocal(x);


.. c:function:: sunbooleantype N_VConstrMaskLocal(N_Vector c, N_Vector x, N_Vector m)

   Performs the following constraint tests based on the values in
   :math:`c_i`:

   .. math::
      \begin{array}{rllll}
      \operatorname{real}(x_i) &>& 0 \;&\text{if}\; &\operatorname{real}(c_i) = 2, \\
      \operatorname{real}(x_i) &\ge& 0 \;&\text{if}\; &\operatorname{real}(c_i) = 1, \\
      \operatorname{real}(x_i) &<& 0 \;&\text{if}\; &\operatorname{real}(c_i) = -2, \\
      \operatorname{real}(x_i) &\le& 0 \;&\text{if}\; &\operatorname{real}(c_i) = -1.
      \end{array}

   for all MPI task-local components of the vectors.
   This routine returns a boolean assigned to ``SUNFALSE`` if any
   task-local element failed the constraint test and assigned to
   ``SUNTRUE`` if all passed.  It also sets a mask vector *m*, with
   elements equal to 1.0 where the constraint test failed, and 0.0
   where the test passed.  This routine is used only for constraint
   checking.

   Usage:

   .. code-block:: c

      t = N_VConstrMaskLocal(c, x, m);


.. c:function:: sunrealtype N_VMinQuotientLocal(N_Vector num, N_Vector denom)

   This routine returns the minimum real component of the quotients obtained
   by term-wise dividing :math:`num_i` by :math:`denom_i`, for all MPI
   task-local components of the vectors.  A zero element in *denom*
   will be skipped. If no such quotients are found, then the large value
   ``SUN_BIG_REAL`` (defined in the header file ``sundials_types.h``)
   is returned.

   Usage:

   .. code-block:: c

      minq = N_VMinQuotientLocal(num, denom);


.. _NVectors.Ops.SingleBufferReduction:

Single Buffer Reduction Operations
----------------------------------

The following *optional* operations are used to combine separate reductions into
a single MPI call by splitting the local computation and communication into
separate functions. These operations are used in low-synchronization
orthogonalization methods to reduce the number of ``MPI_Allreduce`` calls. If a
particular NVECTOR implementation does not define these operations additional
communication will be required.

.. c:function:: SUNErrCode N_VDotProdMultiLocal(int nv, N_Vector x, N_Vector* Y, sunscalartype* d)

   This routine computes the MPI task-local portion of the inner product of *nv* vectors
   :math:`y_j` with a vector :math:`x`:

   .. math::
      d_j = \sum_{i=0}^{n_{local}-1} \overline{y}_{j,i} x_i, \quad j=0,\ldots,nv-1,

   where :math:`d` is an array of scalars containing the computed inner products,
   :math:`y_j` is a vector in the vector array *Y*, :math:`x` is a vector, and
   :math:`n_{local}` corresponds to the number of components in the vector on
   this MPI task. The operation returns a :c:type:`SUNErrCode`.

   Usage:

   .. code-block:: c

      retval = N_VDotProdMultiLocal(nv, x, Y, d);

   If the fused local operation is unavailable, the generic implementation uses
   scalar local dot products and returns the first error. It conjugates each
   vector in *Y*, matching the fused operation. If neither the fused nor the
   scalar local operation is available, the wrapper uses *x*'s
   ``nvdotprodlocalreal`` only if that slot exists and *x* and every vector in
   *Y* have the same real storage format.
   If these requirements are not met, it returns ``SUN_ERR_NOT_IMPLEMENTED``
   without modifying any entry of *d*.

   .. note::

      The call order for :c:func:`N_VDotProdMultiLocal` is somewhat inconsistent with
      :c:func:`N_VDotProdLocal` when the vectors contain complex numbers, since conjugation
      in :c:func:`N_VDotProdMultiLocal` occurs on the entries of *Y* instead of *x*.


.. c:function:: SUNErrCode N_VDotProdMultiAllReduce(int nv, N_Vector x, sunscalartype* d)

   This routine combines the MPI task-local portions of the inner product of a
   vector :math:`x` with *nv* vectors:

   .. code-block:: c

      retval = MPI_Allreduce(MPI_IN_PLACE, d, nv, MPI_SUNSCALARTYPE, MPI_SUM, comm)

   where *d* is an array of *nv* scalars containing the local contributions to
   the inner products and *comm* is the MPI communicator associated with the vector
   *x*. The operation returns a :c:type:`SUNErrCode`.

   Usage:

   .. code-block:: c

      retval = N_VDotProdMultiAllReduce(nv, x, d);


.. _NVectors.Ops.Complex:

Complex operations
------------------

These operations are declared in ``sundials/sundials_nvector.h`` and are
available in both REAL and COMPLEX builds. They return :c:type:`SUNErrCode`
and use :c:type:`SUNComplexCoefficient` for by-value coefficients and
``suncomplextype*`` for coefficient arrays and results, independent of
:c:type:`sunscalartype`. The corresponding regular operations are unchanged.

A dedicated complex operation slot takes precedence over fallback, and its
status is returned without retrying the regular operation. The optional slots
are appended to ``N_Vector_Ops_``; existing member offsets are unchanged, but
the table is larger. Rebuild custom modules against the new headers and use
:c:func:`N_VNewEmpty` to allocate and initialize the table and
:c:func:`N_VCopyOps` to copy it when cloning.

Without a dedicated slot, COMPLEX builds use the corresponding regular
operation with complex values unchanged. In REAL builds, fallback is available
only when every vector operand (including outputs and array entries) has a
registered storage format in the real domain. Unsupported or unregistered
domains return ``SUN_ERR_NOT_IMPLEMENTED`` before any vector or result buffer
is modified, even when error checks are disabled. The real-domain check does
not replace the regular operation's format compatibility requirements.
Fallback uses only the real part of each coefficient; discarding a nonzero
imaginary part logs a warning when :cmakeop:`SUNDIALS_ENABLE_ERROR_CHECKS` is
enabled. If there is no applicable regular operation, the wrapper returns
``SUN_ERR_NOT_IMPLEMENTED``. Status-returning fallback operations propagate
their status.

Elementwise and fused operations
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. c:function:: SUNErrCode N_VLinearSumComplex(SUNComplexCoefficient a, N_Vector x, SUNComplexCoefficient b, N_Vector y, N_Vector z)

   Computes :math:`z \gets ax + by` as in :c:func:`N_VLinearSum`.

.. c:function:: SUNErrCode N_VScaleComplex(SUNComplexCoefficient c, N_Vector x, N_Vector z)

   Computes :math:`z \gets cx` as in :c:func:`N_VScale`.

.. c:function:: SUNErrCode N_VConstComplex(SUNComplexCoefficient c, N_Vector z)

   Fills *z* with *c* as in :c:func:`N_VConst`.

.. c:function:: SUNErrCode N_VAddConstComplex(N_Vector x, SUNComplexCoefficient b, N_Vector z)

   Adds *b* to every entry of *x*, storing the result in *z*, as in
   :c:func:`N_VAddConst`.

.. c:function:: SUNErrCode N_VLinearCombinationComplex(int nvec, suncomplextype* c_1d, N_Vector* X_1d, N_Vector z)

   Combines *nvec* input vectors using *nvec* coefficients, as in
   :c:func:`N_VLinearCombination`.

.. c:function:: SUNErrCode N_VScaleAddMultiComplex(int nvec, suncomplextype* a_1d, N_Vector x, N_Vector* Y_1d, N_Vector* Z_1d)

   Computes ``Z_1d[j] = a_1d[j] * x + Y_1d[j]`` for *nvec* coefficients and
   vector pairs, as in :c:func:`N_VScaleAddMulti`.

Dot products and reductions
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Dot-product wrappers write their results only on ``SUN_SUCCESS``. In REAL
fallback, computed dot products are promoted to :c:type:`suncomplextype`
with zero imaginary part. The allreduce instead preserves both components of
the supplied local contributions.

.. c:function:: SUNErrCode N_VDotProdComplex(N_Vector x, N_Vector y, suncomplextype* result)

   Stores one global Hermitian inner product, conjugating *x* as in
   :c:func:`N_VDotProd`.

.. c:function:: SUNErrCode N_VDotProdLocalComplex(N_Vector x, N_Vector y, suncomplextype* result)

   Stores one task-local Hermitian inner product without a collective,
   conjugating *x* as in :c:func:`N_VDotProdLocal`.

.. c:function:: SUNErrCode N_VDotProdMultiComplex(int nvec, N_Vector x, N_Vector* Y_1d, suncomplextype* dotprods_1d)

   Stores *nvec* global inner products for the *nvec* vectors in *Y_1d*.
   Conjugates each ``Y_1d[j]``, not *x*, as in :c:func:`N_VDotProdMulti`.

.. c:function:: SUNErrCode N_VDotProdMultiLocalComplex(int nvec, N_Vector x, N_Vector* Y_1d, suncomplextype* dotprods_1d)

   Stores *nvec* task-local inner products without a collective. Conjugates
   each ``Y_1d[j]``, not *x*, as in :c:func:`N_VDotProdMultiLocal`.

.. c:function:: SUNErrCode N_VDotProdMultiAllReduceComplex(int nvec_total, N_Vector x, suncomplextype* sum_1d)

   Sums the *nvec_total* complex entries of *sum_1d* across the communicator
   associated with *x*, replacing them on success as in
   :c:func:`N_VDotProdMultiAllReduce`. This operation does not compute dot
   products or apply conjugation. In REAL fallback it uses a single real
   collective with count ``2 * nvec_total`` to reduce both components, even
   when the local imaginary parts are zero. If the doubled count would
   exceed ``INT_MAX``, it returns ``SUN_ERR_ARG_OUTOFRANGE`` before reducing.

Vector-array operations
~~~~~~~~~~~~~~~~~~~~~~~

One-dimensional vector arrays contain *nvec* vectors. Two-dimensional vector
arrays are indexed ``[sum][vector]`` and contain *nsum* arrays of *nvec* vectors.

.. c:function:: SUNErrCode N_VLinearSumVectorArrayComplex(int nvec, SUNComplexCoefficient a, N_Vector* X_1d, SUNComplexCoefficient b, N_Vector* Y_1d, N_Vector* Z_1d)

   Applies :c:func:`N_VLinearSumVectorArray` with the same *a* and *b* for
   all vector pairs.

.. c:function:: SUNErrCode N_VScaleVectorArrayComplex(int nvec, suncomplextype* c_1d, N_Vector* X_1d, N_Vector* Z_1d)

   Applies :c:func:`N_VScaleVectorArray` with one coefficient per vector.

.. c:function:: SUNErrCode N_VConstVectorArrayComplex(int nvec, SUNComplexCoefficient c, N_Vector* Z_1d)

   Applies :c:func:`N_VConstVectorArray` with the same constant for all vectors.

.. c:function:: SUNErrCode N_VScaleAddMultiVectorArrayComplex(int nvec, int nsum, suncomplextype* a_1d, N_Vector* X_1d, N_Vector** Y_2d, N_Vector** Z_2d)

   Uses *nsum* coefficients, one per row of *Y_2d* and *Z_2d*, as in
   :c:func:`N_VScaleAddMultiVectorArray`.

.. c:function:: SUNErrCode N_VLinearCombinationVectorArrayComplex(int nvec, int nsum, suncomplextype* c_1d, N_Vector** X_2d, N_Vector* Z_1d)

   Combines the rows of *X_2d* into *Z_1d* using *nsum* coefficients, as in
   :c:func:`N_VLinearCombinationVectorArray`. If *Z_1d* aliases an input row,
   it must be the first row.


.. _NVectors.Ops.Exchange:

Exchange operations
-------------------

The following vector exchange operations are also *optional* and are
intended only for use when interfacing with the XBraid library for
parallel-in-time integration. In that setting these operations are
required but are otherwise unused by SUNDIALS packages and may be set
to ``NULL``. For each operation, we give the function signature, a
description of the expected behavior, and an example of the function
usage.


.. c:function:: SUNErrCode N_VBufSize(N_Vector x, sunindextype *size)

   This routine returns the buffer size need to exchange in the data in the
   vector *x* between computational nodes.

   Usage:

   .. code-block:: c

      flag = N_VBufSize(x, &buf_size)


.. c:function:: SUNErrCode N_VBufPack(N_Vector x, void *buf)

   This routine fills the exchange buffer *buf* with the vector data in *x*.

   Usage:

   .. code-block:: c

      flag = N_VBufPack(x, &buf)


.. c:function:: SUNErrCode N_VBufUnpack(N_Vector x, void *buf)

   This routine unpacks the data in the exchange buffer *buf* into the vector
   *x*.

   Usage:

   .. code-block:: c

      flag = N_VBufUnpack(x, buf)


.. _NVectors.Ops.Print:

Output operations
-----------------

The following optional vector operations are for writing vector data either to
``stdout`` or to a given file.

.. c:function:: void N_VPrint(N_Vector x)

   This routine prints vector data to ``stdout``

   Usage:

   .. code-block:: c

      N_VPrint(x);

.. c:function:: void N_VPrintFile(N_Vector x, FILE* file)

   This routine writes vector data to the given file pointer.

   Usage:

   .. code-block:: c

      FILE* fp = fopen("vector_data.txt", "w");
      N_VPrintFile(x, fp);
      fclose(fp);
