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

.. _NVectors.NVSerial:

The NVECTOR_SERIAL Module
=========================

NVECTOR_SERIAL is the serial implementation of the NVECTOR module provided
with SUNDIALS. Its content type, ``N_VectorContent_Serial``, is opaque. Use
the public functions below rather than accessing the ``N_Vector`` content
directly.

The header file to be included when using this module is ``nvector_serial.h``.
The installed module library to link to is
``libsundials_nvecserial.lib`` where ``.lib`` is typically ``.so`` for
shared libraries and ``.a`` for static libraries.

Accessing Serial vector data
----------------------------

Use :c:func:`N_VGetLength` to query the vector length and
:c:func:`N_VGetArrayPointer` to obtain a pointer to the contiguous
:c:type:`sunscalartype` array in the configured working format. The pointer
may be ``NULL`` if no array is attached. When looping over the elements,
obtain the pointer once and use zero-based C indexing to read or write
``v_data[i]``. This does not transfer ownership of the array.

Use :c:func:`N_VGetOwnData_Serial` to query whether the vector owns its array.
Use :c:func:`N_VReplaceArrayPointer_Serial` to replace the backing array of a
working-format vector, or :c:func:`N_VReplaceArrayPointerRaw_Serial` for any
compiled storage format. Unlike :c:func:`N_VSetArrayPointer`, these functions
release any previous owned storage when installing a different pointer and
make the vector borrow the new array.


.. _NVectors.NVSerial.Functions:

NVECTOR_SERIAL functions
------------------------

The NVECTOR_SERIAL module defines serial implementations of all vector
operations listed in :numref:`NVectors.Ops.Standard`,
:numref:`NVectors.Ops.Fused`, :numref:`NVectors.Ops.Array`, and
:numref:`NVectors.Ops.Local`. These operations are invoked through the generic
functions in those sections. The standard operations are callable through the
Fortran 2003 interface by prepending an ``F`` to the generic function name
(e.g., ``FN_VDestroy``).

The module NVECTOR_SERIAL provides the following additional
user-callable routines:

.. c:function:: N_Vector N_VNewWithPrecision_Serial(sunindextype length, SUNPrecision precision, SUNContext sunctx)

   Allocates a Serial vector in a compiled storage format. Select additional
   single, double, complex single, and complex double formats with
   ``SUNDIALS_SERIAL_PRECISIONS``. Unavailable formats return ``NULL`` and
   report ``SUN_ERR_ARG_INCOMPATIBLE``. The existing constructor still creates
   vectors at working precision.

   In builds that enable additional formats, Serial arithmetic can combine
   compatible vectors of different formats. Computation accounts for the
   operands and destination; the result is rounded on store. Real values may
   be promoted to complex. Operations writing a complex-valued result require
   complex storage; explicitly real reductions and magnitudes are supported.
   Legacy typed array access is restricted to the working format. A packed
   buffer has no format header and requires a matching destination format.

.. c:function:: N_Vector N_VNew_Serial(sunindextype vec_length, SUNContext sunctx)

   This function creates a serial ``N_Vector`` and allocates its data array
   for *vec_length* elements. The vector owns the array.


.. c:function:: N_Vector N_VNewEmpty_Serial(sunindextype vec_length, SUNContext sunctx)

   This function creates a new serial ``N_Vector`` with an empty
   (``NULL``) data array.


.. c:function:: N_Vector N_VMake_Serial(sunindextype vec_length, sunscalartype* v_data, SUNContext sunctx)

   This function creates a serial vector that borrows the user-provided
   data array, *v_data*. The caller must keep the array valid while the
   vector uses it and is responsible for releasing it.


.. c:function:: sunbooleantype N_VGetOwnData_Serial(N_Vector v)

   Returns ``SUNTRUE`` if the Serial vector owns its data array and
   ``SUNFALSE`` otherwise.


.. c:function:: SUNErrCode N_VReplaceArrayPointer_Serial(sunscalartype* v_data, N_Vector v)

   Attach a caller-owned array to a Serial vector without changing its length
   or copying elements. The array must have room for the vector's elements;
   ``NULL`` is allowed only for a zero-length vector.

   Passing the current pointer leaves both the array and its ownership
   unchanged. Otherwise, the vector releases its previous array if it owned
   it and borrows *v_data*. The replacement must not point into an owned
   array that will be released. The caller must keep the borrowed array valid
   while the vector uses it and is responsible for releasing it.

   A ``NULL`` *v_data* for a nonempty vector returns ``SUN_ERR_ARG_CORRUPT``
   and leaves the vector unchanged. This differs from
   :c:func:`N_VReplaceArrayPointer_Cuda`, where ``NULL`` detaches (and, if
   owned, releases) the host or device array.

   Returns ``SUN_SUCCESS`` on success or a :c:type:`SUNErrCode` on failure.


.. c:function:: SUNErrCode N_VReplaceArrayPointerRaw_Serial(void* v_data, N_Vector v)

   Format-independent version of :c:func:`N_VReplaceArrayPointer_Serial`. The
   replacement may have any compiled storage format and follows the same
   ownership rules. ``NULL`` is allowed only for a zero-length vector.

   Returns ``SUN_SUCCESS`` on success or a :c:type:`SUNErrCode` on failure.


By default all fused and vector array operations are disabled in the NVECTOR_SERIAL
module. The following additional user-callable routines are provided to
enable or disable fused and vector array operations for a specific vector. To
ensure consistency across vectors it is recommended to first create a vector
with :c:func:`N_VNew_Serial`, enable/disable the desired operations for that vector
with the functions below, and create any additional vectors from that vector
using :c:func:`N_VClone`. This guarantees that the new vectors will have the same
operations enabled/disabled as cloned vectors inherit the same enable/disable
options as the vector they are cloned, from while vectors created with
:c:func:`N_VNew_Serial` will have the default settings for the NVECTOR_SERIAL module.

In builds with more than one Serial format, disabling a fused or vector array
operation leaves a guarded operation in its slot rather than ``NULL``, because
the generic fallbacks cannot check mixed-format operands before writing. When
every operand uses working precision, the guarded operation runs the same
kernel as the enabled operation.

.. c:function:: SUNErrCode N_VEnableFusedOps_Serial(N_Vector v, sunbooleantype tf)

   This function enables (``SUNTRUE``) or disables (``SUNFALSE``) all fused and
   vector array operations in the serial vector. The return value is a :c:type:`SUNErrCode`.

.. c:function:: SUNErrCode N_VEnableLinearCombination_Serial(N_Vector v, sunbooleantype tf)

   This function enables (``SUNTRUE``) or disables (``SUNFALSE``) the linear
   combination fused operation in the serial vector. The return value is a :c:type:`SUNErrCode`.

.. c:function:: SUNErrCode N_VEnableScaleAddMulti_Serial(N_Vector v, sunbooleantype tf)

   This function enables (``SUNTRUE``) or disables (``SUNFALSE``) the scale and
   add a vector to multiple vectors fused operation in the serial vector. The
   return value is a :c:type:`SUNErrCode`.

.. c:function:: SUNErrCode N_VEnableDotProdMulti_Serial(N_Vector v, sunbooleantype tf)

   This function enables (``SUNTRUE``) or disables (``SUNFALSE``) the multiple
   dot products fused operation in the serial vector. The return value is a :c:type:`SUNErrCode`.

.. c:function:: SUNErrCode N_VEnableLinearSumVectorArray_Serial(N_Vector v, sunbooleantype tf)

   This function enables (``SUNTRUE``) or disables (``SUNFALSE``) the linear sum
   operation for vector arrays in the serial vector. The return value is a :c:type:`SUNErrCode`.

.. c:function:: SUNErrCode N_VEnableScaleVectorArray_Serial(N_Vector v, sunbooleantype tf)

   This function enables (``SUNTRUE``) or disables (``SUNFALSE``) the scale
   operation for vector arrays in the serial vector. The return value is a :c:type:`SUNErrCode`.

.. c:function:: SUNErrCode N_VEnableConstVectorArray_Serial(N_Vector v, sunbooleantype tf)

   This function enables (``SUNTRUE``) or disables (``SUNFALSE``) the const
   operation for vector arrays in the serial vector. The return value is a :c:type:`SUNErrCode`.

.. c:function:: SUNErrCode N_VEnableWrmsNormVectorArray_Serial(N_Vector v, sunbooleantype tf)

   This function enables (``SUNTRUE``) or disables (``SUNFALSE``) the WRMS norm
   operation for vector arrays in the serial vector. The return value is a :c:type:`SUNErrCode`.

.. c:function:: SUNErrCode N_VEnableWrmsNormMaskVectorArray_Serial(N_Vector v, sunbooleantype tf)

   This function enables (``SUNTRUE``) or disables (``SUNFALSE``) the masked WRMS
   norm operation for vector arrays in the serial vector. The return value is a :c:type:`SUNErrCode`.

.. c:function:: SUNErrCode N_VEnableScaleAddMultiVectorArray_Serial(N_Vector v, sunbooleantype tf)

   This function enables (``SUNTRUE``) or disables (``SUNFALSE``) the scale and
   add a vector array to multiple vector arrays operation in the serial vector. The
   return value is a :c:type:`SUNErrCode`.

.. c:function:: SUNErrCode N_VEnableLinearCombinationVectorArray_Serial(N_Vector v, sunbooleantype tf)

   This function enables (``SUNTRUE``) or disables (``SUNFALSE``) the linear
   combination operation for vector arrays in the serial vector. The return value is a :c:type:`SUNErrCode`.


**Notes**

* To maximize efficiency, vector operations in the NVECTOR_SERIAL
  implementation that have more than one ``N_Vector`` argument do not
  check for consistent internal representation of these vectors. It is
  the user's responsibility to ensure that such routines are called
  with ``N_Vector`` arguments that were all created with the same
  length.


.. _NVectors.NVSerial.Fortran:

NVECTOR_SERIAL Fortran Interface
------------------------------------

The NVECTOR_SERIAL module provides a Fortran 2003 module for use from Fortran applications.

The ``fnvector_serial_mod`` Fortran module defines interfaces to all
NVECTOR_SERIAL C functions using the intrinsic ``iso_c_binding``
module which provides a standardized mechanism for interoperating with C. As
noted in the C function descriptions above, the interface functions are
named after the corresponding C function, but with a leading ``F``. For
example, the function ``N_VNew_Serial`` is interfaced as
``FN_VNew_Serial``.

The Fortran 2003 NVECTOR_SERIAL interface module can be accessed with the ``use``
statement, i.e. ``use fnvector_serial_mod``, and linking to the library
``libsundials_fnvectorserial_mod.lib`` in addition to the C library.
For details on where the library and module file
``fnvector_serial_mod.mod`` are installed see :numref:`Installation`.
We note that the module is accessible from the Fortran 2003 SUNDIALS integrators
*without* separately linking to the ``libsundials_fnvectorserial_mod`` library.
