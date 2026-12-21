.. ----------------------------------------------------------------
   Programmer(s): David J. Gardner @ LLNL
                  Daniel R. Reynolds @ UMBC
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

.. _ARKODE.Usage.MRIStep:

==========================================
Using the MRIStep time-stepping module
==========================================

This section is concerned with the use of the MRIStep time-stepping
module for the solution of initial value problems (IVPs) in a C or C++
language setting.  Usage of MRIStep follows that of the rest of ARKODE,
and so in this section we primarily focus on those usage aspects that
are specific to MRIStep.

As discussed in the main :ref:`ARKODE user-callable function introduction
<ARKODE.Usage.UserCallable>`, each of ARKODE's time-stepping modules clarifies
the categories of user-callable functions that it supports.  MRIStep supports
the following categories:

* temporal adaptivity
* implicit nonlinear and/or linear solvers

MRIStep also has forcing function support when converted to a
:c:type:`SUNStepper` or :c:type:`MRIStepInnerStepper`. See
:c:func:`ARKodeCreateSUNStepper` and :c:func:`ARKodeCreateMRIStepInnerStepper`
for additional details.


.. _ARKODE.Usage.MRIStep.Initialization:

MRIStep initialization functions
--------------------------------

.. c:function:: void* MRIStepCreate(ARKRhsFn fse, ARKRhsFn fsi, sunrealtype t0, N_Vector y0, MRIStepInnerStepper stepper, SUNContext sunctx)

   This function allocates and initializes memory for a problem to
   be solved using the MRIStep time-stepping module in ARKODE.

   :param fse: the name of the function (of type :c:func:`ARKRhsFn()`)
               defining the explicit slow portion of the right-hand side function in
               :math:`\dot{y} = f^E(t,y) + f^I(t,y) + f^F(t,y)`.
   :param fsi: the name of the function (of type :c:func:`ARKRhsFn()`)
               defining the implicit slow portion of the right-hand side function in
               :math:`\dot{y} = f^E(t,y) + f^I(t,y) + f^F(t,y)`.
   :param t0: the initial value of :math:`t`.
   :param y0: the initial condition vector :math:`y(t_0)`.
   :param stepper: an :c:type:`MRIStepInnerStepper` for integrating the fast
                   time scale.
   :param sunctx: the :c:type:`SUNContext` object (see :numref:`SUNDIALS.SUNContext`)

   :returns: If successful, a pointer to initialized problem memory of type ``void*``, to
             be passed to all user-facing MRIStep routines listed below.  If unsuccessful,
             a ``NULL`` pointer will be returned, and an error message will be printed to
             ``stderr``.

   **Example usage:**

      .. code-block:: C

         /* fast (inner) and slow (outer) ARKODE objects */
         void *inner_arkode_mem = NULL;
         void *outer_arkode_mem = NULL;

         /* MRIStepInnerStepper to wrap the inner (fast) object */
         MRIStepInnerStepper stepper = NULL;

         /* create an ARKODE object, setting fast (inner) right-hand side
            functions and the initial condition */
         inner_arkode_mem = *StepCreate(...);

         /* configure the inner integrator */
         retval = ARKodeSet*(inner_arkode_mem, ...);

         /* create MRIStepInnerStepper wrapper for the ARKODE integrator */
         flag = ARKodeCreateMRIStepInnerStepper(inner_arkode_mem, &stepper);

         /* create an MRIStep object, setting the slow (outer) right-hand side
            functions and the initial condition */
         outer_arkode_mem = MRIStepCreate(fse, fsi, t0, y0, stepper, sunctx)

   **Example codes:**
      * ``examples/arkode/C_serial/ark_brusselator_mri.c``
      * ``examples/arkode/C_serial/ark_twowaycouple_mri.c``
      * ``examples/arkode/C_serial/ark_brusselator_1D_mri.c``
      * ``examples/arkode/C_serial/ark_onewaycouple_mri.c``
      * ``examples/arkode/C_serial/ark_reaction_diffusion_mri.c``
      * ``examples/arkode/C_serial/ark_kpr_mri.c``
      * ``examples/arkode/CXX_parallel/ark_diffusion_reaction_p.cpp``
      * ``examples/arkode/CXX_serial/ark_test_kpr_nestedmri.cpp``
        (uses MRIStep within itself)



.. c:function:: void* MRIStepCreateExtSTS(ARKRhsFn fd, ARKRhsFn fe, ARKRhsFn fi, sunrealtype t0, N_Vector y0, SUNContext sunctx)

   This function allocates and initializes memory for a problem to be solved
   using an ExtSTS time-stepping method.

   :param fd: the user-defined function for the diffusive dynamics (required).
   :param fe: the user-defined function for the explicit dynamics
      (may be ``NULL`` if no explicit dynamics are present).
   :param fi: the user-defined function for the implicit dynamics
      (may be ``NULL`` if no implicit dynamics are present).
   :param t0: the initial value of :math:`t`.
   :param y0: the initial condition vector :math:`y(t_0)`.
   :param sunctx: the :c:type:`SUNContext` object (see :numref:`SUNDIALS.SUNContext`).

   :return: If successful, a pointer to initialized problem memory of type
      ``void*``, to be passed to all user-facing MRIStep or ARKODE routines.
      If unsuccessful, a ``NULL`` pointer will be returned, and an error
      message will be printed to ``stderr``.

   .. warning::

      Although ExtSTS methods are packaged within MRIStep, the inner STS solver
      is not subcycled as with other MRI methods.  By default, the inner STS
      solver is configured to be of Runge--Kutta--Chebyshev type, with a maximum
      of 10000 stages per step.  Although users may request the STS solver to
      change these defaults or configure other relevant options, they should never
      change any LSRKStep settings related to time step adaptivity or
      interpolated output, nor should they configure options that would
      request the STS solver to stop a time step prematurely (e.g., through
      calls to :c:func:`ARKodeRootInit` or :c:func:`ARKodeSetConstraints`).
      Similarly, "H-Tol" multirate time step controllers (e.g.,
      :c:func:`SUNAdaptController_MRIHTol`) are not supported on the object
      returned using :c:func:`MRIStepCreateExtSTS`; attaching one will cause
      the first call to :c:func:`ARKodeEvolve` to return ``ARK_ILL_INPUT``.

   .. note::

      By default, ExtSTS temporal error estimates use only the MRI
      embedding, and so do not account for the error of the STS method.
      When that error may dominate, e.g., when :math:`f^E` and
      :math:`f^I` are small relative to :math:`f^D`, the embedded error
      estimates from each STS step may be included by calling
      :c:func:`MRIStepSetUseExtSTSErrorEstimate`.  All of these estimates
      are measured using the error weights of the ExtSTS object (see
      :numref:`ARKODE.Mathematics.MRIStep.ExtSTS`), so tolerances should be
      set only on the object returned by :c:func:`MRIStepCreateExtSTS`, since
      tolerances set on the inner STS stepper do not affect temporal error
      estimation.  Since there is no single combined error vector,
      :c:func:`ARKodeGetEstLocalErrors` returns only the MRI embedding
      (slow) component of the local error estimate.

   .. versionadded:: 7.9.0 (ARKODE 6.9.0)

   **Example usage:**

      .. code-block:: C

         /* create ExtSTS instantiation of MRIStep object */
         void* extsts_mem = MRIStepCreateExtSTS(fd, fe, fi, t0, y0, sunctx);

         /* access the inner STS stepper object */
         void* sts_mem = NULL;
         retval = MRIStepGetSTS(extsts_mem, &sts_mem);

         /* configure ExtSTS integrator */
         retval = MRIStepSet*(extsts_mem, ...);
         retval = ARKodeSet*(extsts_mem, ...);

         /* configure inner STS integrator */
         retval = LSRKStepSet*(sts_mem, ...);

   **Example codes:**
      * ``examples/arkode/CXX_serial/ark_adr1d_extsts.cpp``


.. _ARKODE.Usage.MRIstep.OptionalInputs:

Optional input functions
------------------------

.. c:function:: int MRIStepSetPreInnerFn(void* arkode_mem, MRIStepPreInnerFn prefn)

   Specifies the function called *before* each inner integration.

   :param arkode_mem: pointer to the MRIStep memory block.
   :param prefn: the name of the C function (of type :c:func:`MRIStepPreInnerFn()`)
                 defining pre inner integration function.

   :retval ARK_SUCCESS: if successful
   :retval ARK_MEM_NULL: if the MRIStep memory is ``NULL``



.. c:function:: int MRIStepSetPostInnerFn(void* arkode_mem, MRIStepPostInnerFn postfn)

   Specifies the function called *after* each inner integration.

   :param arkode_mem: pointer to the MRIStep memory block.
   :param postfn: the name of the C function (of type :c:func:`MRIStepPostInnerFn()`)
                  defining post inner integration function.

   :retval ARK_SUCCESS: if successful
   :retval ARK_MEM_NULL: if the MRIStep memory is ``NULL``

.. c:function:: int MRIStepSetCoupling(void* arkode_mem, MRIStepCoupling C)

   Specifies a customized set of slow-to-fast coupling coefficients for the MRI method.

   :param arkode_mem: pointer to the MRIStep memory block.
   :param C: the table of coupling coefficients for the MRI method.

   :retval ARK_SUCCESS: if successful
   :retval ARK_MEM_NULL: if the MRIStep memory is ``NULL``
   :retval ARK_ILL_INPUT: if an argument has an illegal value

   .. note::

      For a description of the :c:type:`MRIStepCoupling` type and related
      functions for creating Butcher tables see :numref:`ARKODE.Usage.MRIStep.MRIStepCoupling`.

      This routine will be called by :c:func:`ARKodeSetOptions`
      when using the key "arkid.coupling_table_name", where ``C``
      is itself constructed by passing the command-line option to
      :c:func:`MRIStepCoupling_LoadTableByName`.

   .. warning::

      This should not be used with :c:func:`ARKodeSetOrder`.


.. c:function:: int MRIStepSetUseExtSTSErrorEstimate(void* arkode_mem, sunbooleantype onoff)

   Specifies whether an ExtSTS method should include the embedded error estimates
   from its STS steps in its temporal error estimate, in addition to the MRI
   embedding (see :numref:`ARKODE.Mathematics.MRIStep.ExtSTS`).  This
   estimate is used both for time step adaptivity and for error accumulation
   with fixed time steps (see :c:func:`ARKodeSetAccumulatedErrorType`).

   :param arkode_mem: pointer to the MRIStep memory block, created with
                      :c:func:`MRIStepCreateExtSTS`.
   :param onoff: flag to include (``SUNTRUE``) or exclude (``SUNFALSE``) the
                 STS error estimates.

   :retval ARK_SUCCESS: if successful
   :retval ARK_MEM_NULL: if the MRIStep memory is ``NULL``
   :retval ARK_ILL_INPUT: if the MRIStep memory was not created with
                          :c:func:`MRIStepCreateExtSTS`

   .. note::

      The STS error estimates are excluded by default.  They should be
      included when the STS error may dominate the temporal error, e.g., when
      :math:`f^E` and :math:`f^I` are small relative to :math:`f^D`.

      This routine may be called at any time; the new value takes effect at
      the next step attempt.  It is reset to the default by
      :c:func:`ARKodeSetDefaults`.

      This routine will be called by :c:func:`ARKodeSetOptions`
      when using the key "arkid.use_extsts_error_estimate".

   .. versionadded:: x.y.z


.. _ARKODE.Usage.MRIStep.OptionalOutputs:

Optional output functions
-------------------------

.. c:function:: int MRIStepGetNumInnerStepperFails(void* arkode_mem, long int* inner_fails)

   Returns the number of recoverable failures reported by the inner stepper (so far).

   :param arkode_mem: pointer to the MRIStep memory block.
   :param inner_fails: number of failed fast (inner) integrations.

   :retval ARK_SUCCESS: if successful
   :retval ARK_MEM_NULL: if the MRIStep memory was ``NULL``

   .. versionadded:: 7.2.0 (ARKODE 6.2.0)


.. c:function:: int MRIStepGetSTS(void* arkode_mem, void** stsptr)

   Returns a pointer to the LSRKStep super-time-stepping object
   used within the MRIStep module when performing ExtSTS time-stepping.

   :param arkode_mem: pointer to the MRIStep memory block.
   :param stsptr: pointer to the LSRKStep super-time-stepping object.

   :retval ARK_SUCCESS: if successful
   :retval ARK_MEM_NULL: if the MRIStep memory was ``NULL``

   .. warning::

      If the user wishes to set different ``user_data`` pointers for the
      MRIStep and LSRKStep components of the ExtSTS solver, they should first
      call :c:func:`ARKodeSetUserData` on the MRIStep object, and then call
      :c:func:`ARKodeSetUserData` on the LSRKStep object returned from
      :c:func:`MRIStepCreateExtSTS`.  By default, the LSRKStep object will
      inherit the ``user_data`` pointer from the MRIStep object.

   .. versionadded:: 7.9.0 (ARKODE 6.9.0)


.. c:function:: int MRIStepGetCurrentCoupling(void* arkode_mem, MRIStepCoupling *C)

   Returns the MRI coupling table currently in use by the solver.

   :param arkode_mem: pointer to the MRIStep memory block.
   :param C: pointer to slow-to-fast MRI coupling structure.

   :retval ARK_SUCCESS: if successful
   :retval ARK_MEM_NULL: if the MRIStep memory was ``NULL``

   .. note::

      The *MRIStepCoupling* data structure is defined in
      the header file ``arkode/arkode_mristep.h``.  For more details
      see :numref:`ARKODE.Usage.MRIStep.MRIStepCoupling`.


.. c:function:: int MRIStepGetLastInnerStepFlag(void* arkode_mem, int* flag)

   Returns the last return value from the inner stepper.

   :param arkode_mem: pointer to the MRIStep memory block.
   :param flag: inner stepper return value.

   :retval ARK_SUCCESS: if successful
   :retval ARK_MEM_NULL: if the MRIStep memory was ``NULL``


.. _ARKODE.Usage.MRIStep.Reinitialization:

MRIStep re-initialization functions
-----------------------------------

.. c:function:: int MRIStepReInit(void* arkode_mem, ARKRhsFn fse, ARKRhsFn fsi, sunrealtype t0, N_Vector y0)

   Provides required problem specifications and re-initializes the
   MRIStep outer (slow) stepper.

   :param arkode_mem: pointer to the MRIStep memory block.
   :param fse: the name of the function (of type :c:func:`ARKRhsFn()`)
               defining the explicit slow portion of the right-hand side function in
               :math:`\dot{y} = f^E(t,y) + f^I(t,y) + f^F(t,y)`.
   :param fsi: the name of the function (of type :c:func:`ARKRhsFn()`)
               defining the implicit slow portion of the right-hand side function in
               :math:`\dot{y} = f^E(t,y) + f^I(t,y) + f^F(t,y)`.
   :param t0: the initial value of :math:`t`.
   :param y0: the initial condition vector :math:`y(t_0)`.

   :retval ARK_SUCCESS: if successful
   :retval ARK_MEM_NULL:  if the MRIStep memory was ``NULL``
   :retval ARK_MEM_FAIL:  if a memory allocation failed
   :retval ARK_ILL_INPUT: if an argument has an illegal value.

   .. note::

      If the inner (fast) stepper also needs to be reinitialized, its
      reinitialization function should be called before calling
      :c:func:`MRIStepReInit()` to reinitialize the outer stepper.

      All previously set options are retained but may be updated by calling
      the appropriate "Set" functions.

      If an error occurred, :c:func:`MRIStepReInit()` also
      sends an error message to the error handler function.


.. c:function:: int MRIStepReInitExtSTS(void* arkode_mem, ARKRhsFn fd, ARKRhsFn fe, ARKRhsFn fi, sunrealtype t0, N_Vector y0)

   Provides required problem specifications and re-initializes
   MRIStep for an Extended Super Time Stepping (ExtSTS) method.

   :param arkode_mem: pointer to the MRIStep memory block.
   :param fd: the user-defined function for the diffusive dynamics
      of the problem-defining right-hand side function
      :math:`\dot{y} = f^D(t,y) + f^E(t,y) + f^I(t,y)` (required).
   :param fe: the user-defined function for the explicit dynamics
      of the problem-defining right-hand side function
      :math:`\dot{y} = f^D(t,y) + f^E(t,y) + f^I(t,y)`
      (may be ``NULL`` if no explicit dynamics are present).
   :param fi: the user-defined function for the implicit dynamics
      of the problem-defining right-hand side function
      :math:`\dot{y} = f^D(t,y) + f^E(t,y) + f^I(t,y)`
      (may be ``NULL`` if no implicit dynamics are present).
   :param t0: the initial value of :math:`t`.
   :param y0: the initial condition vector :math:`y(t_0)`.

   :retval ARK_SUCCESS: if successful
   :retval ARK_MEM_NULL:  if the MRIStep memory was ``NULL``
   :retval ARK_MEM_FAIL:  if a memory allocation failed
   :retval ARK_ILL_INPUT: if an argument has an illegal value.

   .. note::

      All previously set options are retained but may be updated by calling
      the appropriate "Set" functions.

      If an error occurred, :c:func:`MRIStepReInitExtSTS()` also
      sends an error message to the error handler function.

   .. versionadded:: 7.9.0 (ARKODE 6.9.0)


.. _ARKODE.Usage.MRIStep.MRIStepCoupling:

MRI Coupling Coefficients Data Structure
----------------------------------------

MRIStep supplies several built-in MIS, MRI-GARK, and IMEX-MRI-GARK methods, see
:numref:`ARKODE.Usage.MRIStep.MRIStepCoupling.Tables` for the current set of
coupling tables and their corresponding identifiers. Additionally, a user may
supply a custom set of slow-to-fast time scale coupling coefficients by
constructing a coupling table and attaching it with
:c:func:`MRIStepSetCoupling`. A given MRI coupling table can encode any of
the MRI methods supported by MRIStep.  The family of MRI method encoded
by the table is determined by an enumerated type, :c:enum:`MRISTEP_METHOD_TYPE`:

.. c:enum:: MRISTEP_METHOD_TYPE

   The MRI method family encoded by a :c:type:`MRIStepCoupling` table

   .. c:enumerator:: MRISTEP_EXPLICIT

      An explicit MRI-GARK method (does not support a slow implicit operator, :math:`f^I`).

   .. c:enumerator:: MRISTEP_IMPLICIT

      An implicit MRI-GARK method (does not support a slow explicit operator, :math:`f^E`).

   .. c:enumerator:: MRISTEP_IMEX

      An IMEX-MRK-GARK method.

   .. c:enumerator:: MRISTEP_MERK

      A explicit MERK method (does not support a slow implicit operator, :math:`f^I`).

   .. c:enumerator:: MRISTEP_SR

      An IMEX-MRI-SR method.


The MRI coupling tables themselves are stored in an
:c:func:`MRIStepCoupling` object which is a pointer to a
:c:struct:`MRIStepCouplingMem` structure:

.. c:type:: MRIStepCouplingMem *MRIStepCoupling

.. c:struct::  MRIStepCouplingMem

   Structure for storing the coupling coefficients defining an MIS, MRI-GARK, or
   IMEX-MRI-GARK method.

   As described in :numref:`ARKODE.Mathematics.MRIStep`, the coupling from the
   slow time scale to the fast time scale is encoded by a vector of slow
   stage time abscissae, :math:`c^S \in \mathbb{R}^{s+1}` and a set of coupling
   tensors :math:`\Gamma\in\mathbb{R}^{(s+1)\times(s+1)\times k}` and
   :math:`\Omega\in\mathbb{R}^{(s+1)\times(s+1)\times k}`.

   .. c:member:: MRISTEP_METHOD_TYPE type

      Flag indicating the type of MRI method encoded by this table.

   .. c:member:: int nmat

      The value of :math:`k` above i.e., number of coupling matrices in
      :math:`\Omega` for the slow-nonstiff terms and/or in :math:`\Gamma` for
      the slow-stiff terms in :eq:`ARKODE_IVP_two_rate`.

   .. c:member:: int stages

      The number of abscissae i.e., :math:`s+1` above.

   .. c:member:: int q

      The method order of accuracy.

   .. c:member:: int p

      The embedding order of accuracy.

   .. c:member:: sunrealtype* c

      An array of length ``[stages]`` containing the slow abscissae :math:`c^S`
      for the method.

   .. c:member:: sunrealtype*** W

      A three-dimensional array with dimensions ``[nmat][stages+1][stages]``
      containing the method's :math:`\Omega` coupling coefficients for the
      slow-nonstiff (explicit) terms in :eq:`ARKODE_IVP_two_rate`.

   .. c:member:: sunrealtype*** G

      A three-dimensional array with dimensions ``[nmat][stages+1][stages]``
      containing the method's :math:`\Gamma` coupling coefficients for the
      slow-stiff (implicit) terms in :eq:`ARKODE_IVP_two_rate`.

   .. c:member:: int ngroup

      Number of stage groups for the method (only relevant for MERK methods).

   .. c:member:: int** group

      A two-dimensional array with dimensions ``[stages][stages]`` that encodes
      which stages should be combined together within fast integration groups
      (only relevant for MERK methods).


.. _ARKODE.Usage.MRIStep.MRIStepCoupling.Functions:

MRIStepCoupling functions
^^^^^^^^^^^^^^^^^^^^^^^^^^^

This section describes the functions for creating and interacting with coupling
tables. The function prototypes and as well as the relevant integer constants
are defined ``arkode/arkode_mristep.h``.

.. _ARKODE.Usage.MRIStep.MRIStepCoupling.Functions.Table:
.. table:: MRIStepCoupling functions

   +-------------------------------------------+--------------------------------------------------------------------+
   | Function name                             | Description                                                        |
   +===========================================+====================================================================+
   | :c:func:`MRIStepCoupling_LoadTable`       | Loads a pre-defined MRIStepCoupling table by ID                    |
   +-------------------------------------------+--------------------------------------------------------------------+
   | :c:func:`MRIStepCoupling_LoadTableByName` | Loads a pre-defined MRIStepCoupling table by name                  |
   +-------------------------------------------+--------------------------------------------------------------------+
   | :c:func:`MRIStepCoupling_Alloc`           | Allocate an empty MRIStepCoupling table                            |
   +-------------------------------------------+--------------------------------------------------------------------+
   | :c:func:`MRIStepCoupling_Create`          | Create a new MRIStepCoupling table from coefficients               |
   +-------------------------------------------+--------------------------------------------------------------------+
   | :c:func:`MRIStepCoupling_MIStoMRI`        | Create a new MRIStepCoupling table from a Butcher table            |
   +-------------------------------------------+--------------------------------------------------------------------+
   | :c:func:`MRIStepCoupling_Copy`            | Create a copy of a MRIStepCoupling table                           |
   +-------------------------------------------+--------------------------------------------------------------------+
   +-------------------------------------------+--------------------------------------------------------------------+
   | :c:func:`MRIStepCoupling_Free`            | Deallocate a MRIStepCoupling table                                 |
   +-------------------------------------------+--------------------------------------------------------------------+
   | :c:func:`MRIStepCoupling_Write`           | Write the MRIStepCoupling table to an output file                  |
   +-------------------------------------------+--------------------------------------------------------------------+


.. c:function:: MRIStepCoupling MRIStepCoupling_LoadTable(ARKODE_MRITableID method)

   Retrieves a specified coupling table. For further information on the current
   set of coupling tables and their corresponding identifiers, see
   :numref:`ARKODE.Usage.MRIStep.MRIStepCoupling.Tables`.

   :param method: the coupling table identifier.

   :returns:  An :c:type:`MRIStepCoupling` structure if successful. A ``NULL``
                   pointer if *method* was invalid or an allocation error occurred.


.. c:function:: MRIStepCoupling MRIStepCoupling_LoadTableByName(const char* method)

   Retrieves a specified coupling table. For further information on the current
   set of coupling tables and their corresponding name, see
   :numref:`ARKODE.Usage.MRIStep.MRIStepCoupling.Tables`.

   :param method: the coupling table name.

   :returns: An :c:type:`MRIStepCoupling` structure if successful.
             A ``NULL`` pointer if *method* was invalid, *method* was
             ``"ARKODE_MRI_NONE"``, or an allocation error occurred.

   .. note::

      This function is case sensitive.


.. c:function:: MRIStepCoupling MRIStepCoupling_Alloc(int nmat, int stages, MRISTEP_METHOD_TYPE type)

   Allocates an empty MRIStepCoupling table.

   :param nmat: the value of :math:`k` i.e., number of number of coupling
      matrices in :math:`\Omega` for the slow-nonstiff terms and/or in
      :math:`\Gamma` for the slow-stiff terms in :eq:`ARKODE_IVP_two_rate`.
   :param stages: number of stages in the coupling table.
   :param type: the type of MRI method the table will encode.

   :returns: An :c:type:`MRIStepCoupling` structure if successful.
             A ``NULL`` pointer if *stages* or *type* was invalid or an allocation error
             occurred.

   .. note::

      For :c:enumerator:`MRISTEP_EXPLICIT` tables, the *G* and *group* arrays are not allocated.

      For :c:enumerator:`MRISTEP_IMPLICIT` tables, the *W* and *group* arrays are not allocated.

      For :c:enumerator:`MRISTEP_IMEX` tables, the *group* array is not allocated.

      For :c:enumerator:`MRISTEP_MERK` tables, the *G* array is not allocated.

      For :c:enumerator:`MRISTEP_SR` tables, the *group* array is not allocated.

      When allocated, both :math:`\Omega` and :math:`\Gamma`
      are initialized to all zeros, so only nonzero coefficients need to be provided.

      When allocated, all entries in *group* are initialized to ``-1``,
      indicating an unused group and/or the end of a stage group.  Users who
      supply a custom MRISTEP_MERK table should overwrite all active stages in
      each group.  For example the ``ARKODE_MERK32`` method has 4 stages that
      are evolved in 3 groups -- the first group consists of stage 1, the second
      group consists of stages 2 and 4, while the third group consists of
      stage 3.  Thus *ngroup* should equal 3, and *group* should have
      non-default entries

      .. code-block:: C

         C->group[0][0] = 1;
         C->group[1][0] = 2;
         C->group[1][1] = 4;
         C->group[2][0] = 3;

   .. versionchanged:: 7.2.0 (ARKODE 6.2.0)

      This function now supports a broader range of MRI method types.


.. c:function:: MRIStepCoupling MRIStepCoupling_Create(int nmat, int stages, int q, int p, sunrealtype *W, sunrealtype *G, sunrealtype *c)

   Allocates a coupling table and fills it with the given values.

   This routine can only be used to create coupling tables with type
   ``MRISTEP_EXPLICIT``, ``MRISTEP_IMPLICIT``, or  ``MRISTEP_IMEX``.  The
   routine determines the relevant type based on whether either of the
   arguments *W* and *G* are ``NULL``.  Users who wish to create MRI
   methods of type ``MRISTEP_MERK`` or ``MRISTEP_SR`` must currently
   do so manually.

   The assumed size of the input arrays *W* and *G* depends on the
   input value for the embedding order of accuracy, *p*.

   * Non-embedded methods should be indicated by an input *p=0*, in which
     case *W* and/or *G* should have entries stored as a 1D array of size
     ``nmat * stages * stages``, in row-major order.

   * Embedded methods should be indicated by an input *p>0*, in which
     case *W* and/or *G* should have entries stored as a 1D array of size
     ``nmat * (stages+1) * stages``, in row-major order.  The additional
     "row" is assumed to hold the embedding coefficients.

   :param nmat: the value of :math:`k` i.e., number of number of coupling
      matrices in :math:`\Omega` for the slow-nonstiff terms and/or in
      :math:`\Gamma` for the slow-stiff terms in :eq:`ARKODE_IVP_two_rate`.
   :param stages: number of stages in the method.
   :param q: global order of accuracy for the method.
   :param p: global order of accuracy for the embedded method.
   :param W: array of values defining the explicit coupling coefficients
             :math:`\Omega`. If the slow method is implicit pass ``NULL``.
   :param G: array of values defining the implicit coupling coefficients
             :math:`\Gamma`. If the slow method is explicit pass ``NULL``.
   :param c: array of slow abscissae for the MRI method. The entries should be
             stored as a 1D array of length ``stages``.

   :returns:  An :c:type:`MRIStepCoupling` structure if successful.
              A ``NULL`` pointer if ``stages`` was invalid, an allocation error occurred,
              or the input data arrays are inconsistent with the method type.


.. c:function:: MRIStepCoupling MRIStepCoupling_MIStoMRI(ARKodeButcherTable B, int q, int p)

   Creates an MRI coupling table for a traditional MIS method based on the slow
   Butcher table *B*.

   The :math:`s`-stage slow Butcher table must have an explicit first stage
   (i.e., :math:`c_1=0` and :math:`A_{1,j}=0` for :math:`1\le j\le s`),
   sorted abscissae (i.e., :math:`c_{i} \ge c_{i-1}` for :math:`2\le i\le s`),
   and a final abscissa value :math:`c_s \le 1`.  In this case, the
   :math:`(s+1)`-stage coupling table is computed as

   .. math::

      \Omega_{i,j,1} \;\text{or}\; \Gamma_{i,j,1} =
      \begin{cases}
      0, & \text{if}\; i=1,\\
      A_{i,j}-A_{i-1,j}, & \text{if}\; 2\le i\le s,\\
      b_{j}-A_{s,j}, & \text{if}\; i= s+1.
      \end{cases}

   and the embedding coefficients (if applicable) are computed as

   .. math::

      \tilde{\Omega}_{i,j,1} \;\text{or}\; \tilde{\Gamma}_{i,j,1} = \tilde{b}_{j}-A_{s,j}.

   We note that only one of :math:`\Omega` or :math:`\Gamma` will
   be filled in. If *B* corresponded to an explicit method, then this routine
   fills :math:`\Omega`; if *B* is diagonally-implicit, then this routine
   inserts redundant "padding" stages to ensure a solve-decoupled structure and
   then uses the above formula to fill :math:`\Gamma`.

   For general slow tables with at least second-order accuracy, the MIS method will
   be second order.  However, if the slow table is at least third order and
   additionally satisfies

   .. math::

      \sum_{i=2}^s (c_i-c_{i-1})(\mathbf{e}_i+\mathbf{e}_{i-1})^T A c + (1-c_s) \left(\frac12 + \mathbf{e}_s^T A c\right) = \frac13,

   where :math:`\mathbf{e}_j` corresponds to the :math:`j`-th column from the
   :math:`s \times s` identity matrix, then the overall MIS method will be third order.

   As a result, the values of *q* and *p* may differ from the method and
   embedding orders of accuracy for the Runge--Kutta method encoded in *B*,
   which is why these arguments should be supplied separately.

   If *p>0* is input, then the table *B* must include embedding coefficients.


   :param B: the :c:type:`ARKodeButcherTable` for the "slow" MIS method.
   :param q: the overall order of the MIS/MRI method.
   :param p: the overall order of the MIS/MRI embedding.

   :returns: An :c:type:`MRIStepCoupling` structure if successful.
             A ``NULL`` pointer if an allocation error occurred.


.. c:function:: MRIStepCoupling MRIStepCoupling_Copy(MRIStepCoupling C)

   Creates copy of the given coupling table.

   :param C: the coupling table to copy.

   :returns: An :c:type:`MRIStepCoupling` structure if successful.
             A ``NULL`` pointer if an allocation error occurred.

.. c:function:: void MRIStepCoupling_Free(MRIStepCoupling C)

   Deallocate the coupling table memory.

   :param C: the coupling table.


.. c:function:: void MRIStepCoupling_Write(MRIStepCoupling C, FILE *outfile)

   Write the coupling table to the provided file pointer.

   :param C: the coupling table.
   :param outfile: pointer to use for printing the table.

   .. note::

      The *outfile* argument can be ``stdout`` or ``stderr``, or it may point to
      a specific file created using ``fopen``.


.. _ARKODE.Usage.MRIStep.MRIStepCoupling.Tables:

MRI Coupling Tables
^^^^^^^^^^^^^^^^^^^

MRIStep currently includes three classes of coupling tables: those that encode
methods that are explicit at the slow time scale, those that are
diagonally-implicit and solve-decoupled at the slow time scale, and those that
encode methods with an implicit-explicit method at the slow time scale.  We list
the current identifiers, multirate order of accuracy, and relevant references
for each in the tables below. For methods with an implicit component, we also
list the number of implicit solves per step that are required at the slow time
scale.

Each of the coupling tables that are packaged with MRIStep are specified by a
unique ID having type:

.. c:type:: int ARKODE_MRITableID

with values specified for each method below (e.g., ``ARKODE_MIS_KW3``).

.. warning::

   When using any of the following methods that do not include embeddings
   (marked with "Embedding Order" shown as "--"), users must specify the
   time step by calling :c:func:`ARKodeSetFixedStep`.


.. table:: Explicit MRIStep coupling tables.

   ======================================  ==================  ===============  ==============  =====================
   Table name                              Method Order        Embedding Order  Slow RHS Calls  Reference
   ======================================  ==================  ===============  ==============  =====================
   :index:`ARKODE_MRI_GARK_FORWARD_EULER`  :math:`1^*`         --               1
   :index:`ARKODE_MRI_GARK_ERK22a`         2                   1                2               :cite:p:`Sandu:19`
   :index:`ARKODE_MRI_GARK_ERK22b`         :math:`2^{*\circ}`  1                2               :cite:p:`Sandu:19`
   :index:`ARKODE_MRI_GARK_RALSTON2`       2                   1                2               :cite:p:`Roberts:22`
   :index:`ARKODE_MRI_GARK_EXP_ARS222`     2                   1                3               :cite:p:`Reynolds:26`
   :index:`ARKODE_MRI_GARK_EXP_GKC21`      2                   1                3               :cite:p:`Reynolds:26`
   :index:`ARKODE_MERK21`                  2                   1                2               :cite:p:`RAML:26`
   :index:`ARKODE_MIS_KW3`                 :math:`3^*`         --               3               :cite:p:`Schlegel:09`
   :index:`ARKODE_MRI_GARK_ERK33a`         :math:`3^{\circ}`   2                3               :cite:p:`Sandu:19`
   :index:`ARKODE_MRI_GARK_RALSTON3`       3                   2                3               :cite:p:`Roberts:22`
   :index:`ARKODE_MERK32`                  3                   2                3               :cite:p:`RAML:26`
   :index:`ARKODE_MRI_GARK_ERK45a`         :math:`4^{*\circ}`  3                5               :cite:p:`Sandu:19`
   :index:`ARKODE_MERK43`                  4                   3                6               :cite:p:`RAML:26`
   :index:`ARKODE_MERK54`                  :math:`5^{A}`       4                10              :cite:p:`RAML:26`
   ======================================  ==================  ===============  ==============  =====================


Notes regarding the above table:

#. The default method for each order when using fixed step sizes is marked with an
   asterisk (:math:`^*`).

#. The default method for each order when using adaptive time stepping is marked
   with a circle (:math:`^\circ`).

#. The "Slow RHS Calls" column corresponds to the number of calls to the slow
   right-hand side function, :math:`f^E`, per time step.

#. Note A: although all MERK methods were derived in :cite:p:`Luan:20` under an assumption
   that the fast function :math:`f^F(t,y)` is linear in :math:`y`, in :cite:p:`Fish:24` it
   was proven that MERK methods also satisfy all nonlinear order conditions up through
   their linear order.  The lone exception is :index:`ARKODE_MERK54`, where it was only
   proven to satisfy all nonlinear conditions up to order 4 (since :cite:p:`Fish:24` did
   not establish the formulas for the order 5 conditions).  All our numerical tests to
   date have shown :index:`ARKODE_MERK54` to achieve fifth order for nonlinear problems,
   and so we conjecture that it also satisfies the nonlinear fifth order conditions.


.. table:: Diagonally-implicit, solve-decoupled MRI-GARK coupling tables. The default
           method for each order when using fixed step sizes is marked with an asterisk
           (:math:`^*`); the default method for each order when using adaptive time
           stepping is marked with a circle (:math:`^\circ`). The "Implicit Solves"
           column corresponds to the number of slow implicit (non)linear solves required
           per time step.

   ==========================================  ==================  ===============  ===============  ==================
   Table name                                  Method Order        Embedding Order  Implicit Solves  Reference
   ==========================================  ==================  ===============  ===============  ==================
   :index:`ARKODE_MRI_GARK_BACKWARD_EULER`     :math:`1^{*\circ}`  --               1
   :index:`ARKODE_MRI_GARK_IRK21a`             :math:`2^{*\circ}`  1                1                :cite:p:`Sandu:19`
   :index:`ARKODE_MRI_GARK_IMPLICIT_MIDPOINT`  2                   --               2
   :index:`ARKODE_MRI_GARK_ESDIRK34a`          :math:`3^{*\circ}`  2                3                :cite:p:`Sandu:19`
   :index:`ARKODE_MRI_GARK_ESDIRK46a`          :math:`4^{*\circ}`  3                5                :cite:p:`Sandu:19`
   ==========================================  ==================  ===============  ===============  ==================


.. table:: Diagonally-implicit, solve-decoupled IMEX-MRI-GARK coupling tables.
           The default method for each order when using fixed step sizes is marked
           with an asterisk (:math:`^*`); the default method for each order when using
           adaptive time stepping is marked with a circle (:math:`^\circ`).  The
           "Implicit Solves" column corresponds to the number of slow implicit
           (non)linear solves required per time step.

   =========================================  =================  ===============  ===============  ===================
   Table name                                 Method Order       Embedding Order  Implicit Solves  Reference
   =========================================  =================  ===============  ===============  ===================
   :index:`ARKODE_IMEX_MRI_GARK_EULER`        :math:`1^*`        --               1
   :index:`ARKODE_IMEX_MRI_GARK_TRAPEZOIDAL`  :math:`2^*`        --               1
   :index:`ARKODE_IMEX_MRI_GARK_MIDPOINT`     2                  --               2
   :index:`ARKODE_IMEX_MRI_SR21`              :math:`2^{\circ}`  1                3                :cite:p:`Fish:24`
   :index:`ARKODE_IMEX_MRI_GARK_ARS222`       2                  1                2                :cite:p:`Reynolds:26`
   :index:`ARKODE_IMEX_MRI_GARK_GKC21`        2                  1                2                :cite:p:`Reynolds:26`
   :index:`ARKODE_IMEX_MRI_GARK3a`            :math:`3^*`        --               2                :cite:p:`ChiRen:21`
   :index:`ARKODE_IMEX_MRI_GARK3b`            3                  --               2                :cite:p:`ChiRen:21`
   :index:`ARKODE_IMEX_MRI_SR32`              :math:`3^{\circ}`  2                4                :cite:p:`Fish:24`
   :index:`ARKODE_IMEX_MRI_GARK4`             :math:`4^*`        --               5                :cite:p:`ChiRen:21`
   :index:`ARKODE_IMEX_MRI_SR43`              :math:`4^{\circ}`  3                5                :cite:p:`Fish:24`
   =========================================  =================  ===============  ===============  ===================

.. toctree::
   :maxdepth: 1

   Custom_Inner_Stepper/index
