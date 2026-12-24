.. For package-specific references use :ref: rather than :numref: so intersphinx
   links to the appropriate place on read the docs

**Breaking Changes**

The unsuffixed dot products now have the signatures
``SUNErrCode N_VDotProd(N_Vector x, N_Vector y, sunscalartype* result)`` and
``SUNErrCode N_VDotProdLocal(N_Vector x, N_Vector y, sunscalartype* result)``
and store the scalar-typed inner product, conjugating ``x``. The former
two-argument, direct ``sunrealtype`` returns are replaced by
``SUNErrCode N_VDotProdReal(N_Vector x, N_Vector y, sunrealtype* result)`` and
``SUNErrCode N_VDotProdLocalReal(N_Vector x, N_Vector y, sunrealtype* result)``,
which store the real part of the Hermitian inner product in every scalar
configuration. Backend functions are renamed the same way (for example, the
former ``N_VDotProd_Serial`` is now ``N_VDotProdReal_Serial``, and
``N_VDotProd_Serial`` is the new scalar-typed function). The ``nvdotprod`` and
``nvdotprodlocal`` vtable slots keep their names but now take the
status/output-pointer scalar-typed signature; the former real-returning
operations move to the new ``nvdotprodreal``/``nvdotprodlocalreal`` slots,
which keep the two-argument, direct ``sunrealtype`` return. Custom vectors must
move their existing dot functions to the new slots: a stale function left in
``nvdotprod`` compiles with at most a warning in C, and with no diagnostic when
assigned from Fortran with ``c_funloc``, and then returns garbage.
When a real slot is missing, the generic real wrappers store the real part of
the scalar operation, which is exact; with neither slot they return
``SUN_ERR_NOT_IMPLEMENTED`` without modifying the output, even when error
checks are disabled. A failure inside a composite vector's real slot is
reported through the returned status, and a ``NULL`` output pointer returns
``SUN_ERR_ARG_CORRUPT``. Callers of all four generic APIs must pass an output
pointer and check the returned status. Arithmetic and operand conjugation are
preserved. Without a scalar operation, the global and local scalar wrappers
fall back to the real operation only for matching real storage formats. An
unavailable fallback returns ``SUN_ERR_NOT_IMPLEMENTED`` without changing the
output. These scalar-typed APIs remain separate from the
:ref:`always-complex APIs <NVectors.Ops.Complex>`. Norm, minimum, and
maximum reductions are not converted to scalar-typed output-pointer interfaces.
This generic-real wrapper change does not alter the unsuffixed scalar APIs.
The Python ``N_VDotProdReal(x, y)`` and ``N_VDotProdLocalReal(x, y)`` adapters
preserve their two-argument interfaces and Python ``float`` returns, converting
non-success C status codes to exceptions rather than exposing status/output tuples.
The Python ``N_VDotProd``, ``N_VDotProdLocal``, ``N_VDotProdComplex``, and
``N_VDotProdLocalComplex`` bindings return ``(status, result)`` tuples; the
complex variants return a Python ``complex`` in every build.

Optional storage-precision and complex operation slots were appended to
``N_Vector_Ops_`` and ``SUNMatrix_Ops_``. Existing member offsets are unchanged,
but the tables are larger. Rebuild custom modules against the new headers and use
:c:func:`N_VNewEmpty` and :c:func:`SUNMatNewEmpty` to allocate and initialize
the tables, and :c:func:`N_VCopyOps` and :c:func:`SUNMatCopyOps` to copy them
when cloning. The new storage-precision APIs expose scalar data only through
pointers and make no by-value scalar ABI changes.

:ref:`Serial vector content <NVectors.NVSerial>` is now opaque. The Serial
compatibility macros no longer expose writable content fields. Use
:c:func:`N_VGetLength` and :c:func:`N_VGetArrayPointer` to access the length and
elements, :c:func:`N_VGetOwnData_Serial` to query ownership, and
:c:func:`N_VReplaceArrayPointer_Serial` to replace the backing array safely.
Serial storage format support is unchanged. The Python
``N_VectorContent_Serial_`` class is no longer exposed; the other Serial
bindings are unchanged.

Building SUNDIALS now requires a C++20-capable compiler in every configuration,
including builds with C++ examples and optional C++ libraries disabled.
Compilers with partial C++20 support (for example GCC 10) are accepted.
``CMAKE_CXX_STANDARD`` defaults to ``20`` and accepts ``20`` or any newer standard;
``CMAKE_CXX_STANDARD_REQUIRED`` must be ``ON``. The C API remains available to
applications that do not enable C++. A parent project that adds SUNDIALS with
``add_subdirectory`` and sets ``CMAKE_CXX_STANDARD`` below ``20`` gets a warning
instead of an error; its setting is left unchanged, and SUNDIALS C++ sources
are still compiled as at least C++20.

Functions marked with ``SUNDIALS_DEPRECATED_EXPORT_MSG`` or ``[[deprecated]]``
in prior releases have been removed and along with corresponding
``_deprecated.h`` header files.

Deprecated Runge--Kutta table constants in ARKODE have been removed.

The NVECTOR_OPENMPDEV, NVECTOR_PTHREADS, and SUNLINEARSOLVER_CUSOLVERSP_BATCHQR
modules have been removed.

Include guards in all SUNDIALS header files have been updated to use the naming
convention ``SUNDIALS_[FILENAME]``. Any codes relying on these macros will need
to update the names accordingly.

**Major Features**

Added support for complex-valued data throughout SUNDIALS, including a new type,
:c:type:`suncomplextype`, that is appropriately defined based on the requested
SUNDIALS floating-point precision.  Created a new type
:c:type:`sunscalartype` that can be configured during installation as an alias to
either :c:type:`sunrealtype` or :c:type:`suncomplextype`, and that will be used
in all vector data declarations.  Added new mathematical library functions to
``sundials_math.h`` for :c:type:`suncomplextype` numbers of the configured
precision (e.g., ``SUN_CREAL``, ``SUN_CIMAG``, ``SUN_CCONJ``, ``SUNCsqrt``, and
``SUNCabs``).  Added generic :c:type:`sunscalartype` mathematical functions
(e.g., ``SUN_REAL``, ``SUN_IMAG``, ``SUN_CONJ``, ``SUNsqrt``, and ``SUNabs``) that
call either the relevant :c:type:`sunrealtype` or :c:type:`suncomplextype` function
to match the configuration of the :c:type:`sunscalartype` alias.

**New Features and Enhancements**

ManyVector, MPIManyVector, and MPIPlusX now report their child storage formats
and forward precision-aware cloning and conversion. A child-format mismatch
in the query produces ``SUN_PRECISION_COMPOSITE``. Packed buffers concatenate
child payloads and still require a matching destination layout.

Composite vectors forward always-complex coefficient operations to their
children and support local and global complex dot products. MPI reductions
use the configured complex scalar type rather than the child storage types.

Serial vectors can now opt into real and complex single and double storage
through ``SUNDIALS_SERIAL_PRECISIONS``, subject to the working-precision limit.
The default remains working-only. Tagged construction, cloning, conversion,
and raw storage access are available through the precision APIs.

Serial mixed-precision arithmetic now selects its compute width per operation.
Scalar-carrying operations use the operand and output scalar minima, real
reductions accumulate in working real precision, and complex dot products
accumulate in working complex precision. Complex coefficients applied to real
storage use their real component; error-check builds warn when a nonzero
imaginary part is discarded. Added :c:func:`N_VReplaceArrayPointerRaw_Serial`
for format-independent replacement of Serial storage with the same ownership
semantics as :c:func:`N_VReplaceArrayPointer_Serial`.

Static library targets now propagate the C++ runtime to C and Fortran
consumers when their objects require it, including objects embedded from
other SUNDIALS libraries. C and Fortran applications can link C++-implemented
SUNDIALS static libraries without naming the C++ runtime themselves. The
runtime is exported by library name only, without toolchain directories.

Added 16 :ref:`NVECTOR <NVectors.Ops.Complex>` and two
:ref:`SUNMatrix <SUNMatrix.Ops.Complex>` complex operations in both REAL and
COMPLEX builds, without changing the regular operations. By-value coefficients
use :c:type:`SUNComplexCoefficient`, and coefficient arrays and results use
``suncomplextype*``. Dedicated slots take precedence and return their status.
Otherwise, COMPLEX builds use the regular operations unchanged. REAL fallback
requires registered real storage formats; unsupported domains return
``SUN_ERR_NOT_IMPLEMENTED`` before modifying outputs. The fallback projects
coefficients to their real parts, warns when error checks are enabled and a
nonzero imaginary part is discarded, and promotes dot products with zero
imaginary part. The complex allreduce instead preserves both components
using a single real collective with twice the complex entry count.

Added format checks at package initialization and solver boundaries. Package
state inputs and third-party backends require the working format. In REAL
builds the built-in iterative solvers and vector QR routines reject complex
templates and operands rather than applying real scalar arithmetic to them.
In REAL builds, a vector that reports a non-working precision that is not
registered in its :c:type:`SUNContext`, or that has no :c:type:`SUNContext`, is
now treated as complex data and is rejected by solver constructors.

Added :c:func:`N_VSupportsDotProd` and :c:func:`N_VSupportsDotProdLocal`,
non-collective queries that report whether :c:func:`N_VDotProd` or
:c:func:`N_VDotProdLocal` can be computed for vectors like a given vector: the
scalar operation exists, or the real operation exists and the vector stores a
real format. They use the same rule as the dot dispatch, and solvers should
use them instead of testing the operation slots directly.

Added :c:func:`N_VSupportsScalar`, a non-collective query that reports whether
a vector's data fits the build's scalar domain (always true in COMPLEX
builds). The Krylov and fixed-point solver constructors now check their
template with :c:func:`N_VSupportsScalar` and :c:func:`N_VSupportsDotProd`
and no longer enter an MPI collective; MPIManyVector and MPIPlusX agree their
complex-data status across ranks when they are constructed.

Added per-backend mixed-precision format requests and compile-time half and
bfloat16 capability probes. Requested formats are reported separately from
formats implemented by the current kernels.

Added a :ref:`precision format registry <SUNDIALS.SUNContext.PrecisionRegistry>`
to :c:type:`SUNContext`. The C API looks up built-in format descriptors and
registers custom descriptors. The registry provides metadata only: it does not
imply backend format support, change vectors, or provide host conversion hooks.

Added :ref:`NVECTOR <NVectors.Ops.Precision>` and
:ref:`SUNMatrix <SUNMatrix.Ops.Precision>` operations to query storage formats,
clone at a requested format without copying values, convert into an existing
destination, and access raw storage. Conversion dispatches to the destination
backend, which checks dimensions before modifying the destination. The generic
APIs do not expand backend format support. NVECTOR also
has raw host and device setters and exact-match typed getters for ``float``,
``double``, ``suncomplexfloat``, and ``suncomplexdouble``, with matching C++
helpers. Storage pointer getters can return ``NULL``, even for a supported format.

Added ``N_VMakeWithPrecision_Serial``, ``N_VMakeWithPrecision_Cuda``,
``N_VMakeManagedWithPrecision_Cuda``, ``N_VMakeWithPrecision_Hip``, and
``N_VMakeManagedWithPrecision_Hip``. These constructors borrow the supplied
storage and accept only the configured working format; CUDA and HIP remain
real-only.

Migrated KINSOL examples from vector/matrix content macros to accessor
functions, including OpenMP and SuperLU_MT variants.

Migrated IDA and IDAS examples from vector/matrix content macros to accessor
functions, including serial, MPI, and OpenMP variants.

Migrated ARKODE examples from vector/matrix content macros to accessor
functions, preserving cached data pointers and matrix column indexing.

Migrated CVODE and CVODES examples from vector/matrix content macros to
accessor functions, preferring generic N_Vector routines where available.
Except for the now-opaque Serial content (see Breaking Changes), content macro
definitions and public structs remain pending separate removal.

Migrated unit-test and benchmark vector/matrix content accesses to accessor
functions, preferring generic N_Vector routines where available. The Trilinos
vector getter now returns an empty RCP for an empty vector clone.

Replaced band-matrix content macros in package preconditioners, Jacobian
code, and the band linear solver with existing accessors and column indexing.

Added serial/CUDA data-replacement functions that release owned storage before
borrowing external arrays while retaining ownership of unchanged pointers.
CUDA also provides an external-array copy function using the vector's memory
helper and stream. Handwritten Python bindings now use these APIs instead of
direct content access, with additional ownership and copy tests.

Added accessors for underlying Ginkgo matrices and MAGMA/oneMKL execution and
memory resources. Their solvers, examples, and tests now use accessors rather
than reading SUNMatrix content structs.

Added sensitivity-wrapper subvector accessors and a pointer setter. CVODES
and IDAS now attach and access wrapped vectors through these functions
without changing vector ownership. The setter returns
``SUN_ERR_ARG_INCOMPATIBLE`` for a wrapper that owns its vectors.

Added borrowed execution-policy getters for CUDA/HIP vectors and a SYCL queue
getter. CVODE fused GPU kernels and SYCL consumers now use these accessors
instead of reading vector content structs.

Added ``N_VGetNumThreads_OpenMP`` and ``N_VGetNumThreads_Pthreads`` to query
vector thread counts without accessing content macros or structs.
Added SuperLU_MT linear solver support in sundials4py.

Reorganized the ARKODE, CVODE(S), IDA(S), and KINSOL examples by problem with
subdirectories for each problem variant. The subdirectories contain the example
source, input files, scripts, and reference output. The old example Makefiles
are no longer installed; use the installed CMakeLists.txt files instead.

The header-only Kokkos and Ginkgo N_Vector, SUNMatrix, and SUNLinearSolver
targets are now exported by installed SUNDIALS CMake packages. The installed
Ginkgo targets also propagate their Ginkgo dependency to consumers.

Added the utility function, :c:func:`SUNFileFlush` for flushing file
pointers. This is useful when using the Fortran 2003 interfaces.

Added optional Thrust based reduction implementations to the :ref:`HIP NVector
<NVectors.HIP>`. These are enabled by setting the new CMake option
:cmakeop:`SUNDIALS_ENABLE_THRUST_REDUCTIONS` to ``ON``, which requires building
with C++20 or later (the SUNDIALS minimum), and are used by selecting the new
:cpp:func:`SUNHipThrustExecPolicy` reduction execution policy.

Updated :c:func:`ARKodeGetReturnFlagName`, :c:func:`CVodeGetReturnFlagName`,
:c:func:`CVDiagGetReturnFlagName`, :c:func:`IDAGetReturnFlagName`, and
:c:func:`KINGetReturnFlagName` to return ``const char*`` rather than ``char*``.
The returned string should no longer be freed by the user.

Updated the shared embedding coefficients for the
``ARKODE_SSP_LSPUM_ERK_3_1_2`` and ``ARKODE_SSP_LSPUM_SDIRK_3_1_2`` methods to
improve their temporal accuracy estimates.  Users who wish to revert to the
previous coefficients can load the current table(s) using
:c:func:`ARKodeButcherTable_LoadERK` or :c:func:`ARKodeButcherTable_LoadDIRK`
and replace the internal ``d`` coefficients in the returned table with the
previous values, [ 4247.0/9840.0, 21343.0/108240.0, 49.0/132.0 ].

Added support to compute internal difference-quotient approximations to sparse
Jacobians (CSC format only) for all SUNDIALS packages.

sundials4py now supports builds with ``SUNDIALS_SCALAR_TYPE=COMPLEX``. The
``sunscalartype`` attribute identifies the NumPy dtype for vector and matrix
entries, while ``sunrealtype`` remains the dtype for times, tolerances, and
norms.

**Bug Fixes**

The complex ``N_VDotProdMulti`` result for a single output and for the
ManyVector, MPIManyVector, MPIPlusX, Parallel, Serial, and OpenMP vectors now
conjugates each ``Y[j]`` as documented. Before, these paths conjugated ``x``,
so the imaginary part had the wrong sign. ManyVector fused and array
operations now return the first error from a subvector with optional error
checks off. A ManyVector local dot product returns
``SUN_ERR_NOT_IMPLEMENTED`` when a distributed subvector has no local dot
product, instead of calling a collective operation.

Scalar dot products no longer fall back to real-dot operations for complex
or mismatched storage formats. :c:func:`N_VDotProdMultiLocal` checks every input
format before using the real-local fallback, returning ``SUN_ERR_NOT_IMPLEMENTED``
without writing any results if the fallback is unsupported. Multi-dot and
ManyVector forwarding propagate scalar-dot errors even when error checks are
disabled; collective subvector fallbacks are called by all participating ranks.

In Serial builds with more than one storage format, disabling the fused and
vector array operations no longer bypasses the working-format kernels when
every operand has the working format, so it no longer changes behavior. The
one exception is ``N_VDotProdMulti`` with ``nvec == 0``, which returns
``SUN_SUCCESS`` without checking its operands when fused operations are
disabled.

The Newton nonlinear solver now reports missing required callbacks during
initialization in all build configurations, preventing NULL callback crashes
across SUNDIALS packages.

Fixed IDAS staggered forward sensitivity analysis retrying a failed
converged-state residual evaluation without restoring the attempted step.
Recoverable failures now reduce the step size and count toward the existing
convergence-failure limit.

Fixed a bug in the band SUNMatrix ``SUNMatScaleAdd`` operation where entries
outside the band of the second matrix were not scaled.

Fixed the KINSOL dense difference-quotient Jacobian leaving a temporary
perturbation in the solution vector when the system function fails. The
linear-solver setup failure behavior is unchanged.

Fixed a bug in SPRKStep where the right-hand side functions were evaluated at
incorrect stage times, reducing every method to first order for problems with a
time-dependent force.

Fixed a bug in SPRKStep where uninitialized data could be used, producing NaNs,
with methods whose first ``ahat`` coefficient is zero (e.g.,
:c:enumerator:`ARKODE_SPRK_LEAPFROG_2_2` and :c:enumerator:`ARKODE_SPRK_CANDY_ROZMUS_4_4`).

Added missing :c:type:`ARKPreRhsFn` callbacks in SPRKStep when using the
compensated summation form of the algorithm.

Corrected the SPRKStep harmonic oscillator examples, which passed the force and
velocity functions to :c:func:`SPRKStepCreate` in the opposite order from the
documentation. With the functions swapped, :c:enumerator:`ARKODE_SPRK_MCLACHLAN_4_4` and
:c:enumerator:`ARKODE_SPRK_MCLACHLAN_5_6` are only third order.

Fixed intermittent failures in the ARKODE, CVODE, CVODES, IDA, IDAS, and
KINSOL error-handling unit tests when run in parallel by using separate output
files for warning and error messages.

Fixed a segfault that could occur when handling errors without a ``SUNContext``
provided.

Fixed a bug in ``FindMAGMA.cmake`` which didn't allow use of MAGMA versions with
multiple digits in an identifier.

Fixed a bug in the LSRKStep module where the step post-processing function for
the RKL step was called with an incorrect time argument.

Fixed misleading KLU configuration errors. ``FindKLU.cmake`` now reports a
``KLU_INCLUDE_DIR`` without ``klu.h`` or library paths that do not exist instead
of reporting KLU as found, the 64-bit index check no longer reports a failure to
compile against ``klu.h`` as a ``SuiteSparse_long`` size mismatch, and a failed
check is no longer cached across reconfigures. See GitHub issue `#1016
<https://github.com/LLNL/sundials/issues/1016>`__.

Fixed a bug in CVODES where a recoverable failure of the right-hand side
function at the converged state in the staggered sensitivity corrector
(``CV_STAGGERED`` or ``CV_STAGGERED1``) was retried without restoring the
predicted solution or reducing the step size. The next attempt then started
from the advanced time, so the step covered twice the step size and the first
half was never corrected. The failure is now handled like other recoverable
nonlinear solver failures and counts toward the maximum number of convergence
failures.

Fixed a bug in LSRKStep where calls
:c:func:`LSRKStepSetNumDomEigEstPreprocessIters` after the first dominant
eigenvalue estimate incorrectly set the number of preprocessing iterations to
the *initial* instead of the requested value.

Fixed a bug in :c:func:`LSRKStepSetDomEigFrequency` where a negative ``nsteps``
value was stored as the update frequency instead of restoring the default value.

Fixed a bug in LSRKStep where the dominant eigenvalue was not recomputed after
:c:func:`ARKodeResize`, so steps after a resize could use the dominant
eigenvalue of the previous problem size until the update frequency set with
:c:func:`LSRKStepSetDomEigFrequency` elapsed, or for the rest of the simulation
when the dominant eigenvalue was declared constant.

Fixed the Soderlind-family and ImEx Gustafsson ``SUNAdaptController`` modules so
that a zero local error estimate no longer leads to an arbitrary step size
reduction or growth on the following steps. A zero error estimate now restarts
the controller history.

ARKODE now returns ``ARK_CONTROLLER_ERR`` when a ``SUNAdaptController`` returns
``NaN`` for the new step size or otherwise fails during a step. Previously these
failures were reported as ``ARK_ERR_FAILURE`` or ``ARK_UNRECOGNIZED_ERROR``.

**Deprecation Notices**

Public declarations of ``SUNAdaptController``, ``N_Vector``,
``SUNLinearSolver``, and ``SUNNonlinearSolver`` operations specific to a
particular implementation are deprecated and have been moved into new headers
with ``*_deprecated.h`` suffixes. Corresponding generic operations should be
used instead and will be required in version 8.1.0 when the deprecated headers
are removed. For example, ``N_VScale_Serial`` is now deprecated and should be
replaced with ``N_VScale``. To continue using ``N_VScale_Serial``, include
``include/nvector/nvector_serial_deprecated.h``. A full table of the deprecated
operations and their new headers is provided below.

+------------------------+----------------------------------------------+-----------------------------------------------------------------------------------------------------+
| Component              | Deprecated function families                 | New headers to restore deprecated operations                                                        |
+========================+==============================================+=====================================================================================================+
| ``SUNAdaptController`` | 21 ``SUNAdaptController_*_<implementation>`` | ``sunadaptcontroller_imexgus_deprecated.h``, ``sunadaptcontroller_mrihtol_deprecated.h``,           |
|                        | operations                                   | ``sunadaptcontroller_soderlind_deprecated.h``                                                       |
+------------------------+----------------------------------------------+-----------------------------------------------------------------------------------------------------+
| ``N_Vector``           | 628 ``N_V*_<implementation>`` operations     | ``nvector_cuda_deprecated.h``, ``nvector_hip_deprecated.h``, ``nvector_manyvector_deprecated.h``,   |
|                        |                                              | ``nvector_mpimanyvector_deprecated.h``, ``nvector_mpiplusx_deprecated.h``,                          |
|                        |                                              | ``nvector_openmp_deprecated.h``,                                                                    |
|                        |                                              | ``nvector_parallel_deprecated.h``, ``nvector_parhyp_deprecated.h``, ``nvector_petsc_deprecated.h``, |
|                        |                                              | ``nvector_raja_deprecated.h``, ``nvector_serial_deprecated.h``,                                     |
|                        |                                              | ``nvector_sycl_deprecated.h``, ``nvector_trilinos_deprecated.h``                                    |
+------------------------+----------------------------------------------+-----------------------------------------------------------------------------------------------------+
| ``SUNLinearSolver``    | 140 ``SUNLinSol*_<implementation>``          | ``sunlinsol_band_deprecated.h``,                                                                    |
|                        | operations                                   | ``sunlinsol_dense_deprecated.h``, ``sunlinsol_klu_deprecated.h``,                                   |
|                        |                                              | ``sunlinsol_lapackband_deprecated.h``, ``sunlinsol_lapackdense_deprecated.h``,                      |
|                        |                                              | ``sunlinsol_magmadense_deprecated.h``, ``sunlinsol_onemkldense_deprecated.h``,                      |
|                        |                                              | ``sunlinsol_pcg_deprecated.h``, ``sunlinsol_spbcgs_deprecated.h``,                                  |
|                        |                                              | ``sunlinsol_spfgmr_deprecated.h``, ``sunlinsol_spgmr_deprecated.h``,                                |
|                        |                                              | ``sunlinsol_sptfqmr_deprecated.h``, ``sunlinsol_superludist_deprecated.h``,                         |
|                        |                                              | ``sunlinsol_superlumt_deprecated.h``                                                                |
+------------------------+----------------------------------------------+-----------------------------------------------------------------------------------------------------+
| ``SUNNonlinearSolver`` | 50 ``SUNNonlinSol*_<implementation>``        | ``sunnonlinsol_auto_deprecated.h``, ``sunnonlinsol_fixedpoint_deprecated.h``,                       |
|                        | operations                                   | ``sunnonlinsol_newton_deprecated.h``, ``sunnonlinsol_petscsnes_deprecated.h``                       |
+------------------------+----------------------------------------------+-----------------------------------------------------------------------------------------------------+
