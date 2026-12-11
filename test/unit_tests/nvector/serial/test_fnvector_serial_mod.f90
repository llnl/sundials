! -----------------------------------------------------------------
! Programmer(s): Cody J. Balos @ LLNL
! -----------------------------------------------------------------
! SUNDIALS Copyright Start
! Copyright (c) 2025-2026, Lawrence Livermore National Security,
! University of Maryland Baltimore County, and the SUNDIALS contributors.
! Copyright (c) 2013-2025, Lawrence Livermore National Security
! and Southern Methodist University.
! Copyright (c) 2002-2013, Lawrence Livermore National Security.
! All rights reserved.
!
! See the top-level LICENSE and NOTICE files for details.
!
! SPDX-License-Identifier: BSD-3-Clause
! SUNDIALS Copyright End
! -----------------------------------------------------------------
! This file tests the Fortran 2003 interface to the SUNDIALS
! serial N_Vector implementation.
! -----------------------------------------------------------------

module test_nvector_serial
  use, intrinsic :: iso_c_binding

  use fnvector_serial_mod
  use test_utilities
  implicit none

  integer(kind=myindextype), parameter :: N = 100 ! vector length
  integer(c_int), parameter :: nv = 3 ! length of vector arrays

contains

  integer function smoke_tests() result(ret)
    implicit none

    integer(c_long)            :: ival               ! integer work value
    integer(c_int)             :: ierr               ! dot product status
    real(c_double)             :: rval               ! real work value
    real(c_double)             :: dotval             ! real dot product output
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    real(c_double), parameter  :: global_dot = 3.0_c_double*N, local_dot = 2.0_c_double*N
    complex(c_double_complex)  :: sval               ! scalar dot product output
    complex(c_double_complex)  :: Xdata(N)           ! vector data array
    complex(c_double_complex), pointer :: xptr(:)    ! pointer to vector data array
    complex(c_double_complex)  :: nvarr(nv)          ! array of nv scalartype constants to go with vector array
#else
    real(c_double), parameter  :: global_dot = 6.0_c_double*N, local_dot = 4.0_c_double*N
    real(c_double)             :: sval(1)            ! scalar dot product output
    real(c_double)             :: xdata(N)           ! vector data array
    real(c_double), pointer    :: xptr(:)            ! pointer to vector data array
    real(c_double)             :: nvarr(nv)          ! array of nv scalartype constants to go with vector array
#endif
    real(c_double)             :: normarr(nv)        ! array of nv realtype constants to go with vector array
    type(N_Vector), pointer    :: x, y, z, tmp       ! N_Vectors
    type(c_ptr)                :: xvecs, zvecs       ! C pointer to array of C pointers to N_Vectors

    !===== Setup ====
    x => FN_VMake_Serial(N, xdata, sunctx)
    call FN_VConst(ONE, x)
    y => FN_VClone(x)
    call FN_VConst(ONE, y)
    z => FN_VClone(x)
    call FN_VConst(ONE, z)

    xvecs = FN_VCloneVectorArray(nv, x)
    zvecs = FN_VCloneVectorArray(nv, z)
    normarr = (/ONE, ONE, ONE/)
    nvarr = (/ONE, ONE, ONE/)

    !===== Test =====

    ! test constructors
    tmp => FN_VNewEmpty_Serial(N, sunctx)
    call FN_VDestroy(tmp)
    tmp => FN_VMake_Serial(N, xdata, sunctx)
    call FN_VDestroy(tmp)
    tmp => FN_VNew_Serial(N, sunctx)
    call FN_VDestroy(tmp)
    tmp => FN_VCloneEmpty(x)
    call FN_VDestroy(tmp)

    ! test generic vector functions
    ival = FN_VGetVectorID(x)
    xptr => FN_VGetArrayPointer(x)
    call FN_VSetArrayPointer(xdata, x)
    ival = FN_VGetCommunicator(x)
    ival = FN_VGetLength(x)

    ! test standard vector operations
    call FN_VLinearSum(ONE, x, ONE, y, z)
    call FN_VConst(ONE, z)
    call FN_VProd(x, y, z)
    call FN_VDiv(x, y, z)
    call FN_VScale(ONE, x, y)
    call FN_VAbs(x, y)
    call FN_VInv(x, z)
    call FN_VAddConst(x, ONE, z)
    rval = FN_VMaxNorm(x)
    rval = FN_VWrmsNorm(x, y)
    rval = FN_VWrmsNormMask(x, y, z)
    rval = FN_VMin(x)
    rval = FN_VWL2Norm(x, y)
    rval = FN_VL1Norm(x)
    call FN_VCompare(1.d0, x, y)
    ival = FN_VInvTest(x, y)
    ival = FN_VConstrMask(z, x, y)
    rval = FN_VMinQuotient(x, y)

    ! test fused vector operations
    ival = FN_VLinearCombination(nv, nvarr, xvecs, x)
    ival = FN_VScaleAddMulti(nv, nvarr, x, xvecs, zvecs)
    ival = FN_VDotProdMulti(nv, x, xvecs, nvarr)

    ! test vector array operations
    ival = FN_VLinearSumVectorArray(nv, ONE, xvecs, ONE, xvecs, zvecs)
    ival = FN_VScaleVectorArray(nv, nvarr, xvecs, zvecs)
    ival = FN_VConstVectorArray(nv, ONE, xvecs)
    ival = FN_VWrmsNormVectorArray(nv, xvecs, xvecs, normarr)
    ival = FN_VWrmsNormMaskVectorArray(nv, xvecs, xvecs, x, normarr)

    ! test the status and output of each dot product
    ret = 0
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    ! conjg(1+i)*(1+2i) = 3+i, and conjg(1+i)*(1+i) = 2.
    call FN_VConst((1.0_c_double, 1.0_c_double), x)
    call FN_VConst((1.0_c_double, 2.0_c_double), y)
#else
    call FN_VConst(2.0_c_double, x)
    call FN_VConst(3.0_c_double, y)
#endif
    dotval = -1.0_c_double
    ierr = FN_VDotProdReal(x, y, dotval)
    if (ierr /= SUN_SUCCESS) then
      ret = 1
    else if (dotval /= global_dot) then
      ret = 1
    end if
    dotval = -1.0_c_double
    ierr = FN_VDotProdLocalReal(x, x, dotval)
    if (ierr /= SUN_SUCCESS) then
      ret = 1
    else if (dotval /= local_dot) then
      ret = 1
    end if
    ierr = FN_VDotProd(x, y, sval)
    if (ierr /= SUN_SUCCESS) ret = 1

    !==== Cleanup =====
    call FN_VDestroy(x)
    call FN_VDestroy(y)
    call FN_VDestroy(z)
    call FN_VDestroyVectorArray(xvecs, nv)
    call FN_VDestroyVectorArray(zvecs, nv)

  end function smoke_tests

  integer function unit_tests() result(fails)
    use test_fnvector
    implicit none

#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    complex(c_double_complex) :: xdata(N) ! vector data array
#else
    real(c_double)            :: xdata(N) ! vector data array
#endif
    type(N_Vector), pointer   :: x        ! N_Vectors

    !===== Setup ====
    fails = 0

    x => FN_VMake_Serial(N, xdata, sunctx)
    call FN_VConst(ONE, x)

    !==== tests ====
    fails = Test_FN_VMake(x, N, 0)
    fails = Test_FN_VGetArrayPointer(x, N, 0)
    fails = Test_FN_VLinearCombination(x, N, 0)

    !=== cleanup ====
    call FN_VDestroy(x)

  end function unit_tests

end module

function check_ans(ans, X, local_length) result(failure)
  use, intrinsic :: iso_c_binding
  use test_utilities
  implicit none

  integer(kind=myindextype) :: failure
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
  complex(C_DOUBLE_COMPLEX)  :: ans
#else
  real(C_DOUBLE)             :: ans
#endif
  type(N_Vector)             :: X
  integer(kind=myindextype)  :: local_length, i
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
  complex(C_DOUBLE_COMPLEX), pointer :: Xdata(:)
#else
  real(C_DOUBLE), pointer    :: Xdata(:)
#endif

  failure = 0

  Xdata => FN_VGetArrayPointer(X)
  do i = 1, local_length
    if (FNEQ(Xdata(i), ans) > 0) then
      failure = failure + 1
    end if
  end do
end function check_ans

logical function has_data(X) result(failure)
  use, intrinsic :: iso_c_binding
  use test_utilities
  implicit none

  type(N_Vector)          :: X
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
  complex(C_DOUBLE_COMPLEX), pointer :: xptr(:)
#else
  real(C_DOUBLE), pointer :: xptr(:)
#endif

  xptr => FN_VGetArrayPointer(x)
  failure = associated(xptr)
end function has_data

program main
  !======== Inclusions ==========
  use, intrinsic :: iso_c_binding
  use test_nvector_serial

  !======== Declarations ========
  implicit none
  integer :: fails = 0

  !============== Introduction =============
  print *, 'Serial N_Vector Fortran 2003 interface test'

  call Test_Init(SUN_COMM_NULL)

  fails = smoke_tests()
  if (fails /= 0) then
    print *, 'FAILURE: smoke tests failed'
    stop 1
  else
    print *, 'SUCCESS: smoke tests passed'
  end if

  fails = unit_tests()
  if (fails /= 0) then
    print *, 'FAILURE: n unit tests failed'
    stop 1
  else
    print *, 'SUCCESS: all unit tests passed'
  end if

  call Test_Finalize()

end program main
