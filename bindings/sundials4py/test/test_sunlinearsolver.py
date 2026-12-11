# -----------------------------------------------------------------
# Programmer(s): Cody J. Balos @ LLNL
# -----------------------------------------------------------------
# SUNDIALS Copyright Start
# Copyright (c) 2025-2026, Lawrence Livermore National Security,
# University of Maryland Baltimore County, and the SUNDIALS contributors.
# Copyright (c) 2013-2025, Lawrence Livermore National Security
# and Southern Methodist University.
# Copyright (c) 2002-2013, Lawrence Livermore National Security.
# All rights reserved.
#
# See the top-level LICENSE and NOTICE files for details.
#
# SPDX-License-Identifier: BSD-3-Clause
# SUNDIALS Copyright End
# -----------------------------------------------------------------

import os
import sys

import numpy as np
import pytest
from fixtures import *
from sundials4py.core import *


def test_create_dense(sunctx, nvec):
    A = SUNDenseMatrix(N_VGetLength(nvec), N_VGetLength(nvec), sunctx)
    LS = SUNLinSol_Dense(nvec, A, sunctx)
    assert LS is not None


def test_create_band(sunctx, nvec):
    A = SUNBandMatrix(N_VGetLength(nvec), 1, 1, sunctx)
    LS = SUNLinSol_Band(nvec, A, sunctx)
    assert LS is not None


def test_create_spgmr(sunctx, nvec):
    LS = SUNLinSol_SPGMR(nvec, SUN_PREC_NONE, 0, sunctx)
    assert LS is not None


def test_create_pcg(sunctx, nvec):
    LS = SUNLinSol_PCG(nvec, SUN_PREC_NONE, 0, sunctx)
    assert LS is not None


def test_create_spbcgs(sunctx, nvec):
    LS = SUNLinSol_SPBCGS(nvec, SUN_PREC_NONE, 0, sunctx)
    assert LS is not None


def test_create_sptfqmr(sunctx, nvec):
    LS = SUNLinSol_SPTFQMR(nvec, SUN_PREC_NONE, 0, sunctx)
    assert LS is not None


def test_create_klu_if_available(sunctx, nvec):
    if not hasattr(sys.modules[__name__], "SUNLinSol_KLU"):
        pytest.skip("SUNLinSol_KLU is unavailable in this build")

    assert SUNKLU_ORDERING_DEFAULT == 1
    assert SUNKLU_REINIT_FULL == 1
    assert SUNKLU_REINIT_PARTIAL == 2
    n = N_VGetLength(nvec)
    A = SUNSparseMatrix(n, n, n, SUN_CSC_MAT, sunctx)
    assert A is not None

    data = SUNSparseMatrix_Data(A)
    rowvals = SUNSparseMatrix_IndexValues(A)
    colptrs = SUNSparseMatrix_IndexPointers(A)
    data[:] = [1.0] * n
    rowvals[:] = list(range(n))
    colptrs[:] = list(range(n + 1))

    LS = SUNLinSol_KLU(nvec, A, sunctx)
    assert LS is not None
    assert SUNLinSolGetType(LS) == SUNLINEARSOLVER_DIRECT
    assert SUNLinSolGetID(LS) == SUNLINEARSOLVER_KLU

    assert SUNLinSol_KLUSetOrdering(LS, SUNKLU_ORDERING_DEFAULT) == SUN_SUCCESS
    assert SUNLinSol_KLUGetCommon(LS) is not None
    assert SUNLinSolInitialize(LS) == SUN_SUCCESS
    assert SUNLinSolSetup(LS, A) == SUN_SUCCESS
    assert SUNLinSol_KLUGetSymbolic(LS) is not None
    assert SUNLinSol_KLUGetNumeric(LS) is not None

    assert SUNLinSol_KLUReInit(LS, A, n, SUNKLU_REINIT_PARTIAL) == SUN_SUCCESS
    assert SUNLinSolSetup(LS, A) == SUN_SUCCESS
    assert SUNLinSol_KLUReInit(LS, A, n, SUNKLU_REINIT_FULL) == SUN_SUCCESS
    assert SUNSparseMatrix_NNZ(A) == n


def test_create_superlumt_if_available(sunctx, nvec):
    if not hasattr(sys.modules[__name__], "SUNLinSol_SuperLUMT"):
        pytest.skip("SUNLinSol_SuperLUMT is not enabled in this build")

    n = N_VGetLength(nvec)
    A = SUNSparseMatrix(n, n, n, SUN_CSR_MAT, sunctx)
    data = SUNSparseMatrix_Data(A)
    colinds = SUNSparseMatrix_IndexValues(A)
    rowptrs = SUNSparseMatrix_IndexPointers(A)
    data[:] = [1.0] * n
    colinds[:] = list(range(n))
    rowptrs[:] = list(range(n + 1))

    LS = SUNLinSol_SuperLUMT(nvec, A, 1, sunctx)
    assert LS is not None
    assert SUNLinSolGetType(LS) == SUNLINEARSOLVER_DIRECT
    assert SUNLinSolGetID(LS) == SUNLINEARSOLVER_SUPERLUMT
    assert SUNLinSol_SuperLUMTSetOrdering(LS, SUNSLUMT_ORDERING_DEFAULT) == SUN_SUCCESS
    assert SUNLinSolInitialize(LS) == SUN_SUCCESS
    assert SUNLinSolSetup(LS, A) == SUN_SUCCESS


@pytest.mark.parametrize("sparse_type", [SUN_CSR_MAT, SUN_CSC_MAT], ids=["CSR", "CSC"])
@pytest.mark.parametrize("num_threads", [1, 2], ids=["single-thread", "two-threads"])
def test_superlumt_solve_if_available(sunctx, sparse_type, num_threads):
    if not hasattr(sys.modules[__name__], "SUNLinSol_SuperLUMT"):
        message = "SUNLinSol_SuperLUMT is unavailable in this build"
        if os.environ.get("SUNDIALS_REQUIRE_SUPERLUMT") == "1":
            pytest.fail(message)
        pytest.skip(message)

    matrix = np.array([[4.0, 1.0, 0.0], [2.0, 5.0, 1.0], [0.0, 3.0, 6.0]])
    expected = np.array([1.0, 2.0, 3.0])
    rhs_data = matrix @ expected
    y = N_VNew_Serial(3, sunctx)
    rhs = N_VNew_Serial(3, sunctx)
    solution = N_VNew_Serial(3, sunctx)
    N_VGetArrayPointer(rhs)[:] = rhs_data

    A = SUNSparseMatrix(3, 3, 7, sparse_type, sunctx)
    data = SUNSparseMatrix_Data(A)
    indices = SUNSparseMatrix_IndexValues(A)
    pointers = SUNSparseMatrix_IndexPointers(A)
    if sparse_type == SUN_CSR_MAT:
        data[:] = [4.0, 1.0, 2.0, 5.0, 1.0, 3.0, 6.0]
        indices[:] = [0, 1, 0, 1, 2, 1, 2]
    else:
        data[:] = [4.0, 2.0, 1.0, 5.0, 3.0, 1.0, 6.0]
        indices[:] = [0, 1, 0, 1, 2, 1, 2]
    pointers[:] = [0, 2, 5, 7]

    LS = SUNLinSol_SuperLUMT(y, A, num_threads, sunctx)
    assert LS is not None
    assert SUNLinSolGetType(LS) == SUNLINEARSOLVER_DIRECT
    assert SUNLinSolGetID(LS) == SUNLINEARSOLVER_SUPERLUMT
    assert SUNLinSol_SuperLUMTSetOrdering(LS, SUNSLUMT_ORDERING_DEFAULT) == SUN_SUCCESS
    assert SUNLinSolInitialize(LS) == SUN_SUCCESS
    assert SUNLinSolSetup(LS, A) == SUN_SUCCESS
    assert SUNLinSolSolve(LS, A, solution, rhs, 0.0) == SUN_SUCCESS

    computed = N_VGetArrayPointer(solution)
    tolerance = 10 * np.finfo(sunrealtype).eps
    np.testing.assert_allclose(computed, expected, rtol=tolerance, atol=tolerance)
    np.testing.assert_allclose(matrix @ computed, rhs_data, rtol=tolerance, atol=tolerance)


def test_get_type_and_id(sunctx, nvec):
    A = SUNDenseMatrix(N_VGetLength(nvec), N_VGetLength(nvec), sunctx)
    LS = SUNLinSol_Dense(nvec, A, sunctx)
    typ = SUNLinSolGetType(LS)
    id = SUNLinSolGetID(LS)
    assert typ == SUNLINEARSOLVER_DIRECT
    assert id == SUNLINEARSOLVER_DENSE


def test_initialize_setup(sunctx, nvec):
    A = SUNDenseMatrix(N_VGetLength(nvec), N_VGetLength(nvec), sunctx)
    LS = SUNLinSol_Dense(nvec, A, sunctx)
    ret_init = SUNLinSolInitialize(LS)
    ret_setup = SUNLinSolSetup(LS, A)
    assert isinstance(ret_init, int)
    assert isinstance(ret_setup, int)


def test_num_iters_resnorm_lastflag(sunctx, nvec):
    LS = SUNLinSol_SPGMR(nvec, 0, 0, sunctx)
    niters = SUNLinSolNumIters(LS)
    resnorm = SUNLinSolResNorm(LS)
    lastflag = SUNLinSolLastFlag(LS)
    assert isinstance(niters, int)
    assert isinstance(resnorm, float)
    assert isinstance(lastflag, int)


def test_sunlinsol_set_atimes(sunctx):
    x = N_VNew_Serial(1, sunctx)
    y = N_VNew_Serial(1, sunctx)

    LS = SUNLinSol_SPGMR(x, 0, 0, sunctx)
    assert LS is not None

    # Define a dummy ATimes function
    called = {"flag": False}

    def atimes(LS, x, y):
        called["flag"] = True
        return 0

    # Set the ATimes function
    ret = SUNLinSolSetATimes(LS, atimes)
    assert ret == SUN_SUCCESS

    SUNLinSolInitialize(LS)
    SUNLinSolSetup(LS, None)
    SUNLinSolSolve(LS, None, x, y, 1e-2)
    assert called["flag"]


def test_sunlinsol_set_preconditioner(sunctx):
    x = N_VNew_Serial(1, sunctx)
    y = N_VNew_Serial(1, sunctx)

    LS = SUNLinSol_SPGMR(x, SUN_PREC_LEFT, 0, sunctx)
    assert LS is not None

    def atimes(_, x, y):
        return 0

    # Define a dummy preconditioner functions
    called = {"psetup": False, "psolve": False}

    def psetup(_):
        called["psetup"] = True
        return 0

    def psolve(_, r, z, tol, lr):
        called["psolve"] = True
        return 0

    # Set the ATimes function
    ret = SUNLinSolSetATimes(LS, atimes)
    assert ret == SUN_SUCCESS

    ret = SUNLinSolSetPreconditioner(LS, psetup, psolve)
    assert ret == SUN_SUCCESS

    SUNLinSolInitialize(LS)
    SUNLinSolSetup(LS, None)
    SUNLinSolSolve(LS, None, x, y, 1e-2)
    assert called["psetup"]
    assert called["psolve"]
