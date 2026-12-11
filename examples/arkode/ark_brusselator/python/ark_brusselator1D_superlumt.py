#!/usr/bin/env python3
# -----------------------------------------------------------------
# Programmer(s): Cody J. Balos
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
# This is a direct port of the C example,
#   examples/arkode/C_superlu-mt/ark_brusselator1D_FEM_slu.c
# to use sundials4py.
# -----------------------------------------------------------------

import sys

import numpy as np
from sundials4py.arkode import *
from sundials4py.core import *


class Brusselator1DProblem:
    def __init__(self, N, a, b, du, dv, dw, ep):
        self.N = N
        self.a = a
        self.b = b
        self.ep = ep

        # Cluster mesh points near the endpoints, as in the C example.
        z = np.linspace(-5.0, 5.0, N, dtype=sunrealtype)
        self.x = 0.5 * (1.0 + np.arctan(z) / np.arctan(z[-1]))
        self.h = np.diff(self.x)
        self.diffusion = np.array([du, dv, dw], dtype=sunrealtype) / self.h[:, None]

        # Linear basis functions at the three Gauss points on each element.
        point = np.sqrt(3.0 / 5.0)
        points = np.array([-point, 0.0, point], dtype=sunrealtype)
        self.basis = 0.5 * np.column_stack((1.0 - points, 1.0 + points))
        self.weights = self.h[:, None] * np.array([5, 8, 5], dtype=sunrealtype) / 18.0

    def set_init_cond(self, yvec):
        y = N_VGetArrayPointer(yvec).reshape((self.N, 3))
        y[:] = (self.a, self.b / self.a, self.b)
        y[:] += 0.1 * np.sin(np.pi * self.x[:, None])

    def quadrature_state(self, y):
        # Interpolate the two nodal states of each element to its Gauss points.
        return (self.basis @ np.stack((y[:-1], y[1:]), axis=1)).transpose(2, 0, 1)

    def f(self, t, yvec, ydotvec, user_data):
        y = N_VGetArrayPointer(yvec).reshape((self.N, 3))
        ydot = N_VGetArrayPointer(ydotvec).reshape((self.N, 3))
        u, v, w = self.quadrature_state(y)
        reaction = np.stack(
            (
                self.a - (w + 1.0) * u + v * u**2,
                w * u - v * u**2,
                (self.b - w) / self.ep - w * u,
            ),
            axis=-1,
        )
        element_rhs = np.einsum("qi,eq,eqa->eia", self.basis, self.weights, reaction)
        flux = self.diffusion * (y[1:] - y[:-1])
        element_rhs[:, 0] += flux
        element_rhs[:, 1] -= flux

        # Only interior test functions contribute to the RHS.
        ydot[0] = ydot[-1] = 0.0
        ydot[1:-1] = element_rhs[:-1, 1] + element_rhs[1:, 0]
        return 0

    def jac(self, t, yvec, fyvec, J, tmp1, tmp2, tmp3, user_data):
        y = N_VGetArrayPointer(yvec).reshape((self.N, 3))
        u, v, w = self.quadrature_state(y)
        reaction_jac = np.empty((*u.shape, 3, 3), dtype=y.dtype)
        reaction_jac[..., 0, 0] = 2.0 * u * v - w - 1.0
        reaction_jac[..., 0, 1] = u**2
        reaction_jac[..., 0, 2] = -u
        reaction_jac[..., 1, 0] = w - 2.0 * u * v
        reaction_jac[..., 1, 1] = -(u**2)
        reaction_jac[..., 1, 2] = u
        reaction_jac[..., 2, 0] = -w
        reaction_jac[..., 2, 1] = 0.0
        reaction_jac[..., 2, 2] = -1.0 / self.ep - u

        # Element axes: element, test node, equation, trial node, state variable.
        blocks = np.einsum(
            "qi,eq,qj,eqab->eiajb", self.basis, self.weights, self.basis, reaction_jac
        )
        for s in range(3):
            blocks[:, 0, s, 0, s] -= self.diffusion[:, s]
            blocks[:, 0, s, 1, s] += self.diffusion[:, s]
            blocks[:, 1, s, 0, s] += self.diffusion[:, s]
            blocks[:, 1, s, 1, s] -= self.diffusion[:, s]

        # CSR rows are equations. Each interior row depends on the three state
        # variables at the left, center, and right nodes, including endpoints.
        values = np.stack(
            (
                blocks[:-1, 1, :, 0, :],
                blocks[:-1, 1, :, 1, :] + blocks[1:, 0, :, 0, :],
                blocks[1:, 0, :, 1, :],
            ),
            axis=2,
        ).ravel()
        rowptrs = SUNSparseMatrix_IndexPointers(J)
        rowptrs[:3] = 0
        rowptrs[3:-3] = 9 * np.arange(3 * (self.N - 2) + 1)
        rowptrs[-3:] = values.size
        columns = 3 * np.arange(self.N - 2)[:, None] + np.arange(9)
        columns = columns.repeat(3, axis=0).ravel()
        SUNSparseMatrix_IndexValues(J)[: values.size] = columns
        SUNSparseMatrix_Data(J)[: values.size] = values
        return 0

    def mass_matrix(self, t, M, user_data, tmp1, tmp2, tmp3):
        rowptrs = SUNSparseMatrix_IndexPointers(M)
        columns = SUNSparseMatrix_IndexValues(M)
        values = SUNSparseMatrix_Data(M)
        nz = 0
        for i in range(self.N):
            # The two linear basis functions give h/6 * [[2, 1], [1, 2]].
            left = self.h[i - 1] / 6.0 if i > 0 else 0.0
            right = self.h[i] / 6.0 if i < self.N - 1 else 0.0
            for s in range(3):
                row = 3 * i + s
                rowptrs[row] = nz
                if i > 0:
                    columns[nz], values[nz] = row - 3, left
                    nz += 1
                columns[nz], values[nz] = row, 2.0 * (left + right)
                nz += 1
                if i < self.N - 1:
                    columns[nz], values[nz] = row + 3, right
                    nz += 1
        rowptrs[-1] = nz
        return 0


def main(num_threads=1):
    if "SUNLinSol_SuperLUMT" not in globals():
        raise RuntimeError("SUNLinSol_SuperLUMT is unavailable in this build")

    T0 = 0.0
    Tf = 10.0
    Nt = 100
    N = 201
    a = 0.6
    b = 2.0
    du = 0.025
    dv = 0.025
    dw = 0.025
    ep = 1.0e-5
    reltol = 1.0e-6
    abstol = 1.0e-10

    status, sunctx = SUNContext_Create(SUN_COMM_NULL)
    assert status == SUN_SUCCESS
    NEQ = 3 * N
    NNZ = 15 * NEQ
    y = N_VNew_Serial(NEQ, sunctx)
    assert y is not None

    problem = Brusselator1DProblem(N, a, b, du, dv, dw, ep)
    problem.set_init_cond(y)
    masks = [N_VClone(y) for _ in range(3)]
    for s, mask in enumerate(masks):
        N_VConst(0.0, mask)
        N_VGetArrayPointer(mask).reshape((N, 3))[:, s] = 1.0

    ark = ARKStepCreate(None, problem.f, T0, y, sunctx)
    assert ark is not None
    assert ARKodeSStolerances(ark.get(), reltol, abstol) == ARK_SUCCESS
    assert ARKodeResStolerance(ark.get(), abstol) == ARK_SUCCESS
    assert ARKodeSetAutonomous(ark.get(), 1) == ARK_SUCCESS

    A = SUNSparseMatrix(NEQ, NEQ, NNZ, SUN_CSR_MAT, sunctx)
    assert A is not None
    LS = SUNLinSol_SuperLUMT(y, A, num_threads, sunctx)
    assert LS is not None
    M = SUNMatClone(A)
    assert M is not None
    MLS = SUNLinSol_SuperLUMT(y, M, num_threads, sunctx)
    assert MLS is not None

    assert ARKodeSetLinearSolver(ark.get(), LS, A) == ARK_SUCCESS
    assert ARKodeSetJacFn(ark.get(), problem.jac) == ARK_SUCCESS
    assert ARKodeSetMassLinearSolver(ark.get(), MLS, M, 0) == ARK_SUCCESS
    assert ARKodeSetMassFn(ark.get(), problem.mass_matrix) == ARK_SUCCESS

    print("\n1D FEM Brusselator PDE test problem:")
    print(f"    N = {N},  NEQ = {NEQ}")
    print(f"    num_threads = {num_threads}")
    print(f"    problem parameters:  a = {a:g},  b = {b:g},  ep = {ep:g}")
    print(f"    diffusion coefficients:  du = {du:g},  dv = {dv:g},  dw = {dw:g}")
    print(f"    reltol = {reltol:.1e},  abstol = {abstol:.1e}\n")

    np.savetxt("bruss_FEM_mesh.txt", problem.x, fmt="%.16e")
    with (
        open("bruss_FEM_u.txt", "w") as ufid,
        open("bruss_FEM_v.txt", "w") as vfid,
        open("bruss_FEM_w.txt", "w") as wfid,
    ):
        ydata = N_VGetArrayPointer(y).reshape((N, 3))
        for s, fid in enumerate((ufid, vfid, wfid)):
            np.savetxt(fid, ydata[:, s][None, :], fmt="%.16e")

        print("        t      ||u||_rms   ||v||_rms   ||w||_rms")
        print("   ----------------------------------------------")
        for i in range(1, Nt + 1):
            tout = T0 + (Tf - T0) * i / Nt
            status, t = ARKodeEvolve(ark.get(), tout, y, ARK_NORMAL)
            if status < ARK_SUCCESS:
                raise RuntimeError(f"ARKodeEvolve failed with status {status} at t={t}")
            tolerance = 10 * np.finfo(sunrealtype).eps * max(1.0, abs(tout))
            if abs(t - tout) > tolerance:
                raise RuntimeError(
                    f"ARKodeEvolve stopped at t={t}, before requested tout={tout}"
                )

            u, v, w = (N_VWL2Norm(y, mask) / np.sqrt(N) for mask in masks)
            print(f"  {t:10.6f}  {u:10.6f}  {v:10.6f}  {w:10.6f}")
            for s, fid in enumerate((ufid, vfid, wfid)):
                np.savetxt(fid, ydata[:, s][None, :], fmt="%.16e")
        print("   ----------------------------------------------")

    status, nst = ARKodeGetNumSteps(ark.get())
    assert status == ARK_SUCCESS
    status, nst_a = ARKodeGetNumStepAttempts(ark.get())
    assert status == ARK_SUCCESS
    status, nfe = ARKodeGetNumRhsEvals(ark.get(), 0)
    assert status == ARK_SUCCESS
    status, nfi = ARKodeGetNumRhsEvals(ark.get(), 1)
    assert status == ARK_SUCCESS

    print("\nFinal Solver Statistics:")
    print(f"   Internal solver steps = {nst} (attempted = {nst_a})")
    print(f"   Total RHS evals:  Fe = {nfe},  Fi = {nfi}")
    for label, getter in (
        ("Total mass matrix setups", ARKodeGetNumMassSetups),
        ("Total mass matrix solves", ARKodeGetNumMassSolves),
        ("Total mass times evals", ARKodeGetNumMassMult),
        ("Total linear solver setups", ARKodeGetNumLinSolvSetups),
        ("Total number of Jacobian evaluations", ARKodeGetNumJacEvals),
        ("Total number of nonlinear iterations", ARKodeGetNumNonlinSolvIters),
        (
            "Total number of nonlinear solver convergence failures",
            ARKodeGetNumNonlinSolvConvFails,
        ),
        ("Total number of error test failures", ARKodeGetNumErrTestFails),
    ):
        status, count = getter(ark.get())
        assert status == ARK_SUCCESS
        print(f"   {label} = {count}")
    return t


def test_brusselator_fem_csr_jacobian():
    N = 7
    n = 3 * N
    problem = Brusselator1DProblem(N, 0.6, 2.0, 0.025, 0.03, 0.02, 1.0e-5)
    status, sunctx = SUNContext_Create(SUN_COMM_NULL)
    assert status == SUN_SUCCESS
    y = N_VNew_Serial(n, sunctx)
    p = N_VClone(y)
    product = N_VClone(y)
    rhs = N_VClone(y)
    state = np.linspace(0.8, 2.1, n, dtype=sunrealtype)
    direction = np.linspace(-0.7, 0.9, n, dtype=sunrealtype)
    ydata = N_VGetArrayPointer(y)
    ydata[:] = state
    N_VGetArrayPointer(p)[:] = direction

    J = SUNSparseMatrix(n, n, 9 * n, SUN_CSR_MAT, sunctx)
    assert problem.jac(0.0, y, None, J, None, None, None, None) == 0
    assert SUNMatMatvec(J, p, product) == SUN_SUCCESS

    eps = np.finfo(sunrealtype).eps
    step = max(1.0e-4, eps ** (1.0 / 3.0))
    ydata[:] = state + step * direction
    assert problem.f(0.0, y, rhs, None) == 0
    forward = N_VGetArrayPointer(rhs).copy()
    ydata[:] = state - step * direction
    assert problem.f(0.0, y, rhs, None) == 0
    difference = (forward - N_VGetArrayPointer(rhs)) / (2.0 * step)
    actual = N_VGetArrayPointer(product)
    np.testing.assert_allclose(
        actual, difference, rtol=50 * np.sqrt(eps), atol=50 * eps**0.75
    )
    np.testing.assert_array_equal(actual.reshape((N, 3))[[0, -1]], 0.0)


def test_ark_brusselator1d_superlumt(tmp_path, monkeypatch):
    if "SUNLinSol_SuperLUMT" not in globals():
        import pytest

        pytest.skip("SUNLinSol_SuperLUMT is unavailable in this build")
    monkeypatch.chdir(tmp_path)
    assert abs(main(num_threads=2) - 10.0) <= 100 * np.finfo(sunrealtype).eps


if __name__ == "__main__":
    main(int(sys.argv[1], 0) if len(sys.argv) > 1 else 1)
