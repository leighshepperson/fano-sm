#!/usr/bin/env python3
"""ADVERSARIAL TWIN — investigation 1 / claim 1.3 (negative: no conjugation-twisted
O-Hermitian form).

Fresh code; primary h1_*.py neither read nor imported.  The 36 charged
Coxeter returns (M, with the charged Cartans C they preserve) are rebuilt
from the paper's cert_7_1_deck_conductor.py construction (same reconstruction
as independent_lattice_rm.py; duplicated here on purpose so this file is standalone).

Setup.  O = Z[z], z = (1+sqrt21)/2, sigma the nontrivial automorphism of
F0 = Q(sqrt21) (sigma(z) = 1 - z).  The O-structure on Z^4 lets z act as
X = M + M^{-1}.  A sigma-TWISTED (conjugate-Hermitian) refinement of a
rational bilinear form B requires B(z.x, y) = B(x, sigma(z).y), i.e.

        X^T B = B (I - X)                                   (twist)

whereas invariance under the return itself (M^T B M = B) forces

        X^T B = B X                                         (self-adjoint)

(the A2++ Cartan C satisfies the second: X^T C = C X).  Both together give
B (2X - I) = 0, and 2X - I is invertible (det = 441 = 21^2), so B = 0.  In
particular demanding that the twisted form's trace form BE the Cartan C
forces C(2X - I) = 0, i.e. 2X = I, impossible for an integer matrix X.

Claims tested (claim 1.3, negative result):
  T1  X^T C = C X for every distinct return and EVERY charged Cartan it
      preserves (self-adjointness; C nondegenerate, det C = -3).
  T2  det(2X - I) = 441 for all 36 (so 2X = I is impossible; the trace-form
      route to a twisted form is obstructed).
  T3  the full linear system {M^T B M = B, X^T B = B(I - X)} in the 16
      unknowns of B has ONLY the zero solution, for each of the 36 returns
      (no nonzero M-invariant twisted form exists at all — not just none
      refining C).
  T4  honesty check: the twist equation ALONE does have nonzero solutions
      (X^T and I-X share eigenvalues), so the obstruction genuinely comes
      from combining the twist with return-invariance/self-adjointness;
      report the dimensions.

Run:  python3 independent_lattice_obstruction.py    (cwd = this directory)
"""
from __future__ import annotations

import itertools
from collections import Counter

import sympy as sp


# ------------------------------------------------------------ reconstruction
def charged_cartans():
    J = sp.diag(1, -1, 1, 1)
    out = []
    for i in range(3):
        C = sp.Matrix([[2, -1, -1, 0],
                       [-1, 2, -1, 0],
                       [-1, -1, 2, 0],
                       [0, 0, 0, 2]])
        C[i, 3] = -1
        C[3, i] = -1
        out.append(J * C * J)
    return out


def simple_reflections(C):
    refs = []
    for i in range(4):
        S = sp.eye(4)
        for j in range(4):
            S[i, j] = S[i, j] - C[i, j]
        refs.append(S)
    return refs


def build_distinct_returns():
    carts = charged_cartans()
    sources = {}
    mats = {}
    for ci, C in enumerate(carts):
        refs = simple_reflections(C)
        for order in itertools.permutations(range(4)):
            M = sp.eye(4)
            for i in order:
                M = M * refs[i]
            key = tuple(int(v) for v in M)
            sources.setdefault(key, set()).add(ci)
            mats[key] = M
    return [(mats[k], sources[k]) for k in mats], carts


# ------------------------------------------------------------- linear algebra
def solution_dim(eq_mats):
    """Dimension of {B in Q^{4x4} : E(B) = 0 for each linear map E}.

    Each entry of eq_mats is a function B_matrix -> 4x4 matrix, linear in B.
    We build the stacked coefficient matrix on the standard basis E_ij.
    """
    cols = []
    for i in range(4):
        for j in range(4):
            Eij = sp.zeros(4, 4)
            Eij[i, j] = 1
            col = []
            for E in eq_mats:
                out = E(Eij)
                col.extend([out[r, c] for r in range(4) for c in range(4)])
            cols.append(col)
    A = sp.Matrix(cols).T  # (16*len(eqs)) x 16
    return 16 - A.rank()


def run():
    checks = {}
    distinct, carts = build_distinct_returns()
    checks["reconstruction_36_distinct"] = len(distinct) == 36
    I4 = sp.eye(4)

    ok_selfadj = True
    ok_det441 = True
    ok_nondegC = all(int(C.det()) == -3 for C in carts)
    ok_trace_route_blocked = True
    ok_no_twist = True
    twist_only_dims = Counter()
    invariant_only_dims = Counter()

    for M, src in distinct:
        X = M + M.inv()
        # T1 self-adjointness w.r.t. every preserved Cartan
        for ci in src:
            C = carts[ci]
            if not (X.T * C - C * X).is_zero_matrix:
                ok_selfadj = False
            # trace-form route: X^T C = C (I - X) would need C(2X - I) = 0
            if (C * (2 * X - I4)).is_zero_matrix:
                ok_trace_route_blocked = False
        # T2
        if int((2 * X - I4).det()) != 441:
            ok_det441 = False
        # T3: M-invariance + twist  =>  only B = 0
        eq_inv = lambda B, M=M: M.T * B * M - B
        eq_twist = lambda B, X=X: X.T * B - B * (I4 - X)
        d_both = solution_dim([eq_inv, eq_twist])
        if d_both != 0:
            ok_no_twist = False
        # T4 honesty: dimensions of the single conditions
        twist_only_dims[solution_dim([eq_twist])] += 1
        invariant_only_dims[solution_dim([eq_inv])] += 1

    checks["T1_cartans_nondegenerate_det_minus3"] = ok_nondegC
    checks["T1_X_selfadjoint_wrt_all_preserved_cartans"] = ok_selfadj
    checks["T2_det_2X_minus_I_441_all_36"] = ok_det441
    # 2X = I would make 2X - I the zero matrix (det 0), but det = 441 != 0;
    # equivalently X = I/2 is not an integer matrix.
    checks["T2_2X_equals_I_impossible"] = ok_det441
    checks["T3_no_nonzero_M_invariant_twisted_form"] = ok_no_twist
    checks["T2_trace_form_route_obstructed"] = ok_trace_route_blocked
    # T4 is informational; twist-only should be nonzero somewhere to show the
    # obstruction is genuinely the combination
    checks["T4_twist_alone_has_solutions"] = any(
        d > 0 for d in twist_only_dims)

    return checks, dict(twist_only_dims), dict(invariant_only_dims)


def main():
    checks, twist_dims, inv_dims = run()
    print("=== independent_lattice_obstruction: H1.3 (no twisted O-Hermitian form) ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    print(f"  dim profile, twist condition alone   : {twist_dims}")
    print(f"  dim profile, M-invariance alone      : {inv_dims}")
    print(f"  dim profile, both together           : 0 for all 36 (T3)")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
