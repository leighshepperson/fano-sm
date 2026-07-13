#!/usr/bin/env python3
"""Certificate for Thm 7.1 (forced deck and conductor).

FROZEN STATEMENT (THEOREMS.md, Thm 7.1): As verified: unique affine A2 form
(diag 2, kills (1,1,1)); three unit attachments (det -3); 72 ordered Coxeter
returns (36 distinct, each twice) preserving their Cartans with charpoly
f(t) = t^4 - t^3 - 3t^2 - t + 1 and SNF(M-I) = (1,1,1,3); free actions with
denominators {1,3}; unique stable sublattice of index <= 9 (index 9, quotient
(Z/3)^2, regular unipotent mod 3, order 9); conductor pullback =
<2c15*+c17*, 2c12*+c13*> (+) <tau>, dim W/C_cond = 2 = the quotient line.

PROOF STATUS: hand-proved-in-paper (form uniqueness, Cartan preservation,
one charpoly) + CERT-ESSENTIAL (the all-72 family facts, the stability
enumeration).

R4 STATUS NOTE (migration debt item, PLAN.md section 3): the fourth section
column R4 is an IMPORTED REPRESENTATIVE of the broad free generator taken
from the companion program.  It is downstream-verified — every claim checked
here (index-9 uniqueness, regular-unipotency, conductor pullback) is a
property of the induced family {q R M (q R)^{-1}} and was re-verified by the
adversarial twin (adversarial/independent_lattice_deck_fresh.py) under two genuinely
different unimodular Smith decompositions q of G_Z, so the results are
q-choice-independent.  A from-first-principles derivation of R4 remains a
documented open provenance item, not a correctness gap.

Migrated from: v8_deck_conductor.py (complete) + v4_weak_sector.py (the
mod-3 quotient-line checks: rank_3 G_Z = 15, dim W = 5).

DISCREPANCY FLAG (for the editor; review/ status board): the frozen parenthesis
"(36 distinct, each twice)" is HALF right.  Computed: the 72 ordered returns
give exactly 36 distinct matrices, but with multiplicity profile
{once: 12, twice: 12, three times: 12} (sum 72), not "each twice".  The
certificate checks the computed fact; the legacy v8 suite never asserted the
"each twice" clause.  THEOREMS.md wording needs an editor decision.
"""
from __future__ import annotations

import itertools
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402
from sympy.matrices.normalforms import smith_normal_form, hermite_normal_form  # noqa: E402

from capalgebra import G_Z  # noqa: E402
from intlinalg import snf_with_transforms, rank_mod  # noqa: E402


def affine_a2_forced():
    x, y, z = sp.symbols("x y z")
    Q = sp.Matrix([[2, x, y], [x, 2, z], [y, z, 2]])
    delta = sp.Matrix([1, 1, 1])
    sol = sp.solve(Q * delta, [x, y, z], dict=True)
    return sol


def attachment_cartans():
    J = sp.diag(1, -1, 1, 1)
    out = []
    for i in range(3):
        C = sp.Matrix([[2, -1, -1, 0], [-1, 2, -1, 0],
                       [-1, -1, 2, 0], [0, 0, 0, 2]])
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


def run():
    checks = {}
    t = sp.symbols("t")
    SALEM = sp.Poly(t ** 4 - t ** 3 - 3 * t ** 2 - t + 1, t)

    # ---- affine A2 form forced ----
    sol = affine_a2_forced()
    x, y, z = sp.symbols("x y z")
    checks["affine_A2_form_forced_unique"] = (
        len(sol) == 1 and sol[0] == {x: -1, y: -1, z: -1})

    # ---- attachments and the 72 returns ----
    carts = attachment_cartans()
    checks["three_attachments_det_minus3"] = all(int(C.det()) == -3 for C in carts)

    returns = []
    ok_form = ok_poly = ok_snf = True
    for C in carts:
        refs = simple_reflections(C)
        for order in itertools.permutations(range(4)):
            M = sp.eye(4)
            for i in order:
                M = M * refs[i]
            returns.append(M)
            if not (M.T * C * M - C).is_zero_matrix:
                ok_form = False
            if sp.Poly(M.charpoly(t).as_expr(), t) != SALEM:
                ok_poly = False
            S = smith_normal_form(M - sp.eye(4), domain=sp.ZZ)
            fac = [abs(int(S[i, i])) for i in range(4) if S[i, i] != 0]
            if fac != [1, 1, 1, 3]:
                ok_snf = False
    checks["72_returns"] = len(returns) == 72
    checks["returns_preserve_cartan"] = ok_form
    checks["returns_have_salem_charpoly"] = ok_poly
    checks["returns_SNF_M_minus_I_1113"] = ok_snf
    # 36 distinct matrices; the true multiplicity profile is 12/12/12 at
    # multiplicities 1/2/3 (see DISCREPANCY FLAG in the module docstring:
    # THEOREMS.md currently says "each twice", which is not what computation
    # gives — flagged for an editor decision, statement side)
    from collections import Counter
    cnt = Counter(tuple(int(v) for v in M) for M in returns)
    checks["returns_36_distinct"] = len(cnt) == 36
    checks["returns_multiplicity_profile_12x1_12x2_12x3"] = (
        dict(Counter(cnt.values())) == {1: 12, 2: 12, 3: 12})

    # ---- Smith free quotient q of G_Z and the section R ----
    U, S, _V = snf_with_transforms(G_Z)
    dfacs = [int(S[i, i]) for i in range(16)]
    checks["GZ_smith_1_15_6"] = dfacs == [1] * 15 + [6]
    q = U[16:20, :]
    checks["q_kills_gauge_image"] = (q * G_Z).is_zero_matrix

    # R4: imported representative (see status note in the module docstring)
    R4 = sp.Matrix([0, -2, -1, 2, -12, 6, -3, 6, 0, 0,
                    -3, 6, 6, -3, 6, 6, -6, 0, 0, 0])
    R = sp.zeros(20, 4)
    R[1, 0] = 1
    R[2, 1] = 1
    R[3, 2] = -1
    R[:, 3] = R4
    F = q * R
    checks["F_det_pm9"] = abs(int(F.det())) == 9
    HF = hermite_normal_form(F.T).T
    checks["F_lattice_index9_type_1331"] = (
        sorted(abs(int(HF[i, i])) for i in range(4)) == [1, 1, 3, 3])

    Finv = F.inv()
    frees = [F * M * Finv for M in returns]
    dens = set()
    for A in frees:
        for i in range(4):
            for j in range(4):
                dens.add(sp.Rational(A[i, j]).q)
    checks["free_action_denominators_1_3"] = dens <= {1, 3}

    # ---- universal integrality domain (the forced deck) ----
    rows = []
    for A in frees:
        B = 3 * A
        for i in range(4):
            rows.append([int(B[i, j]) % 3 for j in range(4)])
    checks["stacked_congruence_rank_2_mod3"] = rank_mod(rows, 3) == 2
    B1 = 3 * frees[0]
    checks["single_word_gives_rank_1"] = rank_mod(
        [[int(B1[i, j]) % 3 for j in range(4)] for i in range(4)], 3) == 1

    def _diag_tuples(n, k):
        if k == 1:
            return [(n,)]
        res = []
        for d in range(1, n + 1):
            if n % d == 0:
                for rest in _diag_tuples(n // d, k - 1):
                    res.append((d,) + rest)
        return res

    def hnf_sublattices(index):
        outs = []
        idxpairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
        for d in _diag_tuples(index, 4):
            for vals in itertools.product(*[range(d[i]) for (i, j) in idxpairs]):
                H = sp.zeros(4, 4)
                for k in range(4):
                    H[k, k] = d[k]
                for (pair, v) in zip(idxpairs, vals):
                    H[pair[0], pair[1]] = v
                outs.append(H)
        return outs

    def stable(H):
        Hi = H.inv()
        for A in frees:
            X = Hi * A * H
            for i in range(4):
                for j in range(4):
                    if sp.Rational(X[i, j]).q != 1:
                        return False
        return True

    counts = {}
    for idx in (1, 3, 9):
        cnt_s = 0
        stable_H = None
        for H in hnf_sublattices(idx):
            if stable(H):
                cnt_s += 1
                stable_H = H
        counts[idx] = (cnt_s, stable_H)
    checks["unique_stable_lattice_counts_0_0_1"] = (
        counts[1][0] == 0 and counts[3][0] == 0 and counts[9][0] == 1)
    L = counts[9][1]
    SL_ = smith_normal_form(L, domain=sp.ZZ)
    checks["deck_quotient_Z3_squared"] = (
        [abs(int(SL_[i, i])) for i in range(4)] == [1, 1, 3, 3])

    # on the deck: integral, regular unipotent mod 3, order 9
    Li = L.inv()
    reg_ok = ord_ok = True
    for A in frees:
        X = Li * A * L
        Xm = [[int(X[i, j]) % 3 for j in range(4)] for i in range(4)]
        Nn = sp.Matrix(Xm) - sp.eye(4)
        Pj = sp.eye(4)
        rr = []
        for _ in range(4):
            Pj = (Pj * Nn).applyfunc(lambda v: v % 3)
            rr.append(rank_mod([[int(Pj[i, j]) for j in range(4)]
                                for i in range(4)], 3))
        if rr != [3, 2, 1, 0]:
            reg_ok = False
        Y = sp.eye(4)
        o = 0
        for _ in range(9):
            Y = (Y * sp.Matrix(Xm)).applyfunc(lambda v: v % 3)
            o += 1
            if (Y - sp.eye(4)).applyfunc(lambda v: v % 3).is_zero_matrix:
                break
        if o != 9:
            ord_ok = False
    checks["returns_regular_unipotent_mod3_on_deck"] = reg_ok
    checks["returns_order_9_mod3_on_deck"] = ord_ok

    # ---- conductor pullback ----
    Lm = sp.Matrix([[int(L[i, j]) % 3 for j in range(4)] for i in range(4)])
    ann = []
    for yv in itertools.product(range(3), repeat=4):
        if yv == (0, 0, 0, 0):
            continue
        v = sp.Matrix([[yv[0], yv[1], yv[2], yv[3]]])
        if all(int((v * Lm)[0, j]) % 3 == 0 for j in range(4)):
            ann.append(v)
    annM = sp.Matrix.vstack(*ann) if ann else sp.zeros(0, 4)
    checks["annihilator_plane_dim_2"] = rank_mod(
        [[int(annM[i, j]) for j in range(4)] for i in range(annM.rows)], 3) == 2

    tgt = sp.Matrix([
        [0] * 12 + [0, 0, 0, 2, 0, 1, 0, 0],   # 2c15 + c17
        [0] * 12 + [2, 1, 0, 0, 0, 0, 0, 0],   # 2c12 + c13
    ])
    pulled = sp.Matrix.vstack(*[(y * q).applyfunc(lambda v: int(v) % 3)
                                for y in ann])
    both = sp.Matrix.vstack(pulled, tgt)

    def sprank3(Mx):
        return rank_mod([[int(Mx[i, j]) for j in range(Mx.cols)]
                         for i in range(Mx.rows)], 3)

    checks["conductor_pullback_equals_V4_plane"] = (
        sprank3(pulled) == 2 and sprank3(both) == 2)

    tau = sp.zeros(1, 20)
    tau[0, 18] = 1
    tau[0, 19] = 2
    checks["tau_annihilates_G_mod3"] = all(
        int((tau * G_Z)[0, j]) % 3 == 0 for j in range(16))
    cond = sp.Matrix.vstack(pulled, tau)
    checks["conductor_dim_3"] = sprank3(cond) == 3

    # W = mod-3 left null space of G_Z: dim 5; conductor inside W; quotient
    # line has dim 2 (the P^1(F_3) of the weak sector)  [from v4]
    rk = rank_mod([[int(G_Z[i, j]) % 3 for i in range(20)]
                   for j in range(16)], 3)     # rank of G_Z^T = rank of G_Z
    checks["mod3_rank_GZ_15"] = rk == 15
    checks["W_dim_5"] = 20 - rk == 5
    checks["conductor_inside_W"] = all(
        all(int((cond[r, :] * G_Z)[0, j]) % 3 == 0 for j in range(16))
        for r in range(cond.rows))
    checks["quotient_line_dim_2"] = (20 - rk) - sprank3(cond) == 2
    return checks


def main():
    checks = run()
    print("=== cert_lattice_deck_conductor: Thm 7.1 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
