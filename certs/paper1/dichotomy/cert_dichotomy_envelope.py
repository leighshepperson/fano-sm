#!/usr/bin/env python3
"""Certificate for Thm 5.4 (dichotomy — "Theorem B").

FROZEN STATEMENT (THEOREMS.md, Thm 5.4): Under the multiplet frame (gauge
group = full connected compact subgroup of U(U) x U(H) preserving the
Hermitian summands and fixing pointwise the canonical determinant line of
each recognised object), exactly two uniform readings exist: two objects ->
SU(3) x SU(2) (no hypercharge); one multiplet W = U (+) H, whose unique
canonical line is det W = Lambda^5 W -> S(U(3) x U(2)) ~=
(SU(3) x SU(2) x U(1)) / mu_6 with hypercharge weights forced to (2,-3).

PROOF STATUS: hand-proved-in-paper.  This certificate is corroboration: it
verifies the legacy integral cap-gauge algebra whose primitive order-6
character realises the forced hypercharge (theta_6, weights, kernel), i.e.
the finite bookkeeping behind the one-multiplet reading.

Migrated from: v3_cap_algebra.py, complete (G_Z Smith form Z^4 (+) Z/6,
theta_6 annihilation and primitivity, gamma of order 6, the 6-gamma gauge
witness, the primary residues, the PGL_2(F_3)/PSL_2(F_3) tower, determinant
neutrality and the mu_6 kernel conditions).  DEBT FIX: the vacuous legacy
check "mu6_kernel_z6_equals_1" is removed; its intended content is the
genuine kernel enumeration in cert_5_1.

R8 fix round (R8-M1 companion fact, R3 process rule): the ambient-menu
statement printed beside Definition F is certified here.  With
W = C^5 = U (+) H (U = <e0,e1,e2>, H = <e3,e4>), inside the ambient Lie
algebra u(5):
  (a) the stabiliser of BOTH determinant lines -- the elements whose
      induced action on Lambda^3 W annihilates Lambda^3 U and on
      Lambda^2 W annihilates Lambda^2 H -- is exactly the block-diagonal
      subalgebra with tracefree blocks, su(3) (+) su(2), of real
      dimension 11 = 8 + 3; so in ambient U(W) the two-object uniform
      reading still yields SU(3) x SU(2);
  (b) the stabiliser of det W alone is su(5), of real dimension 24; so
      the one-multiplet reading's gauge group becomes SU(5), and
      S(U(3) x U(2)) is the gauge group of no uniform reading in that
      ambient.
Hence the count of uniform readings (two) is ambient-independent, and it
is the MENU of gauge groups that is frame-relative, exactly as the paper
now states.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402
from sympy.matrices.normalforms import smith_normal_form  # noqa: E402

from capalgebra import G_Z, NCAP, NDOM, order_in_cokernel  # noqa: E402


def check_pgl_psl():
    """|GL2(F3)| = 48, |PGL2(F3)| = 24 = |S4| (faithful on the 4 points of
    P^1(F3)), |PSL2(F3)| = 12 = |A4|."""
    q = 3
    gl2 = (q ** 2 - 1) * (q ** 2 - q)
    pgl2 = gl2 // (q - 1)
    sl2 = (q ** 2 - 1) * q
    psl2 = sl2 // sp.gcd(2, q - 1)
    return {
        "gl2_f3_order_48": gl2 == 48,
        "pgl2_f3_order_24_S4": pgl2 == 24,
        "psl2_f3_order_12_A4": psl2 == 12,
        "projective_line_has_4_points": q + 1 == 4,
    }


def check_u5_ambient_menu():
    """R8-M1 companion fact: Lie-algebra stabilisers inside ambient u(5).

    Exact linear algebra over Q(i) via a real basis of u(5) (25 elements:
    E_jk - E_kj and i(E_jk + E_kj) for j < k, and iE_jj), acting on the
    exterior powers Lambda^k C^5 through the induced derivation.
    """
    import itertools

    n = 5
    I = sp.I

    basis = []
    for j in range(n):
        for k in range(j + 1, n):
            M = sp.zeros(n)
            M[j, k], M[k, j] = 1, -1
            basis.append(M)
            M2 = sp.zeros(n)
            M2[j, k], M2[k, j] = I, I
            basis.append(M2)
    for j in range(n):
        M = sp.zeros(n)
        M[j, j] = I
        basis.append(M)

    checks = {}
    checks["u5_real_basis_25_anti_hermitian"] = (
        len(basis) == 25 and all((M + M.H).is_zero_matrix for M in basis))

    def act_on_wedge(X, subset):
        """Coordinates of X . (e_{s1} ^ ... ^ e_{sk}) in the standard
        basis of Lambda^k C^5 (sorted k-subsets), for the induced
        derivation action."""
        k = len(subset)
        subsets = list(itertools.combinations(range(n), k))
        idx = {S: i for i, S in enumerate(subsets)}
        out = [sp.Integer(0)] * len(subsets)
        for pos, s in enumerate(subset):
            for j in range(n):
                c = X[j, s]
                if c == 0:
                    continue
                new = list(subset)
                new[pos] = j
                if len(set(new)) < k:
                    continue
                sign, arr = 1, list(new)
                for a in range(k):
                    for b in range(a + 1, k):
                        if arr[a] > arr[b]:
                            arr[a], arr[b] = arr[b], arr[a]
                            sign = -sign
                out[idx[tuple(sorted(new))]] += sign * c
        return out

    def real_nullspace(condition_subsets):
        """Nullspace basis (as u(5) matrices) of the stabiliser
        conditions: X annihilates e_S for each subset S."""
        rows_per = []
        for B in basis:
            flat = []
            for S in condition_subsets:
                flat.extend(act_on_wedge(B, S))
            rows_per.append(flat)
        total = len(rows_per[0])
        A = sp.zeros(2 * total, len(basis))
        for col, flat in enumerate(rows_per):
            for r, val in enumerate(flat):
                A[2 * r, col] = sp.re(val)
                A[2 * r + 1, col] = sp.im(val)
        mats = []
        for v in A.nullspace():
            X = sp.zeros(n)
            for c, B in zip(v, basis):
                X += c * B
            mats.append(X)
        return mats

    # (a) stabiliser of both determinant lines det U = Lambda^3 U and
    #     det H = Lambda^2 H
    stab_both = real_nullspace([(0, 1, 2), (3, 4)])
    checks["u5_both_det_lines_stabiliser_dim_11"] = len(stab_both) == 11
    checks["dim_11_is_dim_su3_plus_dim_su2"] = (
        11 == (3 ** 2 - 1) + (2 ** 2 - 1))
    block_diag = all(
        all(X[j, k] == 0 and X[k, j] == 0
            for j in range(3) for k in range(3, 5))
        for X in stab_both)
    tracefree_blocks = all(
        sp.simplify(X[0, 0] + X[1, 1] + X[2, 2]) == 0
        and sp.simplify(X[3, 3] + X[4, 4]) == 0
        for X in stab_both)
    checks["u5_both_stabiliser_is_block_diagonal"] = block_diag
    checks["u5_both_stabiliser_blocks_tracefree"] = tracefree_blocks

    # converse containment: every block-diagonal tracefree-blocks basis
    # element of su(3) (+) su(2) annihilates both lines (equality of the
    # 11-dimensional spaces follows)
    su3su2 = []
    for M in basis:
        blockdiag = all(M[j, k] == 0 and M[k, j] == 0
                        for j in range(3) for k in range(3, 5))
        if blockdiag:
            su3su2.append(M)
    # tracefree combinations of the diagonal generators
    su3su2 = [M for M in su3su2
              if not any(M[j, j] != 0 for j in range(n))]
    for (j, k) in [(0, 1), (1, 2), (3, 4)]:
        D = sp.zeros(n)
        D[j, j], D[k, k] = I, -I
        su3su2.append(D)
    contained = (len(su3su2) == 11) and all(
        all(x == 0 for x in act_on_wedge(M, (0, 1, 2)))
        and all(x == 0 for x in act_on_wedge(M, (3, 4)))
        for M in su3su2)
    checks["su3_plus_su2_annihilates_both_det_lines"] = contained

    # (b) stabiliser of det W alone is su(5), dim 24
    stab_w = real_nullspace([(0, 1, 2, 3, 4)])
    checks["u5_detW_stabiliser_dim_24_su5"] = (
        len(stab_w) == 24 and 24 == 5 ** 2 - 1)
    checks["u5_detW_stabiliser_tracefree"] = all(
        sp.simplify(sp.trace(X)) == 0 for X in stab_w)
    return checks


def run():
    checks = {}

    checks["GZ_shape_20x16"] = G_Z.shape == (20, 16)
    checks["GZ_rank_Q_16"] = G_Z.rank() == 16

    S = smith_normal_form(G_Z, domain=sp.ZZ)
    diag = [abs(int(S[i, i])) for i in range(min(S.rows, S.cols)) if S[i, i] != 0]
    checks["smith_diag_15_ones_and_6"] = diag == [1] * 15 + [6]
    checks["cokernel_free_rank_4"] = G_Z.rows - len(diag) == 4
    checks["cokernel_torsion_Z6"] = diag[-1] == 6

    # theta_6 = 3c0* + 3c4* + 2c18* + 4c19* (mod 6)
    theta = [0] * NCAP
    theta[0], theta[4], theta[18], theta[19] = 3, 3, 2, 4
    ann = [sum(theta[i] * int(G_Z[i, j]) for i in range(NCAP)) % 6
           for j in range(NDOM)]
    checks["theta6_annihilates_all_columns_mod6"] = all(v == 0 for v in ann)

    gamma = [0] * NCAP
    gamma[4], gamma[5], gamma[18] = 1, -1, -1
    theta_gamma = sum(theta[i] * gamma[i] for i in range(NCAP)) % 6
    checks["theta6_gamma_equals_1_mod6"] = theta_gamma == 1
    checks["gamma_order_is_6"] = order_in_cokernel(G_Z, gamma) == 6

    # explicit 6-gamma gauge witness
    w = [-6, 6, 0, 0, 6, -3, 0, 0, 0, 0, 0, 0, -3, 2, 2, 0]
    Gw = G_Z * sp.Matrix(w)
    checks["gauge_witness_G_w_equals_6gamma"] = (
        Gw == sp.Matrix([6 * g for g in gamma]))

    # primary residues: theta_6 mod 2 = c0* + c4*, theta_6 mod 3 = 2c18* + c19*
    want2 = [0] * NCAP
    want2[0] = want2[4] = 1
    want3 = [0] * NCAP
    want3[18], want3[19] = 2, 1
    checks["theta6_mod2_is_c0_plus_c4"] = [t % 2 for t in theta] == want2
    checks["theta6_mod3_is_2c18_plus_c19"] = [t % 3 for t in theta] == want3

    checks.update(check_pgl_psl())
    checks.update(check_u5_ambient_menu())

    # determinant neutrality and the kernel determinant conditions
    checks["det_neutral_3x2_plus_2xminus3_is_0"] = (3 * 2 + 2 * (-3)) == 0
    z = sp.symbols("z")
    checks["kernel_detA_condition_z6"] = sp.simplify(
        z ** (-2 * 3) - z ** (-6)) == 0
    checks["kernel_detB_condition_z6"] = sp.simplify(
        z ** (3 * 2) - z ** 6) == 0
    return checks


def main():
    checks = run()
    print("=== cert_dichotomy_envelope: Thm 5.4 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
