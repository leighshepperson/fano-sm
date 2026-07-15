#!/usr/bin/env python3
"""Certificate for Thm 3.3 (splitting; the Galois component).

FROZEN STATEMENT (THEOREMS.md, Thm 3.3): The Singer object C7 is isolated in
the category (Lagrange), so C = B(N_G(Sigma)/Sigma) |_| C_7.  Its intrinsic
field F = F_2[Sigma] has eight elements, and the canonical quotient is
N_G(Sigma)/Sigma = Aut_{F_2}(F) (|N| = 21, C_G(Sigma) = Sigma).  Under any
F_2-coordinate F ~= F_8 this is Gal(F_8/F_2); conjugation acts by field
automorphisms r -> r^{2^k}, identically for every choice of Singer generator.
St^Sigma is the rank-one Z[zeta_3]-module
Z[zeta_3] with Frobenius acting as zeta_3 (A^2 + A + I = 0).

PROOF STATUS: hand-proved-in-paper.  This certificate is corroboration.

Migrated from: v9_galois.py (colour part: Singer normaliser, Frobenius,
Eisenstein relation, Singer bar subcomplex H^1 = Z/3) and v10_klein_a2pp.py
(isolation of the Singer object).  New here: the composition table of
Hom(C7,C7) is verified to be the cyclic group C3, and the field-automorphism
exponent is verified generator-independently (n x n^-1 = x^{m(n)} for EVERY
x in Sigma).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402
from sympy.matrices.normalforms import smith_normal_form  # noqa: E402

from category import build, compose_rep  # noqa: E402
from group import G, ID, INV, PERM, matmul  # noqa: E402
from intlinalg import saturated_kernel  # noqa: E402


def run():
    checks = {}
    data = build()
    sub, basis, dim, morph = data["sub"], data["basis"], data["dim"], data["morph"]
    d0, d1 = data["d0"], data["d1"]
    NAMES = data["names"]

    # ---- isolation (Lagrange): no morphisms between C7 and the rest ----
    checks["singer_object_isolated"] = all(
        len(morph[(a, b)]) == 0 for a in NAMES for b in NAMES
        if (a == "C7 Singer") != (b == "C7 Singer"))

    # ---- Singer normaliser acts by field automorphisms ----
    Sigma = sub["C7 Singer"]
    s = next(g for g in Sigma if g != ID)
    N = [g for g in G
         if frozenset(matmul(matmul(g, c), INV[g]) for c in Sigma) == Sigma]
    C = [g for g in N if all(matmul(g, c) == matmul(c, g) for c in Sigma)]
    checks["normaliser_order_21"] = len(N) == 21
    checks["centraliser_is_Sigma"] = sorted(C) == sorted(Sigma)

    spow = {ID: 0}
    x = ID
    for k in range(1, 7):
        x = matmul(x, s)
        spow[x] = k

    def spower(k):
        y = ID
        for _ in range(k % 7):
            y = matmul(y, s)
        return y

    powers = {}
    galois_ok = True
    generator_independent = True
    for n in N:
        m = spow[matmul(matmul(n, s), INV[n])]
        powers[n] = m
        if m not in (1, 2, 4):
            galois_ok = False
        # the SAME exponent must work for every element of Sigma
        for k in range(7):
            if matmul(matmul(n, spower(k)), INV[n]) != spower(k * m):
                generator_independent = False
    checks["conjugation_acts_by_frobenius_powers_1_2_4"] = galois_ok
    checks["exponent_identical_for_every_generator"] = generator_independent
    checks["all_three_frobenius_powers_realised"] = (
        sorted(set(powers.values())) == [1, 2, 4])
    checks["kernel_of_nu_is_Sigma"] = (
        sorted(n for n in N if powers[n] == 1) == sorted(Sigma))

    # ---- Hom(C7,C7) is the group C3 = Gal(F_8/F_2) under composition ----
    endos = morph[("C7 Singer", "C7 Singer")]
    checks["Hom_C7_C7_has_3_morphisms"] = len(endos) == 3

    def coset_key(g):
        return frozenset(matmul(x, g) for x in Sigma)

    idrep = next(g for g in endos if coset_key(g) == coset_key(ID))
    table_ok = True
    order3_ok = True
    for g1 in endos:
        for g2 in endos:
            gc = compose_rep(data, "C7 Singer", g1, "C7 Singer", g2, "C7 Singer")
            if gc not in endos:
                table_ok = False
        # each endo cubed is the identity coset
        c3 = g1
        for _ in range(2):
            c3 = compose_rep(data, "C7 Singer", c3, "C7 Singer", g1, "C7 Singer")
        if coset_key(c3) != coset_key(idrep):
            order3_ok = False
    checks["endos_closed_under_composition"] = table_ok
    checks["endos_cube_to_identity_C3"] = order3_ok

    # ---- St^Sigma = Z[zeta_3], Frobenius = zeta_3 ----
    n0 = next(n for n in N if powers[n] == 2)      # the literal Frobenius r->r^2
    B = basis["C7 Singer"]                          # 21 x 2 saturated
    p0 = PERM[n0]
    cols = []
    for k in range(2):
        u = B[:, k]
        v = sp.zeros(21, 1)
        for i in range(21):
            v[p0[i], 0] = u[i, 0]
        sol, _ = B.gauss_jordan_solve(v)
        cols.append(sol)
    A = sp.Matrix.hstack(*cols)
    checks["St_Sigma_rank_2"] = B.shape[1] == 2
    checks["frobenius_integral_on_St_Sigma"] = all(
        sp.Rational(A[i, j]).q == 1 for i in range(2) for j in range(2))
    checks["frobenius_order_3_nontrivial"] = (A ** 3 == sp.eye(2)) and (A != sp.eye(2))
    checks["eisenstein_relation_A2_A_I_0"] = (A ** 2 + A + sp.eye(2)).is_zero_matrix
    checks["H1_Gal_Z_zeta3_is_Z3"] = abs(int((A - sp.eye(2)).det())) == 3
    checks["H0_Gal_is_0"] = (A - sp.eye(2)).det() != 0

    # ---- the Singer block of the bar complex is closed and has H^1 = Z/3 ----
    C0i, C1i, C2i = data["C0i"], data["C1i"], data["C2i"]
    mor1, mor2 = data["mor1"], data["mor2"]
    sing0 = [C0i[("C7 Singer", i)] for i in range(2)]
    sing1 = [C1i[(m, i)] for m in mor1
             if m[0] == "C7 Singer" and m[1] == "C7 Singer" for i in range(2)]
    checks["singer_blocks_sizes_2_and_6"] = (len(sing0), len(sing1)) == (2, 6)

    other0 = [j for j in range(len(data["C0"])) if j not in sing0]
    checks["singer_subcomplex_closed_deg01"] = all(
        d0[r, j] == 0 for r in sing1 for j in other0)

    sing2 = [C2i[(pair, i)] for pair in mor2
             if pair[0][0] == pair[0][1] == pair[1][1] == "C7 Singer"
             for i in range(2)]
    checks["singer_C2_block_18"] = len(sing2) == 18
    other1 = [j for j in range(len(data["C1"])) if j not in sing1]
    checks["singer_subcomplex_closed_deg12"] = all(
        d1[r, j] == 0 for r in sing2 for j in other1)

    d0s = d0.extract(sing1, sing0)
    d1s = d1.extract(sing2, sing1)
    Ks = saturated_kernel(d1s)
    Ms = sp.Matrix.hstack(*[Ks.gauss_jordan_solve(d0s[:, j])[0]
                            for j in range(d0s.cols)])
    Ss = smith_normal_form(Ms, domain=sp.ZZ)
    facs = [abs(int(Ss[i, i])) for i in range(min(Ss.shape)) if Ss[i, i] != 0]
    tors = [f for f in facs if f > 1]
    checks["singer_subcomplex_H1_is_Z3_free_0"] = (
        tors == [3] and Ks.shape[1] - len(facs) == 0)
    return checks


def main():
    checks = run()
    print("=== cert_gauge_galois_component: Thm 3.3 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
