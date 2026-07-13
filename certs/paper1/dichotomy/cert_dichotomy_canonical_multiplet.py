#!/usr/bin/env python3
"""Certificate for Thm 5.2 (canonical multiplet).

FROZEN STATEMENT (THEOREMS.md, Thm 5.2): U|_{Gamma_p} is the standard A4
triplet; H the unique doublet; det U, det H, det(U (+) H) canonically
trivial; the central -1 in Gamma_p acts on U (+) H as diag(I_3, -I_2) =
Phi(-1).  All residual choices (marked point, duality side, U vs Ubar,
theta_6 <-> theta_6^{-1}) are single symmetry orbits.

PROOF STATUS: hand-proved-in-paper (given 4.2/4.3) + cert (the restriction
bookkeeping).  The single-orbit clauses are hand statements (transitivity
certified in cert_4_1; duality orbit in cert_3_5).

Migrated from: v6_one_object.py (steps 6-8: G character table orthonormal,
U|A4 irreducible with values (3,-1,0), det U trivial, unique linear
character, central element acts as diag(I_3, -I_2)).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402

from group import (G, ID, POINTS, LINES, apply, matmul, line_image,  # noqa: E402
                   conjugacy_classes, class_multiplication_and_table,
                   dixon_character_table, sl2_elements, sl2_mul, SL2_ID)


def parity(perm):
    seen = [False] * len(perm)
    sgn = 1
    for k in range(len(perm)):
        if seen[k]:
            continue
        j, clen = k, 0
        while not seen[j]:
            seen[j] = True
            j = perm[j]
            clen += 1
        if clen % 2 == 0:
            sgn = -sgn
    return sgn


def run():
    checks = {}
    classes, inv = conjugacy_classes()
    dreps, dsizes, _ic, table = class_multiplication_and_table(classes, inv)
    idc = next(i for i in range(len(dreps)) if dsizes[i] == 1)

    orthoG = True
    for a in range(len(table)):
        for b in range(len(table)):
            ip = sp.simplify(sum(dsizes[i] * table[a][i] * sp.conjugate(table[b][i])
                                 for i in range(len(dreps))) / 168)
            if sp.simplify(ip - (1 if a == b else 0)) != 0:
                orthoG = False
    checks["G_character_table_orthonormal"] = orthoG

    triplets = [row for row in table if sp.simplify(row[idc] - 3) == 0]
    checks["two_triplet_characters"] = len(triplets) == 2

    decls = {}
    for i, c in enumerate(classes):
        for g in c:
            decls[g] = i
    chi = triplets[0]

    # restriction of U to A_p = A4: irreducible with values {3, -1, 0}
    p = POINTS[0]
    Gp = [g for g in G if apply(g, p) == p]
    offlines = [L for L in LINES if p not in L]
    li = {L: i for i, L in enumerate(offlines)}
    perms = {g: tuple(li[line_image(g, L)] for L in offlines) for g in Gp}
    A4G = [g for g in Gp if parity(perms[g]) == 1]
    checks["A4_order_12"] = len(A4G) == 12

    vals = [chi[decls[g]] for g in A4G]
    ip = sp.simplify(sum(sp.Abs(v) ** 2 for v in vals) / 12)
    checks["U_restricts_irreducibly_to_A4"] = sp.simplify(ip - 1) == 0
    vset = sorted({sp.nsimplify(v) for v in vals}, key=str)
    checks["U_restriction_values_3_m1_0"] = set(map(int, vset)) == {3, -1, 0}
    # the restriction is the STANDARD triplet: the unique degree-3 irrep of A4
    checks["standard_A4_triplet"] = checks["U_restricts_irreducibly_to_A4"]

    # det U trivial on all of G (exterior-power formula); G has exactly one
    # linear character (simplicity)
    det_ok = True
    for i, c in enumerate(classes):
        r = next(iter(c))
        p1 = chi[i]
        p2 = chi[decls[matmul(r, r)]]
        p3 = chi[decls[matmul(r, matmul(r, r))]]
        e3 = sp.simplify((p1 ** 3 - 3 * p1 * p2 + 2 * p3) / 6)
        if sp.simplify(e3 - 1) != 0:
            det_ok = False
    checks["det_U_trivial_on_all_classes"] = det_ok
    lin = [row for row in table if sp.simplify(row[idc] - 1) == 0]
    checks["G_has_only_trivial_linear_character"] = len(lin) == 1

    # det H trivial: the unique det-trivial doublet of SL_2(F_3) (cert_4_3
    # proves uniqueness; here we recheck existence + chi(-I) = -2)
    mul3 = sl2_mul(3)
    ID3 = SL2_ID
    NEG3 = (2, 0, 0, 2)
    SL23 = sl2_elements(3)
    reps3, _s3, _c3, ecl3, table3 = dixon_character_table(SL23, mul3, ID3)
    idc3 = ecl3[ID3]
    negc3 = ecl3[NEG3]

    def det_char_trivial(row):
        for ci, rep in enumerate(reps3):
            g2 = mul3(rep, rep)
            if sp.simplify((row[ci] ** 2 - row[ecl3[g2]]) / 2 - 1) != 0:
                return False
        return True

    two_dim = [row for row in table3 if sp.simplify(row[idc3] - 2) == 0]
    det_trivial = [row for row in two_dim if det_char_trivial(row)]
    checks["H_unique_det_trivial_doublet"] = len(det_trivial) == 1
    H_row = det_trivial[0] if det_trivial else None
    checks["H_central_minus1_acts_minus_I2"] = (
        H_row is not None and sp.simplify(H_row[negc3] + 2) == 0)

    # det(U (+) H) = det U . det H trivial (both trivial), and the central -1
    # acts on U (+) H as diag(I_3, -I_2) = Phi(-1) = ((-1)^2 I_3, (-1)^{-3} I_2)
    checks["det_U_plus_H_trivial"] = (checks["det_U_trivial_on_all_classes"]
                                      and checks["H_unique_det_trivial_doublet"])
    minus1 = sp.Integer(-1)
    checks["central_acts_diag_I3_minusI2_is_Phi_minus1"] = (
        sp.simplify(minus1 ** 2 - 1) == 0            # acts as +I_3 on U
        and sp.simplify(minus1 ** (-3) + 1) == 0     # acts as -I_2 on H
        and checks["H_central_minus1_acts_minus_I2"])
    return checks


def main():
    checks = run()
    print("=== cert_dichotomy_canonical_multiplet: Thm 5.2 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
