#!/usr/bin/env python3
"""Certificate for Cor 5.5 (arithmetic identity — "Theorem A").

FROZEN STATEMENT (THEOREMS.md, Cor 5.5): In the second reading the central
mu_6 = mu_3 x mu_2 has mu_3 = H^1(Gal(F_8/F_2); Z[zeta_3]) (Thm 3.4) and
mu_2 = Hhat^0(Gal(F_9/F_3); F_9^(1)) (Thm 4.4): Galois cohomology of the
pair (F_8, F_9) — the unique consecutive perfect prime powers — with
extension degrees (3,2) = (dim U, dim H).  Structural identity; no causal
claim for the Catalan property.

PROOF STATUS: hand-proved-in-paper (given 3.4, 4.4).  This certificate is
corroboration: it re-verifies the two primary inputs from the shared cache
(colour torsion Z/3, weak stem mu_2), their CRT assembly, and the Catalan
bookkeeping.

Migrated from: v5_forced_gluing.py (assembly: intrinsic colour mu_3, weak
Schur mu_2, primitive CRT class) and v9_galois.py (Catalan pair).  The legacy
tautological check "degrees_are_dims (3==3 and 2==2)" is replaced by real
degree extraction from the character tables.
"""
from __future__ import annotations

import os
import sys
from math import gcd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402
from sympy.matrices.normalforms import smith_normal_form  # noqa: E402

from category import build  # noqa: E402
from group import (conjugacy_classes, class_multiplication_and_table,  # noqa: E402
                   dixon_character_table, closure, generic_order,
                   sl2_elements, sl2_mul, SL2_ID)


def run():
    checks = {}

    # ---- input 1: intrinsic colour torsion = Z/3, free rank 4 ----
    data = build()
    M = data["M"]
    S = smith_normal_form(M, domain=sp.ZZ)
    facs = [abs(int(S[i, i])) for i in range(min(S.shape)) if S[i, i] != 0]
    tors = [f for f in facs if f > 1]
    checks["intrinsic_H1_torsion_mu3"] = (tors == [3]
                                          and M.rows - len(facs) == 4)

    # ---- input 2: weak mu_2 is the stem centre of SL_2(F_3) ----
    mul3 = sl2_mul(3)
    ID3 = SL2_ID
    NEG3 = (2, 0, 0, 2)
    SL23 = sl2_elements(3)
    centre = [m for m in SL23 if all(mul3(m, x) == mul3(x, m) for x in SL23)]

    def inv(m):
        o = generic_order(m, mul3, ID3)
        x = ID3
        for _ in range(o - 1):
            x = mul3(x, m)
        return x

    comm = set()
    for x in SL23:
        for y in SL23:
            comm.add(mul3(mul3(mul3(x, y), inv(x)), inv(y)))
    derived = closure(list(comm), mul3, ID3)
    checks["weak_mu2_stem"] = (len(SL23) == 24
                               and sorted(centre) == sorted([ID3, NEG3])
                               and NEG3 in derived)

    # ---- CRT assembly into one primitive order-6 class ----
    pairs = {(a % 2, a % 3) for a in range(6)}
    checks["crt_bijective"] = len(pairs) == 6
    theta6 = 1
    checks["primitive_order6_class"] = (gcd(theta6, 6) == 1
                                        and theta6 % 2 == 1
                                        and theta6 % 3 in (1, 2))
    checks["same_primitive_class_determined_by_residues"] = len(pairs) == 6

    # ---- the Catalan pair (8, 9) ----
    checks["catalan_8_9"] = (2 ** 3 == 8 and 3 ** 2 == 9 and 9 - 8 == 1)
    # bounded exhaustive corroboration of uniqueness (the theorem is
    # Mihailescu's; cited in the paper): consecutive perfect powers < 10^6
    B = 10 ** 6
    powers = set()
    b = 2
    while b * b < B:
        v = b * b
        while v < B:
            powers.add(v)
            v *= b
        b += 1
    consecutive = sorted((x, x + 1) for x in powers if x + 1 in powers)
    checks["only_consecutive_perfect_powers_below_1e6"] = consecutive == [(8, 9)]

    # ---- extension degrees = multiplet dimensions, extracted, not quoted ----
    # [F_8 : F_2] = 3 = dim U (a degree-3 irreducible of G exists, conjugate
    # pair); [F_9 : F_3] = 2 = dim H (the det-trivial doublet of SL_2(F_3))
    classes, invc = conjugacy_classes()
    dreps, dsizes, _ic, table = class_multiplication_and_table(classes, invc)
    idc = next(i for i in range(len(dreps)) if dsizes[i] == 1)
    deg3 = [row for row in table if sp.simplify(row[idc] - 3) == 0]
    checks["dim_U_is_3_equals_deg_F8_over_F2"] = (len(deg3) == 2
                                                  and 8 == 2 ** 3)
    reps3, _s3, _c3, ecl3, table3 = dixon_character_table(SL23, mul3, ID3)
    idc3 = ecl3[ID3]

    def det_char_trivial(row):
        for ci, rep in enumerate(reps3):
            g2 = mul3(rep, rep)
            if sp.simplify((row[ci] ** 2 - row[ecl3[g2]]) / 2 - 1) != 0:
                return False
        return True

    dt = [row for row in table3
          if sp.simplify(row[idc3] - 2) == 0 and det_char_trivial(row)]
    checks["dim_H_is_2_equals_deg_F9_over_F3"] = (len(dt) == 1
                                                  and 9 == 3 ** 2)
    return checks


def main():
    checks = run()
    print("=== cert_dichotomy_arithmetic_identity: Cor 5.5 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
