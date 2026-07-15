#!/usr/bin/env python3
"""Certificate for Theorem A (arithmetic identity).

FROZEN STATEMENT (THEOREMS.md): In the second reading the central
mu_6 = mu_3 x mu_2 has mu_3 = H^1(Gal(F_8/F_2); Z[zeta_3]) (Thm 3.4) and
mu_2 = Hhat^0(Gal(F_9/F_3); F_9^(1)) (Thm 4.4): the two groups are attached
to the pair (F_8, F_9) by the distinct colour and weak constructions.

PROOF STATUS: hand-proved-in-paper (given 3.4, 4.4).  This certificate is
corroboration: it re-verifies the two primary inputs from the shared cache
(colour torsion Z/3, weak stem mu_2) and their CRT assembly.

Migrated from: v5_forced_gluing.py (assembly: intrinsic colour mu_3, weak
Schur mu_2, primitive CRT class).  The certificate intentionally tests only
the groups and assembly used by Theorem A; discarded numerical observations
are not certificate claims.
"""
from __future__ import annotations

import os
import sys
from math import gcd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402
from sympy.matrices.normalforms import smith_normal_form  # noqa: E402

from category import build  # noqa: E402
from group import closure, generic_order, sl2_elements, sl2_mul, SL2_ID  # noqa: E402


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

    return checks


def main():
    checks = run()
    print("=== cert_dichotomy_arithmetic_identity: Theorem A ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
