#!/usr/bin/env python3
"""Certificate for Prop 2.2 (the group).

FROZEN STATEMENT (THEOREMS.md, Prop 2.2): |G| = 168; G is simple;
G ~= PSL(2,7) (explicit computational isomorphism; classical).  Six conjugacy
classes, orders 1,2,3,4,7,7; irreducible degrees 1,3,3,6,7,8; exactly one
linear character.

PROOF STATUS: hand-proved-in-paper (simplicity, classes, degrees)
              + cert (the explicit isomorphism).

Migrated from: v1_geometry.py (check c, character-table part) and
v6_one_object.py (steps 1-2: simplicity via normal closures, explicit
generator-BFS isomorphism G -> PSL(2,7)).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402

from group import (G, ID, matmul, order_of, conjugacy_classes,  # noqa: E402
                   class_multiplication_and_table, inner_product,
                   closure, bfs_iso, generic_order, sl2_elements, sl2_mul)


def psl27():
    """PSL(2,7) as canonical representatives of {m, -m} in SL(2,7)."""
    mul7 = sl2_mul(7)

    def neg(m):
        return tuple((-x) % 7 for x in m)

    def canon(m):
        n = neg(m)
        return m if m <= n else n

    SL7 = sl2_elements(7)
    PSL7 = sorted({canon(m) for m in SL7})

    def mulp(a, b):
        return canon(mul7(a, b))

    return PSL7, mulp, canon((1, 0, 0, 1))


def run():
    checks = {}
    checks["gl3f2_order_168"] = len(G) == 168

    classes, inv = conjugacy_classes()
    orders = sorted(order_of(next(iter(c))) for c in classes)
    checks["six_conjugacy_classes"] = len(classes) == 6
    checks["class_orders_1_2_3_4_7_7"] = orders == [1, 2, 3, 4, 7, 7]

    # simplicity: the normal closure of every nontrivial class is all of G
    simple = True
    for c in classes:
        if len(c) == 1:
            continue
        if len(closure(list(c), matmul, ID)) != 168:
            simple = False
    checks["G_simple_normal_closures"] = simple

    # explicit isomorphism G -> PSL(2,7) via a (2,3,7) generating pair
    invols = [g for g in G if order_of(g) == 2]
    thirds = [g for g in G if order_of(g) == 3]
    genA = None
    for a in invols:
        for b in thirds:
            if order_of(matmul(a, b)) == 7 and len(closure([a, b], matmul, ID)) == 168:
                genA = (a, b)
                break
        if genA:
            break
    checks["G_has_2_3_7_generating_pair"] = genA is not None

    iso = None
    if genA:
        PSL7, mulp, IDP = psl27()
        pinv = [m for m in PSL7 if m != IDP and generic_order(m, mulp, IDP) == 2]
        pth = [m for m in PSL7 if generic_order(m, mulp, IDP) == 3]
        for b1 in pinv:
            for b2 in pth:
                if generic_order(mulp(b1, b2), mulp, IDP) != 7:
                    continue
                iso = bfs_iso(genA, (b1, b2), matmul, mulp, ID, IDP, 168)
                if iso:
                    break
            if iso:
                break
    checks["explicit_iso_G_to_PSL27"] = iso is not None

    # character table: orthonormal rows, degrees 1,3,3,6,7,8, one linear char
    dreps, dsizes, _inv_class, table = class_multiplication_and_table(classes, inv)
    n = len(G)
    orthonormal = True
    for a in range(len(table)):
        for b in range(len(table)):
            ip = inner_product(table[a], table[b], dsizes, n)
            if sp.simplify(ip - (1 if a == b else 0)) != 0:
                orthonormal = False
    checks["character_table_orthonormal"] = orthonormal
    id_col = next(i for i in range(len(dreps)) if dsizes[i] == 1)
    degrees = sorted(int(sp.re(row[id_col])) for row in table)
    checks["irrep_degrees_1_3_3_6_7_8"] = degrees == [1, 3, 3, 6, 7, 8]
    lin = [row for row in table if sp.simplify(row[id_col] - 1) == 0]
    checks["exactly_one_linear_character"] = len(lin) == 1
    return checks


def main():
    checks = run()
    print("=== cert_gauge_group_psl27: Prop 2.2 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
