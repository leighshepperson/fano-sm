#!/usr/bin/env python3
"""Certificate for Thm 4.3 (the doublet).

FROZEN STATEMENT (THEOREMS.md, Thm 4.3): Among the three 2-dim irreducibles
of SL_2(F_3) exactly one has trivial determinant character: H, faithful,
H c SU(2), -1 |-> -I_H.  A4 itself has no faithful 2-dim representation
(degrees 1,1,1,3).  The two det-trivial doublets of the binary octahedral
cover restrict to the same H on 2.A4 (sign character trivial on A4).

PROOF STATUS: hand-proved-in-paper (character theory).  This certificate is
corroboration.

Migrated from: v4_weak_sector.py (SL_2(F_3) character table, unique faithful
SU(2) doublet), v6_one_object.py (step 6: exactly one det-trivial doublet),
v5_forced_gluing.py (A4 needs the double cover; here the A4 degrees 1,1,1,3
are COMPUTED from the quotient group rather than quoted).  New here: the
binary-octahedral restriction clause is verified explicitly.
"""
from __future__ import annotations

import os
import sys
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402

from group import (dixon_character_table, generic_order, closure,  # noqa: E402
                   sl2_elements, sl2_mul, SL2_ID)

mul3 = sl2_mul(3)
ID3 = SL2_ID
NEG3 = (2, 0, 0, 2)


def det_char_trivial(row, reps, ecl, mul):
    """Determinant character of a 2-dim rep: det(g) = (chi(g)^2 - chi(g^2))/2."""
    for ci, rep in enumerate(reps):
        g2 = mul(rep, rep)
        detg = sp.simplify((row[ci] ** 2 - row[ecl[g2]]) / 2)
        if sp.simplify(detg - 1) != 0:
            return False
    return True


def orthonormal(table, sizes, n):
    for a in range(len(table)):
        for b in range(len(table)):
            ip = sp.simplify(sum(sizes[i] * table[a][i] * sp.conjugate(table[b][i])
                                 for i in range(len(sizes))) / n)
            if sp.simplify(ip - (1 if a == b else 0)) != 0:
                return False
    return True


def run():
    checks = {}
    SL23 = sl2_elements(3)
    checks["sl2f3_order_24"] = len(SL23) == 24
    centre = [m for m in SL23 if all(mul3(m, x) == mul3(x, m) for x in SL23)]
    checks["centre_is_pm_I"] = sorted(centre) == sorted([ID3, NEG3])
    oc = dict(Counter(sorted(generic_order(m, mul3, ID3) for m in SL23)))
    checks["binary_tetrahedral_order_profile"] = oc == {1: 1, 2: 1, 3: 8, 4: 6, 6: 8}

    reps, sizes, _classes, ecl, table = dixon_character_table(SL23, mul3, ID3)
    idc = ecl[ID3]
    negc = ecl[NEG3]
    degrees = sorted(int(sp.re(row[idc])) for row in table)
    checks["irrep_degrees_1_1_1_2_2_2_3"] = degrees == [1, 1, 1, 2, 2, 2, 3]
    checks["SL23_character_table_orthonormal"] = orthonormal(table, sizes, 24)

    two_dim = [row for row in table if sp.simplify(row[idc] - 2) == 0]
    checks["three_2dim_irreps"] = len(two_dim) == 3
    det_trivial = [row for row in two_dim
                   if det_char_trivial(row, reps, ecl, mul3)]
    checks["exactly_one_det_trivial_doublet"] = len(det_trivial) == 1
    H_row = det_trivial[0] if det_trivial else None
    checks["H_faithful_minus1_acts_minus_I2"] = (
        H_row is not None and sp.simplify(H_row[negc] + 2) == 0)

    # PSL_2(F_3) = A4 (order 12): degrees computed from the QUOTIENT group
    cosets = sorted({frozenset({m, mul3(NEG3, m)}) for m in SL23},
                    key=lambda s: sorted(s))
    checks["psl2f3_is_A4_order_12"] = len(cosets) == 12
    rep_of = {c: min(c) for c in cosets}

    def mulq(c1, c2):
        prod = mul3(rep_of[c1], rep_of[c2])
        return frozenset({prod, mul3(NEG3, prod)})

    idq = frozenset({ID3, NEG3})
    repsq, sizesq, _clq, eclq, tableq = dixon_character_table(cosets, mulq, idq)
    idcq = eclq[idq]
    degq = sorted(int(sp.re(row[idcq])) for row in tableq)
    checks["A4_degrees_1_1_1_3_no_2dim"] = degq == [1, 1, 1, 3]
    # a faithful 2-dim rep would be irreducible (none of degree 2) or a sum of
    # linears, which all kill the derived subgroup V4:
    derived = set()
    def invq(c):
        o = generic_order(c, mulq, idq)
        x = idq
        for _ in range(o - 1):
            x = mulq(x, c)
        return x
    comm = set()
    for x in cosets:
        for y in cosets:
            comm.add(mulq(mulq(x, y), mulq(invq(x), invq(y))))
    derived = closure(list(comm), mulq, idq)
    checks["A4_derived_V4_order_4"] = len(derived) == 4

    # ---- binary octahedral cover: both det-trivial doublets restrict to H --
    # build 2.S4 as the subgroup of SL(2,7) covering an S4 < PSL(2,7); use the
    # concrete model: normaliser construction via a (4,3)-generated order-48
    # subgroup of SL(2,7) containing a 2A4.  Simplest concrete route: take the
    # binary octahedral group inside SL(2,7) as the preimage of a maximal S4.
    from group import sl2_elements as sl2e, sl2_mul as sl2m
    mul7 = sl2m(7)
    ID7 = SL2_ID
    SL7 = sl2e(7)

    def neg7(m):
        return tuple((-x) % 7 for x in m)

    # find an order-48 subgroup with unique involution (binary octahedral):
    # generated by an order-8 element and an order-3 element
    order8 = [m for m in SL7 if generic_order(m, mul7, ID7) == 8]
    order3 = [m for m in SL7 if generic_order(m, mul7, ID7) == 3]
    bo = None
    for u in order8:
        for v in order3:
            H48 = closure([u, v], mul7, ID7)
            if len(H48) == 48:
                bo = H48
                break
        if bo:
            break
    checks["binary_octahedral_order_48_found"] = bo is not None
    if bo is not None:
        bo = sorted(bo)
        invols = [m for m in bo if m != ID7 and mul7(m, m) == ID7]
        checks["binary_octahedral_unique_involution"] = invols == [neg7(ID7)]
        # its 2A4: the (unique) index-2 subgroup = closure of squares
        sq = closure([mul7(m, m) for m in bo], mul7, ID7)
        checks["binary_octahedral_2A4_index2"] = len(sq) == 24
        prof = dict(Counter(sorted(generic_order(m, mul7, ID7) for m in sq)))
        checks["binary_octahedral_2A4_profile"] = prof == {1: 1, 2: 1, 3: 8,
                                                           4: 6, 6: 8}
        repsb, sizesb, _clb, eclb, tableb = dixon_character_table(bo, mul7, ID7)
        idcb = eclb[ID7]
        two_b = [row for row in tableb if sp.simplify(row[idcb] - 2) == 0]
        det_triv_b = [row for row in two_b
                      if det_char_trivial(row, repsb, eclb, mul7)]
        checks["cover_has_exactly_two_det_trivial_doublets"] = len(det_triv_b) == 2
        if len(det_triv_b) == 2:
            r1, r2 = det_triv_b
            # restrictions to 2A4 agree elementwise
            same = all(sp.simplify(r1[eclb[m]] - r2[eclb[m]]) == 0 for m in sq)
            checks["both_doublets_restrict_identically_to_2A4"] = same
            # and the common restriction is irreducible (hence = H by
            # uniqueness of the det-trivial doublet of 2A4)
            ip = sp.simplify(sum(sp.Abs(r1[eclb[m]]) ** 2 for m in sq) / 24)
            checks["restriction_irreducible_hence_H"] = sp.simplify(ip - 1) == 0
        else:
            checks["both_doublets_restrict_identically_to_2A4"] = False
            checks["restriction_irreducible_hence_H"] = False
    else:
        for k in ("binary_octahedral_unique_involution",
                  "binary_octahedral_2A4_index2", "binary_octahedral_2A4_profile",
                  "cover_has_exactly_two_det_trivial_doublets",
                  "both_doublets_restrict_identically_to_2A4",
                  "restriction_irreducible_hence_H"):
            checks[k] = False
    return checks


def main():
    checks = run()
    print("=== cert_weak_doublet: Thm 4.3 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
