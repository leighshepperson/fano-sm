#!/usr/bin/env python3
"""Certificate for Thm 4.2 (canonical cover).

FROZEN STATEMENT (THEOREMS.md, Thm 4.2): SL(2,7) is perfect with centre
{+-I} and -I its unique involution: a stem double cover of PSL(2,7) ~= G;
granted H_2(PSL(2,7); Z) = Z/2 [Schur; the paper's single classical
citation], it is the universal central extension 2.G.  The preimage of A_p in
2.G is SL_2(F_3) ~= 2.A4 (explicit isomorphism; order profile
1:1, 2:1, 3:8, 4:6, 6:8); the preimage of G_p is the binary octahedral group.

PROOF STATUS: hand-proved-in-paper (perfect, unique involution, stem)
              + cert (the explicit isomorphisms).

Migrated from: v6_one_object.py (steps 3 and 5).
"""
from __future__ import annotations

import itertools
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

from group import (G, ID, POINTS, LINES, apply, matmul, order_of,  # noqa: E402
                   line_image, closure, bfs_iso, generic_order,
                   sl2_elements, sl2_mul, SL2_ID)

mul7 = sl2_mul(7)
ID7 = SL2_ID


def neg7(m):
    return tuple((-x) % 7 for x in m)


def canon(m):
    n = neg7(m)
    return m if m <= n else n


SL7 = sl2_elements(7)
PSL7 = sorted({canon(m) for m in SL7})


def mulp(a, b):
    return canon(mul7(a, b))


IDP = canon(ID7)


def inv7(m):
    o = generic_order(m, mul7, ID7)
    x = ID7
    for _ in range(o - 1):
        x = mul7(x, m)
    return x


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


def find_iso():
    """Explicit isomorphism G -> PSL(2,7) via a (2,3,7) generating pair."""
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
    if genA is None:
        return None
    pinv = [m for m in PSL7 if m != IDP and generic_order(m, mulp, IDP) == 2]
    pth = [m for m in PSL7 if generic_order(m, mulp, IDP) == 3]
    for b1 in pinv:
        for b2 in pth:
            if generic_order(mulp(b1, b2), mulp, IDP) != 7:
                continue
            iso = bfs_iso(genA, (b1, b2), matmul, mulp, ID, IDP, 168)
            if iso:
                return iso
    return None


def run():
    checks = {}

    # ---- SL(2,7): perfect stem double cover ----
    checks["SL27_order_336"] = len(SL7) == 336
    centre = [m for m in SL7 if all(mul7(m, x) == mul7(x, m) for x in SL7)]
    checks["SL27_centre_pm_I"] = sorted(centre) == sorted([ID7, neg7(ID7)])
    involutions7 = [m for m in SL7 if m != ID7 and mul7(m, m) == ID7]
    checks["SL27_unique_involution"] = involutions7 == [neg7(ID7)]

    comms = set()
    for x in SL7[:40]:
        for y in SL7[:40]:
            comms.add(mul7(mul7(x, y), mul7(inv7(x), inv7(y))))
    checks["SL27_perfect"] = len(closure(list(comms), mul7, ID7)) == 336
    # stem: -I lies in the commutator subgroup (= all of SL(2,7), perfect)
    checks["SL27_stem_minusI_in_derived"] = neg7(ID7) in closure(
        list(comms), mul7, ID7)

    # ---- explicit iso and preimages of the point stabiliser ----
    iso = find_iso()
    checks["explicit_iso_G_to_PSL27"] = iso is not None
    if iso is None:
        for k in ("preimage_A4_order_24", "preimage_S4_order_48_binary_octahedral",
                  "preimage_A4_order_profile_2A4", "explicit_iso_preimage_to_SL2F3"):
            checks[k] = False
        return checks

    p = POINTS[0]
    Gp = [g for g in G if apply(g, p) == p]
    offlines = [L for L in LINES if p not in L]
    li = {L: i for i, L in enumerate(offlines)}
    perms = {g: tuple(li[line_image(g, L)] for L in offlines) for g in Gp}
    A4G = [g for g in Gp if parity(perms[g]) == 1]

    imA4 = {iso[g] for g in A4G}
    pre24 = [m for m in SL7 if canon(m) in imA4]
    imS4 = {iso[g] for g in Gp}
    pre48 = [m for m in SL7 if canon(m) in imS4]
    checks["preimage_A4_order_24"] = len(pre24) == 24
    checks["preimage_S4_order_48_binary_octahedral"] = (
        len(pre48) == 48 and
        [m for m in pre48 if m != ID7 and mul7(m, m) == ID7] == [neg7(ID7)])
    profile = dict(Counter(sorted(generic_order(m, mul7, ID7) for m in pre24)))
    checks["preimage_A4_order_profile_2A4"] = profile == {1: 1, 2: 1, 3: 8, 4: 6, 6: 8}

    # explicit isomorphism preimage -> SL_2(F_3)
    ID3 = SL2_ID
    mul3 = sl2_mul(3)
    SL23 = sl2_elements(3)
    gen24 = None
    for u in pre24:
        if generic_order(u, mul7, ID7) != 4:
            continue
        for v in pre24:
            if generic_order(v, mul7, ID7) != 3:
                continue
            if len(closure([u, v], mul7, ID7)) == 24:
                gen24 = (u, v)
                break
        if gen24:
            break
    iso23 = None
    if gen24:
        o_uv = generic_order(mul7(*gen24), mul7, ID7)
        cand1 = [m for m in SL23 if generic_order(m, mul3, ID3) == 4]
        cand2 = [m for m in SL23 if generic_order(m, mul3, ID3) == 3]
        for c1 in cand1:
            for c2 in cand2:
                if generic_order(mul3(c1, c2), mul3, ID3) != o_uv:
                    continue
                iso23 = bfs_iso(gen24, (c1, c2), mul7, mul3, ID7, ID3, 24)
                if iso23:
                    break
            if iso23:
                break
    checks["explicit_iso_preimage_to_SL2F3"] = iso23 is not None
    return checks


def main():
    checks = run()
    print("=== cert_weak_canonical_cover: Thm 4.2 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
