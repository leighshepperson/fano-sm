#!/usr/bin/env python3
"""investigation 5 preamble: reconstruct the 24 non-symmetric rank-4 path GCMs
realising the Salem polynomial f(t) = t^4 - t^3 - 3t^2 - t + 1 (paper R7).

Sweep: ALL connected GCMs whose diagram is a 4-vertex path.
 * 12 labelled path shapes (orderings v0-v1-v2-v3 of {0,1,2,3} up to reversal),
 * each of the 3 edges gets an entry pair (a_{uv}, a_{vu}) in {-1,-2,-3}^2
   (9 choices per edge, 729 per shape; 8748 GCMs total, matching the
   cert_lattice_salem family count 12 * 9^3),
 * for EACH matrix all 24 Coxeter orderings are computed exactly.

Claims checked:
 C1. exactly 24 matrices realise f (for at least one ordering);
 C2. each realiser realises f for ALL 24 orderings (path = tree, so the
     charpoly set is a singleton -- verified, not assumed);
 C3. every realiser is non-symmetric, with unit bonds (-1,-1) on both outer
     edges and an asymmetric {-1,-3} pair on the MIDDLE edge; 12 per
     orientation of the middle bond;
 C4. no symmetric path matrix realises f.
"""
from __future__ import annotations

import itertools
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_weld_gcm import SALEM, coxeter_charpolys, pmat  # noqa: E402

ENTRIES = (-1, -2, -3)


def path_shapes():
    """12 labelled 4-vertex paths (permutations up to reversal)."""
    seen, shapes = set(), []
    for p in itertools.permutations(range(4)):
        if p[::-1] in seen:
            continue
        seen.add(p)
        shapes.append(p)
    return shapes


def build(shape, pairs):
    A = [[2 if i == j else 0 for j in range(4)] for i in range(4)]
    for e in range(3):
        u, v = shape[e], shape[e + 1]
        A[u][v], A[v][u] = pairs[e]
    return A


def main():
    shapes = path_shapes()
    assert len(shapes) == 12
    realisers = []          # (shape, pairs, A)
    some_not_all = 0        # realise f for some but not all orderings
    symmetric_hits = 0
    total = 0
    for shape in shapes:
        for pairs in itertools.product(
                itertools.product(ENTRIES, ENTRIES), repeat=3):
            total += 1
            A = build(shape, pairs)
            polys = coxeter_charpolys(A)          # all 24 orderings
            if SALEM in polys:
                if len(polys) > 1:
                    some_not_all += 1
                realisers.append((shape, pairs, A))
                if all(A[i][j] == A[j][i] for i in range(4) for j in range(4)):
                    symmetric_hits += 1
    print(f"swept {total} path GCMs (expect 8748): {total == 8748}")
    print(f"realisers of f: {len(realisers)} (expect 24)")
    print(f"realisers with some-but-not-all orderings: {some_not_all} "
          f"(expect 0; tree conjugacy)")
    print(f"symmetric realisers: {symmetric_hits} (expect 0)")

    # structural check C3
    ok_structure = 0
    orientations = {"middle(-1,-3)": 0, "middle(-3,-1)": 0}
    for shape, pairs, A in realisers:
        outer_ok = pairs[0] == (-1, -1) and pairs[2] == (-1, -1)
        mid = pairs[1]
        mid_ok = set(mid) == {-1, -3}
        if outer_ok and mid_ok:
            ok_structure += 1
            key = "middle(-1,-3)" if mid == (-1, -3) else "middle(-3,-1)"
            orientations[key] += 1
    print(f"realisers with unit outer bonds + asymmetric {{-1,-3}} middle "
          f"bond: {ok_structure} (expect 24)")
    print(f"orientation split: {orientations} (expect 12 / 12)")

    # canonical representative used downstream (shape (0,1,2,3),
    # middle bond a_{12}=-1, a_{21}=-3)
    canon = build((0, 1, 2, 3), (((-1, -1)), (-1, -3), (-1, -1)))
    in_list = any(A == canon for _, _, A in realisers)
    print(f"\ncanonical representative present in the 24: {in_list}")
    pmat(canon, "P (canonical Salem path GCM)")
    print("\nVERDICT: 24 reconstructed" if len(realisers) == 24
          and ok_structure == 24 and some_not_all == 0
          and symmetric_hits == 0 and in_list
          else "\nVERDICT: MISMATCH -- see counts above")


if __name__ == "__main__":
    main()
