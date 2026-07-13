#!/usr/bin/env python3
"""claim 5.1 addendum: match the Salem path GCM against the
Carbone-Chung-Cobbs-McRae-Nandi-Naqvi-Penta tables
("Classification of hyperbolic Dynkin diagrams, root lengths and Weyl
group orbits", J. Phys. A 43 (2010) 155209; arXiv:1003.0564).

Their rank-4 tables (Tables 12-15, global nos. 124-176 = H_1^(4)..H_53^(4);
"X^" = wedge/hat = over-extension of the affine diagram X) contain, on
Table 14 (p. 28 of the arXiv version):

  no. 159  H_36^(4) = G_2^(1)^   : path o-o-o=>o  (triple arrow END edge)
                                   Weyl orbits W{a1,a2,a3} u W{a4}
  no. 160  H_37^(4) = D_4^(3)^   : dual of 159, D = diag(1,1,1,3),
                                   Weyl orbits W{a1,a2,a3} u W{a4}
  no. 161  H_38^(4)  (NO other-notation name)
                                 : path o-o=>o-o  (triple arrow MIDDLE edge)
                                   D = diag(3,3,1,1),
                                   Weyl orbits W{a1,a2} u W{a3,a4}
  no. 126  H_3^(4)  = A_2^(1)^   : the paw = A_2^{++}, D = diag(1,1,1,1)

This script certifies the matching invariants computed from OUR matrices:

 (1) the 24 Salem realisers form the relabelling orbit of ONE abstract
     Dynkin diagram (trivial diagram-automorphism group: orbit size 24),
     so a single classification row covers all of them;
 (2) canonical P has primitive symmetrizer (3,3,1,1) and simple-root
     length split 2 long + 2 short, with the two long (resp. short)
     simple roots joined by a single edge -- i.e. Weyl orbit data
     W{a1,a2} u W{a3,a4} -- matching row 161 (H_38^(4)) and NEITHER
     row 159 nor 160 (whose split is 3+1);
 (3) the S_3-folding Q of D_4^{++} has symmetrizer (1,1,1,3) and split
     3+1, matching row 160 (D_4^(3)^), and Q^T matches row 159
     (G_2^(1)^, symmetrizer (3,3,3,1));
 (4) A_2^{++} is symmetric (D = 1) with all four simple roots in one
     orbit, matching row 126 (H_3^(4) = A_2^(1)^).

Root-length/orbit rule used (their Section 4 + [CCP] criterion): the
number of distinct d_i equals the number of root lengths; two simple
roots lie in the same Weyl orbit iff they are connected in the
subdiagram spanned by single (symmetric, multiplicity-1) edges among
equal-length roots.
"""
from __future__ import annotations

import itertools
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_weld_gcm import (SALEM, connected_components, coxeter_charpolys,  # noqa: E402
                     pmat, symmetrizer)

P = [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -3, 2, -1], [0, 0, -1, 2]]
Q = [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -3], [0, 0, -1, 2]]  # fold(D4++)
A2pp = [[2, -1, -1, 0], [-1, 2, -1, 0], [-1, -1, 2, -1], [0, 0, -1, 2]]


def relabelling_orbit(A):
    n = len(A)
    out = set()
    for p in itertools.permutations(range(n)):
        out.add(tuple(tuple(A[p[i]][p[j]] for j in range(n)) for i in range(n)))
    return out


def orbit_split(A):
    """Partition of simple roots into Weyl orbits by the [CCP] rule."""
    d = symmetrizer(A)
    n = len(A)
    # keep only single symmetric edges between equal-length nodes
    B = [[0] * n for _ in range(n)]
    for i in range(n):
        B[i][i] = 2
        for j in range(n):
            if i != j and A[i][j] == -1 and A[j][i] == -1 and d[i] == d[j]:
                B[i][j] = -1
    return sorted(connected_components(B), key=lambda c: (len(c), c))


def main():
    # (1) one abstract diagram
    orb = relabelling_orbit(P)
    print(f"(1) relabelling orbit size of P: {len(orb)} (expect 24: trivial "
          f"diagram automorphism group -- the reversal flips the arrow)")
    PT = tuple(tuple(r) for r in zip(*P))
    print(f"    P^T lies in the relabelling orbit of P: {PT in orb}")
    print("    => the 24 Salem realisers of h5_0 are ONE abstract diagram.")

    # (2) P vs row 161
    dP = symmetrizer(P)
    sP = orbit_split(P)
    print(f"\n(2) P: symmetrizer {dP} (paper row 161: diag(3,3,1,1)): "
          f"{dP == [3, 3, 1, 1]}")
    print(f"    Weyl orbit split of simple roots: {sP} "
          f"(row 161: {{a1,a2}} u {{a3,a4}}): "
          f"{sP == [[0, 1], [2, 3]]}")
    print(f"    split is 2+2, NOT 3+1 (rows 159/160): "
          f"{sorted(len(c) for c in sP) == [2, 2]}")
    print("    => P = H_38^(4), diagram no. 161 (no classical name).")

    # (3) Q vs rows 160/159
    dQ = symmetrizer(Q)
    sQ = orbit_split(Q)
    QT = [list(r) for r in zip(*Q)]
    dQT = symmetrizer(QT)
    sQT = orbit_split(QT)
    print(f"\n(3) Q = fold(D_4^{{++}}, S_3): symmetrizer {dQ} "
          f"(row 160 D_4^(3)^: diag(1,1,1,3)): {dQ == [1, 1, 1, 3]}")
    print(f"    orbit split {sQ} (3+1): {sorted(len(c) for c in sQ) == [1, 3]}")
    print(f"    Q^T: symmetrizer {dQT} (row 159 G_2^(1)^ = G_2^{{++}}: "
          f"diag(3,3,3,1)): {dQT == [3, 3, 3, 1]}")
    print(f"    Q^T orbit split {sQT} (3+1): "
          f"{sorted(len(c) for c in sQT) == [1, 3]}")
    print(f"    Q in relabelling orbit of P: "
          f"{tuple(tuple(r) for r in Q) in orb} (expect False)")
    print("    => fold(D_4^{++}) = H_37^(4) (no. 160) = over-extended "
          "D_4^(3), a DIFFERENT diagram from P.")

    # (4) A_2^{++} vs row 126
    dA = symmetrizer(A2pp)
    sA = orbit_split(A2pp)
    print(f"\n(4) A_2^{{++}}: symmetrizer {dA} (row 126 H_3^(4) = A_2^(1)^: "
          f"diag(1,1,1,1)): {dA == [1, 1, 1, 1]}")
    print(f"    orbit split {sA} (all one orbit): {sA == [[0, 1, 2, 3]]}")
    print(f"    Coxeter charpoly = f: {coxeter_charpolys(A2pp) == {SALEM}}")

    print("\nSummary: P (Salem path, Coxeter charpoly f) = H_38^(4), "
          "CCCMNP no. 161;")
    print("         fold(D_4^{++}) = H_37^(4) = D_4^(3)^, no. 160 "
          "(Coxeter charpoly t^4-t^3-t^2-t+1 != f);")
    print("         A_2^{++} = H_3^(4) = A_2^(1)^, no. 126.")


if __name__ == "__main__":
    main()
