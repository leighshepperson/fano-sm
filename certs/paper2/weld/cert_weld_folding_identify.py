#!/usr/bin/env python3
"""claim 5.1: identify the Salem path GCM in the standard classification.

Canonical representative (from cert_weld_folding_reconstruct_24.py; all 24 realisers are
equal to this up to node relabelling and matrix transposition):

    P = [[ 2,-1, 0, 0],
         [-1, 2,-1, 0],
         [ 0,-3, 2,-1],
         [ 0, 0,-1, 2]]     (nodes 0-1-2-3 a path; middle bond a_12=-1, a_21=-3)

Checks:
 (a) symmetrizability: primitive integer symmetrizer d with d_i a_ij = d_j a_ji,
     and the symmetrization B = diag(d) . P (printed, det, signature);
 (b) det(P), signature of B  -->  Lorentzian?
 (c) EVERY proper connected subdiagram classified finite/affine (exactly);
     together with (b) this is the standard definition of a rank-4
     HYPERBOLIC (compact-or-not) GCM;
 (d) the two rank-3 subdiagrams containing the triple bond, identified
     against Kac's tables by their marks (right null vector) and comarks
     (left null vector).  Convention stated explicitly:
        Kac Aff 1:  G_2^(1) has marks (1,2,3), comarks (1,2,1);
        Kac Aff 3:  D_4^(3) has marks (1,2,1), comarks (1,2,3);
     transposition swaps the two.
 (e) transpose behaviour of P (the other 12 realisers) and invariance of
     all numeric identifications.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp  # noqa: E402

from lib_weld_gcm import (SALEM, coxeter_charpolys, connected_components,  # noqa: E402
                     gcm_type, pmat, poly_str, right_null_primitive,
                     signature, subdiagram, symmetrizer)

P = [[2, -1, 0, 0],
     [-1, 2, -1, 0],
     [0, -3, 2, -1],
     [0, 0, -1, 2]]


def classify_subdiagrams(A, name):
    n = len(A)
    print(f"proper connected subdiagrams of {name}:")
    all_fin_aff = True
    for size in range(1, n):
        import itertools
        for nodes in itertools.combinations(range(n), size):
            comps = connected_components(A, nodes)
            if len(comps) != 1:
                continue
            t = gcm_type(subdiagram(A, nodes))
            flag = "" if t in ("finite", "affine") else "   <-- INDEFINITE"
            print(f"   nodes {nodes}: {t}{flag}")
            if t not in ("finite", "affine"):
                all_fin_aff = False
    return all_fin_aff


def identify_rank3(A, nodes, label):
    S = subdiagram(A, nodes)
    ST = [list(r) for r in zip(*S)]
    marks = right_null_primitive(S)
    comarks = right_null_primitive(ST)
    print(f"\nrank-3 subdiagram {label}, nodes {nodes}:")
    pmat(S)
    print(f"   type: {gcm_type(S)}")
    print(f"   marks   (primitive right null vector): {marks}")
    print(f"   comarks (primitive left  null vector): {comarks}")
    key = (tuple(sorted(marks)), tuple(sorted(comarks)))
    if key == ((1, 1, 2), (1, 2, 3)):
        name = "D_4^(3)  [Kac Aff 3: marks (1,2,1), comarks (1,2,3)]"
    elif key == ((1, 2, 3), (1, 1, 2)):
        name = "G_2^(1)  [Kac Aff 1: marks (1,2,3), comarks (1,2,1)]"
    else:
        name = "UNRECOGNISED"
    print(f"   identification: {name}")
    return name


def main():
    t = sp.symbols("t")
    print("=" * 72)
    print("H5.1 identification of the canonical Salem path GCM P")
    print("=" * 72)
    pmat(P, "P")
    print(f"\nCoxeter charpoly, all 24 orderings: "
          f"{[poly_str(c) for c in sorted(coxeter_charpolys(P))]}")
    print(f"equals Salem f: {coxeter_charpolys(P) == {SALEM}}")

    # (a) symmetrizer
    d = symmetrizer(P)
    print(f"\n(a) symmetrizable: {d is not None}; "
          f"primitive symmetrizer d = {d}")
    B = [[d[i] * P[i][j] for j in range(4)] for i in range(4)]
    pmat(B, "symmetrization B = diag(d) . P  (symmetric)")
    print(f"   B symmetric: {all(B[i][j] == B[j][i] for i in range(4) for j in range(4))}")

    # (b) dets and signature
    detP = int(sp.Matrix(P).det())
    detB = int(sp.Matrix(B).det())
    sig = signature(B)
    print(f"\n(b) det(P) = {detP};  det(B) = {detB};  "
          f"signature of B (n+, n-, n0) = {sig}")
    print(f"   Lorentzian (3,1): {sig == (3, 1, 0)}")

    # (c) hyperbolicity
    ok = classify_subdiagrams(P, "P")
    print(f"   ALL proper connected subdiagrams finite or affine: {ok}")
    print(f"   => P is of HYPERBOLIC type (indefinite + all proper "
          f"connected subdiagrams finite/affine): {ok and sig == (3, 1, 0)}")
    # compact hyperbolic would need all proper subdiagrams FINITE; the two
    # affine rank-3 subdiagrams below show P is non-compact hyperbolic.

    # (d) the two rank-3 subdiagrams containing the triple bond
    n123 = identify_rank3(P, (0, 1, 2), "{0,1,2} (drop right end)")
    n234 = identify_rank3(P, (1, 2, 3), "{1,2,3} (drop left end)")

    # (e) transpose
    PT = [list(r) for r in zip(*P)]
    dT = symmetrizer(PT)
    print("\n(e) transpose P^T (the other orientation class of the 24):")
    pmat(PT, "P^T")
    print(f"   Coxeter charpoly set equals {{f}}: "
          f"{coxeter_charpolys(PT) == {SALEM}}")
    print(f"   symmetrizer of P^T: {dT}")
    print(f"   det(P^T) = {int(sp.Matrix(PT).det())}")
    print("   transposition swaps the two rank-3 identifications:")
    identify_rank3(PT, (0, 1, 2), "{0,1,2} of P^T")
    identify_rank3(PT, (1, 2, 3), "{1,2,3} of P^T")

    print("\nSummary line for the ledger:")
    print("   P is a symmetrizable NON-SYMMETRIC hyperbolic rank-4 GCM,")
    print("   symmetrizer (3,3,1,1), det -3, Lorentzian signature (3,1);")
    print(f"   its two triple-bond rank-3 subdiagrams are {n123.split()[0]}"
          f" and {n234.split()[0]} -- one of EACH dual pair, glued along"
          " their common G_2 core:")
    print("   diagram:  o---o=>=o---o   (triple arrow on the MIDDLE edge,")
    print("   pointing from node 1 to node 2 in P, i.e. alpha_2 short).")


if __name__ == "__main__":
    main()
