#!/usr/bin/env python
"""ADVERSARIAL TWIN cross-check of the CCCMNP identification for claim 5.1/claim 5.2 (investigation 5).
Fresh code; no imports from h5_*.py or lib_weld_gcm.py.

Source consulted (2026-07-11): Carbone, Chung, Cobbs, McRae, Nandi, Naqvi, Penta,
"Classification of hyperbolic Dynkin diagrams, root lengths and Weyl group
orbits", J. Phys. A 43 (2010) 155209; PDF fetched from
https://sites.math.rutgers.edu/~sefiroth/HypClass.pdf (= arXiv:1003.0564).
Rank-4 tables: Tables 12-15, entries numbered 124-176 (53 rank-4 diagrams;
rank-3 diagrams occupy nos. 1-123).  Page 28 (Table 14) was rendered at 200 dpi
and read off; the relevant crop is saved alongside this script as
twin_cccmnp_p28_rows158_163.png.  Rows transcribed VERBATIM from that page:

  159.  H_36^(4),  G_2^(1)^wedge :  o--o--o=>=o (nodes 1 2 3 4; triple bond 3-4,
        arrow towards 4),  D = diag(3,3,3,1),  orbits W{a1,a2,a3} u W{a4}
  160.  H_37^(4),  D_4^(3)^wedge :  o--o--o=<=o (triple bond 3-4, arrow towards 3),
        D = diag(1,1,1,3),  orbits W{a1,a2,a3} u W{a4}
  161.  H_38^(4)  (no 'other notation' column entry) :
        o--o=>=o--o (triple bond 2-3, arrow towards 3),
        D = diag(3,3,1,1),  orbits W{a1,a2} u W{a3,a4}

Arrow convention (standard, and consistent with CCCMNP's D columns): the arrow
on a non-symmetric bond points from the LONG root to the SHORT root; with
symmetrizer D = diag(d_i) making DA symmetric, (alpha_i, alpha_i) = 2 d_i, and
on an edge with d_i = 3 d_j one has a_ij = -1, a_ji = -3.

This script checks, by pure arithmetic, that:
  (1) the Salem middle-bond path found by the exhaustive twin sweep
      (independent_weld_folding_sweep.py) has exactly the data of entry no. 161 = H_38^(4):
      symmetrizer (3,3,1,1), two root lengths grouping {1,2} long / {3,4} short
      (matching the printed Weyl-orbit split), triple bond in the middle with
      the arrow towards node 3;
  (2) the S3-folding of D4^{++} computed in independent_weld_folding_fold_web.py has exactly the
      data of entry no. 160 = H_37^(4) = D_4^(3)^wedge: end triple bond, arrow
      towards node 3, symmetrizer (1,1,1,3), root lengths {1,2,3} short / {4}
      long -- and independently that over-extending Kac's D_4^(3) reproduces
      that matrix, while over-extending Kac's G_2^(1) gives entry 159's data
      diag(3,3,3,1) (dual pair);
  (3) numbering consistency: H_38^(4) as the 38th rank-4 entry = overall
      no. 123 + 38 = 161.
"""

from fractions import Fraction
import sys

def symmetrizer(A):
    """primitive positive integer symmetrizer of a connected symmetrizable GCM"""
    n = len(A)
    d = [None] * n
    d[0] = Fraction(1)
    changed = True
    while changed:
        changed = False
        for i in range(n):
            for j in range(n):
                if A[i][j] != 0 and d[i] is not None and d[j] is None:
                    d[j] = d[i] * Fraction(A[i][j], A[j][i])
                    changed = True
    from math import gcd
    L = 1
    for x in d:
        L = L * x.denominator // gcd(L, x.denominator)
    di = [int(x * L) for x in d]
    g = 0
    for x in di:
        g = gcd(g, x)
    di = [x // g for x in di]
    assert all(di[i] * A[i][j] == di[j] * A[j][i] for i in range(n) for j in range(n))
    return di

def main():
    ok = True

    # ---- (1) the Salem path from the sweep vs CCCMNP no. 161 = H_38^(4) ----
    P = [[2, -1, 0, 0],
         [-1, 2, -1, 0],
         [0, -3, 2, -1],
         [0, 0, -1, 2]]      # a_23 = -1, a_32 = -3: arrow 2 -> 3 (node 3 short)
    dP = symmetrizer(P)
    lengths = [2 * x for x in dP]
    long_nodes = [i + 1 for i, x in enumerate(dP) if x == max(dP)]
    short_nodes = [i + 1 for i, x in enumerate(dP) if x == min(dP)]
    print("[1] Salem middle-bond path (twin sweep result), nodes 1-2-3-4:")
    for row in P:
        print("     ", row)
    print(f"    symmetrizer D = diag{tuple(dP)}          CCCMNP no.161: diag(3, 3, 1, 1)")
    print(f"    root lengths 2*d_i = {lengths}: long roots {{a{long_nodes[0]},a{long_nodes[1]}}}, "
          f"short {{a{short_nodes[0]},a{short_nodes[1]}}}")
    print(f"    CCCMNP no.161 orbits: W{{a1,a2}} u W{{a3,a4}}")
    print(f"    triple bond on edge 2-3 (middle), arrow towards node 3 (short): "
          f"a_23={P[1][2]}, a_32={P[2][1]}")
    c1 = (dP == [3, 3, 1, 1] and long_nodes == [1, 2] and short_nodes == [3, 4]
          and P[1][2] == -1 and P[2][1] == -3)
    print(f"    MATCH with CCCMNP entry no. 161 = H_38^(4): {c1}")
    ok &= c1

    # ---- (2) the D4^{++} folding vs CCCMNP no. 160 = H_37^(4) = D_4^(3)^wedge ----
    F = [[2, -1, 0, 0],
         [-1, 2, -1, 0],
         [0, -1, 2, -3],
         [0, 0, -1, 2]]      # from independent_weld_folding_fold_web.py, nodes (ext, aff, centre, leaves)
    dF = symmetrizer(F)
    print("\n[2] S3-folding of D4^{++} (twin folding result):")
    for row in F:
        print("     ", row)
    print(f"    symmetrizer D = diag{tuple(dF)}          CCCMNP no.160: diag(1, 1, 1, 3)")
    # CCCMNP no.160 diagram: triple bond at END edge 3-4, arrow towards node 3,
    # i.e. node 4 long: a_43 = -1? no: arrow long->short, node 4 long (d=3):
    # a_34 = <a4, a3^vee> = -3, a_43 = -1.
    c2a = (dF == [1, 1, 1, 3] and F[2][3] == -3 and F[3][2] == -1
           and F[0][1] == F[1][0] == -1 and F[1][2] == F[2][1] == -1)
    print(f"    end triple bond, arrow towards node 3, other bonds unit: {c2a}")
    print(f"    root lengths {[2*x for x in dF]}: orbits {{a1,a2,a3}} u {{a4}} "
          f"(CCCMNP no.160: W{{a1,a2,a3}} u W{{a4}})")

    # independent reconstruction: over-extend Kac's D_4^(3).
    # Kac D_4^(3) (Table Aff 3), affine node 0 first: [[2,-1,0],[-1,2,-3],[0,-1,2]],
    # marks (1,2,1).  Over-extension: new node attached to the affine node by a
    # single bond (both entries -1).  Node order (new, 0, 1, 2):
    D43pp = [[2, -1, 0, 0],
             [-1, 2, -1, 0],
             [0, -1, 2, -3],
             [0, 0, -1, 2]]
    c2b = D43pp == F
    print(f"    over-extension of Kac D_4^(3) equals the folded matrix: {c2b}")
    # dual partner: over-extend Kac's G_2^(1) = [[2,-1,0],[-1,2,-1],[0,-3,2]], marks (1,2,3):
    G21pp = [[2, -1, 0, 0],
             [-1, 2, -1, 0],
             [0, -1, 2, -1],
             [0, 0, -3, 2]]
    dG = symmetrizer(G21pp)
    c2c = dG == [3, 3, 3, 1]
    print(f"    over-extension of Kac G_2^(1): symmetrizer diag{tuple(dG)} "
          f"(CCCMNP no.159 = H_36^(4) = G_2^(1)^wedge: diag(3, 3, 3, 1)): {c2c}")
    # transpose-duality of the pair 159/160 (up to node relabelling: same order here)
    c2d = all(G21pp[i][j] == D43pp[j][i] for i in range(4) for j in range(4))
    print(f"    entries 159 and 160 are transpose-dual GCMs: {c2d}")
    ok &= c2a and c2b and c2c and c2d

    # ---- (3) numbering ----
    n_rank3 = 123          # CCCMNP: rank-3 entries are nos. 1-123 (Tables 1-11)
    no_h38 = n_rank3 + 38
    print(f"\n[3] rank-4 entries start at no. 124 (observed in Table 12: 124. = H_1^(4));")
    print(f"    H_38^(4) => overall no. {no_h38} (claim: 161): {no_h38 == 161}")
    print(f"    rank-4 entries end at no. 176 = H_53^(4)-region (observed, Table 15),")
    print(f"    giving 53 rank-4 hyperbolic diagrams.")
    ok &= (no_h38 == 161)

    print(f"\nTWIN VERDICT CCCMNP cross-check: {'CONFIRMED' if ok else 'CHECK OUTPUT'}")
    print("NOTE: items marked 'CCCMNP no.X' are transcriptions from the rendered PDF")
    print("page 28 (crop saved as twin_cccmnp_p28_rows158_163.png); everything else")
    print("is recomputed here from first principles.")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
