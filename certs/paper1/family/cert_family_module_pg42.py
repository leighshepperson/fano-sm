#!/usr/bin/env python3
"""claim 3.2 (c),(d) — the PG(4,2) point-hyperplane cycle lattice, its
Singer-fixed sublattice, the Frobenius action, and H^1(C_5; M^Sigma).

(c) Incidence graph of PG(4,2): 31 points + 31 hyperplanes, each point on 15
    hyperplanes, 465 edges, connected.  M = cycle lattice = ker(boundary),
    rank 465 - 61 = 404.  Singer Sigma = C_31 acts freely on points,
    hyperplanes and edges (15 edge orbits).  Every edge-orbit sum has
    boundary H - P (sum of all hyperplanes minus sum of all points), so
    M^Sigma = {a in Z^15 : sum a_i = 0}  (rank 14),
    inside the orbit-sum lattice (Z^465)^Sigma = Z^15.  Saturation: M^Sigma
    is the intersection of two saturated sublattices of Z^465 — the fixed
    lattice of a permutation action and the kernel of an integer matrix —
    hence saturated; verified by SNF (all invariant factors 1).

(d) The Frobenius A permutes the 15 edge orbits; we compute the cycle type,
    the minimal polynomial of A on M^Sigma, the Z[zeta_5]-structure, and
    H^1(C_5; M^Sigma) = ker(Norm)/im(A-1) by exact integer SNF.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp
from lib_family import (gf2_identity, gf2_mul, gf2_inv, gf2_pow, order_of,
                      companion, frobenius_matrix, poly_irreducible,
                      incidence_graph, graph_connected, group_action_on_graph,
                      edge_orbits, rank_gfp, gf2_matvec, popparity,
                      h1_cyclic, smith_torsion, saturated_kernel)

N_DIM = 5
PENT = 0b100101  # x^5 + x^2 + 1
x = sp.Symbol("x")


def main():
    S = companion(PENT)
    Frb = frobenius_matrix(PENT)
    assert order_of(S) == 31 and order_of(Frb) == 5

    # ---- (c) graph ----
    points, hypers, edges = incidence_graph(N_DIM)
    assert len(points) == 31 and len(hypers) == 31
    assert len(edges) == 31 * 15 == 465
    for v in points:
        assert sum(1 for f in hypers if not popparity(v & f)) == 15
    for f in hypers:
        assert sum(1 for v in points if not popparity(v & f)) == 15
    assert graph_connected(points, hypers, edges)
    print("PG(4,2) incidence graph: 31+31 vertices, 465 edges, degrees 15, "
          "connected  OK")

    # boundary d: Z^465 -> Z^62, edge (p,h) -> h - p
    pidx = {v: i for i, v in enumerate(points)}
    hidx = {f: 31 + i for i, f in enumerate(hypers)}
    bd_rows = [[0] * 465 for _ in range(62)]
    for j, (v, f) in enumerate(edges):
        bd_rows[pidx[v]][j] = -1
        bd_rows[hidx[f]][j] = 1
    r3 = rank_gfp([r[:] for r in bd_rows], 465, 3)
    r_big = rank_gfp([r[:] for r in bd_rows], 465, 1009)
    assert r3 == 61 and r_big == 61
    # rank over Q: >= 61 (rank mod p is a lower bound), <= 61 (the all-ones
    # covector kills every column h - p) => exactly 61.
    betti = 465 - 61
    assert betti == 404
    print("boundary rank = 61 (mod 3 and mod 1009; = rank over Q since the "
          "all-ones covector annihilates the image)")
    print("=> cycle lattice M = ker(d) has rank 465 - 61 = 404  OK")

    # Singer action preserves incidence; free on points/hypers/edges
    for g in (S, Frb):
        pmap, hmap = group_action_on_graph(g, points, hypers)
        for (v, f) in edges:
            assert not popparity(pmap[v] & hmap[f])
    for k in range(1, 31):
        Sk = gf2_pow(S, k)
        assert all(gf2_matvec(Sk, v) != v for v in points)
    print("S^k fixes no point/hyperplane for k = 1..30 (free action); S and "
          "Frb preserve incidence  OK")

    orbits = edge_orbits(S, points, hypers, edges)
    assert len(orbits) == 15 and all(len(o) == 31 for o in orbits)
    # each orbit covers each point once and each hyperplane once
    for o in orbits:
        assert sorted(p for p, _ in o) == sorted(points)
        assert sorted(h for _, h in o) == sorted(hypers)
    print("15 free edge orbits of size 31; each covers every point once and "
          "every hyperplane once => d(orbit sum) = H - P for all 15 orbits")

    # Fixed lattice (Z^465)^Sigma = orbit-sum lattice Z^15 (permutation action:
    # fixed vectors are exactly the orbit-constant ones).  M^Sigma = kernel of
    # d restricted to it: since every orbit sum maps to H - P != 0,
    # M^Sigma = {a in Z^15 : sum a_i = 0}, rank 14.
    HP = sp.Matrix([0] * 62)
    for v in points:
        HP[pidx[v], 0] -= 1
    for f in hypers:
        HP[hidx[f], 0] += 1
    for o in orbits:
        col = sp.Matrix([0] * 62)
        for (v, f) in o:
            col[pidx[v], 0] -= 1
            col[hidx[f], 0] += 1
        assert col == HP
    m = len(orbits)
    rank_MS = m - 1
    print("M^Sigma = {a in Z^15 : sum a_i = 0}, rank %d" % rank_MS)

    # saturation: basis b_i = e_i - e_m expanded to Z^465 must have all SNF
    # invariant factors 1.  (Also follows: intersection of the saturated
    # fixed lattice with the saturated kernel of an integer matrix.)
    basis465 = sp.zeros(465, rank_MS)
    for i in range(rank_MS):
        for j, e in enumerate(edges):
            if e in set(orbits[i]):
                basis465[j, i] += 1
            if e in set(orbits[m - 1]):
                basis465[j, i] -= 1
    facs = smith_torsion(basis465)
    assert facs == [] and basis465.rank() == rank_MS
    print("saturation check: SNF invariant factors of the embedded basis all "
          "= 1 => M^Sigma saturated in Z^465 (hence in M)  OK")

    # ---- (d) Frobenius action ----
    pmapF, hmapF = group_action_on_graph(Frb, points, hypers)
    orb_of = {}
    for i, o in enumerate(orbits):
        for e in o:
            orb_of[e] = i
    perm = []
    for i, o in enumerate(orbits):
        imgs = {orb_of[(pmapF[v], hmapF[f])] for (v, f) in o}
        assert len(imgs) == 1, "Frb does not permute Sigma-orbits!?"
        perm.append(imgs.pop())
    assert sorted(perm) == list(range(15))
    # cycle type
    seen = set()
    cycles = []
    for i in range(15):
        if i in seen:
            continue
        c = [i]
        seen.add(i)
        j = perm[i]
        while j != i:
            c.append(j)
            seen.add(j)
            j = perm[j]
        cycles.append(len(c))
    cycles.sort()
    print("Frobenius permutation of the 15 edge orbits: cycle type %s"
          % cycles)
    n_fixed_orbits = cycles.count(1)
    print("Galois-fixed edge orbits: %d  (action %s)"
          % (n_fixed_orbits, "FREE" if n_fixed_orbits == 0 and
             set(cycles) == {5} else "NOT free"))

    # A on M^Sigma in basis b_i = e_i - e_{m-1} (i = 0..13):
    # A b_i = e_{perm(i)} - e_{perm(m-1)} = b_{perm(i)} - b_{perm(m-1)}
    # (with b_{m-1} := 0).
    A = sp.zeros(rank_MS, rank_MS)
    for i in range(rank_MS):
        if perm[i] != m - 1:
            A[perm[i], i] += 1
        if perm[m - 1] != m - 1:
            A[perm[m - 1], i] -= 1
    assert A ** 5 == sp.eye(rank_MS)

    Phi5 = x**4 + x**3 + x**2 + x + 1
    cands = {"x-1": x - 1, "Phi_5": Phi5, "(x-1)*Phi_5": (x - 1) * Phi5}
    ann = {}
    for name, poly in cands.items():
        coeffs = sp.Poly(poly, x).all_coeffs()
        R = sp.zeros(rank_MS, rank_MS)
        for c in coeffs:
            R = R * A + sp.eye(rank_MS) * c
        ann[name] = R.is_zero_matrix
    minpoly = min((n for n, v in ann.items() if v),
                  key=lambda n: sp.Poly(cands[n], x).degree())
    print("annihilation on M^Sigma: %s" % ann)
    print("minimal polynomial of A on M^Sigma: %s" % minpoly)

    # isotypic ranks
    fix_rank = saturated_kernel(A - sp.eye(rank_MS)).shape[1]
    coeffs = sp.Poly(Phi5, x).all_coeffs()
    R = sp.zeros(rank_MS, rank_MS)
    for c in coeffs:
        R = R * A + sp.eye(rank_MS) * c
    phi5_rank = saturated_kernel(R).shape[1]
    assert fix_rank + phi5_rank == rank_MS
    print("rank of A-fixed part: %d;  rank of Phi_5-part: %d "
          "(Z[zeta_5]-rank %d)" % (fix_rank, phi5_rank, phi5_rank // 4))
    free_zzeta5 = (fix_rank == 0)
    print("M^Sigma a FREE Z[zeta_5]-module (min poly Phi_5, fixed part 0)? %s"
          % free_zzeta5)

    tors, freerk = h1_cyclic(A, 5)
    assert freerk == 0
    grp = "0" if not tors else " x ".join("Z/%d" % t for t in tors)
    print()
    print("H^1(C_5; M^Sigma) = ker(Norm)/im(A-1) = %s   (free rank %d)"
          % (grp, freerk))
    print()
    print("registered expectations vs computed:")
    print("  * rank M = 404: computed 404                        -> OK")
    print("  * M^Sigma saturated: verified                       -> OK")
    print("  * min poly Phi_5 / free Z[zeta_5]-module: computed %s,"
          % minpoly)
    print("    fixed part rank %d, Phi_5-part Z[zeta_5]-rank %d"
          % (fix_rank, phi5_rank // 4))
    print("  * H^1(C_5;M^Sigma) = (Z/5)^k, k = rank: computed %s" % grp)
    print()
    print("H3.2(c,d) computation complete")


if __name__ == "__main__":
    main()
