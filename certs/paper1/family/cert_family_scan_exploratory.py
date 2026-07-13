#!/usr/bin/env python3
"""EXPLORATORY (post-hoc; NOT pre-registered; rule 2 applies) — family scan
of the Singer-sector mechanism for PG(n-1,2), n = 3,4,5,6.

Observed while computing claim 3.2/claim 3.3, with a one-line LES proof sketch:

  Sigma = Singer C_{2^n-1} acts freely on the edges of the point-hyperplane
  incidence graph; every edge-orbit sum has boundary H - P, so
  M^Sigma = ker( Z^{orbits} --aug--> Z ), an exact sequence of
  Gal = C_n-modules 0 -> M^Sigma -> Z^{orbits} -> Z -> 0 with Z^{orbits} a
  permutation module (H^1 = 0 by Shapiro).  The connecting map gives

      H^1(C_n; M^Sigma) = coker( sum of orbit-norms -> Z ) = Z / gcd(sizes)

  where "sizes" are the C_n-orbit sizes on the Sigma-edge-orbits.  In
  particular the mechanism yields Z/n exactly when the Galois action on the
  Singer edge-orbits is FREE, and yields 0 as soon as one Galois-fixed
  Singer edge-orbit exists (any fixed orbit makes the gcd 1).

  n=3 is the KNOWN case (Heawood): must give Z/3 (mu_3 cross-check).
  n=4: fixed orbit exists (parity forces one) -> 0.
  n=5: free -> Z/5.
  n=6 (new, exploratory): composite Singer again; computed below.

This script verifies the gcd formula against the exact SNF computation of
H^1 for each n.  Everything here stays EXPLORATORY until re-registered.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp
from lib_family import (gf2_pow, order_of, companion, frobenius_matrix,
                      poly_irreducible, poly_str, incidence_graph,
                      graph_connected, group_action_on_graph, edge_orbits,
                      gf2_matvec, popparity, h1_cyclic)

PRIMITIVE = {3: 0b1011, 4: 0b10011, 5: 0b100101, 6: 0b1000011}


def pipeline(n):
    p = PRIMITIVE[n]
    assert poly_irreducible(p)
    S = companion(p)
    q = (1 << n) - 1
    assert order_of(S) == q, "polynomial not primitive"
    Frb = frobenius_matrix(p)
    assert order_of(Frb) == n

    points, hypers, edges = incidence_graph(n)
    assert graph_connected(points, hypers, edges)
    for k in range(1, q):
        Sk = gf2_pow(S, k)
        assert all(gf2_matvec(Sk, v) != v for v in points)
    orbits = edge_orbits(S, points, hypers, edges)
    m = len(orbits)
    assert m * q == len(edges)
    for o in orbits:
        assert sorted(pt for pt, _ in o) == sorted(points)
        assert sorted(h for _, h in o) == sorted(hypers)

    pmapF, hmapF = group_action_on_graph(Frb, points, hypers)
    orb_of = {}
    for i, o in enumerate(orbits):
        for e in o:
            orb_of[e] = i
    perm = []
    for o in orbits:
        imgs = {orb_of[(pmapF[v], hmapF[f])] for (v, f) in o}
        assert len(imgs) == 1
        perm.append(imgs.pop())
    seen, cycles = set(), []
    for i in range(m):
        if i in seen:
            continue
        c, j = 1, perm[i]
        seen.add(i)
        while j != i:
            c += 1
            seen.add(j)
            j = perm[j]
        cycles.append(c)
    cycles.sort()

    rank_MS = m - 1
    A = sp.zeros(rank_MS, rank_MS)
    for i in range(rank_MS):
        if perm[i] != m - 1:
            A[perm[i], i] += 1
        if perm[m - 1] != m - 1:
            A[perm[m - 1], i] -= 1
    tors, freerk = h1_cyclic(A, n)
    assert freerk == 0
    grp = "0" if not tors else " x ".join("Z/%d" % t for t in tors)
    predicted = sp.igcd(*cycles) if len(cycles) > 1 else cycles[0]
    pred_grp = "0" if predicted == 1 else "Z/%d" % predicted
    assert grp == pred_grp, "gcd formula fails at n=%d" % n
    return q, m, cycles, grp


def main():
    print("EXPLORATORY family scan: H^1(C_n; M^Sigma) for PG(n-1,2)")
    print("=" * 72)
    print("%3s %10s %8s %18s %14s %10s" %
          ("n", "Singer", "orbits", "Gal cycle type", "gcd formula",
           "H^1 (SNF)"))
    for n in (3, 4, 5, 6):
        q, m, cycles, grp = pipeline(n)
        g = sp.igcd(*cycles) if len(cycles) > 1 else cycles[0]
        print("%3d %10s %8d %18s %14s %10s" %
              (n, "C_%d" % q, m, str(cycles),
               "Z/%d" % g if g > 1 else "0", grp))
    print("=" * 72)
    print("n=3 reproduces the paper's mu_3 = Z/3 (known-case cross-check for")
    print("the 'same mechanism' claim of H3.2); the formula")
    print("H^1 = Z/gcd(Galois orbit sizes on Singer edge-orbits) matches the")
    print("exact SNF computation at every n tested.  STATUS: EXPLORATORY.")


if __name__ == "__main__":
    main()
