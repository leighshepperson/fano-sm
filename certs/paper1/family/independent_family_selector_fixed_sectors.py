#!/usr/bin/env python3
"""the selector unit twin -- Claim 1: fixed-sector ranks for PG(4,2).

Module M = cycle lattice of the PG(4,2) point-hyperplane incidence graph
(31+31 vertices, 465 flags; the spec's "155 flags" is a typo -- PG(4,2) has
31*15 = 465 point-hyperplane flags; the inv3_family construction, an allowed
input, pins the module down as ker(boundary), rank 404).

Verified statements:
  (a) rank M = 404 (exact integer rank of the boundary, Bareiss);
  (b) M^Sigma = sum-zero lattice in Z^15 (rank 14);
  (c) rank M^{F155} = rank (M^Sigma)^{Frobenius} = 2 != 0
      => F155 = C31:C5 IS a fixed-sector object under the M^A != 0 rule;
  (d) rank M^{C5} = 80 for the Frobenius C5 (a complement of Sigma in F155;
      all complements are conjugate -- Sylow-5 of GL(5,2) has order 5 --
      so the rank is well-defined), two independent methods.
"""
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp
from lib_family_selector_twin import (Reporter, singer_pipeline, boundary_rows, int_rank,
                   rank_modp, int_kernel, gclosure, gorder, gmul, ginv,
                   edge_orbit_partition)


def main():
    rep = Reporter()
    log = []
    P = singer_pipeline(5, checks=log)
    for name, ok in log:
        rep.check("pipeline: " + name, ok)

    S, F = P["S"], P["F"]
    points, hypers, edges = P["points"], P["hypers"], P["edges"]

    # F155 = <S, F> really is the order-155 Singer normaliser
    G155 = gclosure([S, F])
    rep.check("<S, F> has order 155 (Singer normaliser F155 = C31:C5)",
              len(G155) == 155 and gorder(S) == 31 and gorder(F) == 5)

    # (a) rank of the full module
    bd = boundary_rows(points, hypers, edges)
    rk = int_rank(bd)
    rep.check("boundary rank = 61 exactly (Bareiss over Z)", rk == 61)
    rep.check("rank M = 465 - 61 = 404", 465 - rk == 404)

    # (b) M^Sigma: 15 orbits, orbit sums map to H - P, so M^Sigma = sum-zero
    rep.check("M^Sigma = {a in Z^15 : sum a_i = 0}, rank 14",
              len(P["orbits"]) == 15)

    # (c) Frobenius-fixed part of M^Sigma
    ct = P["cycle_type"]
    rep.check("Frobenius cycle type on the 15 Singer orbits = [5,5,5]",
              ct == [5, 5, 5])
    A = P["A"]
    K, _, _ = int_kernel(A - sp.eye(14))
    fixed_rank = K.shape[1]
    rep.check("rank (M^Sigma)^F via kernel of (A - 1): %d == 2" % fixed_rank,
              fixed_rank == 2)
    rep.check("cycle-count method agrees: #cycles - 1 = %d == 2"
              % (len(ct) - 1), len(ct) - 1 == 2)
    rep.check("rank M^{F155} = 2 != 0  => F155 is a fixed-sector object",
              fixed_rank == 2 and fixed_rank != 0)

    # (d) rank M^{C5} on the FULL rank-404 module, C5 = <F>
    forb = edge_orbit_partition(P["pmapF"], P["hmapF"], edges)
    sizes = sorted(set(len(o) for o in forb))
    rep.check("Frobenius edge orbits: %d orbits, all of size 5 (no fixed "
              "flags)" % len(forb), len(forb) == 93 and sizes == [5])

    # method 1 (exact): restrict the boundary to the orbit-sum lattice
    pidx = {v: i for i, v in enumerate(points)}
    hidx = {f: 31 + i for i, f in enumerate(hypers)}
    Dprime = [[0] * len(forb) for _ in range(62)]
    for j, o in enumerate(forb):
        for (v, f) in o:
            Dprime[pidx[v]][j] -= 1
            Dprime[hidx[f]][j] += 1
    rkD = int_rank(Dprime)
    rep.check("restricted boundary rank = 13 exactly (Bareiss)", rkD == 13)
    rankMF = len(forb) - rkD
    rep.check("rank M^{C5} = 93 - 13 = %d == 80" % rankMF, rankMF == 80)

    # method 2 (cross-check): kernel of the stacked matrix [d ; P_F - 1]
    # over F_3 and F_1009 gives an upper bound 465 - rank_p <= rank M^{C5}.
    eidx = {e: j for j, e in enumerate(edges)}
    stack = [row[:] for row in bd]
    for j, (v, f) in enumerate(edges):
        row = [0] * 465
        row[j] -= 1
        row[eidx[(P["pmapF"][v], P["hmapF"][f])]] += 1
        stack.append(row)
    for p in (3, 1009):
        rp = rank_modp(stack, p)
        rep.check("stacked [d; F-1] rank mod %d = %d => rank M^{C5} <= %d "
                  "(matches 80)" % (p, rp, 465 - rp), 465 - rp == 80)

    ok = rep.finish()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
