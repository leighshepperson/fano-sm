#!/usr/bin/env python3
"""the selector unit twin -- Claim 4 (counting lemma, binding form): for PG(n-1,2),
n = 3,4,5,6, the Singer-normaliser-fixed part of the cycle lattice

    rank M^{N(Sigma)} = rank (M^Sigma)^{Frobenius}
                      = (#Frobenius cycles on the 2^{n-1}-1 Singer
                         edge orbits) - 1

vanishes EXACTLY for the Fano case n = 3.

Two independent methods per n: (a) exact kernel of (A - 1) on the sum-zero
lattice via my own SNF transforms; (b) cycle count of the Frobenius
permutation minus 1.  Also verifies the elementary inequality that explains
uniqueness: Frobenius cycles have length <= n, so transitivity on the
m = 2^{n-1}-1 orbits (the only way to get rank 0) needs 2^{n-1}-1 <= n,
which among n >= 3 holds only at n = 3.
"""
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp
from lib_family_selector_twin import Reporter, singer_pipeline, int_kernel, cyclic_cohomology


def main():
    rep = Reporter()
    results = {}
    for n in (3, 4, 5, 6):
        log = []
        P = singer_pipeline(n, checks=log)
        allok = all(ok for _, ok in log)
        rep.check("n=%d pipeline (%d internal checks)" % (n, len(log)),
                  allok)
        if not allok:
            for name, ok in log:
                if not ok:
                    print("        failed: %s" % name)
        m = (1 << (n - 1)) - 1
        A = P["A"]
        K, _, _ = int_kernel(A - sp.eye(m - 1))
        rank_fixed = K.shape[1]
        ct = P["cycle_type"]
        rep.check("n=%d: kernel method rank (M^Sigma)^Frob = %d equals "
                  "cycle-count method %d - 1 (cycle type %s)"
                  % (n, rank_fixed, len(ct), ct),
                  rank_fixed == len(ct) - 1)
        results[n] = (rank_fixed, ct)
        # informational: H^1(C_n; M^Sigma)
        t1, f1 = cyclic_cohomology(A, n, 1)
        grp = "0" if not t1 else " x ".join("Z/%d" % t for t in t1)
        print("       n=%d: m=%d orbits, cycle type %s, rank M^{N(Sigma)} "
              "= %d, H^1(C_%d; M^Sigma) = %s (free %d)"
              % (n, m, ct, rank_fixed, n, grp, f1))

    rep.check("rank M^{N(Sigma)}: n=3 -> %d, n=4 -> %d, n=5 -> %d, "
              "n=6 -> %d" % tuple(results[n][0] for n in (3, 4, 5, 6)),
              True)
    rep.check("ZERO exactly at the Fano case: rank = 0 iff n = 3",
              results[3][0] == 0
              and all(results[n][0] > 0 for n in (4, 5, 6)))
    rep.check("n=5 value matches Claim 1: rank 2", results[5][0] == 2)
    rep.check("uniqueness inequality: 2^{n-1}-1 <= n (transitivity "
              "possible) holds among n=3..6 only for n=3",
              [(1 << (n - 1)) - 1 <= n for n in (3, 4, 5, 6)]
              == [True, False, False, False])

    ok = rep.finish()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
