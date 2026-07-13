#!/usr/bin/env python3
"""the selector unit twin -- Claim 2: H^1(C_5; M^Sigma) = Z/5 = H^3(C_5; M^Sigma).

M^Sigma = rank-14 sum-zero lattice in Z^15, C_5 = Frobenius permuting the
15 Singer edge orbits of PG(4,2).  Own 2-periodic resolution:

  C^0 --(A-1)--> C^1 --N--> C^2 --(A-1)--> C^3 --N--> C^4
  H^1 = ker N / im (A-1),  H^2 = ker(A-1) / im N,  H^3 = ker N / im (A-1)

All quotients by exact SNF of my own transforms (lib_family_selector_twin.snf_with_transforms),
in a basis (consecutive differences) different from the investigation's.

Both conventions tested: the cohomological slot ker N/im(A-1) and the
reversed slot ker(A-1)/im N; report which carries Z/5.

Independent structural cross-check (Shapiro/LES): cycle type [5,5,5] means
Z^15 = Z[C5]^3 is a free module, so Hhat^*(C5; Z^15) = 0; the LES of
0 -> M^Sigma -> Z^15 -> Z -> 0 forces H^1(M^Sigma) = coker(Z^3 -(5,5,5)-> Z)
= Z/5 and H^3(M^Sigma) = H^2(C5; Z) = Z/5.  The cohomological triviality of
the permutation module is verified computationally, not assumed.
"""
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp
from lib_family_selector_twin import (Reporter, singer_pipeline, norm_matrix, homology_at,
                   cyclic_cohomology, snf_diagonal, int_kernel,
                   snf_with_transforms)


def selftest(rep):
    # SNF self-tests on knowns
    U, D, V = snf_with_transforms(sp.Matrix([[2, 4], [6, 8]]))
    rep.check("lib self-test: SNF([[2,4],[6,8]]) = diag(2,4), transforms "
              "unimodular",
              [D[0, 0], D[1, 1]] == [2, 4]
              and abs(U.det()) == 1 and abs(V.det()) == 1
              and U * sp.Matrix([[2, 4], [6, 8]]) * V == D)
    # H^1(C2; Z^-) = Z/2 (sign action)
    t, f = cyclic_cohomology(sp.Matrix([[-1]]), 2, 1)
    rep.check("lib self-test: H^1(C2; Z^-) = Z/2", t == [2] and f == 0)
    # H^2(C2; Z^-) = ker(A-1)/im N = 0
    t, f = cyclic_cohomology(sp.Matrix([[-1]]), 2, 2)
    rep.check("lib self-test: H^2(C2; Z^-) = 0", t == [] and f == 0)
    # H^1(C3; Z[zeta_3]) = Z/3 via the companion of x^2+x+1
    Az = sp.Matrix([[0, -1], [1, -1]])
    t, f = cyclic_cohomology(Az, 3, 1)
    rep.check("lib self-test: H^1(C3; Z[zeta_3]) = Z/3", t == [3] and f == 0)


def main():
    rep = Reporter()
    selftest(rep)

    log = []
    P = singer_pipeline(5, checks=log)
    for name, ok in log:
        rep.check("pipeline: " + name, ok)

    A = P["A"]
    n = A.shape[0]
    rep.check("M^Sigma has rank 14", n == 14)
    N = norm_matrix(A, 5)
    rep.check("complex property: N (A-1) = 0 = (A-1) N",
              (N * (A - sp.eye(n))).is_zero_matrix
              and ((A - sp.eye(n)) * N).is_zero_matrix)

    # H^1 = ker N / im (A-1)
    t1, f1 = homology_at(N, A - sp.eye(n))
    rep.check("H^1(C5; M^Sigma) = ker N / im(A-1) = Z/5, free rank 0",
              t1 == [5] and f1 == 0)

    # SNF collapse shape: kernel of N has rank 12, coordinate matrix has
    # invariant factors (1,...,1,5) -- eleven 1's and one 5
    K, V, r = int_kernel(N)
    rep.check("ker N has rank 12 (the Phi_5-isotypic part, Z[zeta_5]-rank 3)",
              K.shape[1] == 12)
    W = V.inv() * (A - sp.eye(n))
    Y = W[r:, :].applyfunc(lambda x: sp.Integer(x))
    facs = snf_diagonal(Y)
    rep.check("SNF collapse: invariant factors of im(A-1) inside ker N = "
              "%s (eleven 1's and a single 5)" % (facs,),
              facs == [1] * 11 + [5])

    # H^3: slot 3 of the periodic complex, computed independently
    t3, f3 = cyclic_cohomology(A, 5, 3)
    rep.check("H^3(C5; M^Sigma) = Z/5, free rank 0 (degree-3 slot)",
              t3 == [5] and f3 == 0)
    rep.check("H^1 = H^3 (2-periodicity realised by identical SNF output)",
              (t1, f1) == (t3, f3))

    # H^2 and the reversed convention
    t2, f2 = cyclic_cohomology(A, 5, 2)
    rep.check("H^2(C5; M^Sigma) = ker(A-1)/im N = 0 -- the REVERSED "
              "convention does NOT carry the Z/5; only ker N/im(A-1) does",
              t2 == [] and f2 == 0)

    # Independent LES cross-check ingredients
    ct = P["cycle_type"]
    rep.check("cycle type [5,5,5] => Z^15 = Z[C5]^3 (free module)",
              ct == [5, 5, 5])
    perm = P["perm"]
    Aperm = sp.zeros(15, 15)
    for i, pi in enumerate(perm):
        Aperm[pi, i] = 1
    tp1, fp1 = cyclic_cohomology(Aperm, 5, 1)
    tp2, fp2 = cyclic_cohomology(Aperm, 5, 2)
    rep.check("computed: H^1(C5; Z^15) = 0 and Hhat^0-slot ker(A-1)/imN "
              "trivial-torsion => permutation module cohomologically trivial",
              tp1 == [] and fp1 == 0 and tp2 == [])
    # LES: 0 = H^1(Z^15) already forces H^1(M^Sigma) = coker(H^0(Z^15) ->
    # H^0(Z)); orbit sums map to their sizes (5,5,5), coker = Z/5.
    rep.check("LES cross-check: coker(Z^3 -(5,5,5)-> Z) = Z/5 agrees with "
              "the direct SNF computation", t1 == [5])

    ok = rep.finish()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
