#!/usr/bin/env python
"""ADVERSARIAL TWIN for claim 5.2 (investigation 5). Fresh code; no imports from h5_*.py or lib_weld_gcm.py.

Claims under test (claim 5.2 refutation package):
  (a) Aut(D4^{++}) = S3 (diagram automorphism group of the over-extended D4 GCM,
      rank 6).
  (b) The orbit-folding of D4^{++} by (any subgroup of) its automorphism group,
      in particular the full S3, is the rank-4 path with the (-1,-3) bond at the
      END (not the middle), unit bonds elsewhere.
  (c) The Coxeter characteristic polynomial of that folded path, for all 24
      orderings, is g(t) = t^4 - t^3 - t^2 - t + 1, which is NOT
      f(t) = t^4 - t^3 - 3t^2 - t + 1.
  (d) The Coxeter charpoly of D4^{++} itself is (t+1)^2 (t^4 - t^3 - t^2 - t + 1)
      for ALL 720 orderings, and f does not divide it.

Construction of D4^{++} used here (independent, from first principles):
  D4 simple roots a1,a3,a4 attached to the centre a2 (Bourbaki labels).
  Highest root theta = a1 + 2 a2 + a3 + a4; the affine node a0 attaches to the
  unique node i with <theta, a_i^vee> != 0, which is the centre (giving the
  4-valent star D4^(1)).  The over-extended node a_{-1} attaches to a0 with a
  single bond (standard over-extension: attach -theta-node chain, i.e. a new
  node joined to the affine node by a single edge).  We *verify* the attachment
  of a0 from theta rather than assuming the star shape.

Conventions as in independent_weld_folding_sweep.py: r_i(alpha_j) = alpha_j - a_ij alpha_i,
Coxeter element = product of all simple reflections in a given order.
Orbit folding for an automorphism group G acting on nodes with the property
that no two nodes in one orbit are adjacent: folded GCM on orbits I, J:
      a_IJ = sum_{j in J} a_{i j}   for any fixed i in I
(well-defined by G-invariance; this is the standard folding of symmetrizable
GCMs, cf. e.g. Fuchs-Schweigert / Kac exercises).

Run:  .venv/bin/python independent_weld_folding_fold_web.py
"""

from fractions import Fraction
from itertools import permutations, combinations
import sys

# ---- exact helpers (duplicated deliberately: twin must not share code) ----

def mat_mul(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

def det_int(M):
    n = len(M)
    if n == 1:
        return M[0][0]
    if n == 2:
        return M[0][0] * M[1][1] - M[0][1] * M[1][0]
    d = 0
    for j in range(n):
        if M[0][j] == 0:
            continue
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        d += (-1) ** j * M[0][j] * det_int(minor)
    return d

def charpoly(M):
    """det(tI - M), coefficients highest-first, exact integers."""
    n = len(M)
    coeffs = [1]
    for k in range(1, n + 1):
        ek = 0
        for S in combinations(range(n), k):
            sub = [[M[i][j] for j in S] for i in S]
            ek += det_int(sub)
        coeffs.append((-1) ** k * ek)
    return coeffs

def simple_reflection(A, i):
    n = len(A)
    R = [[1 if r == c else 0 for c in range(n)] for r in range(n)]
    for j in range(n):
        R[i][j] = (1 if i == j else 0) - A[i][j]
    return R

def coxeter_matrix(A, order):
    n = len(A)
    C = [[1 if r == c else 0 for c in range(n)] for r in range(n)]
    for i in order:
        C = mat_mul(C, simple_reflection(A, i))
    return C

def poly_mul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r

def poly_divmod(num, den):
    """polynomial division over Q, coefficients highest-first."""
    num = [Fraction(x) for x in num]
    den = [Fraction(x) for x in den]
    q = []
    while len(num) >= len(den):
        c = num[0] / den[0]
        q.append(c)
        num = [a - c * b for a, b in zip(num, den + [Fraction(0)] * (len(num) - len(den)))][1:]
    return q, num  # remainder = num

# ---------------------------------------------------------------- build D4^{++}

def main():
    # D4 (Bourbaki): nodes 1,2,3,4; centre = 2; edges 1-2, 2-3, 2-4, all single.
    D4 = [[2, -1, 0, 0],
          [-1, 2, -1, -1],
          [0, -1, 2, 0],
          [0, -1, 0, 2]]
    theta = [1, 2, 1, 1]  # highest root of D4 in simple-root coords
    # verify theta is a root of the right length and dominant: <theta, a_i^vee> = sum_j theta_j a_ij
    pair = [sum(theta[j] * D4[i][j] for j in range(4)) for i in range(4)]
    print(f"[setup] <theta, a_i^vee> for D4 = {pair} (affine node attaches where nonzero)")
    assert pair == [0, 1, 0, 0], "theta must pair nonzero only with the centre"
    # so a0 attaches to node 2 (index 1) with a single bond:
    #   a_{0,i} = -<theta, a_i^vee>  gives a single edge to the centre.
    # D4^{++} nodes: index 0 = over-extended (-1), 1 = affine (0), 2..5 = D4 nodes 1,2,3,4
    # edges: 0-1 single; 1-centre single; centre-leaves single.
    # node order: [ext, aff, d1, d2(centre), d3, d4]
    A = [[2, -1, 0, 0, 0, 0],
         [-1, 2, 0, -1, 0, 0],
         [0, 0, 2, -1, 0, 0],
         [0, -1, -1, 2, -1, -1],
         [0, 0, 0, -1, 2, 0],
         [0, 0, 0, -1, 0, 2]]
    n = 6
    names = ["ext", "aff", "leaf1", "centre", "leaf3", "leaf4"]
    print(f"[setup] D4^{{++}} GCM (nodes {names}):")
    for row in A:
        print("   ", row)
    print(f"[setup] det = {det_int(A)}, rank 6, symmetric: {all(A[i][j]==A[j][i] for i in range(n) for j in range(n))}")

    # ---- (a) automorphism group ----
    auts = [p for p in permutations(range(n))
            if all(A[p[i]][p[j]] == A[i][j] for i in range(n) for j in range(n))]
    print(f"\n[H5.2a] |Aut(D4^{{++}})| = {len(auts)}")
    # group structure: it acts faithfully on the 3 leaves {2,4,5} and fixes ext/aff/centre
    fixes = all(p[0] == 0 and p[1] == 1 and p[3] == 3 for p in auts)
    images = sorted(tuple(p[i] for i in (2, 4, 5)) for p in auts)
    is_s3 = (len(auts) == 6 and fixes and len(set(images)) == 6)
    print(f"        every automorphism fixes ext, aff, centre and permutes the 3 leaves: {fixes}")
    print(f"        faithful and transitive on all 6 leaf-permutations => S3: {is_s3}")

    # ---- (b) orbit folding by S3 ----
    orbits = [(0,), (1,), (3,), (2, 4, 5)]  # ext | aff | centre | leaves
    onames = ["ext", "aff", "centre", "leaves"]
    # check no orbit contains an adjacent pair (required for the standard folding)
    for O in orbits:
        for i in O:
            for j in O:
                if i != j:
                    assert A[i][j] == 0, "orbit contains adjacent nodes"
    m = len(orbits)
    F = [[0] * m for _ in range(m)]
    for I in range(m):
        for J in range(m):
            i = orbits[I][0]
            vals = {sum(A[ii][j] for j in orbits[J]) for ii in orbits[I]}
            assert len(vals) == 1, "folding not well-defined"
            F[I][J] = vals.pop()
    print(f"\n[H5.2b] folded GCM on orbits {onames}:")
    for row in F:
        print("   ", row)
    # shape check: path ext - aff - centre - leaves with the non-unit bond at the END
    is_path = (F[0][1] != 0 and F[1][2] != 0 and F[2][3] != 0
               and F[0][2] == F[0][3] == F[1][3] == 0)
    end_bond = (F[2][3], F[3][2])
    unit_rest = (F[0][1] == F[1][0] == -1 and F[1][2] == F[2][1] == -1)
    print(f"        path shape: {is_path}; centre-leaves bond = {end_bond} "
          f"(claim: (-3,-1)-type at the END); other bonds unit: {unit_rest}")
    # also fold by each nontrivial proper subgroup (the three C2's and C3) to be thorough
    from itertools import product as iproduct
    def close(gens):
        G = {tuple(range(n))}
        frontier = list(gens)
        while frontier:
            g = frontier.pop()
            if g in G:
                continue
            G.add(g)
            for h in list(G):
                frontier.append(tuple(g[h[i]] for i in range(n)))
                frontier.append(tuple(h[g[i]] for i in range(n)))
        return G
    subgroup_results = {}
    for g in auts:
        if g == tuple(range(n)):
            continue
        G = close([g])
        # orbits of G
        os, seen = [], set()
        for i in range(n):
            if i in seen:
                continue
            orb = tuple(sorted({h[i] for h in G}))
            os.append(orb)
            seen.update(orb)
        key = tuple(sorted(os))
        if key in subgroup_results:
            continue
        FF = []
        ok = True
        for O in os:
            row = []
            for P in os:
                vals = {sum(A[ii][j] for j in P) for ii in O}
                if len(vals) != 1:
                    ok = False
                row.append(vals.pop())
            FF.append(row)
        subgroup_results[key] = (len(G), FF, ok)
    print(f"        foldings by proper nontrivial subgroups (C2s give rank-5, C3 gives rank-4):")
    for key, (order, FF, ok) in sorted(subgroup_results.items(), key=lambda kv: kv[1][0]):
        cp = charpoly(coxeter_matrix(FF, tuple(range(len(FF)))))
        print(f"          |G|={order}, rank {len(FF)}, folded Coxeter charpoly {cp}")

    # ---- (c) Coxeter charpolys of the folded path, all 24 orderings ----
    F_SALEM = [1, -1, -3, -1, 1]
    G_CLAIM = [1, -1, -1, -1, 1]
    cps = {tuple(charpoly(coxeter_matrix(F, o))) for o in permutations(range(4))}
    print(f"\n[H5.2c] folded path: distinct Coxeter charpolys over 24 orderings: "
          f"{[list(c) for c in cps]}")
    c_ok = cps == {tuple(G_CLAIM)}
    print(f"        equals t^4-t^3-t^2-t+1 for all orderings: {c_ok}; equals f: {cps == {tuple(F_SALEM)}}")

    # ---- (d) Coxeter charpoly of D4^{++} itself, all 720 orderings ----
    cps6 = {tuple(charpoly(coxeter_matrix(A, o))) for o in permutations(range(6))}
    print(f"\n[H5.2d] D4^{{++}}: distinct Coxeter charpolys over 720 orderings: "
          f"{[list(c) for c in cps6]}")
    target6 = poly_mul(poly_mul([1, 1], [1, 1]), G_CLAIM)  # (t+1)^2 * g(t)
    print(f"        (t+1)^2 (t^4-t^3-t^2-t+1) = {target6}")
    d_ok = cps6 == {tuple(target6)}
    print(f"        matches for all orderings: {d_ok}")
    cp6 = list(next(iter(cps6)))
    q, r = poly_divmod(cp6, F_SALEM)
    f_divides = all(x == 0 for x in r)
    print(f"        f(t) divides the D4^{{++}} Coxeter charpoly: {f_divides} "
          f"(remainder {[str(x) for x in r]})")

    verdict = (is_s3 and is_path and unit_rest
               and sorted(end_bond) == [-3, -1]
               # the non-unit bond must be at the END of the path, i.e. the
               # folded diagram is NOT the middle-bond Salem diagram:
               and c_ok and not (cps == {tuple(F_SALEM)})
               and d_ok and not f_divides)
    print(f"\nTWIN VERDICT H5.2 refutation package: {'CONFIRMED' if verdict else 'CHECK OUTPUT'}")
    return 0 if verdict else 1


if __name__ == "__main__":
    sys.exit(main())
