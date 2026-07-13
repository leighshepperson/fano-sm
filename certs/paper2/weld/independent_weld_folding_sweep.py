#!/usr/bin/env python
"""ADVERSARIAL TWIN for claim 5.1 (investigation 5). Fresh code; no imports from h5_*.py or lib_weld_gcm.py.

Claim under test (claim 5.1):
  Exhaustive sweep of rank-4 path-shaped GCMs (off-diagonal entries on edges in
  {-1,-2,-3}) x all 24 Coxeter orderings yields EXACTLY 24 realisers of
      f(t) = t^4 - t^3 - 3t^2 - t + 1,
  all of which are relabellings of ONE abstract diagram: a middle-edge (-1,-3)
  bond flanked by unit bonds.  Further properties of that diagram:
    - symmetrizable, symmetrizer proportional to (3,3,1,1)
    - det(symmetrization D A) = -27 (with the integer symmetrizer (3,3,1,1))
    - det(A) = -3
    - signature of symmetrization: (3,1)
    - the two connected rank-3 subdiagrams containing the triple bond are the
      affine Cartan matrices G2^(1) and D4^(3) in Kac's convention.

Conventions used here (stated explicitly, derived from Kac, "Infinite dimensional
Lie algebras", 3rd ed.):
  - GCM A = (a_ij), a_ii = 2, a_ij <= 0 integers off-diagonal, a_ij = 0 iff a_ji = 0.
  - Simple reflection r_i acts on the root lattice (basis alpha_1..alpha_n) by
        r_i(alpha_j) = alpha_j - a_ij * alpha_i,
    i.e. as a matrix in the alpha-basis, R_i = I except row i:
        (R_i)_{i,j} = delta_{ij} - a_{ij}.
  - Coxeter element for an ordering sigma: C = R_{sigma(1)} R_{sigma(2)} ... R_{sigma(n)}.
  - Kac's affine matrices are identified by their MARKS: right null vector
    A . a = 0 with coprime positive integer entries.  Table Aff 1 gives
    G2^(1) marks (1,2,3); Table Aff 3 gives D4^(3) marks (1,2,1).
    Explicit Kac-convention matrices (node 0 = affine node first):
       G2^(1):  [[ 2,-1, 0],
                 [-1, 2,-1],
                 [ 0,-3, 2]]      (A.(1,2,3)^T = 0)
       D4^(3):  [[ 2,-1, 0],
                 [-1, 2,-3],
                 [ 0,-1, 2]]      (A.(1,2,1)^T = 0; transpose of G2^(1))
    Matching of subdiagrams is done UP TO SIMULTANEOUS PERMUTATION P A P^T,
    and cross-checked against the marks (multiset of null-vector entries),
    which are permutation-invariant.

Run:  .venv/bin/python independent_weld_folding_sweep.py
"""

from fractions import Fraction
from itertools import permutations, product
import sys

# ---------------------------------------------------------------- exact linear algebra

def mat_mul(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

def det_int(M):
    """Exact determinant of a small integer/Fraction matrix (cofactor expansion)."""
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
    """Coefficients [c_n, ..., c_1, c_0] of det(tI - M) = sum c_k t^k, highest first.
    Uses sums of principal minors: coefficient of t^{n-k} is (-1)^k e_k where
    e_k = sum of k x k principal minors of M.  Exact integer arithmetic."""
    from itertools import combinations
    n = len(M)
    coeffs = [1]
    for k in range(1, n + 1):
        ek = 0
        for S in combinations(range(n), k):
            sub = [[M[i][j] for j in S] for i in S]
            ek += det_int(sub)
        coeffs.append((-1) ** k * ek)
    return coeffs  # length n+1, [1, -e1, +e2, ...]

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

# ---------------------------------------------------------------- target polynomial

# f(t) = t^4 - t^3 - 3 t^2 - t + 1, highest first:
F_TARGET = [1, -1, -3, -1, 1]

# ---------------------------------------------------------------- the sweep

def all_path_gcms():
    """All rank-4 GCMs whose underlying graph is a path on labelled nodes {0,1,2,3}
    and whose off-diagonal entries on edges lie in {-1,-2,-3}.
    A labelled path = an ordering of the 4 nodes up to reversal: 4!/2 = 12 graphs;
    each of the 3 edges carries an ordered pair (a_ij, a_ji) in {-1,-2,-3}^2.
    Total 12 * 9^3 = 8748 matrices."""
    vals = (-1, -2, -3)
    seen_graphs = set()
    for perm in permutations(range(4)):
        edges = tuple(sorted(tuple(sorted((perm[k], perm[k + 1]))) for k in range(3)))
        if edges in seen_graphs:
            continue
        seen_graphs.add(edges)
        edge_list = [(perm[k], perm[k + 1]) for k in range(3)]
        for assignment in product(product(vals, vals), repeat=3):
            A = [[2 if r == c else 0 for c in range(4)] for r in range(4)]
            for (u, v), (auv, avu) in zip(edge_list, assignment):
                A[u][v] = auv
                A[v][u] = avu
            yield A

def canonical_form(A):
    """Canonical representative of A under simultaneous row/col permutation."""
    n = len(A)
    best = None
    for p in permutations(range(n)):
        B = tuple(tuple(A[p[i]][p[j]] for j in range(n)) for i in range(n))
        if best is None or B < best:
            best = B
    return best

def main():
    orderings = list(permutations(range(4)))
    assert len(orderings) == 24

    realisers = []            # GCMs for which ALL 24 orderings give f
    partial = []              # GCMs realising f for SOME but not all orderings (would break tree-conjugacy)
    n_swept = 0
    for A in all_path_gcms():
        n_swept += 1
        hits = 0
        for order in orderings:
            if charpoly(coxeter_matrix(A, order)) == F_TARGET:
                hits += 1
        if hits == 24:
            realisers.append([row[:] for row in A])
        elif hits > 0:
            partial.append(([row[:] for row in A], hits))

    print(f"swept {n_swept} path GCMs x 24 orderings = {n_swept * 24} charpolys")
    print(f"GCMs realising f for ALL 24 orderings : {len(realisers)}")
    print(f"GCMs realising f for SOME but not all : {len(partial)}")
    assert n_swept == 8748, f"sweep size {n_swept} != 8748"

    # --- claim: exactly 24 realisers, all relabellings of ONE abstract diagram
    ok_count = (len(realisers) == 24 and len(partial) == 0)
    print(f"\n[H5.1a] exactly 24 realisers (as labelled GCMs), none ordering-dependent: {ok_count}")

    canon = {canonical_form(A) for A in realisers}
    print(f"[H5.1b] number of abstract diagrams among realisers (canonical forms): {len(canon)}")
    A0 = [list(r) for r in sorted(canon)[0]]
    print("representative abstract diagram (canonical labelling):")
    for row in A0:
        print("   ", row)

    # Re-express in a path-ordered labelling for readability: find a labelling
    # where the path is 0-1-2-3.
    A_path = None
    for A in realisers:
        if A[0][1] != 0 and A[1][2] != 0 and A[2][3] != 0 and A[0][2] == 0 and A[0][3] == 0 and A[1][3] == 0:
            # want middle bond = (-1,-3) as stated (a_12 = -1, a_21 = -3 in 0-indexed: A[1][2], A[2][1])
            if {A[1][2], A[2][1]} == {-1, -3} and A[0][1] == A[1][0] == -1 and A[2][3] == A[3][2] == -1:
                A_path = A
                if A[1][2] == -1:
                    break
    print("\npath-ordered representative (nodes 0-1-2-3):")
    for row in A_path:
        print("   ", row)
    mid = (A_path[1][2], A_path[2][1])
    ends_unit = (A_path[0][1] == A_path[1][0] == -1 and A_path[2][3] == A_path[3][2] == -1)
    print(f"[H5.1c] middle bond = {mid} (claim: (-1,-3) up to direction), end bonds both unit: {ends_unit}")

    # --- symmetrizer
    A = A_path
    # solve d_i a_ij = d_j a_ji along the path, d as Fractions, then clear denominators
    d = [Fraction(1)] * 4
    for i, j in [(0, 1), (1, 2), (2, 3)]:
        d[j] = d[i] * Fraction(A[i][j], A[j][i])
    from math import gcd
    lcm_den = 1
    for x in d:
        lcm_den = lcm_den * x.denominator // gcd(lcm_den, x.denominator)
    dint = [int(x * lcm_den) for x in d]
    g = 0
    for x in dint:
        g = gcd(g, x)
    dint = [x // g for x in dint]
    DA = [[dint[i] * A[i][j] for j in range(4)] for i in range(4)]
    sym_ok = all(DA[i][j] == DA[j][i] for i in range(4) for j in range(4))
    print(f"\n[H5.1d] symmetrizable: {sym_ok}; primitive symmetrizer D = {dint} "
          f"(claim: proportional to (3,3,1,1) with the (-1,-3) node-pair in the middle)")
    print(f"[H5.1e] det(A) = {det_int(A)}   (claim -3)")
    print(f"[H5.1f] det(DA) = {det_int(DA)} (claim -27)")

    # signature of DA via characteristic polynomial root signs (exact: Descartes on
    # the exactly-computed charpoly, verified by Sturm through sympy)
    import sympy
    t = sympy.symbols('t')
    cp = sympy.Matrix(DA).charpoly(t).as_expr()
    roots_pos = sympy.polys.polytools.count_roots(sympy.Poly(cp, t), 0, sympy.oo)
    roots_neg = sympy.polys.polytools.count_roots(sympy.Poly(cp, t), -sympy.oo, 0)
    zero_root = sympy.Poly(cp, t).eval(0) == 0
    print(f"[H5.1g] signature of DA: ({roots_pos},{roots_neg}), zero eigenvalue: {zero_root} (claim (3,1), none)")

    # --- Coxeter charpoly of the diagram, printed once
    cpC = charpoly(coxeter_matrix(A, (0, 1, 2, 3)))
    print(f"[H5.1h] Coxeter charpoly (identity ordering) coeffs (t^4..t^0): {cpC}  target {F_TARGET}")

    # --- rank-3 connected subdiagrams containing the triple bond (nodes {1,2})
    # subdiagram on {0,1,2} and on {1,2,3}
    def sub(A, S):
        return [[A[i][j] for j in S] for i in S]

    KAC_G2_1 = [[2, -1, 0], [-1, 2, -1], [0, -3, 2]]   # marks (1,2,3)
    KAC_D4_3 = [[2, -1, 0], [-1, 2, -3], [0, -1, 2]]   # marks (1,2,1)

    def null_marks(M):
        """coprime positive integer right-null vector, or None"""
        m = sympy.Matrix(M)
        ns = m.nullspace()
        if len(ns) != 1:
            return None
        v = ns[0]
        denoms = [sympy.fraction(x)[1] for x in v]
        l = sympy.ilcm(*denoms) if len(denoms) > 1 else denoms[0]
        w = [sympy.Integer(x * l) for x in v]
        g = sympy.igcd(*w)
        w = [int(x / g) for x in w]
        if all(x < 0 for x in w):
            w = [-x for x in w]
        return w if all(x > 0 for x in w) else None

    def iso_class(M, target):
        return any(
            all(M[p[i]][p[j]] == target[i][j] for i in range(3) for j in range(3))
            for p in permutations(range(3))
        )

    for S, name in (((0, 1, 2), "{0,1,2}"), ((1, 2, 3), "{1,2,3}")):
        B = sub(A, S)
        marks = null_marks(B)
        is_g2 = iso_class(B, KAC_G2_1)
        is_d4 = iso_class(B, KAC_D4_3)
        ident = "G2^(1)" if is_g2 else ("D4^(3)" if is_d4 else "NEITHER")
        print(f"\n[H5.1i] subdiagram on nodes {name}:")
        for row in B:
            print("      ", row)
        print(f"        det = {det_int(B)} (affine iff 0); marks (right null vector) = {marks}")
        print(f"        matches Kac G2^(1) [[2,-1,0],[-1,2,-1],[0,-3,2]] up to relabelling: {is_g2}")
        print(f"        matches Kac D4^(3) [[2,-1,0],[-1,2,-3],[0,-1,2]] up to relabelling: {is_d4}")
        print(f"        => identified as {ident} in Kac's convention")

    # sanity: Kac reference matrices have the advertised marks
    print(f"\n[sanity] Kac G2^(1) marks = {null_marks(KAC_G2_1)} (expect [1,2,3]); "
          f"Kac D4^(3) marks = {null_marks(KAC_D4_3)} (expect [1,2,1])")

    # --- hyperbolicity check (defining property, used if the CCCMNP list is unreachable):
    # A is of hyperbolic type iff A is indecomposable symmetrizable of signature (n-1,1)
    # and every proper connected subdiagram is of finite or affine type.
    def sym_type(M):
        """'finite' / 'affine' / 'indefinite' for an indecomposable symmetrizable GCM."""
        k = len(M)
        # symmetrize
        dd = [Fraction(1)] * k
        # BFS over the (connected) diagram
        from collections import deque
        seen = {0}
        q = deque([0])
        while q:
            u = q.popleft()
            for v in range(k):
                if v not in seen and M[u][v] != 0:
                    dd[v] = dd[u] * Fraction(M[u][v], M[v][u])
                    seen.add(v)
                    q.append(v)
        S = sympy.Matrix([[dd[i] * M[i][j] for j in range(k)] for i in range(k)])
        p = S.charpoly()
        # strip zero eigenvalues so count_roots' closed-interval endpoint at 0
        # cannot inflate the positive count
        x = p.gen
        expr = p.as_expr()
        n_zero = 0
        while sympy.Poly(expr, x).eval(0) == 0:
            expr = sympy.cancel(expr / x)
            n_zero += 1
        ev_pos = sympy.polys.polytools.count_roots(sympy.Poly(expr, x), 0, sympy.oo)
        if n_zero == 0 and ev_pos == k:
            return "finite"
        if n_zero == 1 and ev_pos == k - 1:
            return "affine"
        return "indefinite"

    def connected(M, S):
        from collections import deque
        S = list(S)
        seen = {S[0]}
        q = deque([S[0]])
        while q:
            u = q.popleft()
            for v in S:
                if v not in seen and M[u][v] != 0:
                    seen.add(v)
                    q.append(v)
        return len(seen) == len(S)

    from itertools import combinations
    all_proper_ok = True
    for k in (2, 3):
        for S in combinations(range(4), k):
            if not connected(A, S):
                continue
            tclass = sym_type(sub(A, list(S)))
            print(f"[hyperbolic check] connected subdiagram {S}: {tclass}")
            if tclass == "indefinite":
                all_proper_ok = False
    print(f"[H5.1j] every proper connected subdiagram finite or affine "
          f"(=> A is of hyperbolic type, given signature (3,1)): {all_proper_ok}")

    # --- verdict
    verdict = (ok_count and len(canon) == 1 and mid in ((-1, -3), (-3, -1)) and ends_unit
               and sym_ok and sorted(dint) == [1, 1, 3, 3] and dint[0] == dint[1] == 3
               and det_int(A) == -3 and det_int(DA) == -27
               and (roots_pos, roots_neg) == (3, 1) and not zero_root
               and cpC == F_TARGET and all_proper_ok)
    print(f"\nTWIN VERDICT H5.1 core claims: {'CONFIRMED' if verdict else 'REFUTED / CHECK OUTPUT'}")
    return 0 if verdict else 1


if __name__ == "__main__":
    sys.exit(main())
