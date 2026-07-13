#!/usr/bin/env python3
"""lib_family_pg62 -- fresh shared machinery for program registration the PG(6,2) suite
(PG(6,2) forward predictions).  PRIMARY investigator code.

Written fresh for this investigation (the registered predictions come from
the PROVEN the selector unit/the Schur unit/the colour unit family machinery; per the investigation discipline everything
built on is RECOMPUTED here, with cross-corpus code imported only as a
read-only cross-implementation check in step 1).

Exact arithmetic only: GF(2) matrices as tuples of row-bitmask ints,
integer linear algebra with Python ints / Fractions, SNF with unimodular
transforms self-tested against sympy's smith_normal_form at runtime in
every script that uses it.  Floats appear nowhere.

Conventions (identical to the PROVEN family machinery, re-derived):
* GF(2) matrix: tuple of n ints; row i is a bitmask, bit j = entry (i,j).
* PG(n-1,2): points = nonzero vectors 1..2^n-1, hyperplanes = nonzero
  covectors 1..2^n-1, incidence <=> parity(v & h) = 0.
* g acts on points by v -> g v, on covectors by h -> h o g^{-1}.
* boundary d(v,h) = [h] - [v]; M = ker d (the cycle lattice);
  M^Sigma = Singer-fixed part of M = the zero-sum lattice on the Singer
  edge-orbit basis (each Singer orbit-sum has boundary H - P: exact);
  A = Frobenius action on M^Sigma in the basis b_i = e_i - e_last.
"""
from fractions import Fraction

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form


# ===========================================================================
# GF(2) linear algebra (bitmask rows)
# ===========================================================================

def popparity(x):
    return bin(x).count("1") & 1


def mat_id(n):
    return tuple(1 << i for i in range(n))


def mat_cols(A):
    n = len(A)
    return [sum(((A[k] >> j) & 1) << k for k in range(n)) for j in range(n)]


def gf2_mul(A, B):
    n = len(A)
    Bc = mat_cols(B)
    return tuple(sum(popparity(A[i] & Bc[j]) << j for j in range(n))
                 for i in range(n))


def gf2_matvec(A, v):
    return sum(popparity(A[i] & v) << i for i in range(len(A)))


def gf2_inv(A):
    n = len(A)
    M = list(A)
    I = list(mat_id(n))
    for col in range(n):
        piv = None
        for r in range(col, n):
            if (M[r] >> col) & 1:
                piv = r
                break
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        I[col], I[piv] = I[piv], I[col]
        for r in range(n):
            if r != col and ((M[r] >> col) & 1):
                M[r] ^= M[col]
                I[r] ^= I[col]
    return tuple(I)


def gf2_pow(A, k):
    R = mat_id(len(A))
    B = A
    while k:
        if k & 1:
            R = gf2_mul(R, B)
        B = gf2_mul(B, B)
        k >>= 1
    return R


def order_of(A, cap=10 ** 6):
    I = mat_id(len(A))
    X = A
    for k in range(1, cap + 1):
        if X == I:
            return k
        X = gf2_mul(X, A)
    raise RuntimeError("order cap exceeded")


def gf2_rank(rows):
    """Rank over F_2 of a list of bitmask rows."""
    basis = []
    r = 0
    for row in rows:
        cur = row
        for b in basis:
            cur = min(cur, cur ^ b)
        if cur:
            basis.append(cur)
            basis.sort(reverse=True)
            r += 1
    return r


# ===========================================================================
# polynomials over F_2 as int bitmasks (bit i = coeff of x^i); field F_2^n
# ===========================================================================

def pdeg(p):
    return p.bit_length() - 1


def pmod(a, m):
    dm = pdeg(m)
    while a and pdeg(a) >= dm:
        a ^= m << (pdeg(a) - dm)
    return a


def pmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def poly_irreducible(p):
    """Trial division over F_2 (fine for deg <= 8)."""
    d = pdeg(p)
    if d <= 0:
        return False
    for q in range(2, 1 << (d // 2 + 1)):
        if pdeg(q) >= 1 and pdeg(q) < d and pmod(p, q) == 0:
            return False
    return True


def companion(p):
    """Companion matrix of monic p over F_2: multiplication by x on
    F_2[x]/(p) in the power basis 1, x, ..., x^{n-1}."""
    n = pdeg(p)
    cols = [pmod(1 << (j + 1), p) for j in range(n)]
    return tuple(sum(((cols[j] >> i) & 1) << j for j in range(n))
                 for i in range(n))


def frobenius_matrix(p):
    """Matrix of v -> v^2 on F_2[x]/(p) in the power basis."""
    n = pdeg(p)
    cols = [pmod(pmul(pmod(1 << j, p), pmod(1 << j, p)), p)
            for j in range(n)]
    return tuple(sum(((cols[j] >> i) & 1) << j for j in range(n))
                 for i in range(n))


def fmul(a, b, p):
    """Field multiplication in F_2[x]/(p)."""
    return pmod(pmul(a, b), p)


def ftrace(u, p):
    """Absolute trace of u in F_2[x]/(p) (must land in {0, 1})."""
    n = pdeg(p)
    t, s = 0, u
    for _ in range(n):
        t ^= s
        s = fmul(s, s, p)
    assert t in (0, 1), "trace not in the prime field"
    return t


def trace_matrix(p):
    """F_2 matrix T with T[i] bit j = Tr(x^{i+j}): T b = (Tr(b x^i))_i."""
    n = pdeg(p)
    tv = [ftrace(pmod(1 << k, p), p) for k in range(2 * n - 1)]
    return tuple(sum(tv[i + j] << j for j in range(n)) for i in range(n))


def charpoly_mod2(A):
    n = len(A)
    M = sp.Matrix(n, n, lambda i, j: (A[i] >> j) & 1)
    coeffs = M.charpoly().all_coeffs()
    mask = 0
    for k, c in enumerate(coeffs):
        if int(c) % 2:
            mask |= 1 << (n - k)
    return mask


# ===========================================================================
# PG(n-1,2) incidence graph and group actions
# ===========================================================================

def build_graph(n):
    points = list(range(1, 1 << n))
    hypers = list(range(1, 1 << n))
    edges = [(v, h) for v in points for h in hypers if not popparity(v & h)]
    return points, hypers, edges


def action_maps(g, n):
    """(point map, hyperplane map) for g acting on PG(n-1,2)."""
    gi = gf2_inv(g)
    gic = mat_cols(gi)
    pmap = {v: gf2_matvec(g, v) for v in range(1, 1 << n)}
    hmap = {h: sum(popparity(h & gic[j]) << j for j in range(n))
            for h in range(1, 1 << n)}
    return pmap, hmap


def edge_orbits_under(gens_maps, edges):
    """Orbits on edges of the group generated by the (pmap, hmap) pairs."""
    idx = {e: i for i, e in enumerate(edges)}
    seen = [False] * len(edges)
    orbits = []
    for i, e in enumerate(edges):
        if seen[i]:
            continue
        orb = [e]
        seen[i] = True
        stack = [e]
        while stack:
            (v, h) = stack.pop()
            for (pm, hm) in gens_maps:
                e2 = (pm[v], hm[h])
                assert e2 in idx, "action does not preserve incidence"
                j = idx[e2]
                if not seen[j]:
                    seen[j] = True
                    orb.append(e2)
                    stack.append(e2)
        orbits.append(orb)
    return orbits


def perm_cycle_type(perm):
    seen = set()
    cyc = []
    for i in range(len(perm)):
        if i in seen:
            continue
        c, j = 1, perm[i]
        seen.add(i)
        while j != i:
            c += 1
            seen.add(j)
            j = perm[j]
        cyc.append(c)
    return sorted(cyc)


def singer_package(n, p):
    """Fresh family package for PG(n-1,2) with Singer = companion(p).

    Returns (points, hypers, edges, S, Frb, orbits, perm, A):
    orbits = Singer edge-orbits; perm = Frobenius permutation of orbits;
    A = Frobenius action on M^Sigma in the basis b_i = e_i - e_last."""
    assert poly_irreducible(p) and pdeg(p) == n
    S = companion(p)
    Frb = frobenius_matrix(p)
    points, hypers, edges = build_graph(n)
    pmapS, hmapS = action_maps(S, n)
    orbits = edge_orbits_under([(pmapS, hmapS)], edges)
    pmapF, hmapF = action_maps(Frb, n)
    orb_of = {}
    for i, o in enumerate(orbits):
        for e in o:
            orb_of[e] = i
    perm = []
    for o in orbits:
        imgs = {orb_of[(pmapF[v], hmapF[h])] for (v, h) in o}
        assert len(imgs) == 1, "Frobenius does not permute Singer orbits"
        perm.append(imgs.pop())
    m = len(orbits)
    A = [[0] * (m - 1) for _ in range(m - 1)]
    for i in range(m - 1):
        if perm[i] != m - 1:
            A[perm[i]][i] += 1
        if perm[m - 1] != m - 1:
            A[perm[m - 1]][i] -= 1
    return points, hypers, edges, S, Frb, orbits, perm, A


def smallest_irreducibles(n, count):
    """The `count` smallest-bitmask monic irreducible degree-n polys."""
    out = []
    for mask in range((1 << n) | 1, 1 << (n + 1), 2):
        if poly_irreducible(mask):
            out.append(mask)
            if len(out) == count:
                break
    return out


# ===========================================================================
# exact integer linear algebra
# ===========================================================================

def int_id(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def int_mul(A, B):
    m, k = len(A), len(B)
    n = len(B[0]) if k else 0
    C = [[0] * n for _ in range(m)]
    for i in range(m):
        Ai, Ci = A[i], C[i]
        for t in range(k):
            a = Ai[t]
            if a:
                Bt = B[t]
                for j in range(n):
                    Ci[j] += a * Bt[j]
    return C


def int_sub(A, B):
    return [[a - b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def int_add(A, B):
    return [[a + b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def int_cols(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def int_matvec(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v)))
            for i in range(len(A))]


def is_zero_mat(A):
    return all(a == 0 for row in A for a in row)


def xgcd(a, b):
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        old_r, old_s, old_t = -old_r, -old_s, -old_t
    return old_r, old_s, old_t


def snf_with_transforms(A):
    """U A V = S diagonal with d_i | d_{i+1}; U, V unimodular.
    Fresh implementation; self-test with snf_selftest() at runtime."""
    m = len(A)
    n = len(A[0]) if m else 0
    S = [list(map(int, row)) for row in A]
    U = int_id(m)
    V = int_id(n)

    def row_combine(i, j, a, b, c, d):
        for M in (S, U):
            ri = [a * x + b * y for x, y in zip(M[i], M[j])]
            rj = [c * x + d * y for x, y in zip(M[i], M[j])]
            M[i], M[j] = ri, rj

    def col_combine(i, j, a, b, c, d):
        for M in (S, V):
            for row in M:
                x, y = row[i], row[j]
                row[i], row[j] = a * x + b * y, c * x + d * y

    t = 0
    while t < min(m, n):
        piv = None
        for i in range(t, m):
            for j in range(t, n):
                if S[i][j]:
                    piv = (i, j)
                    break
            if piv:
                break
        if piv is None:
            break
        i0, j0 = piv
        if i0 != t:
            row_combine(t, i0, 0, 1, 1, 0)
        if j0 != t:
            col_combine(t, j0, 0, 1, 1, 0)
        while True:
            done = True
            for i in range(t + 1, m):
                if S[i][t]:
                    if S[i][t] % S[t][t] == 0:
                        q = S[i][t] // S[t][t]
                        row_combine(i, t, 1, -q, 0, 1)
                    else:
                        g, x, y = xgcd(S[t][t], S[i][t])
                        a, b = S[t][t] // g, S[i][t] // g
                        row_combine(t, i, x, y, -b, a)
                        done = False
            for j in range(t + 1, n):
                if S[t][j]:
                    if S[t][j] % S[t][t] == 0:
                        q = S[t][j] // S[t][t]
                        col_combine(j, t, 1, -q, 0, 1)
                    else:
                        g, x, y = xgcd(S[t][t], S[t][j])
                        a, b = S[t][t] // g, S[t][j] // g
                        col_combine(t, j, x, y, -b, a)
                        done = False
            if done:
                break
        if S[t][t] < 0:
            S[t] = [-v for v in S[t]]
            U[t] = [-v for v in U[t]]
        t += 1
    for i in range(min(m, n)):
        if S[i][i] < 0:
            S[i] = [-v for v in S[i]]
            U[i] = [-v for v in U[i]]
    changed = True
    while changed:
        changed = False
        for i in range(min(m, n) - 1):
            a, b = S[i][i], S[i + 1][i + 1]
            if a and b and b % a != 0:
                col_combine(i, i + 1, 1, 1, 0, 1)
                g, x, y = xgcd(S[i][i], S[i + 1][i])
                aa, bb = S[i][i] // g, S[i + 1][i] // g
                row_combine(i, i + 1, x, y, -bb, aa)
                if S[i][i + 1]:
                    q = S[i][i + 1] // S[i][i]
                    col_combine(i + 1, i, 1, -q, 0, 1)
                if S[i + 1][i]:
                    q = S[i + 1][i] // S[i][i]
                    row_combine(i + 1, i, 1, -q, 0, 1)
                for k in (i, i + 1):
                    if S[k][k] < 0:
                        S[k] = [-v for v in S[k]]
                        U[k] = [-v for v in U[k]]
                changed = True
    return U, S, V


def diag_of(S):
    return [S[i][i] for i in range(min(len(S), len(S[0]) if S else 0))]


def snf_selftest(trials=25, seed=17):
    """U A V = S, S diagonal-divisible, diag matches sympy, dets +-1."""
    import random
    rng = random.Random(seed)
    for _ in range(trials):
        m = rng.randint(1, 6)
        n = rng.randint(1, 6)
        A = [[rng.randint(-6, 6) for _ in range(n)] for _ in range(m)]
        U, S, V = snf_with_transforms(A)
        if int_mul(int_mul(U, A), V) != S:
            return False
        d = diag_of(S)
        for i in range(len(d) - 1):
            if d[i] and d[i + 1] and d[i + 1] % d[i]:
                return False
            if d[i] == 0 and d[i + 1] != 0:
                return False
        Ss = smith_normal_form(sp.Matrix(A))
        ds = [abs(int(Ss[i, i])) for i in range(min(m, n))]
        if [abs(x) for x in d] != ds:
            return False
        if abs(sp.Matrix(U).det()) != 1 or abs(sp.Matrix(V).det()) != 1:
            return False
    return True


def saturated_kernel_cols(A):
    """Integer basis (columns) of ker(A) as a saturated sublattice of Z^n:
    the columns of V beyond the rank in U A V = S."""
    m = len(A)
    n = len(A[0]) if m else 0
    U, S, V = snf_with_transforms(A)
    assert int_mul(int_mul(U, A), V) == S
    r = sum(1 for i in range(min(m, n)) if S[i][i] != 0)
    return [[V[i][j] for i in range(n)] for j in range(r, n)]


def solve_exact_multi(Kcols, Bcols):
    """All x^(t) with sum_j x_j K_j = B_t simultaneously (Fractions).
    Asserts the K columns are independent and every B_t is in their span."""
    n = len(Kcols[0])
    k = len(Kcols)
    m = len(Bcols)
    A = [[Fraction(Kcols[j][i]) for j in range(k)]
         + [Fraction(Bcols[t][i]) for t in range(m)] for i in range(n)]
    row = 0
    piv_cols = []
    for col in range(k):
        piv = None
        for i in range(row, n):
            if A[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[row], A[piv] = A[piv], A[row]
        pv = A[row][col]
        A[row] = [a / pv for a in A[row]]
        for i in range(n):
            if i != row and A[i][col] != 0:
                f = A[i][col]
                A[i] = [a - f * b for a, b in zip(A[i], A[row])]
        piv_cols.append(col)
        row += 1
    assert len(piv_cols) == k, "dependent basis columns"
    for i in range(row, n):
        assert all(A[i][k + t] == 0 for t in range(m)), "RHS not in span"
    sols = []
    for t in range(m):
        x = [Fraction(0)] * k
        for r, c in enumerate(piv_cols):
            x[c] = A[r][k + t]
        sols.append(x)
    return sols


def in_image(Mat, vec):
    """Is vec in the integer column span of Mat?  Via U Mat V = S:
    vec in span iff (U vec) is coordinatewise divisible by diag(S)
    (and zero beyond the rank)."""
    m = len(Mat)
    n = len(Mat[0]) if m else 0
    U, S, V = snf_with_transforms(Mat)
    assert int_mul(int_mul(U, Mat), V) == S
    y = [sum(U[i][j] * vec[j] for j in range(m)) for i in range(m)]
    r = sum(1 for i in range(min(m, n)) if S[i][i] != 0)
    for i in range(m):
        if i < r:
            if y[i] % S[i][i] != 0:
                return False
        elif y[i] != 0:
            return False
    return True


def presentation_matrix(Kcols, imcols):
    """X = integral coordinates of the image generators in the kernel
    basis: columns of X = coords of imcols in Kcols."""
    sols = solve_exact_multi(Kcols, imcols)
    k = len(Kcols)
    X = [[0] * len(imcols) for _ in range(k)]
    for j, x in enumerate(sols):
        assert all(f.denominator == 1 for f in x), "image not integral"
        for i in range(k):
            X[i][j] = int(x[i])
    return X


def signature_from_X(X):
    """(free rank, torsion tuple) of Z^k / col-span(X)."""
    U, S, V = snf_with_transforms(X)
    assert int_mul(int_mul(U, X), V) == S
    facs = [S[i][i] for i in range(min(len(S), len(S[0]))) if S[i][i]]
    free = len(X) - len(facs)
    tors = tuple(f for f in facs if f > 1)
    return (free, tors)


# ===========================================================================
# periodic-resolution cohomology of a cyclic group C_m on L = Z^k
# ===========================================================================

def norm_matrix(A, m):
    k = len(A)
    N = int_id(k)
    P = int_id(k)
    for _ in range(m - 1):
        P = int_mul(A, P)
        N = int_add(N, P)
    return N


def periodic_presentation(A, m, deg):
    """(signature, Kcols, X) of H^deg(C_m; Z^k) via the 2-periodic complex
    ... ->(A-1) L ->(N) L ->(A-1) L -> ...
    deg odd:      ker N / im (A-1)
    deg even >=2: ker (A-1) / im N"""
    k = len(A)
    I = int_id(k)
    N = norm_matrix(A, m)
    AmI = int_sub(A, I)
    if deg % 2 == 1:
        K = saturated_kernel_cols(N)
        im = int_cols(AmI)
    else:
        K = saturated_kernel_cols(AmI)
        im = int_cols(N)
    if not K:
        assert all(all(v == 0 for v in c) for c in im)
        return (0, ()), K, []
    X = presentation_matrix(K, im)
    return signature_from_X(X), K, X


# ===========================================================================
# reporting
# ===========================================================================

def print_checks(title, checks):
    print("=== %s ===" % title)
    npass = sum(1 for v in checks.values() if v)
    for k, v in checks.items():
        print("  [%s] %s" % ("PASS" if v else "FAIL", k))
    ok = all(checks.values())
    print("checks: %d/%d" % (npass, len(checks)))
    print("ALL_CHECKS_PASSED = %s" % ok)
    return ok
