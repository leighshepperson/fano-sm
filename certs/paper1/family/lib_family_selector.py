#!/usr/bin/env python3
"""lib_family_selector -- FRESH shared machinery for pre-registered unit the selector unit
(family-anomaly-functor-4d-visibility).

Written from scratch for this unit (registration demands fresh code; the
investigation 3/investigation 4 scripts and the planner scratchpad were treated as de-risk only).
Everything is exact: GF(2) matrices as tuples of row-bitmask ints, integer
linear algebra with Python ints / Fractions, SNF with unimodular transforms
self-tested against sympy's smith_normal_form.

Conventions
-----------
* GF(2) matrix: tuple of n ints; row i bitmask, bit j = entry (i,j).
* Vector over GF(2): int bitmask, bit i = coordinate i.
* PG(n-1,2): points = nonzero vectors 1..2^n-1; hyperplanes = nonzero
  covectors 1..2^n-1; incidence <=> popparity(v & h) == 0.
* g acts on points by v -> g v, on covectors by h -> h o g^{-1}.
* Integer matrices: list of lists of Python ints.
"""
from fractions import Fraction
from itertools import product as iproduct

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

# ===========================================================================
# GF(2) linear algebra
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
    n = len(A)
    R = mat_id(n)
    B = A
    while k:
        if k & 1:
            R = gf2_mul(R, B)
        B = gf2_mul(B, B)
        k >>= 1
    return R


def order_of(A, cap=10 ** 7):
    n = len(A)
    I = mat_id(n)
    X = A
    for k in range(1, cap + 1):
        if X == I:
            return k
        X = gf2_mul(X, A)
    raise RuntimeError("order cap exceeded")


# ---------------------------------------------------------------------------
# polynomials over F_2 as int bitmasks (bit i = coeff of x^i)
# ---------------------------------------------------------------------------

def pdeg(p):
    return p.bit_length() - 1


def pmod(a, m):
    dm = pdeg(m)
    while pdeg(a) >= dm and a:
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
        if pdeg(q) >= 1 and pmod(p, q) == 0 and pdeg(q) < d:
            return False
    return True


def companion(p):
    """Companion matrix of monic p over F_2 (multiplication by x on
    F_2[x]/(p), basis 1, x, ..., x^{n-1})."""
    n = pdeg(p)
    cols = []
    for j in range(n):
        xj1 = pmod(1 << (j + 1), p)
        cols.append(xj1)
    rows = tuple(sum(((cols[j] >> i) & 1) << j for j in range(n))
                 for i in range(n))
    return rows


def frobenius_matrix(p):
    """Matrix of v -> v^2 on F_2[x]/(p) in the power basis."""
    n = pdeg(p)
    cols = [pmod(pmul(pmod(1 << j, p), pmod(1 << j, p)), p) for j in range(n)]
    rows = tuple(sum(((cols[j] >> i) & 1) << j for j in range(n))
                 for i in range(n))
    return rows


def charpoly_mod2(A):
    n = len(A)
    M = sp.Matrix(n, n, lambda i, j: (A[i] >> j) & 1)
    cp = M.charpoly()
    coeffs = cp.all_coeffs()  # highest degree first
    mask = 0
    for k, c in enumerate(coeffs):
        d = n - k
        if int(c) % 2:
            mask |= 1 << d
    return mask


def poly_str(p):
    terms = [("x^%d" % i if i > 1 else ("x" if i == 1 else "1"))
             for i in range(pdeg(p), -1, -1) if (p >> i) & 1]
    return " + ".join(terms)


# ===========================================================================
# PG(n-1,2) incidence graph and group actions
# ===========================================================================

def build_graph(n):
    points = list(range(1, 1 << n))
    hypers = list(range(1, 1 << n))
    edges = [(v, h) for v in points for h in hypers if not popparity(v & h)]
    return points, hypers, edges


def action_maps(g, n):
    """(point map, hyperplane map) for g in GL(n,2)."""
    gi = gf2_inv(g)
    gic = mat_cols(gi)
    pmap = {v: gf2_matvec(g, v) for v in range(1, 1 << n)}
    hmap = {h: sum(popparity(h & gic[j]) << j for j in range(n))
            for h in range(1, 1 << n)}
    return pmap, hmap


def edge_orbits_under(gens_maps, edges):
    """Orbits of the group generated by the given (pmap, hmap) pairs."""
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
                j = idx[e2]
                if not seen[j]:
                    seen[j] = True
                    orb.append(e2)
                    stack.append(e2)
        orbits.append(orb)
    return orbits


def perm_cycle_type(perm):
    npts = len(perm)
    seen = set()
    cyc = []
    for i in range(npts):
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


# ===========================================================================
# exact integer linear algebra (fresh; self-testable against sympy)
# ===========================================================================

def int_id(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def int_mul(A, B):
    m, k = len(A), len(B)
    n = len(B[0]) if k else 0
    C = [[0] * n for _ in range(m)]
    for i in range(m):
        Ai = A[i]
        Ci = C[i]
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
    """U A V = S diagonal with d_i | d_{i+1}, U, V unimodular.
    Fresh implementation; verify with snf_selftest()."""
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
        # find pivot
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
                        # row_i <- row_i - q row_t  (row t untouched)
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
                        # col_j <- col_j - q col_t  (col t untouched)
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
    # enforce negation robustly
    for i in range(min(m, n)):
        if S[i][i] < 0:
            S[i] = [-v for v in S[i]]
            U[i] = [-v for v in U[i]]
    # divisibility fix
    changed = True
    while changed:
        changed = False
        for i in range(min(m, n) - 1):
            a, b = S[i][i], S[i + 1][i + 1]
            if a and b and b % a != 0:
                col_combine(i, i + 1, 1, 1, 0, 1)  # C_i <- C_i + C_{i+1}
                # now S[i+1][i] = b, S[i][i] = a; clear the 2x2 corner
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


def snf_selftest(trials=25, seed=7):
    """Check U A V = S, S diagonal-divisible, and diag matches sympy."""
    import random
    rng = random.Random(seed)
    for _ in range(trials):
        m = rng.randint(1, 6)
        n = rng.randint(1, 6)
        A = [[rng.randint(-6, 6) for _ in range(n)] for _ in range(m)]
        U, S, V = snf_with_transforms(A)
        if int_mul(int_mul(U, A), V) != S:
            return False
        d = [x for x in diag_of(S)]
        for i in range(len(d) - 1):
            if d[i] and d[i + 1] and d[i + 1] % d[i]:
                return False
            if d[i] == 0 and d[i + 1] != 0:
                return False
        Ms = sp.Matrix(A)
        Ss = smith_normal_form(Ms)
        ds = [abs(int(Ss[i, i])) for i in range(min(m, n))]
        if [abs(x) for x in d] != ds:
            return False
        if abs(sp.Matrix(U).det()) != 1 or abs(sp.Matrix(V).det()) != 1:
            return False
    return True


def saturated_kernel_cols(A):
    """Integer basis (list of columns) of ker(A) as a saturated sublattice of
    Z^n: the columns of V past the rank in U A V = S."""
    m = len(A)
    n = len(A[0]) if m else 0
    U, S, V = snf_with_transforms(A)
    assert int_mul(int_mul(U, A), V) == S
    r = sum(1 for i in range(min(m, n)) if S[i][i] != 0)
    return [[V[i][j] for i in range(n)] for j in range(r, n)]


def solve_exact(Kcols, b):
    """x with sum_j x_j K_j = b (Fractions), or None."""
    n = len(b)
    k = len(Kcols)
    A = [[Fraction(Kcols[j][i]) for j in range(k)] + [Fraction(b[i])]
         for i in range(n)]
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
                A[i] = [a - f * b2 for a, b2 in zip(A[i], A[row])]
        piv_cols.append(col)
        row += 1
    for i in range(row, n):
        if A[i][k] != 0:
            return None
    if len(piv_cols) != k:
        raise RuntimeError("dependent columns in solve_exact")
    x = [Fraction(0)] * k
    for r, c in enumerate(piv_cols):
        x[c] = A[r][k]
    return x


def in_image(Mat, vec):
    """Is vec in the integer column span of Mat?  Via U Mat V = S:
    span(Mat) = span(U^{-1} S), so vec in span iff (U vec) is divisible
    coordinatewise by the diagonal of S (zero beyond the rank)."""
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


class Quotient:
    """H = (saturated lattice spanned by Kcols in Z^n) / (span of imcols)."""

    def __init__(self, Kcols, imcols):
        self.K = Kcols
        self.n = len(Kcols[0]) if Kcols else 0
        k = len(Kcols)
        if k == 0:
            # zero lattice: every image generator must be zero
            assert all(all(v == 0 for v in c) for c in imcols), \
                "image not inside (zero) kernel lattice"
            self.U = []
            self.facs = []
            self.free_rank = 0
            self.torsion = []
            return
        X = []
        for c in imcols:
            x = solve_exact(Kcols, c)
            assert x is not None, "image not inside kernel lattice"
            assert all(f.denominator == 1 for f in x), "image not integral"
            X.append([int(f) for f in x])
        if X:
            Xmat = [[X[j][i] for j in range(len(X))] for i in range(k)]
        else:
            Xmat = [[0] for _ in range(k)]
        U, S, V = snf_with_transforms(Xmat)
        assert int_mul(int_mul(U, Xmat), V) == S
        facs = [S[i][i] for i in range(min(len(S), len(S[0]))) if S[i][i]]
        self.U = U
        self.facs = facs
        self.free_rank = k - len(facs)
        self.torsion = [f for f in facs if f > 1]

    def signature(self):
        return (self.free_rank, tuple(self.torsion))

    def torsion_generator(self, factor):
        idx = next(i for i, f in enumerate(self.facs) if f == factor)
        k = len(self.U)
        e = [Fraction(int(i == idx)) for i in range(k)]
        Ucols = [[self.U[i][t] for i in range(k)] for t in range(k)]
        coords = solve_exact(Ucols, e)
        coords = [int(f) for f in coords]
        vec = [0] * self.n
        for j, c in enumerate(coords):
            if c:
                for i in range(self.n):
                    vec[i] += c * self.K[j][i]
        return vec, idx

    def class_coord(self, w, idx):
        x = solve_exact(self.K, w)
        if x is None or any(f.denominator != 1 for f in x):
            return None
        y = [int(f) for f in x]
        z = sum(self.U[idx][t] * y[t] for t in range(len(y)))
        return z % self.facs[idx]


# ===========================================================================
# periodic-resolution cohomology of a cyclic group
# ===========================================================================

def norm_matrix(A, m):
    k = len(A)
    N = int_id(k)
    P = int_id(k)
    for _ in range(m - 1):
        P = int_mul(A, P)
        N = int_add(N, P)
    return N


def periodic_H(A, m, deg):
    """H^deg(C_m; L) for A = action of a generator on L = Z^k, via the
    2-periodic complex ... ->(A-1) L ->(N) L ->(A-1) L -> ...
    deg odd  : ker N / im (A-1)
    deg even>=2: ker (A-1) / im N"""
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
    # restrict image generators to those inside the kernel lattice: they all
    # must be (complex property: im(d) subset ker(d')), asserted in Quotient
    return Quotient(K, im)


# ===========================================================================
# bar complex over Z/m, trivial rank-1 coefficients (for x cup beta(x))
# ===========================================================================

def bar_D_trivial(m, k):
    dom = list(iproduct(range(m), repeat=k))
    cod = list(iproduct(range(m), repeat=k + 1))
    di = {t: i for i, t in enumerate(dom)}
    D = [[0] * len(dom) for _ in range(len(cod))]
    for r, tup in enumerate(cod):
        D[r][di[tup[1:]]] += 1
        for t in range(1, k + 1):
            merged = tup[:t - 1] + ((tup[t - 1] + tup[t]) % m,) + tup[t + 1:]
            D[r][di[merged]] += (-1) ** t
        D[r][di[tup[:k]]] += (-1) ** (k + 1)
    return D


def rank_mod(rows, p):
    M = [[x % p for x in row] for row in rows]
    m = len(M)
    n = len(M[0]) if m else 0
    r = 0
    for col in range(n):
        piv = None
        for i in range(r, m):
            if M[i][col] % p:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][col], -1, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(m):
            if i != r and M[i][col]:
                f = M[i][col]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        r += 1
        if r == m:
            break
    return r


def cocycle_class_ratio(D_out_rows, D_in_rows, w1, w2, p):
    """Assuming w1, w2 are p-cocycles (D_out w = 0 mod p) and w2 nonzero in
    cohomology: return c in F_p with [w1] = c [w2], or None."""
    base = rank_mod(D_in_rows, p)
    aug2 = [row + [w2[i]] for i, row in enumerate(D_in_rows)]
    assert rank_mod(aug2, p) == base + 1, "w2 is a coboundary"
    for c in range(p):
        diff = [(w1[i] - c * w2[i]) % p for i in range(len(w1))]
        aug = [row + [diff[i]] for i, row in enumerate(D_in_rows)]
        if rank_mod(aug, p) == base:
            return c
    return None


# ===========================================================================
# family package: Singer + Frobenius + orbits for PG(n-1,2)
# ===========================================================================

FAMILY_POLY = {3: 0b1011,        # x^3 + x + 1
               4: 0b10011,       # x^4 + x + 1
               5: 0b100101}      # x^5 + x^2 + 1


def family_package(n):
    """(points, hypers, edges, S, Frb, orbits, perm, A) for PG(n-1,2).
    S = Singer generator (companion of the primitive polynomial), Frb the
    Frobenius matrix, orbits = Singer edge-orbits, perm = Frobenius action
    on the orbits, A = Frobenius action on M^Sigma = sum-zero lattice in the
    orbit basis b_i = e_i - e_{last}."""
    p = FAMILY_POLY[n]
    assert poly_irreducible(p)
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
    for i, o in enumerate(orbits):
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


def print_checks(title, checks):
    print("=== %s ===" % title)
    for k, v in checks.items():
        print("  [%s] %s" % ("PASS" if v else "FAIL", k))
    ok = all(checks.values())
    print("ALL_CHECKS_PASSED = %s" % ok)
    return ok
