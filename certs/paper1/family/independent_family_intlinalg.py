"""ADVERSARIAL TWIN (investigation 3) -- exact linear algebra, written from scratch.

Fresh code for the investigation 3 adversarial confirmation run. Written against the
status board statements only; does NOT import or copy from lib_family.py / h3_*.py.

Contents:
  * exact integer Smith normal form with unimodular transforms (U A V = D)
  * saturated integer kernels, exact integer linear solves, matrix ops
  * abelian-group structure of cokernels Z^r / im(C)
  * exact rational rank and rational minimal polynomial (Fractions)
  * GF(2) matrices as tuples of row-bitmasks: multiply, inverse, apply,
    minimal polynomial, and F_{2^d} polynomial arithmetic for Singer models
"""

from fractions import Fraction
from math import gcd


# ----------------------------------------------------------------------
# integer matrices: list of rows (lists of ints)
# ----------------------------------------------------------------------

def int_identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def int_matmul(A, B):
    m, k = len(A), len(B)
    n = len(B[0]) if k else 0
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) for col in Bt] for row in A]


def int_matadd(A, B):
    return [[a + b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def int_matsub(A, B):
    return [[a - b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def int_matpow(A, e):
    n = len(A)
    R = int_identity(n)
    for _ in range(e):
        R = int_matmul(R, A)
    return R


def int_mat_eq(A, B):
    return all(ra == rb for ra, rb in zip(A, B))


def smith_normal_form(A):
    """Exact SNF: return (D, U, V) with U*A*V = D diagonal, U,V unimodular.

    Diagonal entries are nonnegative; nonzero entries occupy positions
    0..rank-1.  (Divisibility chain NOT enforced in-matrix; use
    invariant_factors() on the diagonal for group structure.)
    """
    m = len(A)
    n = len(A[0]) if m else 0
    D = [list(map(int, row)) for row in A]
    U = int_identity(m)
    V = int_identity(n)

    def swap_rows(i, j):
        D[i], D[j] = D[j], D[i]
        U[i], U[j] = U[j], U[i]

    def swap_cols(i, j):
        for r in D:
            r[i], r[j] = r[j], r[i]
        for r in V:
            r[i], r[j] = r[j], r[i]

    def addmul_row(i, j, c):  # row_i += c*row_j
        D[i] = [a + c * b for a, b in zip(D[i], D[j])]
        U[i] = [a + c * b for a, b in zip(U[i], U[j])]

    def addmul_col(i, j, c):  # col_i += c*col_j
        for r in D:
            r[i] += c * r[j]
        for r in V:
            r[i] += c * r[j]

    def negate_row(i):
        D[i] = [-a for a in D[i]]
        U[i] = [-a for a in U[i]]

    t = 0
    while t < m and t < n:
        # locate a nonzero entry of minimal |.| in the trailing submatrix
        piv, best = None, None
        for i in range(t, m):
            for j in range(t, n):
                v = abs(D[i][j])
                if v and (best is None or v < best):
                    best, piv = v, (i, j)
        if piv is None:
            break
        swap_rows(t, piv[0])
        swap_cols(t, piv[1])
        while True:
            if D[t][t] < 0:
                negate_row(t)
            p = D[t][t]
            for i in range(t + 1, m):
                if D[i][t]:
                    addmul_row(i, t, -(D[i][t] // p))
            for j in range(t + 1, n):
                if D[t][j]:
                    addmul_col(j, t, -(D[t][j] // p))
            col_bad = [i for i in range(t + 1, m) if D[i][t]]
            row_bad = [j for j in range(t + 1, n) if D[t][j]]
            if not col_bad and not row_bad:
                break
            # remainders are strictly smaller than |pivot|; bring one in
            if col_bad:
                swap_rows(t, col_bad[0])
            else:
                swap_cols(t, row_bad[0])
        t += 1
    if D[0] if m else False:
        pass
    return D, U, V


def snf_diagonal(D):
    r = min(len(D), len(D[0]) if D else 0)
    return [D[i][i] for i in range(r)]


def invariant_factors(diag):
    """Multiset of nonzero diagonal entries -> invariant-factor chain."""
    ds = [abs(x) for x in diag if x != 0]
    changed = True
    while changed:
        changed = False
        for i in range(len(ds)):
            for j in range(i + 1, len(ds)):
                if ds[j] % ds[i]:
                    g = gcd(ds[i], ds[j])
                    ds[i], ds[j] = g, ds[i] * ds[j] // g
                    changed = True
    return sorted(ds)


def integer_kernel(A):
    """Saturated basis (as columns) of {x in Z^n : A x = 0}.

    Returns an n x k list-of-rows matrix whose columns form a basis of a
    DIRECT SUMMAND of Z^n (guaranteed: columns of a unimodular V).
    """
    m = len(A)
    n = len(A[0]) if m else 0
    D, U, V = smith_normal_form(A)
    diag = snf_diagonal(D)
    rank = sum(1 for d in diag if d != 0)
    ker_idx = list(range(rank, n))
    B = [[V[i][j] for j in ker_idx] for i in range(n)]
    # verify
    if ker_idx:
        Z = int_matmul(A, B)
        assert all(all(z == 0 for z in row) for row in Z), "kernel check failed"
    return B


def solve_int(B, Y):
    """Solve B X = Y exactly over Z (B: m x n with independent columns,
    Y: m x c). Raises AssertionError if no integral solution. Returns X (n x c)."""
    m = len(B)
    n = len(B[0]) if m else 0
    c = len(Y[0]) if Y else 0
    D, U, V = smith_normal_form(B)
    diag = snf_diagonal(D)
    rank = sum(1 for d in diag if d != 0)
    UY = int_matmul(U, Y)
    Z = [[0] * c for _ in range(n)]
    for j in range(c):
        for i in range(m):
            if i < rank:
                q, r = divmod(UY[i][j], diag[i])
                assert r == 0, "solve_int: non-integral solution"
                Z[i][j] = q
            else:
                assert UY[i][j] == 0, "solve_int: inconsistent system"
    X = int_matmul(V, Z)
    assert int_mat_eq(int_matmul(B, X), Y), "solve_int: verification failed"
    return X


def cokernel_structure(C, r):
    """Structure of Z^r / (column span of C), C an r x c integer matrix.

    Returns (torsion, free_rank): torsion = invariant factors > 1."""
    if not C or not C[0]:
        return [], r
    D, U, V = smith_normal_form(C)
    diag = snf_diagonal(D)
    rank = sum(1 for d in diag if d != 0)
    tors = [d for d in invariant_factors(diag) if d > 1]
    return tors, r - rank


# ----------------------------------------------------------------------
# exact rational linear algebra
# ----------------------------------------------------------------------

def rational_rank(A):
    M = [[Fraction(x) for x in row] for row in A]
    m = len(M)
    n = len(M[0]) if m else 0
    rank, row = 0, 0
    for col in range(n):
        piv = next((r for r in range(row, m) if M[r][col] != 0), None)
        if piv is None:
            continue
        M[row], M[piv] = M[piv], M[row]
        inv = 1 / M[row][col]
        M[row] = [x * inv for x in M[row]]
        for r in range(m):
            if r != row and M[r][col] != 0:
                c = M[r][col]
                M[r] = [a - c * b for a, b in zip(M[r], M[row])]
        row += 1
        rank += 1
    return rank


def rational_minpoly(S):
    """Minimal polynomial over Q of an integer matrix S.

    Returns monic coefficient list [c_0, ..., c_{d-1}, 1] (Fractions)."""
    n = len(S)
    ech = []  # (pivot_index, vec, combo)
    cur = int_identity(n)
    k = 0
    while True:
        vec = [Fraction(cur[i][j]) for i in range(n) for j in range(n)]
        combo = [Fraction(0)] * (k + 1)
        combo[k] = Fraction(1)
        for piv, bvec, bcombo in ech:
            if vec[piv] != 0:
                c = vec[piv] / bvec[piv]
                vec = [a - c * b for a, b in zip(vec, bvec)]
                bc = bcombo + [Fraction(0)] * (len(combo) - len(bcombo))
                combo = [a - c * b for a, b in zip(combo, bc)]
        if all(a == 0 for a in vec):
            lead = combo[-1]
            return [c / lead for c in combo]
        piv = next(i for i, a in enumerate(vec) if a != 0)
        ech.append((piv, vec, combo))
        cur = int_matmul(cur, S)
        k += 1
        assert k <= n, "minpoly degree exceeded matrix size"


# ----------------------------------------------------------------------
# GF(2) matrices: tuple of rows, row = int bitmask over columns
# ----------------------------------------------------------------------

def g2_identity(n):
    return tuple(1 << i for i in range(n))


def g2_mul(X, Y):
    out = []
    for xr in X:
        r, b, j = 0, xr, 0
        while b:
            if b & 1:
                r ^= Y[j]
            b >>= 1
            j += 1
        out.append(r)
    return tuple(out)


def g2_pow(X, e):
    R = g2_identity(len(X))
    for _ in range(e):
        R = g2_mul(R, X)
    return R


def g2_inv(X):
    n = len(X)
    A = [X[i] | (1 << (n + i)) for i in range(n)]
    row = 0
    for col in range(n):
        piv = next((r for r in range(row, n) if (A[r] >> col) & 1), None)
        if piv is None:
            return None
        A[row], A[piv] = A[piv], A[row]
        for r in range(n):
            if r != row and (A[r] >> col) & 1:
                A[r] ^= A[row]
        row += 1
    return tuple(A[i] >> n for i in range(n))


def g2_apply(M, v):
    """M * v for a column vector v (bitmask). Bit i of result = <row_i, v>."""
    out = 0
    for i, row in enumerate(M):
        if (row & v).bit_count() & 1:
            out |= 1 << i
    return out


def g2_row_apply(f, M):
    """f * M for a row vector f (bitmask): XOR of rows of M indexed by f."""
    r, j = 0, 0
    while f:
        if f & 1:
            r ^= M[j]
        f >>= 1
        j += 1
    return r


def g2_minpoly(M):
    """Minimal polynomial of M over F_2, as an int bitmask (bit i = coeff of x^i)."""
    n = len(M)

    def flat(X):
        v = 0
        for i, row in enumerate(X):
            v |= row << (i * n)
        return v

    ech = {}  # pivot bit -> (vec, combo)
    cur = g2_identity(n)
    k = 0
    while True:
        v, c = flat(cur), 1 << k
        while v:
            p = v.bit_length() - 1
            if p in ech:
                bv, bc = ech[p]
                v ^= bv
                c ^= bc
            else:
                ech[p] = (v, c)
                v = 0
                c = None
        if c is not None:
            return c
        cur = g2_mul(cur, M)
        k += 1
        assert k <= n, "minpoly degree exceeded"


# ----------------------------------------------------------------------
# F_2[x] and F_{2^d} arithmetic (polynomials as int bitmasks)
# ----------------------------------------------------------------------

def p2_mulmod(a, b, f):
    """a*b mod f over F_2; f monic of degree d (bit d set)."""
    d = f.bit_length() - 1
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if (a >> d) & 1:
            a ^= f
    return r


def p2_powmod(a, e, f):
    r = 1
    while e:
        if e & 1:
            r = p2_mulmod(r, a, f)
        a = p2_mulmod(a, a, f)
        e >>= 1
    return r


def p2_irreducible(f):
    """Brute-force irreducibility of f over F_2 (trial division, deg <= d/2)."""
    d = f.bit_length() - 1
    for deg in range(1, d // 2 + 1):
        for g in range(1 << deg, 1 << (deg + 1)):
            # divide f by g over F_2, check remainder
            r = f
            while r.bit_length() >= g.bit_length():
                r ^= g << (r.bit_length() - g.bit_length())
            if r == 0:
                return False
    return True


def mult_order(a, f, bound):
    """Multiplicative order of a in F_2[x]/f (a != 0), searching up to bound."""
    r, k = a, 1
    while r != 1:
        r = p2_mulmod(r, a, f)
        k += 1
        assert k <= bound, "order exceeded bound"
    return k


# ----------------------------------------------------------------------
# self-tests
# ----------------------------------------------------------------------

def _selftest():
    import random
    rng = random.Random(20260711)
    # SNF on random matrices
    for _ in range(200):
        m = rng.randint(1, 6)
        n = rng.randint(1, 6)
        A = [[rng.randint(-9, 9) for _ in range(n)] for _ in range(m)]
        D, U, V = smith_normal_form(A)
        assert int_mat_eq(int_matmul(int_matmul(U, A), V), D)
        # unimodularity via SNF of U and V themselves (diag all 1)
        for W in (U, V):
            DW, _, _ = smith_normal_form(W)
            assert all(abs(d) == 1 for d in snf_diagonal(DW))
        # kernel
        K = integer_kernel(A)
        assert len(K[0]) == n - rational_rank(A) if K and K[0] else True
    # solve
    for _ in range(100):
        n = rng.randint(1, 5)
        c = rng.randint(1, 3)
        B = [[rng.randint(-5, 5) for _ in range(n)] for _ in range(n + 2)]
        if rational_rank(B) < n:
            continue
        X = [[rng.randint(-5, 5) for _ in range(c)] for _ in range(n)]
        Y = int_matmul(B, X)
        X2 = solve_int(B, Y)
        assert int_mat_eq(int_matmul(B, X2), Y)
    # GF(2)
    for _ in range(100):
        n = rng.randint(1, 6)
        M = tuple(rng.randint(0, (1 << n) - 1) for _ in range(n))
        Mi = g2_inv(M)
        if Mi is not None:
            assert g2_mul(M, Mi) == g2_identity(n)
    # minpoly sanity: companion matrix of x^3+x+1 over F_2
    C = (0b010, 0b100, 0b011)  # columns: e2, e3, e1+e2 -> rows built by hand below
    # build companion properly: A e1 = e2, A e2 = e3, A e3 = e1 + e2
    rows = [0, 0, 0]
    cols = [0b010, 0b100, 0b011]
    for j, col in enumerate(cols):
        for i in range(3):
            if (col >> i) & 1:
                rows[i] |= 1 << j
    A = tuple(rows)
    assert g2_minpoly(A) == 0b1011  # x^3 + x + 1
    # rational minpoly sanity
    S = [[0, -1], [1, -1]]  # order 3, minpoly x^2+x+1
    mp = rational_minpoly(S)
    assert mp == [Fraction(1), Fraction(1), Fraction(1)]
    print("independent_family_intlinalg selftest: OK")


if __name__ == "__main__":
    _selftest()
