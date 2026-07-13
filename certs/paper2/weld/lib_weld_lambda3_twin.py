"""the lambda3 unit adversarial twin - pure-integer / exact-rational linear algebra.

Fresh code written for the adversarial twin. Everything here is exact:
python ints and fractions.Fraction only. sympy is used ONLY by the caller
scripts for independent cross-checks of this module (self-tests).

Conventions:
  * matrices are lists of rows; vectors in a lattice are COLUMN vectors,
    a basis of a rank-k sublattice of Z^n is an n x k matrix whose COLUMNS
    are the basis vectors (callers transpose when they need row form).
  * snf_with_transforms(A) returns (U, S, V) with U*A*V = S, U,V unimodular,
    S diagonal with nonnegative entries d1 | d2 | ... .
"""
from fractions import Fraction
from math import isqrt
import itertools


# ---------------------------------------------------------------- basics
def eye(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def zeros(m, n):
    return [[0] * n for _ in range(m)]


def mat_mul(A, B):
    m, k, n = len(A), len(B), len(B[0])
    assert len(A[0]) == k
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) for col in Bt] for row in A]


def mat_add(A, B):
    return [[a + b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def mat_sub(A, B):
    return [[a - b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def mat_scal(c, A):
    return [[c * a for a in row] for row in A]


def transpose(A):
    return [list(r) for r in zip(*A)]


def is_zero(A):
    return all(a == 0 for row in A for a in row)


def mat_eq(A, B):
    return len(A) == len(B) and all(ra == rb for ra, rb in zip(A, B))


def frac_mat(A):
    return [[Fraction(a) for a in row] for row in A]


def int_cast(A):
    out = []
    for row in A:
        r = []
        for a in row:
            fa = Fraction(a)
            if fa.denominator != 1:
                raise ValueError("non-integer entry %s" % a)
            r.append(int(fa))
        out.append(r)
    return out


def is_integral(A):
    try:
        int_cast(A)
        return True
    except ValueError:
        return False


# ------------------------------------------------- exact Gaussian inverse/det
def mat_det_frac(A):
    n = len(A)
    M = frac_mat(A)
    det = Fraction(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = -det
        det *= M[c][c]
        inv = Fraction(1) / M[c][c]
        M[c] = [x * inv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return det


def mat_inv_frac(A):
    n = len(A)
    M = [list(map(Fraction, row)) + [Fraction(1 if i == j else 0)
                                     for j in range(n)]
         for i, row in enumerate(A)]
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None:
            raise ValueError("singular")
        M[c], M[piv] = M[piv], M[c]
        inv = Fraction(1) / M[c][c]
        M[c] = [x * inv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]


def mat_inv_int(A):
    """inverse of a unimodular integer matrix, as ints."""
    return int_cast(mat_inv_frac(A))


# ------------------------------------------------------------------- SNF
def snf_with_transforms(A_in):
    """U*A*V = S; U, V unimodular; S diagonal, d_i >= 0, d1|d2|... .
    Verified internally by reassembly."""
    m, n = len(A_in), len(A_in[0])
    A = [list(map(int, row)) for row in A_in]
    U = eye(m)
    V = eye(n)

    def swap_rows(i, j):
        A[i], A[j] = A[j], A[i]
        U[i], U[j] = U[j], U[i]

    def swap_cols(i, j):
        for r in range(m):
            A[r][i], A[r][j] = A[r][j], A[r][i]
        for r in range(n):
            V[r][i], V[r][j] = V[r][j], V[r][i]

    def addmul_row(dst, src, q):
        A[dst] = [a + q * b for a, b in zip(A[dst], A[src])]
        U[dst] = [a + q * b for a, b in zip(U[dst], U[src])]

    def addmul_col(dst, src, q):
        for r in range(m):
            A[r][dst] += q * A[r][src]
        for r in range(n):
            V[r][dst] += q * V[r][src]

    def negate_row(i):
        A[i] = [-a for a in A[i]]
        U[i] = [-a for a in U[i]]

    def process(t0):
        t = t0
        while t < min(m, n):
            piv = None
            for i in range(t, m):
                for j in range(t, n):
                    if A[i][j] != 0 and (piv is None or
                                         abs(A[i][j]) < abs(A[piv[0]][piv[1]])):
                        piv = (i, j)
            if piv is None:
                break
            if piv[0] != t:
                swap_rows(t, piv[0])
            if piv[1] != t:
                swap_cols(t, piv[1])
            while True:
                dirty = False
                for i in range(t + 1, m):
                    if A[i][t] != 0:
                        q = A[i][t] // A[t][t]
                        if q:
                            addmul_row(i, t, -q)
                        if A[i][t] != 0:
                            swap_rows(i, t)
                            dirty = True
                if dirty:
                    continue
                for j in range(t + 1, n):
                    if A[t][j] != 0:
                        q = A[t][j] // A[t][t]
                        if q:
                            addmul_col(j, t, -q)
                        if A[t][j] != 0:
                            swap_cols(j, t)
                            dirty = True
                if dirty:
                    continue
                break
            if A[t][t] < 0:
                negate_row(t)
            t += 1
        return t

    r = process(0)
    # enforce divisibility chain
    guard = 0
    while True:
        guard += 1
        assert guard < 10000, "SNF divisibility loop failed to terminate"
        bad = None
        for k in range(r - 1):
            if A[k + 1][k + 1] % A[k][k] != 0:
                bad = k
                break
        if bad is None:
            break
        addmul_col(bad, bad + 1, 1)
        process(bad)

    # verify reassembly and unimodularity
    S = A
    assert mat_eq(mat_mul(mat_mul(U, A_in), V), S), "SNF reassembly failed"
    assert abs(mat_det_frac(U)) == 1 and abs(mat_det_frac(V)) == 1
    for i in range(min(m, n)):
        for j in range(min(m, n)):
            if i != j:
                assert S[i][j] == 0
    return U, S, V


def snf_diag(A):
    _, S, _ = snf_with_transforms(A)
    return [S[i][i] for i in range(min(len(S), len(S[0]))) if S[i][i] != 0]


def int_kernel_cols(A):
    """Saturated basis (columns of an n x k matrix) of {x in Z^n : A x = 0}."""
    U, S, V = snf_with_transforms(A)
    m, n = len(A), len(A[0])
    r = sum(1 for i in range(min(m, n)) if S[i][i] != 0)
    cols = [[V[i][j] for i in range(n)] for j in range(r, n)]
    if not cols:
        return [[] for _ in range(n)]
    return transpose(cols)  # n x (n-r)


def saturate_rows(A):
    """Basis (rows, r x n) of the saturation of the row span of A in Z^n."""
    U, S, V = snf_with_transforms(A)
    n = len(A[0])
    r = sum(1 for i in range(min(len(A), n)) if S[i][i] != 0)
    Vinv = mat_inv_int(V)
    return [Vinv[i] for i in range(r)]


# ------------------------------------------------------------------- HNF
def row_hnf(A_in):
    """Canonical row-style HNF (pivots positive, entries above a pivot
    reduced into [0, pivot)); zero rows dropped. Lattice-equality test:
    equal HNFs <=> equal row lattices."""
    A = [list(map(int, row)) for row in A_in if any(row)]
    if not A:
        return []
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        while True:
            rest = [i for i in range(r + 1, m) if A[i][c] != 0]
            if not rest:
                break
            for i in rest:
                q = A[i][c] // A[r][c]
                A[i] = [a - q * b for a, b in zip(A[i], A[r])]
                if A[i][c] != 0:
                    A[r], A[i] = A[i], A[r]
        if A[r][c] < 0:
            A[r] = [-a for a in A[r]]
        for i in range(r):
            q = A[i][c] // A[r][c]
            if q:
                A[i] = [a - q * b for a, b in zip(A[i], A[r])]
        r += 1
        if r == m:
            break
    return [row for row in A[:r]]


def same_row_lattice(A, B):
    return row_hnf(A) == row_hnf(B)


def same_col_lattice(A, B):
    return same_row_lattice(transpose(A), transpose(B))


# -------------------------------------------------------------- signature
def signature_sym(G):
    """Exact signature (n_pos, n_neg, n_zero) of a symmetric matrix,
    by rational congruence diagonalisation."""
    n = len(G)
    A = frac_mat(G)
    assert all(A[i][j] == A[j][i] for i in range(n) for j in range(n))
    pos = neg = zer = 0
    for t in range(n):
        if A[t][t] == 0:
            j = next((j for j in range(t + 1, n) if A[j][j] != 0), None)
            if j is not None:
                A[t], A[j] = A[j], A[t]
                for row in A:
                    row[t], row[j] = row[j], row[t]
            else:
                j = next((j for j in range(t + 1, n) if A[t][j] != 0), None)
                if j is None:
                    zer += 1
                    continue
                for k in range(n):
                    A[t][k] += A[j][k]
                for k in range(n):
                    A[k][t] += A[k][j]
        d = A[t][t]
        if d > 0:
            pos += 1
        else:
            neg += 1
        fs = {i: A[i][t] / d for i in range(t + 1, n) if A[i][t] != 0}
        for i, f in fs.items():
            A[i] = [x - f * y for x, y in zip(A[i], A[t])]
        for i, f in fs.items():
            for k in range(n):
                A[k][i] -= f * A[k][t]
    return pos, neg, zer


def is_pos_def(G):
    """Sylvester: all leading principal minors > 0 (exact)."""
    n = len(G)
    for k in range(1, n + 1):
        sub = [row[:k] for row in G[:k]]
        if mat_det_frac(sub) <= 0:
            return False
    return True


# ------------------------------------------------- short vector enumeration
def _floor_sqrt_frac(x):
    """floor(sqrt(x)) for a nonnegative Fraction x."""
    assert x >= 0
    return isqrt(x.numerator * x.denominator) // x.denominator


def short_vectors(G, bound):
    """COMPLETE list of (x, norm) with x in Z^n nonzero, 0 < x^T G x <= bound,
    G positive definite. Method: provable coordinate box from the dual form
    (Cauchy-Schwarz in the G-inner product: x_i^2 <= (G^{-1})_ii * (x^T G x)),
    then exact filtering. Both x and -x are listed."""
    n = len(G)
    assert is_pos_def(G)
    Ginv = mat_inv_frac(G)
    lim = [_floor_sqrt_frac(Ginv[i][i] * Fraction(bound)) for i in range(n)]
    out = []
    for x in itertools.product(*[range(-l, l + 1) for l in lim]):
        if all(v == 0 for v in x):
            continue
        norm = sum(x[i] * G[i][j] * x[j] for i in range(n) for j in range(n))
        if 0 < norm <= bound:
            out.append((x, norm))
    return out


# ------------------------------------------------------------- charpoly
def charpoly_int(A):
    """Faddeev-LeVerrier, exact ints. Returns [1, c1, ..., cn] with
    det(tI - A) = t^n + c1 t^{n-1} + ... + cn. Cayley-Hamilton residual
    checked."""
    n = len(A)
    M = eye(n)
    coeffs = [1]
    for k in range(1, n + 1):
        AM = mat_mul(A, M)
        tr = sum(AM[i][i] for i in range(n))
        assert tr % k == 0, "FL divisibility failed"
        c = -(tr // k)
        coeffs.append(c)
        M = [[AM[i][j] + (c if i == j else 0) for j in range(n)]
             for i in range(n)]
    assert is_zero(M), "Cayley-Hamilton residual nonzero"
    return coeffs


def poly_at_matrix(coeffs, A):
    """coeffs [a0, a1, ..., ad] means a0*t^d + ... + ad (same order as
    charpoly_int output); evaluate at matrix A."""
    n = len(A)
    R = zeros(n, n)
    for c in coeffs:
        R = mat_mul(R, A)
        for i in range(n):
            R[i][i] += c
    return R
