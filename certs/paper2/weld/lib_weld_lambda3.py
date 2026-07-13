#!/usr/bin/env python3
"""the lambda3 unit shared library — fresh exact-arithmetic code for the
coxeter-kernel-glue-decomposition unit (cross-corpus slate entry the lambda3 unit).

Everything here is EXACT: sympy Rational / Integer, integer HNF/kernels,
congruent diagonalization over Q, complete short-vector enumeration via
rational LDL^T, and arithmetic in L = Q(lambda), lambda a root of the Salem
polynomial f(t) = t^4 - t^3 - 3t^2 - t + 1, with F0 = Q(sqrt21) the real
quadratic subfield (z = lambda + 1/lambda = (1+sqrt21)/2).

Fresh code: nothing is imported from the paper certs or from investigation 1/investigation 5
scripts.  The three attachment Cartans and the reflection convention
s_i(alpha_j) = alpha_j - a_ij alpha_i are re-implemented from their
published definitions (cert_7_1 / claim 5.3 conventions, re-typed, not imported).
"""
from __future__ import annotations

import itertools
from fractions import Fraction

import sympy as sp
from sympy import Matrix, Rational, Integer, eye, zeros
from sympy.matrices.normalforms import smith_normal_form

t = sp.symbols("t")
F_SALEM = sp.Poly(t**4 - t**3 - 3*t**2 - t + 1, t)
PHI3 = sp.Poly(t**2 + t + 1, t)

# --------------------------------------------------------------------------
# T = E6^(1) + pendant at hub  (nodes: 0 = hub, legs (1,2),(3,4),(5,6)
# as (mid, tip), 7 = pendant), simply laced, Gram = GCM (symmetric).
# --------------------------------------------------------------------------
T_EDGES = [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6), (0, 7)]


def build_T():
    A = 2 * eye(8)
    for u, v in T_EDGES:
        A[u, v] = A[v, u] = -1
    return A


def reflection(A, i):
    """s_i(alpha_j) = alpha_j - a_ij alpha_i; matrix rows convention:
    (s_i)_{jk} = delta_jk - delta_ji a_ik  (same convention as the paper)."""
    n = A.shape[0]
    S = eye(n)
    for k in range(n):
        S[i, k] = S[i, k] - A[i, k]
    return S


def coxeter(A, order):
    n = A.shape[0]
    M = eye(n)
    for i in order:
        M = reflection(A, i) * M
    return M


# S3-symmetric Coxeter ordering: pendant, hub, mids (commuting), tips
# (commuting) -> w commutes with the arm-permutation S3.
SYM_ORDER = [7, 0, 1, 3, 5, 2, 4, 6]

# S3 diagram automorphisms as node permutations (rot: legs 1->2->3->1,
# flip: swap legs 1,2), fixing hub 0 and pendant 7.
ROT = {0: 0, 1: 3, 2: 4, 3: 5, 4: 6, 5: 1, 6: 2, 7: 7}
FLIP = {0: 0, 1: 3, 2: 4, 3: 1, 4: 2, 5: 5, 6: 6, 7: 7}


def perm_matrix(p):
    n = len(p)
    P = zeros(n, n)
    for j in range(n):
        P[p[j], j] = 1
    return P


# --------------------------------------------------------------------------
# The three investigation 1 attachment Cartans (verbatim definition, re-typed):
# C_i = J * (affine-A2 + node with single bond to node i) * J, J=diag(1,-1,1,1)
# --------------------------------------------------------------------------
def attachment_cartans():
    J = sp.diag(1, -1, 1, 1)
    out = []
    for i in range(3):
        C = Matrix([[2, -1, -1, 0], [-1, 2, -1, 0],
                    [-1, -1, 2, 0], [0, 0, 0, 2]])
        C[i, 3] = -1
        C[3, i] = -1
        out.append(J * C * J)
    return out


def charged_returns():
    """72 ordered Coxeter returns of the three attachment Cartans;
    returns (list_of_36_distinct_matrices, incidence dict M-key -> set of
    cartan indices preserved BY CONSTRUCTION)."""
    carts = attachment_cartans()
    distinct = {}
    n_ordered = 0
    for ci, C in enumerate(carts):
        refs = [reflection(C, i) for i in range(4)]
        for order in itertools.permutations(range(4)):
            M = eye(4)
            for i in order:
                M = refs[i] * M
            n_ordered += 1
            key = tuple(int(x) for x in M)
            if key not in distinct:
                distinct[key] = (M, set())
            distinct[key][1].add(ci)
    return carts, distinct, n_ordered


# --------------------------------------------------------------------------
# Integer linear algebra: row HNF with unimodular transform, integer
# (automatically saturated) kernels, canonical column HNF, SNF diagonal.
# --------------------------------------------------------------------------
def row_hnf_transform(A):
    """Return (H, U) with U*A = H, U unimodular (integer row ops only),
    H in canonical row HNF (pivots positive, entries above pivots reduced)."""
    A = [[int(x) for x in row] for row in A.tolist()]
    m = len(A)
    n = len(A[0]) if m else 0
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    row = 0
    for col in range(n):
        while True:
            nz = [r for r in range(row, m) if A[r][col] != 0]
            if not nz:
                break
            r0 = min(nz, key=lambda r: abs(A[r][col]))
            if r0 != row:
                A[row], A[r0] = A[r0], A[row]
                U[row], U[r0] = U[r0], U[row]
            done = True
            for r in range(row + 1, m):
                if A[r][col] != 0:
                    q = A[r][col] // A[row][col]
                    A[r] = [a - q * b for a, b in zip(A[r], A[row])]
                    U[r] = [a - q * b for a, b in zip(U[r], U[row])]
                    if A[r][col] != 0:
                        done = False
            if done:
                break
        if row < m and A[row][col] != 0:
            if A[row][col] < 0:
                A[row] = [-a for a in A[row]]
                U[row] = [-a for a in U[row]]
            for r in range(row):
                q = A[r][col] // A[row][col]
                if q:
                    A[r] = [a - q * b for a, b in zip(A[r], A[row])]
                    U[r] = [a - q * b for a, b in zip(U[r], U[row])]
            row += 1
            if row == m:
                break
    return Matrix(A), Matrix(U)


def integer_kernel(N):
    """Basis (columns) of {x in Z^n : N x = 0}.  Kernels of integer
    matrices are automatically saturated (N(kx)=0 => Nx=0 over Q => x in
    ker if integral); the HNF-transform method returns the FULL integer
    kernel: rows of U opposite zero rows of H = U N^T."""
    H, U = row_hnf_transform(N.T)
    rows = [r for r in range(H.shape[0]) if all(x == 0 for x in H.row(r))]
    if not rows:
        return zeros(N.shape[1], 0)
    K = Matrix([list(U.row(r)) for r in rows]).T
    return K


def col_hnf(B):
    """Canonical HNF basis (columns) of the lattice spanned by columns of B
    (integer matrix); used for exact lattice equality tests."""
    H, _ = row_hnf_transform(B.T)
    rows = [r for r in range(H.shape[0]) if any(x != 0 for x in H.row(r))]
    return Matrix([list(H.row(r)) for r in rows]).T


def lattices_equal(B1, B2):
    return col_hnf(B1) == col_hnf(B2)


def snf_diagonal(G):
    S = smith_normal_form(Matrix(G), domain=sp.ZZ)
    n = min(S.shape)
    d = [abs(int(S[i, i])) for i in range(n)]
    return d


# --------------------------------------------------------------------------
# Exact signature by congruent diagonalization over Q (no eigenvalues).
# --------------------------------------------------------------------------
def congruent_signature(G):
    n = G.shape[0]
    A = Matrix(G).applyfunc(Rational)
    pos = neg = zer = 0
    A = A.as_mutable()
    for i in range(n):
        if A[i, i] == 0:
            piv = None
            for j in range(i + 1, n):
                if A[j, j] != 0:
                    piv = ("swap", j)
                    break
            if piv is None:
                for j in range(i + 1, n):
                    if A[i, j] != 0:
                        piv = ("add", j)
                        break
            if piv is None:
                zer += 1
                continue
            kind, j = piv
            if kind == "swap":
                A.row_swap(i, j)
                A.col_swap(i, j)
            else:
                for k in range(n):
                    A[i, k] += A[j, k]
                for k in range(n):
                    A[k, i] += A[k, j]
        d = A[i, i]
        if d > 0:
            pos += 1
        else:
            neg += 1
        for j in range(i + 1, n):
            if A[i, j] != 0:
                f = A[i, j] / d
                for k in range(n):
                    A[j, k] -= f * A[i, k]
                for k in range(n):
                    A[k, j] -= f * A[k, i]
    return (pos, neg, zer)


# --------------------------------------------------------------------------
# Complete short-vector enumeration (positive definite G, exact rational).
# --------------------------------------------------------------------------
def _floor_sqrt_rational(q):
    """floor(sqrt(q)) for a nonnegative Rational q."""
    q = Rational(q)
    if q < 0:
        raise ValueError("negative")
    p, r = q.p, q.q
    return sp.Integer(sp.integer_nthroot(p * r, 2)[0]) / r  # not used directly


def _int_range_for(center, radius2):
    """Integers x with (x + center)^2 <= radius2 (center, radius2 Rational)."""
    if radius2 < 0:
        return []
    # sqrt bound: x in [-center - s, -center + s], s = sqrt(radius2)
    p, q = sp.fraction(Rational(radius2))
    s_num = sp.integer_nthroot(int(p) * int(q), 2)[0]  # floor(sqrt(p*q))
    # floor(sqrt(radius2)) <= s_num/q <= sqrt(radius2): use loose bounds then
    # exact-filter.
    lo = sp.floor(-center - Rational(s_num + 1, q))
    hi = sp.ceiling(-center + Rational(s_num + 1, q))
    return [x for x in range(int(lo), int(hi) + 1)
            if (x + center) ** 2 <= radius2]


def ldl(G):
    n = G.shape[0]
    A = Matrix(G).applyfunc(Rational).as_mutable()
    L = eye(n).as_mutable()
    D = [Rational(0)] * n
    for i in range(n):
        D[i] = A[i, i] - sum(L[i, k] ** 2 * D[k] for k in range(i))
        if D[i] <= 0:
            raise ValueError("not positive definite")
        for j in range(i + 1, n):
            L[j, i] = (A[j, i] - sum(L[j, k] * L[i, k] * D[k]
                                     for k in range(i))) / D[i]
    return L, D


def short_vectors(G, bound):
    """ALL nonzero x in Z^n with x^T G x <= bound (exact, complete).
    Returns list of (norm, vector-tuple); includes both x and -x."""
    n = G.shape[0]
    L, D = ldl(G)
    out = []

    def rec(i, rem, partial):
        # Q(x) = sum_k D[k] * (x_k + sum_{j>k} L[j,k] x_j)^2
        if i < 0:
            v = tuple(partial[k] for k in range(n))
            if any(v):
                norm = sum(Rational(v[a] * G[a, b] * v[b])
                           for a in range(n) for b in range(n))
                out.append((norm, v))
            return
        center = sum(L[j, i] * partial[j] for j in range(i + 1, n))
        for x in _int_range_for(center, Rational(rem) / D[i]):
            partial[i] = x
            used = D[i] * (x + center) ** 2
            rec(i - 1, rem - used, partial)
        partial[i] = 0

    rec(n - 1, Rational(bound), [0] * n)
    return out


# --------------------------------------------------------------------------
# Arithmetic in L = Q(lambda), f(lambda) = 0;  F0 = Q(z), z = lam + 1/lam.
# Elements of L: sympy Poly coeff tuples (c0, c1, c2, c3) for
# c0 + c1*lam + c2*lam^2 + c3*lam^3, Rational coefficients.
# --------------------------------------------------------------------------
FCOEFFS = [1, -1, -3, -1, 1]  # t^4 - t^3 - 3t^2 - t + 1

ONE = (Rational(1), Rational(0), Rational(0), Rational(0))
LAM = (Rational(0), Rational(1), Rational(0), Rational(0))
# 1/lam = -lam^3 + lam^2 + 3 lam + 1  (divide f(lam)=0 by lam)
LAMINV = (Rational(1), Rational(3), Rational(1), Rational(-1))


def ladd(a, b):
    return tuple(x + y for x, y in zip(a, b))


def lsub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def lscale(c, a):
    c = Rational(c)
    return tuple(c * x for x in a)


def lmul(a, b):
    prod = [Rational(0)] * 7
    for i in range(4):
        if a[i] == 0:
            continue
        for j in range(4):
            if b[j] == 0:
                continue
            prod[i + j] += a[i] * b[j]
    # reduce degrees 6,5,4 by lam^4 = lam^3 + 3 lam^2 + lam - 1
    for d in (6, 5, 4):
        c = prod[d]
        if c != 0:
            prod[d] = Rational(0)
            prod[d - 1] += c            # lam^{d-1}
            prod[d - 2] += 3 * c        # 3 lam^{d-2}
            prod[d - 3] += c            # lam^{d-3}
            prod[d - 4] -= c            # -lam^{d-4}
    return tuple(prod[:4])


def lpow(a, k):
    if k < 0:
        return lpow(linv(a), -k)
    r = ONE
    b = a
    while k:
        if k & 1:
            r = lmul(r, b)
        b = lmul(b, b)
        k >>= 1
    return r


def linv(a):
    """Inverse in L via 4x4 linear solve."""
    cols = [lmul(a, (Rational(i == 0), Rational(i == 1),
                     Rational(i == 2), Rational(i == 3))) for i in range(4)]
    Mm = Matrix(4, 4, lambda r, c: cols[c][r])
    sol = Mm.solve(Matrix([1, 0, 0, 0]))
    return tuple(Rational(x) for x in sol)


Z_EL = ladd(LAM, LAMINV)  # z = (1, 4, 1, -1)


def involution(a):
    """The L/F0 involution lam -> 1/lam (Salem conjugation)."""
    r = lscale(a[0], ONE)
    p = ONE
    for i in range(1, 4):
        p = lmul(p, LAMINV)
        r = ladd(r, lscale(a[i], p))
    return r


_PS = None


def trace_L(a):
    """Tr_{L/Q} of an element (exact, via power sums of f)."""
    global _PS
    if _PS is None:
        # power sums s_k = sum lam_i^k: s0=4, s1=e1=1, and Newton recursion
        e1, e2, e3, e4 = 1, -3, 1, 1
        s = [Rational(4), Rational(e1)]
        s.append(e1 * s[1] - 2 * e2)                       # s2
        s.append(e1 * s[2] - e2 * s[1] + 3 * e3)           # s3
        _PS = s
    return sum(a[i] * _PS[i] for i in range(4))


# ---- F0 = Q(sqrt21) elements as (a, b) meaning a + b*sqrt21 --------------
def f0_from_L(x):
    """Convert an element of L KNOWN to lie in F0 = Q(z) to (a, b) with
    x = a + b*sqrt21.  z = (1+sqrt21)/2, and in the lam-basis
    p + q*z has vector (p+q, 4q, q, -q).  Raises if x not in F0."""
    q = x[2]
    p = x[0] - q
    if not (x[1] == 4 * q and x[3] == -q):
        raise ValueError(f"element not in F0: {x}")
    # p + q z = (p + q/2) + (q/2) sqrt21
    return (p + q / 2, q / 2)


def f0_mul(u, v):
    return (u[0] * v[0] + 21 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def f0_div(u, v):
    n = v[0] ** 2 - 21 * v[1] ** 2
    conj = (v[0], -v[1])
    w = f0_mul(u, conj)
    return (w[0] / n, w[1] / n)


def f0_norm(u):
    return u[0] ** 2 - 21 * u[1] ** 2


def f0_sign(u, embedding):
    """Exact sign of a + b*sqrt21 at embedding +1 (sqrt21>0) or -1."""
    a, b = Rational(u[0]), Rational(u[1]) * embedding
    if b == 0:
        return 0 if a == 0 else (1 if a > 0 else -1)
    if a == 0:
        return 1 if b > 0 else -1
    if a > 0 and b > 0:
        return 1
    if a < 0 and b < 0:
        return -1
    # opposite signs: compare a^2 vs 21 b^2
    if a > 0:  # b < 0
        return 1 if a ** 2 > 21 * b ** 2 else -1
    return 1 if a ** 2 < 21 * b ** 2 else -1


EPS_F0 = (Rational(5, 2), Rational(1, 2))       # (5+sqrt21)/2, fundamental
# gamma* = (13 - 5z)/21 = (13 - 5(1+sqrt21)/2)/21 = (21/2 - (5/2)sqrt21)/21
GAMMA_STAR = (Rational(1, 2), Rational(-5, 42))


def eps_power_of(u, kmax=40):
    """If u = +eps^k or -eps^k in F0, return (sign, k); else None."""
    for sign in (1, -1):
        v = (Rational(sign) * u[0], Rational(sign) * u[1])
        # multiply/divide by eps until 1
        w = v
        for k in range(0, kmax + 1):
            if w == (1, 0) or w == (Rational(1), Rational(0)):
                return (sign, k)
            w = f0_div(w, EPS_F0)
        w = f0_mul(v, EPS_F0)
        for k in range(1, kmax + 1):
            if w == (Rational(1), Rational(0)):
                return (sign, -k)
            w = f0_mul(w, EPS_F0)
    return None


# --------------------------------------------------------------------------
# The trace-form model of an equivariant lattice:
# (Z^r, G, W) with charpoly(W) = f, X = W + W^{-1}:
# find v with Z-basis (v, Xv, Wv, XWv) <-> beta = (1, z, lam, z*lam);
# solve B(b_i, b_j) = Tr(gamma * beta_i * bar(beta_j)) for gamma in F0.
# --------------------------------------------------------------------------
BETA = [ONE, Z_EL, LAM, lmul(Z_EL, LAM)]
BETA_MAT = Matrix(4, 4, lambda r, c: BETA[c][r])  # columns = beta in lam-basis


def good_v(G, W, box=2):
    Winv = W.inv()
    X = W + Winv
    rng = sorted(range(-box, box + 1), key=abs)
    for v0 in itertools.product(rng, repeat=4):
        if not any(v0):
            continue
        v = Matrix(4, 1, [Integer(x) for x in v0])
        B = Matrix.hstack(v, X * v, W * v, X * W * v)
        if abs(B.det()) == 1:
            return v, B
    raise RuntimeError("no good v found in box")


def gamma_of(G, W, v=None, Bbasis=None):
    """Return (gamma as F0 pair, v, Bbasis).  B(x,y) = x^T G y on the model;
    gamma solves Gram(b_i,b_j) = Tr_L(gamma beta_i bar beta_j), gamma in F0."""
    if v is None:
        v, Bbasis = good_v(G, W)
    Gb = Bbasis.T * G * Bbasis
    # unknown gamma = g0 + g1 * z  (z as element of L)
    rows = []
    rhs = []
    for i in range(4):
        for j in range(4):
            prod = lmul(BETA[i], involution(BETA[j]))
            c0 = trace_L(prod)                    # coeff of g0
            c1 = trace_L(lmul(Z_EL, prod))        # coeff of g1
            rows.append([c0, c1])
            rhs.append(Rational(Gb[i, j]))
    # solve the overdetermined system exactly: use two independent rows,
    # then verify all 16 equations
    sol = None
    for (i1, i2) in itertools.combinations(range(16), 2):
        M2 = Matrix([rows[i1], rows[i2]])
        if M2.det() != 0:
            sol = M2.solve(Matrix([rhs[i1], rhs[i2]]))
            break
    assert sol is not None
    # verify ALL 16 equations
    ok = all(rows[k][0] * sol[0] + rows[k][1] * sol[1] == rhs[k]
             for k in range(16))
    if not ok:
        raise ValueError("trace-form solve inconsistent (not a trace form)")
    g0, g1 = Rational(sol[0]), Rational(sol[1])
    # gamma = g0 + g1 z = (g0 + g1/2) + (g1/2) sqrt21
    gamma = (g0 + g1 / 2, g1 / 2)
    return gamma, v, Bbasis


def mult_matrix(u):
    """Matrix of multiplication by u in the lam-power basis of L."""
    cols = [lmul(u, (Rational(i == 0), Rational(i == 1),
                     Rational(i == 2), Rational(i == 3))) for i in range(4)]
    return Matrix(4, 4, lambda r, c: cols[c][r])


def equivariant_isometry(G_src, W_src, G_tgt, W_tgt, kmax=30):
    """Explicit F in GL_4(Z) with F W_src F^{-1} = W_tgt and
    B_tgt(Fx,Fy) = B_src(x,y), via the trace-form delta comparison with
    unit u = (1+lam)^k  (N_{L/F0}(1+lam) = eps).  Returns (F, k, gammas)
    or (None, reason, gammas)."""
    gam_s, v_s, B_s = gamma_of(G_src, W_src)
    gam_t, v_t, B_t = gamma_of(G_tgt, W_tgt)
    delta = f0_div(gam_s, gam_t)          # need N(u) = gamma_s / gamma_t
    sk = eps_power_of(delta, kmax)
    if sk is None:
        return None, "delta not +-eps^k within bound", (gam_s, gam_t)
    sign, k = sk
    if sign == -1:
        return None, "delta = -eps^k: no unit has negative z'-norm", \
            (gam_s, gam_t)
    u = lpow(ladd(ONE, LAM), k)
    MU = mult_matrix(u)
    F = B_t * BETA_MAT.inv() * MU * BETA_MAT * B_s.inv()
    # exact integrality + unimodularity checks are the caller's job
    return F, k, (gam_s, gam_t)


def is_integer_matrix(M):
    return all(Rational(x).q == 1 for x in M)


def sylvester_space(M1, M2):
    """Basis of {Z : Z M1 = M2 Z} (4x4 rational matrices), via 16x16
    nullspace: (I ⊗ M1^T - M2 ⊗ I) vec_r(Z) = 0 with row-major vec."""
    I4 = eye(4)
    Op = sp.kronecker_product(I4, M1.T) - sp.kronecker_product(M2, I4)
    ns = Op.nullspace()
    mats = [Matrix(4, 4, lambda r, c: vec[4 * r + c]) for vec in ns]
    return mats


# --------------------------------------------------------------------------
# Check-printing helpers
# --------------------------------------------------------------------------
class Checks:
    def __init__(self):
        self.results = []

    def check(self, name, ok):
        ok = bool(ok)
        self.results.append((name, ok))
        print(f"[{'PASS' if ok else 'FAIL'}] {name}")
        return ok

    def finish(self):
        npass = sum(1 for _, ok in self.results if ok)
        nfail = len(self.results) - npass
        print(f"-- {npass} passed, {nfail} failed --")
        if nfail == 0:
            print("ALL_CHECKS_PASSED")
            return 0
        print("CHECKS_FAILED")
        return 1
