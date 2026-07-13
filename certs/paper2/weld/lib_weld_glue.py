#!/usr/bin/env python3
"""the glue suite shared library — fresh exact-arithmetic code for the order-3 glue
action registration (certs/lib/data/status_board.md the glue suite).

Everything EXACT (sympy Rational / Integer; integer HNF kernels; integer
Smith normal form WITH unimodular transforms; complete short-vector
enumeration via rational LDL^T).  Fresh code: the T / Coxeter / S3
conventions are re-typed from their published definitions (the lambda3 unit NOTES.md
conventions: nodes 0 = hub, legs (1,2),(3,4),(5,6) as (mid,tip),
7 = pendant; s_i(a_j) = a_j - a_ij a_i; SYM_ORDER = [7,0,1,3,5,2,4,6]);
every fact of the lambda3 unit that the glue suite builds on is recomputed downstream.
"""
from __future__ import annotations

import itertools

import sympy as sp
from sympy import Matrix, Rational, Integer, eye, zeros

t = sp.symbols("t")
F_SALEM = sp.Poly(t**4 - t**3 - 3*t**2 - t + 1, t)
PHI3 = sp.Poly(t**2 + t + 1, t)

# ---------------------------------------------------------------- T, w, S3
T_EDGES = [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6), (0, 7)]
SYM_ORDER = [7, 0, 1, 3, 5, 2, 4, 6]
ROT = {0: 0, 1: 3, 2: 4, 3: 5, 4: 6, 5: 1, 6: 2, 7: 7}
FLIP = {0: 0, 1: 3, 2: 4, 3: 1, 4: 2, 5: 5, 6: 6, 7: 7}


def build_T():
    A = 2 * eye(8)
    for u, v in T_EDGES:
        A[u, v] = A[v, u] = -1
    return A


def reflection(A, i):
    n = A.shape[0]
    S = eye(n)
    for k in range(n):
        S[i, k] = S[i, k] - A[i, k]
    return S


def coxeter(A, order):
    M = eye(A.shape[0])
    for i in order:
        M = reflection(A, i) * M
    return M


def perm_matrix(p):
    n = len(p)
    P = zeros(n, n)
    for j in range(n):
        P[p[j], j] = 1
    return P


# ------------------------------------------------- integer linear algebra
def row_hnf_transform(A):
    """(H, U) with U*A = H, U unimodular, H in row HNF."""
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
    """Basis (columns) of the saturated integer kernel {x : N x = 0}."""
    H, U = row_hnf_transform(N.T)
    rows = [r for r in range(H.shape[0]) if all(x == 0 for x in H.row(r))]
    if not rows:
        return zeros(N.shape[1], 0)
    return Matrix([list(U.row(r)) for r in rows]).T


def col_hnf(B):
    H, _ = row_hnf_transform(B.T)
    rows = [r for r in range(H.shape[0]) if any(x != 0 for x in H.row(r))]
    return Matrix([list(H.row(r)) for r in rows]).T


def lattices_equal(B1, B2):
    return col_hnf(B1) == col_hnf(B2)


def smith_transforms(Ain):
    """(U, D, V) with U*A*V = D, U and V unimodular, D in Smith normal
    form (diagonal, nonneg, divisibility d1 | d2 | ...)."""
    M0 = Matrix(Ain)
    A = [[int(x) for x in M0.row(i)] for i in range(M0.shape[0])]
    m, n = len(A), len(A[0])
    U = [[int(i == j) for j in range(m)] for i in range(m)]
    V = [[int(i == j) for j in range(n)] for i in range(n)]

    def swap_rows(i, j):
        A[i], A[j] = A[j], A[i]
        U[i], U[j] = U[j], U[i]

    def swap_cols(i, j):
        for r in range(m):
            A[r][i], A[r][j] = A[r][j], A[r][i]
        for r in range(n):
            V[r][i], V[r][j] = V[r][j], V[r][i]

    def addrow(i, j, c):  # row_i += c*row_j
        A[i] = [a + c * b for a, b in zip(A[i], A[j])]
        U[i] = [a + c * b for a, b in zip(U[i], U[j])]

    def addcol(i, j, c):  # col_i += c*col_j
        for r in range(m):
            A[r][i] += c * A[r][j]
        for r in range(n):
            V[r][i] += c * V[r][j]

    t0 = 0
    while t0 < min(m, n):
        piv = None
        for i in range(t0, m):
            for j in range(t0, n):
                if A[i][j] != 0 and (piv is None or
                                     abs(A[i][j]) < abs(A[piv[0]][piv[1]])):
                    piv = (i, j)
        if piv is None:
            break
        swap_rows(t0, piv[0])
        swap_cols(t0, piv[1])
        while (any(A[i][t0] for i in range(t0 + 1, m)) or
               any(A[t0][j] for j in range(t0 + 1, n))):
            for i in range(t0 + 1, m):
                if A[i][t0]:
                    q = A[i][t0] // A[t0][t0]
                    addrow(i, t0, -q)
                    if A[i][t0]:
                        swap_rows(t0, i)
            for j in range(t0 + 1, n):
                if A[t0][j]:
                    q = A[t0][j] // A[t0][t0]
                    addcol(j, t0, -q)
                    if A[t0][j]:
                        swap_cols(t0, j)
        bad = None
        for i in range(t0 + 1, m):
            for j in range(t0 + 1, n):
                if A[i][j] % A[t0][t0] != 0:
                    bad = i
                    break
            if bad is not None:
                break
        if bad is not None:
            addrow(t0, bad, 1)
            continue
        if A[t0][t0] < 0:
            A[t0] = [-a for a in A[t0]]
            U[t0] = [-a for a in U[t0]]
        t0 += 1
    return Matrix(U), Matrix(A), Matrix(V)


def snf_diagonal(G):
    _, D, _ = smith_transforms(G)
    n = min(D.shape)
    return [int(D[i, i]) for i in range(n)]


def congruent_signature(G):
    n = G.shape[0]
    A = Matrix(G).applyfunc(Rational).as_mutable()
    pos = neg = zer = 0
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


# --------------------------------------------- short vectors (pos. def.)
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


def _int_range_for(center, radius2):
    if radius2 < 0:
        return []
    p, q = sp.fraction(Rational(radius2))
    s_num = sp.integer_nthroot(int(p) * int(q), 2)[0]
    lo = sp.floor(-center - Rational(s_num + 1, q))
    hi = sp.ceiling(-center + Rational(s_num + 1, q))
    return [x for x in range(int(lo), int(hi) + 1)
            if (x + center) ** 2 <= radius2]


def short_vectors(G, bound):
    """ALL nonzero x with x^T G x <= bound (exact, complete)."""
    n = G.shape[0]
    L, D = ldl(G)
    out = []

    def rec(i, rem, partial):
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


# --------------------------------------------------- discriminant groups
class Disc:
    """A_L = L^*/L for an integral nondegenerate Gram G.

    Elements are represented in 'u-coordinates': u in Z^n stands for the
    class of G^{-1} u in L^*/L; u ~ u' iff u - u' in G Z^n.  Canonical
    coordinates via Smith: U G V = D, class(u) = (U u) mod diag(D)."""

    def __init__(self, G):
        self.G = Matrix(G)
        self.n = self.G.shape[0]
        self.Ginv = self.G.inv()
        self.U, self.D, self.V = smith_transforms(self.G)
        assert (self.U * self.G * self.V - self.D).is_zero_matrix
        assert abs(self.U.det()) == 1 and abs(self.V.det()) == 1
        self.d = [int(self.D[i, i]) for i in range(self.n)]
        self.idx = [i for i in range(self.n) if self.d[i] > 1]
        self.Uinv = self.U.inv()

    def coords(self, u):
        v = self.U * Matrix(self.n, 1, [Integer(x) for x in u])
        return tuple(int(v[i]) % self.d[i] for i in self.idx)

    def lift(self, c):
        v = [0] * self.n
        for k, i in enumerate(self.idx):
            v[i] = int(c[k])
        return self.Uinv * Matrix(self.n, 1, v)

    def elements(self):
        ranges = [range(self.d[i]) for i in self.idx]
        return [self.lift(c) for c in itertools.product(*ranges)]

    def group_structure(self):
        return [self.d[i] for i in self.idx]

    def act_matrix(self, P):
        """Action of the isometry P (P^T G P = G) on u-coordinates."""
        M = (P.T).inv()
        assert all(Rational(x).q == 1 for x in M)
        return M

    def bilinear(self, u1, u2):
        val = (Matrix(u1).T * self.Ginv * Matrix(u2))[0, 0]
        return Rational(val) - sp.floor(Rational(val))

    def quad(self, u):
        val = (Matrix(u).T * self.Ginv * Matrix(u))[0, 0]
        r = Rational(val) % 2
        return r

    def is_zero(self, u):
        return all(c == 0 for c in self.coords(u))

    def subgroup(self, gens):
        """All coords-tuples of the subgroup generated by gens (u-vectors)."""
        seen = {self.coords([0] * self.n)}
        frontier = [self.lift(self.coords(g)) for g in gens]
        elems = {self.coords([0] * self.n): Matrix(self.n, 1, [0] * self.n)}
        changed = True
        while changed:
            changed = False
            cur = list(elems.values())
            for a in cur:
                for g in frontier:
                    s = a + g
                    c = self.coords(s)
                    if c not in elems:
                        elems[c] = self.lift(c)
                        changed = True
        return elems  # dict coords -> lift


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


# --------------------------------------------- weld package (recomputed)
def weld_package(order=None):
    """Rebuild (T, w, K_f, K_c, Grams, actions).  All facts recomputed."""
    T = build_T()
    w = coxeter(T, SYM_ORDER if order is None else order)
    f_w = w**4 - w**3 - 3*w**2 - w + eye(8)
    p3_w = w**2 + w + eye(8)
    Bf = integer_kernel(f_w)
    Bc = integer_kernel(p3_w * p3_w)
    Gf = Bf.T * T * Bf
    Gc = Bc.T * T * Bc
    Wf = (Bf.T * Bf).inv() * Bf.T * (w * Bf)
    Wc = (Bc.T * Bc).inv() * Bc.T * (w * Bc)
    return dict(T=T, w=w, Bf=Bf, Bc=Bc, Gf=Gf, Gc=Gc, Wf=Wf, Wc=Wc)
