#!/usr/bin/env python3
"""the Clifford unit adversarial twin - shared exact-arithmetic core (FRESH code).

Everything here is built from first principles for the blind reproduction:
  * the quartic field L = Q[t]/(f), f = t^4 - t^3 - 3t^2 - t + 1, with the
    Galois involution sigma: lambda -> 1/lambda and exact traces;
  * a from-scratch integral Clifford algebra of a 4x4 even Gram matrix
    (normal-ordered subset basis, two quadratic-form conventions);
  * pure-python integer linear algebra: integer kernel via the HNF trick,
    Smith normal form with transforms.

No code, data or intermediate results of the primary investigator or of the
paper certs is imported; only sympy.
"""
from __future__ import annotations

from fractions import Fraction
import itertools

import sympy as sp

t = sp.symbols("t")
F_POLY = sp.Poly(t**4 - t**3 - 3 * t**2 - t + 1, t, domain=sp.QQ)


# ---------------------------------------------------------------------------
# The field L = Q(lambda) as Q[t]/(f); elements = sympy Poly reduced mod f
# ---------------------------------------------------------------------------

def Lred(p):
    """Reduce a sympy expression/Poly to the canonical rep mod f."""
    return sp.Poly(p, t, domain=sp.QQ).rem(F_POLY)


def Lmul(a, b):
    return (a * b).rem(F_POLY)


def Linv(a):
    """Inverse in L via the extended Euclidean algorithm."""
    s, _, g = sp.gcdex(a.as_expr(), F_POLY.as_expr(), t)
    g = sp.Poly(g, t, domain=sp.QQ)
    assert g.degree() == 0
    c = g.nth(0)
    return Lred(sp.Poly(s, t, domain=sp.QQ) * sp.Rational(1) / c)


LAM = Lred(t)
LAM_INV = Linv(LAM)


def sigma(a):
    """Galois involution of L/F0: lambda -> 1/lambda (f is reciprocal)."""
    a = Lred(a)
    out = sp.Poly(0, t, domain=sp.QQ)
    for k, c in enumerate(reversed(a.all_coeffs())):
        if c:
            out = out + c * LAM_INV**k
    return Lred(out)


def mul_matrix(a):
    """4x4 rational matrix of multiplication by a on basis (1,lam,lam^2,lam^3)."""
    a = Lred(a)
    cols = []
    for k in range(4):
        p = Lmul(a, LAM**k)
        cc = [sp.Rational(0)] * 4
        for deg, c in enumerate(reversed(p.all_coeffs())):
            cc[deg] = sp.Rational(c)
        cols.append(cc)
    return sp.Matrix(4, 4, lambda i, j: cols[j][i])


def trace_LQ(a):
    return sum(mul_matrix(a)[i, i] for i in range(4))


# ---------------------------------------------------------------------------
# Integral Clifford algebra of an even 4x4 Gram matrix
#
# Convention "half" (standard even-lattice Clifford, q(x) = x^T C x / 2):
#     e_i^2 = C_ii/2,  e_i e_j + e_j e_i = C_ij  (i != j)
# Convention "full" (q(x) = x^T C x):
#     e_i^2 = C_ii,    e_i e_j + e_j e_i = 2 C_ij
#
# Elements: dict {sorted tuple S: Fraction}; basis e_S normal-ordered.
# ---------------------------------------------------------------------------

class Cliff:
    def __init__(self, C, convention="half"):
        n = C.shape[0]
        self.n = n
        if convention == "half":
            self.sq = [Fraction(int(C[i, i]), 2) for i in range(n)]
            self.anti = [[Fraction(int(C[i, j])) for j in range(n)]
                         for i in range(n)]
        elif convention == "full":
            self.sq = [Fraction(int(C[i, i])) for i in range(n)]
            self.anti = [[Fraction(2 * int(C[i, j])) for j in range(n)]
                         for i in range(n)]
        else:
            raise ValueError(convention)
        self.basis = [tuple(s) for k in range(n + 1)
                      for s in itertools.combinations(range(n), k)]
        self.index = {S: i for i, S in enumerate(self.basis)}
        self.even_basis = [S for S in self.basis if len(S) % 2 == 0]

    # -- elements ----------------------------------------------------------
    @staticmethod
    def add(x, y):
        out = dict(x)
        for S, c in y.items():
            out[S] = out.get(S, Fraction(0)) + c
        return {S: c for S, c in out.items() if c}

    @staticmethod
    def scal(c, x):
        c = Fraction(c)
        return {S: c * v for S, v in x.items() if c * v}

    def mono_times_gen(self, S, k):
        """e_S * e_k as an element dict."""
        if not S:
            return {(k,): Fraction(1)}
        j = S[-1]
        Sp = S[:-1]
        if j < k:
            return {S + (k,): Fraction(1)}
        if j == k:
            return {Sp: self.sq[k]}
        # j > k:  e_j e_k = anti[j][k] - e_k e_j
        out = {Sp: self.anti[j][k]} if self.anti[j][k] else {}
        inner = self.mono_times_gen(Sp, k)
        for T, c in inner.items():
            # every element of T is < j, so appending j keeps normal order
            out[T + (j,)] = out.get(T + (j,), Fraction(0)) - c
        return {T: c for T, c in out.items() if c}

    def elem_times_gen(self, x, k):
        out = {}
        for S, c in x.items():
            for T, v in self.mono_times_gen(S, k).items():
                out[T] = out.get(T, Fraction(0)) + c * v
        return {T: c for T, c in out.items() if c}

    def mul(self, x, y):
        out = {}
        for T, cy in y.items():
            z = {S: cx * cy for S, cx in x.items()}
            for k in T:
                z = self.elem_times_gen(z, k)
            for S, c in z.items():
                out[S] = out.get(S, Fraction(0)) + c
        return {S: c for S, c in out.items() if c}

    def rev(self, x):
        """Reversal anti-automorphism: reverse each generator word."""
        out = {}
        for S, c in x.items():
            z = {(): c}
            for k in reversed(S):
                z = self.elem_times_gen(z, k)
            for T, v in z.items():
                out[T] = out.get(T, Fraction(0)) + v
        return {T: c for T, c in out.items() if c}

    def vec(self, v):
        """Degree-1 element from a length-n rational coordinate vector."""
        return {(i,): Fraction(sp.Rational(v[i]).p, sp.Rational(v[i]).q)
                for i in range(self.n) if v[i]}

    @staticmethod
    def commutator(A, x, y):
        return A.add(A.mul(x, y), A.scal(-1, A.mul(y, x)))


# ---------------------------------------------------------------------------
# Pure-python integer linear algebra
# ---------------------------------------------------------------------------

def _row_echelon_int(B, ncols_left):
    """In-place integer row echelon on the first ncols_left columns of B
    (list of lists of python ints).  Returns rows that end up with zero
    left part (their full rows)."""
    rows = [list(r) for r in B]
    m = len(rows)
    pivot_row = 0
    for col in range(ncols_left):
        # find rows with nonzero entry in col at or below pivot_row
        while True:
            nz = [r for r in range(pivot_row, m) if rows[r][col] != 0]
            if len(nz) <= 1:
                break
            # combine the two smallest-abs entries
            nz.sort(key=lambda r: abs(rows[r][col]))
            r0, r1 = nz[0], nz[1]
            qq = rows[r1][col] // rows[r0][col]
            rows[r1] = [a - qq * b for a, b in zip(rows[r1], rows[r0])]
        nz = [r for r in range(pivot_row, m) if rows[r][col] != 0]
        if nz:
            r0 = nz[0]
            rows[pivot_row], rows[r0] = rows[r0], rows[pivot_row]
            pivot_row += 1
    return rows[pivot_row:], rows[:pivot_row]


def int_kernel(A):
    """Basis of the (saturated) integer kernel {x in Z^n : A x = 0} of an
    integer matrix A (list of lists or sympy Matrix), as a list of vectors.

    HNF trick: run integer row echelon on [column_i(A) | e_i]; rows whose
    left block vanishes span the kernel lattice.
    """
    if isinstance(A, sp.MatrixBase):
        m, n = A.shape
        cols = [[int(A[i, j]) for i in range(m)] for j in range(n)]
    else:
        m = len(A)
        n = len(A[0]) if m else 0
        cols = [[int(A[i][j]) for i in range(m)] for j in range(n)]
    B = [cols[j] + [1 if k == j else 0 for k in range(n)] for j in range(n)]
    zero_rows, _ = _row_echelon_int(B, m)
    ker = [r[m:] for r in zero_rows]
    # normalize sign / content
    out = []
    for v in ker:
        g = 0
        for x in v:
            g = sp.igcd(g, x)
        assert g != 0
        out.append([x // g if g else x for x in v])
    return out


def snf_with_transforms(A):
    """Smith normal form with transforms: returns (U, S, V) sympy Matrices
    with U*A*V = S, U, V unimodular.  Textbook algorithm, exact ints."""
    A = sp.Matrix(A)
    m, n = A.shape
    S = [[int(A[i, j]) for j in range(n)] for i in range(m)]
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    V = [[1 if i == j else 0 for j in range(n)] for i in range(n)]

    def swap_rows(i, j):
        S[i], S[j] = S[j], S[i]
        U[i], U[j] = U[j], U[i]

    def swap_cols(i, j):
        for r in S:
            r[i], r[j] = r[j], r[i]
        for r in V:
            r[i], r[j] = r[j], r[i]

    def addmul_row(dst, src, c):
        S[dst] = [a + c * b for a, b in zip(S[dst], S[src])]
        U[dst] = [a + c * b for a, b in zip(U[dst], U[src])]

    def addmul_col(dst, src, c):
        for r in S:
            r[dst] += c * r[src]
        for r in V:
            r[dst] += c * r[src]

    k = 0
    while k < min(m, n):
        # find pivot
        piv = None
        best = None
        for i in range(k, m):
            for j in range(k, n):
                if S[i][j] != 0 and (best is None or abs(S[i][j]) < best):
                    best = abs(S[i][j])
                    piv = (i, j)
        if piv is None:
            break
        swap_rows(k, piv[0])
        swap_cols(k, piv[1])
        while True:
            done = True
            for i in range(k + 1, m):
                if S[i][k] % S[k][k] != 0:
                    addmul_row(i, k, -(S[i][k] // S[k][k]))
                    if S[i][k] != 0:
                        swap_rows(k, i)
                        done = False
                elif S[i][k] != 0:
                    addmul_row(i, k, -(S[i][k] // S[k][k]))
            for j in range(k + 1, n):
                if S[k][j] % S[k][k] != 0:
                    addmul_col(j, k, -(S[k][j] // S[k][k]))
                    if S[k][j] != 0:
                        swap_cols(k, j)
                        done = False
                elif S[k][j] != 0:
                    addmul_col(j, k, -(S[k][j] // S[k][k]))
            if done and all(S[i][k] == 0 for i in range(k + 1, m)) \
                    and all(S[k][j] == 0 for j in range(k + 1, n)):
                break
        # divisibility of trailing block
        d = S[k][k]
        bad = None
        for i in range(k + 1, m):
            for j in range(k + 1, n):
                if S[i][j] % d != 0:
                    bad = (i, j)
                    break
            if bad:
                break
        if bad:
            addmul_row(k, bad[0], 1)
            continue
        if d < 0:
            S[k] = [-x for x in S[k]]
            U[k] = [-x for x in U[k]]
        k += 1
    return sp.Matrix(U), sp.Matrix(S), sp.Matrix(V)


def check(checks, name, cond):
    checks[name] = bool(cond)
    print(f"  [{'PASS' if cond else 'FAIL'}] {name}")
