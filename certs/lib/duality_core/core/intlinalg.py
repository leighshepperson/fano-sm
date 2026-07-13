#!/usr/bin/env python3
"""Exact integer linear algebra shared by the certificate suite.

Smith normal form with transforms, saturated integer kernels, torsion of
integer cokernels, a PROPER integer linear solver (SNF-based; replaces the
gauss_jordan_solve + set-free-parameters-to-zero pattern flagged as debt in
the legacy v9), exact ranks over F_p (dense and sparse), and p-adic minor
valuations.  Matrices are sympy integer Matrices unless stated otherwise.
"""
from __future__ import annotations

import sympy as sp


def snf_with_transforms(A):
    """Return (U, S, V) with U*A*V = S in Smith normal form; U,V unimodular.

    Terminating: each pivot round reduces by the smallest absolute nonzero
    entry, so the pivot magnitude strictly decreases until row+column clear.
    """
    S = sp.Matrix(A)
    m, n = S.shape
    U = sp.eye(m)
    V = sp.eye(n)

    def row_swap(i, j):
        S.row_swap(i, j); U.row_swap(i, j)

    def col_swap(i, j):
        S.col_swap(i, j); V.col_swap(i, j)

    def row_add(i, j, q):  # row_i += q*row_j
        for c in range(n):
            S[i, c] += q * S[j, c]
        for c in range(m):
            U[i, c] += q * U[j, c]

    def col_add(i, j, q):  # col_i += q*col_j
        for r in range(m):
            S[r, i] += q * S[r, j]
        for r in range(n):
            V[r, i] += q * V[r, j]

    t = 0
    while t < min(m, n):
        found = False
        for i in range(t, m):
            for j in range(t, n):
                if S[i, j] != 0:
                    found = True
                    break
            if found:
                break
        if not found:
            break
        while True:
            best = None
            for i in range(t, m):
                for j in range(t, n):
                    if S[i, j] != 0 and (best is None or
                                         abs(S[i, j]) < abs(S[best[0], best[1]])):
                        best = (i, j)
            bi, bj = best
            if bi != t:
                row_swap(t, bi)
            if bj != t:
                col_swap(t, bj)
            piv = S[t, t]
            for i in range(t + 1, m):
                if S[i, t] != 0:
                    row_add(i, t, -(S[i, t] // piv))
            for j in range(t + 1, n):
                if S[t, j] != 0:
                    col_add(j, t, -(S[t, j] // piv))
            if any(S[i, t] != 0 for i in range(t + 1, m)):
                continue
            if any(S[t, j] != 0 for j in range(t + 1, n)):
                continue
            bad = None
            for i in range(t + 1, m):
                for j in range(t + 1, n):
                    if S[i, j] % S[t, t] != 0:
                        bad = (i, j)
                        break
                if bad:
                    break
            if bad is None:
                break
            row_add(t, bad[0], 1)
        if S[t, t] < 0:
            for c in range(n):
                S[t, c] = -S[t, c]
            for c in range(m):
                U[t, c] = -U[t, c]
        t += 1
    return U, S, V


def saturated_kernel(C):
    """Z-basis (columns) of the saturated integer kernel {y in Z^n : C y = 0}."""
    C = sp.Matrix(C)
    _k, n = C.shape
    ns = C.nullspace()
    if not ns:
        return sp.zeros(n, 0)
    from sympy import igcd, ilcm
    cols = []
    for v in ns:
        dens = [sp.Rational(x).q for x in v]
        L = 1
        for d in dens:
            L = ilcm(L, d)
        w = [int(sp.Rational(x) * L) for x in v]
        g = 0
        for e in w:
            g = igcd(g, e)
        if g:
            w = [e // g for e in w]
        cols.append(sp.Matrix(w))
    N = sp.Matrix.hstack(*cols)
    d = N.rank()
    U, _S, _V = snf_with_transforms(N)
    return U.inv()[:, :d]


def smith_torsion(A):
    """List of torsion invariant factors (>1) of coker of integer matrix A."""
    from sympy.matrices.normalforms import smith_normal_form
    S = smith_normal_form(sp.Matrix(A), domain=sp.ZZ)
    facs = [abs(int(S[i, i])) for i in range(min(S.rows, S.cols)) if S[i, i] != 0]
    return [f for f in facs if f > 1]


def solve_integer(A, b):
    """Return an INTEGER solution x of A x = b, or None if none exists.

    SNF-based (complete): with U A V = S, A x = b has an integer solution iff
    y = U b satisfies s_i | y_i on pivot coordinates and y_i = 0 beyond the
    rank; then x = V y' is integral.  This replaces the legacy pattern
    "gauss_jordan_solve then set free parameters to zero", which is not a
    decision procedure for integral solvability.
    """
    A = sp.Matrix(A)
    b = sp.Matrix(b)
    U, S, V = snf_with_transforms(A)
    y = U * b
    m, n = S.shape
    r = 0
    while r < min(m, n) and S[r, r] != 0:
        r += 1
    for i in range(r, m):
        if y[i] != 0:
            return None
    yprime = sp.zeros(n, 1)
    for i in range(r):
        q, rem = divmod(int(y[i]), int(S[i, i]))
        if rem != 0:
            return None
        yprime[i] = q
    return V * yprime


# ---------------------------------------------------------------------------
# fast exact linear algebra on plain int lists
# ---------------------------------------------------------------------------

def to_int_rows(M):
    """sympy integer Matrix -> list of int rows."""
    return [[int(M[i, j]) for j in range(M.cols)] for i in range(M.rows)]


def int_matmul(A, B):
    """Plain-int matrix product for speed on large integer matrices."""
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) for col in Bt] for row in A]


def rank_mod(rows, p):
    """Exact rank over F_p of a dense integer matrix given as list of rows."""
    A = [[x % p for x in row] for row in rows]
    nrows = len(A)
    ncols = len(A[0]) if nrows else 0
    r = 0
    for c in range(ncols):
        piv = next((i for i in range(r, nrows) if A[i][c] % p != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(nrows):
            if i != r and A[i][c] % p != 0:
                f = A[i][c]
                A[i] = [(x - f * y) % p for x, y in zip(A[i], A[r])]
        r += 1
    return r


def sparse_rank_modp(cols, p):
    """Rank over F_p of a sparse integer matrix given as column dicts
    {row: value}.  Returns (rank, pivot_cols, pivot_rows)."""
    pivots = {}                # pivot row -> normalized column dict
    pivot_cols = []
    pivot_row_of_col = {}
    for j, cdict in enumerate(cols):
        col = {r: v % p for r, v in cdict.items() if v % p != 0}
        while col:
            r = min(col)
            if r not in pivots:
                break
            factor = col[r]
            for rr, vv in pivots[r].items():
                nv = (col.get(rr, 0) - factor * vv) % p
                if nv:
                    col[rr] = nv
                elif rr in col:
                    del col[rr]
            col.pop(r, None)
        if not col:
            continue
        pr = min(col)
        inv = pow(col[pr], p - 2, p)
        pivots[pr] = {rr: (v * inv) % p for rr, v in col.items()}
        pivot_cols.append(j)
        pivot_row_of_col[j] = pr
    pivot_rows = [pivot_row_of_col[j] for j in pivot_cols]
    return len(pivot_cols), pivot_cols, pivot_rows


def sparse_compose_is_zero(cols_next, cols_prev):
    """Check d_{n+1} d_n = 0 where both differentials are given as sparse
    column dicts: cols_prev[j] = column j of d_n as {row: val} (rows index the
    domain of d_{n+1}), cols_next[r] = column r of d_{n+1}."""
    for j in range(len(cols_prev)):
        acc = {}
        for r, v in cols_prev[j].items():
            for rr, vv in cols_next[r].items():
                acc[rr] = acc.get(rr, 0) + v * vv
        if any(x != 0 for x in acc.values()):
            return False
    return True


def dense_to_sparse_cols(rows, ncols):
    """List-of-int-rows matrix -> list of column dicts {row: val}."""
    cols = [dict() for _ in range(ncols)]
    for i, row in enumerate(rows):
        for j, v in enumerate(row):
            if v != 0:
                cols[j][i] = v
    return cols


def bareiss_det(rows):
    """Exact determinant of an integer square matrix (list of int rows),
    fraction-free Bareiss elimination."""
    A = [row[:] for row in rows]
    n = len(A)
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if piv is None:
                return 0
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        akk = A[k][k]
        for i in range(k + 1, n):
            Ai, Ak = A[i], A[k]
            aik = Ai[k]
            for j in range(k + 1, n):
                Ai[j] = (akk * Ai[j] - aik * Ak[j]) // prev
            Ai[k] = 0
        prev = akk
    return sign * A[n - 1][n - 1]


def sparse_invariant_factors(cols, nrows):
    """Exact nonzero Smith invariant factors of an integer matrix given as
    sparse column dicts {row: value}.

    Method: repeatedly pivot on entries of absolute value 1.  Clearing the
    pivot row by integer column operations and then the pivot column by
    integer row operations (which, once the row is cleared, touch nothing
    outside the pivot column) is a unimodular equivalence, so it preserves
    the Smith normal form; each unit pivot splits off an invariant factor 1.
    Pivots are chosen by the Markowitz rule (minimal fill-in).  When no
    +-1 entry remains, the small residual matrix is finished exactly with
    sympy's dense Smith normal form.  Returns the full multiset (list) of
    nonzero invariant factors, unit factors included.
    """
    col = {j: dict(c) for j, c in enumerate(cols) if c}
    row = {}
    for j, c in col.items():
        for i, v in c.items():
            row.setdefault(i, {})[j] = v

    def drop(i, j):
        del col[j][i]
        if not col[j]:
            del col[j]
        del row[i][j]
        if not row[i]:
            del row[i]

    def put(i, j, v):
        if v:
            col.setdefault(j, {})[i] = v
            row.setdefault(i, {})[j] = v
        else:
            if j in col and i in col[j]:
                drop(i, j)

    units = 0
    while True:
        best = None
        best_cost = None
        for i, r in row.items():
            for j, v in r.items():
                if v == 1 or v == -1:
                    cost = (len(r) - 1) * (len(col[j]) - 1)
                    if best_cost is None or cost < best_cost:
                        best, best_cost = (i, j), cost
                        if cost == 0:
                            break
            if best_cost == 0:
                break
        if best is None:
            break
        pi, pj = best
        v = col[pj][pi]
        # clear the pivot row by column operations: col_j' -= (w/v) col_pj
        for j2, w in list(row[pi].items()):
            if j2 == pj:
                continue
            f = w * v          # w / v since v = +-1
            for i2, u in list(col[pj].items()):
                put(i2, j2, col.get(j2, {}).get(i2, 0) - f * u)
        # pivot row now lives only in column pj; clearing the rest of column
        # pj by row operations touches nothing outside it: just delete
        for i2 in list(col[pj]):
            drop(i2, pj)
        if pi in row and pj in row[pi]:
            drop(pi, pj)
        units += 1

    if not col:
        return [1] * units
    rows_left = sorted({i for c in col.values() for i in c})
    cols_left = sorted(col)
    ri = {i: k for k, i in enumerate(rows_left)}
    R = sp.zeros(len(rows_left), len(cols_left))
    for k, j in enumerate(cols_left):
        for i, v in col[j].items():
            R[ri[i], k] = v
    from sympy.matrices.normalforms import smith_normal_form
    S = smith_normal_form(R, domain=sp.ZZ)
    resid = [abs(int(S[i, i])) for i in range(min(S.shape)) if S[i, i] != 0]
    return [1] * units + resid


def padic_det_valuation(rows, p, K=13):
    """p-adic valuation of det of an integer square matrix (list of int rows),
    via fraction-free elimination mod p^K with minimal-valuation pivoting.
    Returns v_p(det) if < K, else None (valuation >= K or det ~ 0 mod p^K)."""
    M = p ** K
    A = [[x % M for x in row] for row in rows]
    n = len(A)

    def val(x):
        if x == 0:
            return K
        v = 0
        while x % p == 0 and v < K:
            x //= p
            v += 1
        return v

    det_val = 0
    for k in range(n):
        best, bv = None, K
        for i in range(k, n):
            Ai = A[i]
            for j in range(k, n):
                v = val(Ai[j])
                if v < bv:
                    best, bv = (i, j), v
                    if v == 0:
                        break
            if bv == 0:
                break
        if best is None or bv >= K:
            return None
        pi, pj = best
        if pi != k:
            A[k], A[pi] = A[pi], A[k]
        if pj != k:
            for row in A:
                row[k], row[pj] = row[pj], row[k]
        piv = A[k][k]
        u = piv // (p ** bv)
        uinv = pow(u % M, -1, M)
        det_val += bv
        Ak = A[k]
        for i in range(k + 1, n):
            e = A[i][k]
            if e == 0:
                continue
            we = val(e)
            ue = e // (p ** we)
            f = (pow(p, we - bv, M) * (ue % M) * uinv) % M
            Ai = A[i]
            for j in range(k, n):
                Ai[j] = (Ai[j] - f * Ak[j]) % M
    return det_val
