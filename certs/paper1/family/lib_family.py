#!/usr/bin/env python3
"""Shared GF(2) linear-algebra machinery for investigation 3 (PG(n-1,2) family).

Built from scratch for arbitrary rank n (the paper's core/ is rank-3
specific in its group builders; we import ONLY its generic exact integer
linear algebra, read-only).

Conventions
-----------
* A vector in F_2^n is an int v with bit j = coordinate j.
* A matrix is a tuple of n ints, M[i] = row i as a bitmask (bit j = M_ij).
* A functional (hyperplane) is an int f; f(v) = parity(popcount(f & v));
  the hyperplane is ker f.  g sends f to f' with f'(v) = f(g^{-1} v),
  i.e. f' = (g^{-1})^T f.
* Polynomials over F_2 are ints with bit k = coefficient of x^k.
"""
from __future__ import annotations

import sys
import os

CERTS = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     "..", "..", "lib", "spectral_core")
if CERTS not in sys.path:
    sys.path.insert(0, CERTS)

import sympy as sp
from core.intlinalg import (snf_with_transforms, smith_torsion,
                            saturated_kernel, solve_integer)  # noqa: F401


# ---------------------------------------------------------------------------
# GF(2) matrices as tuples of row bitmasks
# ---------------------------------------------------------------------------

def gf2_identity(n):
    return tuple(1 << i for i in range(n))


def popparity(x):
    return bin(x).count("1") & 1


def gf2_matvec(M, v):
    out = 0
    for i, row in enumerate(M):
        if popparity(row & v):
            out |= 1 << i
    return out


def gf2_mul(A, B):
    n = len(A)
    C = []
    for i in range(n):
        r = 0
        a = A[i]
        j = 0
        while a:
            if a & 1:
                r ^= B[j]
            a >>= 1
            j += 1
        C.append(r)
    return tuple(C)


def gf2_transpose(M):
    n = len(M)
    return tuple(sum(((M[i] >> j) & 1) << i for i in range(n))
                 for j in range(n))


def gf2_inv(M):
    """Inverse via Gauss-Jordan on [M | I]; None if singular."""
    n = len(M)
    rows = [(M[i], 1 << i) for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if (rows[r][0] >> col) & 1:
                piv = r
                break
        if piv is None:
            return None
        rows[col], rows[piv] = rows[piv], rows[col]
        for r in range(n):
            if r != col and ((rows[r][0] >> col) & 1):
                rows[r] = (rows[r][0] ^ rows[col][0],
                           rows[r][1] ^ rows[col][1])
    return tuple(rows[i][1] for i in range(n))


def gf2_pow(M, k):
    n = len(M)
    R = gf2_identity(n)
    B = M
    while k:
        if k & 1:
            R = gf2_mul(R, B)
        B = gf2_mul(B, B)
        k >>= 1
    return R


def order_of(M, cap=10 ** 6):
    n = len(M)
    I = gf2_identity(n)
    P = M
    k = 1
    while P != I:
        P = gf2_mul(P, M)
        k += 1
        if k > cap:
            raise RuntimeError("order cap exceeded")
    return k


def charpoly_mod2(M):
    """Characteristic polynomial of the bit-matrix M, over F_2, as a bitmask."""
    n = len(M)
    A = sp.Matrix(n, n, lambda i, j: (M[i] >> j) & 1)
    x = sp.Symbol("x")
    cp = A.charpoly(x).as_expr()
    p = sp.Poly(cp, x)
    mask = 0
    for k, c in enumerate(reversed(p.all_coeffs())):
        if int(c) % 2:
            mask |= 1 << k
    return mask


# ---------------------------------------------------------------------------
# Polynomials over F_2 (int bitmasks)
# ---------------------------------------------------------------------------

def poly_deg(p):
    return p.bit_length() - 1


def poly_mulmod(a, b, mod):
    r = 0
    d = poly_deg(mod)
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if poly_deg(a) >= d:
            a ^= mod
    # reduce r fully
    while poly_deg(r) >= d:
        r ^= mod << (poly_deg(r) - d)
    return r


def poly_divmod(a, b):
    q = 0
    db = poly_deg(b)
    while poly_deg(a) >= db and a:
        s = poly_deg(a) - db
        q ^= 1 << s
        a ^= b << s
    return q, a


def poly_irreducible(p):
    """Trial division by all polys of degree 1..deg(p)//2."""
    d = poly_deg(p)
    if d < 1:
        return False
    for e in range(1, d // 2 + 1):
        for q in range(1 << e, 1 << (e + 1)):
            if poly_divmod(p, q)[1] == 0:
                return False
    return True


def poly_str(p):
    terms = [("x^%d" % k if k > 1 else ("x" if k == 1 else "1"))
             for k in range(p.bit_length()) if (p >> k) & 1]
    return " + ".join(reversed(terms)) if terms else "0"


# ---------------------------------------------------------------------------
# Field / Singer constructions
# ---------------------------------------------------------------------------

def companion(p):
    """Multiplication-by-x on F_2[x]/(p), basis 1,x,...,x^{d-1}.

    Column j = coords of x*x^j.  Row-bitmask convention: bit j of row i is
    the coefficient of x^i in x^{j+1} mod p.
    """
    d = poly_deg(p)
    cols = []
    for j in range(d):
        cols.append(poly_mulmod(1 << j, 2, p))  # x * x^j mod p
    rows = []
    for i in range(d):
        rows.append(sum(((cols[j] >> i) & 1) << j for j in range(d)))
    return tuple(rows)


def frobenius_matrix(p):
    """The F_2-linear map v -> v^2 on F_2[x]/(p): column j = x^{2j} mod p."""
    d = poly_deg(p)
    cols = [poly_mulmod(1 << j, 1 << j, p) for j in range(d)]
    rows = []
    for i in range(d):
        rows.append(sum(((cols[j] >> i) & 1) << j for j in range(d)))
    return tuple(rows)


def block_diag(blocks, n):
    """Block diagonal bit-matrix from a list of (matrix, size)."""
    rows = []
    off = 0
    for M, sz in blocks:
        for i in range(sz):
            rows.append(M[i] << off)
        off += sz
    assert off == n
    return tuple(rows)


# ---------------------------------------------------------------------------
# Group closure / subgroup utilities
# ---------------------------------------------------------------------------

def closure(gens):
    n = len(gens[0])
    I = gf2_identity(n)
    seen = {I}
    frontier = [I]
    while frontier:
        new = []
        for g in frontier:
            for h in gens:
                x = gf2_mul(g, h)
                if x not in seen:
                    seen.add(x)
                    new.append(x)
        frontier = new
    return seen


def conj(g, h):
    return gf2_mul(gf2_mul(g, h), gf2_inv(g))


def commutator(a, b):
    return gf2_mul(gf2_mul(a, b), gf2_mul(gf2_inv(a), gf2_inv(b)))


def derived_subgroup(group_gens, full_order=None):
    """Commutator subgroup = normal closure of commutators of generators."""
    gens = list(group_gens)
    dgens = [commutator(a, b) for a in gens for b in gens]
    dgens = [g for g in dgens if g != gf2_identity(len(g))]
    if not dgens:
        return {gf2_identity(len(gens[0]))}
    while True:
        D = closure(dgens)
        extra = []
        for g in gens:
            gi = gf2_inv(g)
            for d in dgens:
                c = gf2_mul(gf2_mul(g, d), gi)
                if c not in D:
                    extra.append(c)
        if not extra:
            return D
        dgens.extend(extra)
        if full_order is not None and len(D) == full_order:
            return D


# ---------------------------------------------------------------------------
# GF(p) rank of an integer matrix given as list of rows
# ---------------------------------------------------------------------------

def rank_gfp(rows, ncols, p):
    rows = [[x % p for x in r] for r in rows]
    rank = 0
    col = 0
    r = 0
    while r < len(rows) and col < ncols:
        piv = None
        for i in range(r, len(rows)):
            if rows[i][col] % p:
                piv = i
                break
        if piv is None:
            col += 1
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][col], p - 2, p)
        rows[r] = [(x * inv) % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col]:
                c = rows[i][col]
                rows[i] = [(a - c * b) % p for a, b in zip(rows[i], rows[r])]
        r += 1
        rank += 1
        col += 1
    return rank


# ---------------------------------------------------------------------------
# GF(2) nullspace (for centralizer algebras)
# ---------------------------------------------------------------------------

def gf2_nullspace(eq_rows, nvars):
    """Nullspace basis of a GF(2) system; equations are bitmasks over nvars."""
    rows = [r for r in eq_rows if r]
    pivots = {}
    reduced = []
    for r in rows:
        for pcol, prow in pivots.items():
            if (r >> pcol) & 1:
                r ^= prow
        if r:
            pc = r.bit_length() - 1
            # eliminate this pivot from existing rows
            for c in list(pivots):
                if (pivots[c] >> pc) & 1:
                    pivots[c] ^= r
            pivots[pc] = r
    pivot_cols = set(pivots)
    free_cols = [c for c in range(nvars) if c not in pivot_cols]
    basis = []
    for fc in free_cols:
        v = 1 << fc
        for pc, prow in pivots.items():
            if (prow >> fc) & 1:
                v |= 1 << pc
        basis.append(v)
    return basis


def centralizer_algebra_basis(S):
    """Basis of {X in M_n(F_2) : SX = XS}; X encoded as n^2-bit ints
    (variable index n*i + j for entry X_ij)."""
    n = len(S)
    eqs = []
    for i in range(n):
        for j in range(n):
            mask = 0
            # (SX)_ij = sum_k S_ik X_kj ; (XS)_ij = sum_k X_ik S_kj
            for k in range(n):
                if (S[i] >> k) & 1:
                    mask ^= 1 << (n * k + j)
                if (S[k] >> j) & 1:
                    mask ^= 1 << (n * i + k)
            eqs.append(mask)
    sols = gf2_nullspace(eqs, n * n)
    mats = []
    for s in sols:
        M = tuple(sum(((s >> (n * i + j)) & 1) << j for j in range(n))
                  for i in range(n))
        mats.append(M)
    return mats


def matrix_to_bits(entries01, n):
    return tuple(sum((entries01[i][j] & 1) << j for j in range(n))
                 for i in range(n))


# ---------------------------------------------------------------------------
# Point-hyperplane incidence graph of PG(n-1,2) and the cycle lattice
# ---------------------------------------------------------------------------

def incidence_graph(n):
    """Points = nonzero vectors, hyperplanes = nonzero functionals,
    edges = incident pairs (f(v)=0).  Returns (points, hypers, edges)."""
    points = list(range(1, 1 << n))
    hypers = list(range(1, 1 << n))
    edges = [(v, f) for v in points for f in hypers if not popparity(v & f)]
    return points, hypers, edges


def graph_connected(points, hypers, edges):
    adj = {}
    for v, f in edges:
        adj.setdefault(("p", v), []).append(("h", f))
        adj.setdefault(("h", f), []).append(("p", v))
    start = ("p", points[0])
    seen = {start}
    stack = [start]
    while stack:
        x = stack.pop()
        for y in adj.get(x, []):
            if y not in seen:
                seen.add(y)
                stack.append(y)
    return len(seen) == len(points) + len(hypers)


def group_action_on_graph(g, points, hypers):
    """Return (point_map, hyper_map) for g in GL(n,2)."""
    gi = gf2_inv(g)
    giT = gf2_transpose(gi)
    pmap = {v: gf2_matvec(g, v) for v in points}
    hmap = {f: gf2_matvec(giT, f) for f in hypers}
    return pmap, hmap


def edge_orbits(S, points, hypers, edges):
    """Orbits of <S> on edges; asserts the action is free on edges."""
    pmap, hmap = group_action_on_graph(S, points, hypers)
    eset = set(edges)
    unseen = set(edges)
    orbits = []
    while unseen:
        e = min(unseen)
        orb = []
        cur = e
        while True:
            orb.append(cur)
            assert cur in eset
            cur = (pmap[cur[0]], hmap[cur[1]])
            if cur == e:
                break
        for x in orb:
            unseen.discard(x)
        assert len(set(orb)) == len(orb), "action not free on this orbit"
        orbits.append(orb)
    return orbits


# ---------------------------------------------------------------------------
# H^1 of a cyclic group acting on a lattice by an integer matrix
# ---------------------------------------------------------------------------

def h1_cyclic(A, d):
    """H^1(C_d; L) = ker(Norm)/im(A-1) for A integral with A^d = 1 on L=Z^n.

    Returns (invariant_factors>1, free_rank).
    """
    A = sp.Matrix(A)
    n = A.shape[0]
    assert A ** d == sp.eye(n), "A^d != identity"
    Nrm = sp.zeros(n, n)
    P = sp.eye(n)
    for _ in range(d):
        Nrm += P
        P = P * A
    assert (Nrm * (A - sp.eye(n))).is_zero_matrix
    K = saturated_kernel(Nrm)          # columns: Z-basis of ker(Norm)
    r = K.shape[1]
    if r == 0:
        return [], 0
    B = A - sp.eye(n)                  # image lattice = column lattice of B
    # coordinates of each column of B in the basis K (exactly integral)
    cols = []
    for j in range(n):
        x = solve_integer(K, B[:, j])
        assert x is not None, "im(A-1) not inside saturated ker(Norm)?"
        cols.append(x)
    X = sp.Matrix.hstack(*cols)        # r x n
    tors = smith_torsion(X)
    free_rank = r - X.rank()
    return tors, free_rank


def lattice_min_poly_divisors(A, candidates, x=sp.Symbol("x")):
    """Which monic divisors (given as sympy polys in x) annihilate A."""
    A = sp.Matrix(A)
    out = {}
    for name, poly in candidates.items():
        M = sp.Poly(poly, x).eval  # not used; evaluate via horner below
        coeffs = sp.Poly(poly, x).all_coeffs()
        R = sp.zeros(A.shape[0], A.shape[0])
        for c in coeffs:
            R = R * A + sp.eye(A.shape[0]) * c
        out[name] = R.is_zero_matrix
    return out
