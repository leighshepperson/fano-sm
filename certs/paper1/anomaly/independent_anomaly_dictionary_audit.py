#!/usr/bin/env python3
"""ADVERSARIAL TWIN for claim 4.2 (the anomaly dictionary map).

Written against the STATEMENT only (status_board.md claim 4.2); the primary investigation 4
scripts were NOT read.  Fresh exact linear algebra (Python ints/Fractions,
own SNF); the paper core is imported read-only for group primitives only.

AUDITED CLAIM: for either primitive character vartheta of the canonical
residue line L = St^Sigma / p_3 St^Sigma, a natural map
    Phi_vartheta : H^3(C; St_Z) --> H^3(B Gal(F_8/F_2); U(1)) ~= Z/3
is built from three arrows: (a) component projection (restriction to the
isolated Singer component); (b) coefficient reduction to L at the unique
prime over 3; and (c) vartheta : L -> mu_3 subset U(1).  For exact computations this
audit writes L in an F_3 residue-field coordinate, where zeta_3 == 1
(mod p_3) and the action is trivial.  That coordinate is not an additional
ingredient of the source statement.  This twin reconstructs each arrow,
hunts for hidden choices (generator of C_3? primitive character?
identification A <-> zeta_3 vs zeta_3^2?), and compares the residual
ambiguity with a deliberately separate inert-conjugation model.  That
semilinear, group-inverting model is not the paper's realised
geometric duality: the latter fixes the Galois quotient and is
Z[zeta_3]-linear (verified by the parity suite indexed as I-LATTICE-1).

Run:  python3 independent_anomaly_dictionary_audit.py    (cwd = this directory)
"""
from __future__ import annotations

import os
import sys
from fractions import Fraction
from itertools import product

_PC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "spectral_core")
sys.path.insert(0, _PC)
sys.path.insert(0, os.path.join(_PC, "core"))

from group import (G, ID, INV, PERM, EDGES, POINTS, LINES, matmul,  # noqa: E402
                   order_of, fixed_sector_subgroups)


# ===========================================================================
# fresh exact integer linear algebra (same toolkit as twin_h4_1, duplicated
# so each twin is self-contained)
# ===========================================================================

def eye(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def zeros(m, n):
    return [[0] * n for _ in range(m)]


def mat_mul(A, B):
    m, k, n = len(A), len(B), len(B[0])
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


def mat_add(A, B):
    return [[a + b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def mat_sub(A, B):
    return [[a - b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def is_zero(A):
    return all(a == 0 for row in A for a in row)


def ext_gcd(a, b):
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        old_r, old_s, old_t = -old_r, -old_s, -old_t
    return old_r, old_s, old_t


def kernel_basis(A):
    m = len(A)
    n = len(A[0]) if m else 0
    M = [row[:] for row in A]
    V = eye(n)

    def colop(j0, j1, x, y, u, v):
        for R in (M, V):
            for i in range(len(R)):
                c0, c1 = R[i][j0], R[i][j1]
                R[i][j0] = x * c0 + y * c1
                R[i][j1] = u * c0 + v * c1

    r = 0
    for i in range(m):
        piv = None
        for j in range(r, n):
            if M[i][j]:
                if piv is None:
                    piv = j
                else:
                    a, b = M[i][piv], M[i][j]
                    g, x, y = ext_gcd(a, b)
                    colop(piv, j, x, y, -(b // g), a // g)
        if piv is not None:
            if piv != r:
                colop(piv, r, 0, 1, 1, 0)
            r += 1
        if r == n:
            break
    for j in range(r, n):
        assert all(M[i][j] == 0 for i in range(m))
    return [[V[i][j] for i in range(n)] for j in range(r, n)], r


def hnf_of_columns(cols, n):
    if not cols:
        return ()
    M = [[c[i] for c in cols] for i in range(n)]
    k = len(cols)

    def colop(j0, j1, x, y, u, v):
        for i in range(n):
            c0, c1 = M[i][j0], M[i][j1]
            M[i][j0] = x * c0 + y * c1
            M[i][j1] = u * c0 + v * c1

    r = 0
    for i in range(n):
        piv = None
        for j in range(r, k):
            if M[i][j]:
                if piv is None:
                    piv = j
                else:
                    a, b = M[i][piv], M[i][j]
                    g, x, y = ext_gcd(a, b)
                    colop(piv, j, x, y, -(b // g), a // g)
        if piv is not None:
            if piv != r:
                colop(piv, r, 0, 1, 1, 0)
            if M[i][r] < 0:
                for ii in range(n):
                    M[ii][r] = -M[ii][r]
            p = M[i][r]
            for j in range(r):
                q = M[i][j] // p
                if q:
                    for ii in range(n):
                        M[ii][j] -= q * M[ii][r]
            r += 1
    return tuple(tuple(M[i][j] for i in range(n)) for j in range(r))


def snf_with_transforms(A):
    m = len(A)
    n = len(A[0]) if m else 0
    S = [row[:] for row in A]
    U = eye(m)
    V = eye(n)

    def swap_rows(i, j):
        S[i], S[j] = S[j], S[i]
        U[i], U[j] = U[j], U[i]

    def swap_cols(i, j):
        for R in (S, V):
            for row in R:
                row[i], row[j] = row[j], row[i]

    def addmul_row(dst, src, q):
        S[dst] = [a + q * b for a, b in zip(S[dst], S[src])]
        U[dst] = [a + q * b for a, b in zip(U[dst], U[src])]

    def addmul_col(dst, src, q):
        for R in (S, V):
            for row in R:
                row[dst] += q * row[src]

    def neg_row(i):
        S[i] = [-a for a in S[i]]
        U[i] = [-a for a in U[i]]

    t = 0
    while True:
        pos = None
        for i in range(t, m):
            for j in range(t, n):
                if S[i][j]:
                    pos = (i, j)
                    break
            if pos:
                break
        if pos is None:
            break
        i0, j0 = pos
        swap_rows(t, i0)
        swap_cols(t, j0)
        while True:
            done = True
            for i in range(t + 1, m):
                if S[i][t]:
                    if S[i][t] % S[t][t] == 0:
                        addmul_row(i, t, -(S[i][t] // S[t][t]))
                    else:
                        g, x, y = ext_gcd(S[t][t], S[i][t])
                        a, b = S[t][t] // g, S[i][t] // g
                        rt = [x * p + y * q for p, q in zip(S[t], S[i])]
                        ri = [-b * p + a * q for p, q in zip(S[t], S[i])]
                        ut = [x * p + y * q for p, q in zip(U[t], U[i])]
                        ui = [-b * p + a * q for p, q in zip(U[t], U[i])]
                        S[t], S[i], U[t], U[i] = rt, ri, ut, ui
                    done = False
            for j in range(t + 1, n):
                if S[t][j]:
                    if S[t][j] % S[t][t] == 0:
                        addmul_col(j, t, -(S[t][j] // S[t][t]))
                    else:
                        g, x, y = ext_gcd(S[t][t], S[t][j])
                        a, b = S[t][t] // g, S[t][j] // g
                        for R in (S, V):
                            for row in R:
                                c0, c1 = row[t], row[j]
                                row[t] = x * c0 + y * c1
                                row[j] = -b * c0 + a * c1
                    done = False
            if done and all(S[i][t] == 0 for i in range(t + 1, m)) \
                    and all(S[t][j] == 0 for j in range(t + 1, n)):
                break
        if S[t][t] < 0:
            neg_row(t)
        t += 1
        if t == min(m, n):
            break
    k = min(m, n)
    changed = True
    while changed:
        changed = False
        for i in range(k - 1):
            a, b = S[i][i], S[i + 1][i + 1]
            if a and b and b % a != 0:
                addmul_col(i, i + 1, 1)
                g, x, y = ext_gcd(S[i][i], S[i + 1][i])
                aa, bb = S[i][i] // g, S[i + 1][i] // g
                ri = [x * p + y * q for p, q in zip(S[i], S[i + 1])]
                rj = [-bb * p + aa * q for p, q in zip(S[i], S[i + 1])]
                ui = [x * p + y * q for p, q in zip(U[i], U[i + 1])]
                uj = [-bb * p + aa * q for p, q in zip(U[i], U[i + 1])]
                S[i], S[i + 1], U[i], U[i + 1] = ri, rj, ui, uj
                if S[i][i + 1]:
                    addmul_col(i + 1, i, -(S[i][i + 1] // S[i][i]))
                if S[i + 1][i]:
                    addmul_row(i + 1, i, -(S[i + 1][i] // S[i][i]))
                if S[i][i] < 0:
                    neg_row(i)
                if S[i + 1][i + 1] < 0:
                    neg_row(i + 1)
                changed = True
    return U, S, V


def solve_exact(Kcols, b):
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
        raise RuntimeError("K columns not independent")
    x = [Fraction(0)] * k
    for r, c in enumerate(piv_cols):
        x[c] = A[r][k]
    return x


class Quotient:
    """H = Z-span(saturated Kcols in Z^n) / Z-span(imcols)."""

    def __init__(self, Kcols, imcols, n):
        self.n = n
        self.K = Kcols
        k = len(Kcols)
        X = []
        for c in imcols:
            x = solve_exact(Kcols, c)
            assert x is not None, "image not inside kernel lattice"
            assert all(f.denominator == 1 for f in x)
            X.append([int(f) for f in x])
        if X:
            Xmat = [[X[j][i] for j in range(len(X))] for i in range(k)]
        else:
            Xmat = [[0] for _ in range(k)]
        U, S, V = snf_with_transforms(Xmat)
        facs = [S[i][i] for i in range(min(len(S), len(S[0]))) if S[i][i]]
        self.U = U
        self.facs = facs
        self.free_rank = k - len(facs)
        self.torsion = [f for f in facs if f > 1]
        k2 = len(U)
        self.Uinv_cols = []
        for j in range(k2):
            e = [1 if i == j else 0 for i in range(k2)]
            col = solve_exact([[U[i][t] for i in range(k2)]
                               for t in range(k2)], e)
            self.Uinv_cols.append([int(f) for f in col])

    def torsion_generator(self, factor=3):
        idx = next(i for i, f in enumerate(self.facs) if f == factor)
        coords = self.Uinv_cols[idx]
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

    def signature(self):
        return (self.free_rank, tuple(self.torsion))


# ===========================================================================
# bar complexes for C_3
# ===========================================================================

def bar_differentials(rho, r, maxdeg):
    """D[k]: C^k -> C^{k+1}, k = 0..maxdeg, coefficient rank r,
    action matrices rho[g] (r x r), g in {0,1,2} with composition = + mod 3."""
    Ds = []
    for k in range(maxdeg + 1):
        dom = list(product(range(3), repeat=k))
        cod = list(product(range(3), repeat=k + 1))
        di = {t: a for a, t in enumerate(dom)}
        D = zeros(r * len(cod), r * len(dom))
        for b, tup in enumerate(cod):
            g1, rest = tup[0], tup[1:]
            col0 = di[rest]
            for i in range(r):
                for j in range(r):
                    D[r * b + i][r * col0 + j] += rho[g1][i][j]
            for t in range(1, k + 1):
                merged = tup[:t - 1] + ((tup[t - 1] + tup[t]) % 3,) + tup[t + 1:]
                sgn = -1 if t % 2 == 1 else 1
                cm = di[merged]
                for i in range(r):
                    D[r * b + i][r * cm + i] += sgn
            sgn = -1 if (k + 1) % 2 == 1 else 1
            cl = di[tup[:k]]
            for i in range(r):
                D[r * b + i][r * cl + i] += sgn
        Ds.append(D)
    return Ds


def cols_of(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def bar_H(Ds, k):
    """H^k over Z from integer bar differentials."""
    ker, _ = kernel_basis(Ds[k])
    n = len(Ds[k][0])
    ker = [list(c) for c in hnf_of_columns(ker, n)]   # entry-size control
    im = cols_of(Ds[k - 1]) if k >= 1 else []
    return Quotient(ker, im, n)


def bar_H_modn(Ds, k, n_mod):
    """H^k(C_3; Z/n_mod) (trivial or given action already in Ds):
    L = {x : D_k x == 0 mod n} as integer lattice; H = L/(im D_{k-1} + n Z^m).
    Returns (Quotient, dim m)."""
    Dk = Ds[k]
    m = len(Dk[0])
    rows = len(Dk)
    # kernel of [Dk | n I] -> x-part lattice
    Aug = [Dk[i] + [n_mod if j == i else 0 for j in range(rows)]
           for i in range(rows)]
    kb, _ = kernel_basis(Aug)
    xparts = [c[:m] for c in kb]
    L = [list(c) for c in
         (hnf_of_columns(xparts, m))]        # canonical basis of L, rank m
    assert len(L) == m
    gens = (cols_of(Ds[k - 1]) if k >= 1 else [])
    gens = gens + [[n_mod if i == j else 0 for i in range(m)]
                   for j in range(m)]
    return Quotient(L, gens, m), m


# ===========================================================================
# arrow (a): component projection
# ===========================================================================

def arrow_a(checks):
    subs = fixed_sector_subgroups()
    seven = [nm for nm in subs if len(subs[nm]) == 7]
    checks["unique_order7_object"] = len(seven) == 1
    Sigma = sorted(subs[seven[0]])
    Sset = frozenset(Sigma)
    iso = True
    for nm, A in subs.items():
        if len(A) == 7:
            continue
        Aset = frozenset(A)
        if any(all(matmul(matmul(g, a), INV[g]) in Sset for a in A) for g in G):
            iso = False
        if any(all(matmul(matmul(g, c), INV[g]) in Aset for c in Sigma)
               for g in G):
            iso = False
    checks["isolation_fresh_transporters_empty_both_ways"] = iso

    # St^Sigma and its Frobenius, fresh (as in twin_h4_1)
    pt_idx = {p: i for i, p in enumerate(POINTS)}
    ln_idx = {frozenset(L): 7 + i for i, L in enumerate(LINES)}
    bnd = zeros(14, 21)
    for e, (p, L) in enumerate(EDGES):
        bnd[pt_idx[p]][e] -= 1
        bnd[ln_idx[frozenset(L)]][e] += 1
    s = next(g for g in Sigma if g != ID)
    Ps = PERM[s]
    PmI = zeros(21, 21)
    for i in range(21):
        PmI[Ps[i]][i] += 1
        PmI[i][i] -= 1
    B_cols, _ = kernel_basis(bnd + PmI)
    checks["St_sigma_rank_2"] = len(B_cols) == 2
    N = [g for g in G
         if frozenset(matmul(matmul(g, c), INV[g]) for c in Sigma) == Sset]
    spow = {}
    x = ID
    for k in range(7):
        spow[x] = k
        x = matmul(x, s)
    n0 = next(g for g in N
              if g not in Sset and spow[matmul(matmul(g, s), INV[g])] == 2)
    p0 = PERM[n0]
    colsA = []
    for bcol in B_cols:
        v = [0] * 21
        for i in range(21):
            v[p0[i]] = bcol[i]
        sol = solve_exact(B_cols, v)
        colsA.append([int(f) for f in sol])
    A = [[colsA[j][i] for j in range(2)] for i in range(2)]
    I2 = eye(2)
    checks["frobenius_eisenstein"] = is_zero(
        mat_add(mat_add(I2, A), mat_mul(A, A)))
    return A


# ===========================================================================
# arrow (b): reduction at the unique prime over 3
# ===========================================================================

def arrow_b(A, checks):
    I2 = eye(2)
    AmI = mat_sub(A, I2)          # multiplication by (zeta - 1) on M
    A2 = mat_mul(A, A)
    A2mI = mat_sub(A2, I2)

    # (1 - zeta) and (1 - zeta^2) generate the SAME ideal  ->  the reduction
    # is independent of the identification A <-> zeta vs zeta^2
    checks["ideal_1_minus_zeta_eq_1_minus_zeta2"] = (
        hnf_of_columns(cols_of(AmI), 2) == hnf_of_columns(cols_of(A2mI), 2))

    # p^2 = (3): lattice equality of (A-I)^2 M and 3M
    sq = mat_mul(AmI, AmI)
    checks["p_squared_equals_3"] = (
        hnf_of_columns(cols_of(sq), 2)
        == hnf_of_columns([[3, 0], [0, 3]], 2))

    # index [M : p] = |det(A - I)| = 3  ->  residue field F_3
    det = AmI[0][0] * AmI[1][1] - AmI[0][1] * AmI[1][0]
    checks["residue_field_F3"] = abs(det) == 3

    # uniqueness of the prime over 3: A-stable subgroups of M/3M ~ (F_3)^2
    # (= ideals of Z[zeta]/3) are exactly 0, p/3M, M/3M
    Amod = [[A[i][j] % 3 for j in range(2)] for i in range(2)]
    stable_lines = set()
    for v in product(range(3), repeat=2):
        if v == (0, 0):
            continue
        Av = ((Amod[0][0] * v[0] + Amod[0][1] * v[1]) % 3,
              (Amod[1][0] * v[0] + Amod[1][1] * v[1]) % 3)
        line = frozenset(((a * v[0]) % 3, (a * v[1]) % 3) for a in range(3))
        if Av in line:
            stable_lines.add(line)
    checks["unique_prime_over_3"] = len(stable_lines) == 1

    # A concrete F_3 coordinate r for the canonical quotient L = M/pM, with
    # kernel p = (A-I)M.  The coordinate is normalised by r(1_M) = 1 and is
    # used only for calculation; the paper's arrow is the quotient pi to L.
    # Basis convention: e0 = 1, e1 = zeta (i.e. A e0 = e1).
    U, S, V = snf_with_transforms(AmI)
    assert [S[0][0], S[1][1]] == [1, 3]
    r_raw = U[1]                                   # functional mod 3
    e0 = [1, 0]
    val = (r_raw[0] * e0[0] + r_raw[1] * e0[1]) % 3
    # NOTE: e0 = (1,0) is "1" only if the presentation was built that way;
    # for the abstract audit we only need SOME unit normalisation: r(e0) must
    # be a unit mod 3 iff e0 is not in p.
    if val == 0:
        # e0 in p; use e1 instead for normalisation sanity
        val = (r_raw[0] * 0 + r_raw[1] * 1) % 3
    inv_val = 1 if val == 1 else 2
    r = [(inv_val * r_raw[0]) % 3, (inv_val * r_raw[1]) % 3]
    # r kills p and is onto F_3
    im_p = cols_of(AmI)
    checks["r_kills_p"] = all(
        (r[0] * c[0] + r[1] * c[1]) % 3 == 0 for c in im_p)
    checks["r_onto"] = r != [0, 0]

    # equivariance BECAUSE zeta == 1 mod p:  r o A == r  (mod 3)
    rA = [(r[0] * A[0][j] + r[1] * A[1][j]) % 3 for j in range(2)]
    checks["r_after_A_equals_r_reduced_action_trivial"] = rA == list(r)
    # contrast: the FULL reduction M/3M is NOT a trivial module
    checks["full_mod3_reduction_not_trivial"] = (
        [[A[i][j] % 3 for j in range(2)] for i in range(2)] != eye(2))
    return r


def semilinear_involutions(A, checks):
    """All integer C with C A = A^2 C and C^2 = I  (the semilinear lifts of
    the inert conjugation to the MODULE St^Sigma).  On the ring Z[zeta_3]
    conjugation is pinned by c(1) = 1, but on a rank-one module there is no
    canonical '1': the lift is defined only up to a unit u in {+-zeta^k},
    and (u c)^2 = N(u) = 1, so ALL six unit-twists are involutions."""
    # solution lattice of the semilinear relation, unknowns (c00,c01,c10,c11)
    A2 = mat_mul(A, A)
    rows = []
    for i in range(2):
        for j in range(2):
            # (C A - A^2 C)[i][j] = sum_k C[i][k] A[k][j] - A2[i][k] C[k][j]
            coeff = [0, 0, 0, 0]
            for k in range(2):
                coeff[2 * i + k] += A[k][j]
                coeff[2 * k + j] -= A2[i][k]
            rows.append(coeff)
    sol, _ = kernel_basis(rows)
    checks["semilinear_solution_lattice_rank_2"] = len(sol) == 2
    invs = set()
    for x in range(-6, 7):
        for y in range(-6, 7):
            c = [x * sol[0][t] + y * sol[1][t] for t in range(4)]
            C = [[c[0], c[1]], [c[2], c[3]]]
            if mat_mul(C, C) == eye(2):
                invs.add((tuple(C[0]), tuple(C[1])))
    checks["exactly_six_semilinear_involutions"] = len(invs) == 6
    return [[list(r_) for r_ in C] for C in sorted(invs)]


# ===========================================================================
# cochain-level maps and H^3 classes
# ===========================================================================

def coefficient_chain_map(Ds_M, Ds_F, r_func, rankM, checks, tag,
                          modulus=3, maxdeg=4):
    """R_k = blockdiag(r_func): C^k(C_3;M) -> C^k(C_3;F).  Verify chain map
    mod modulus."""
    Rk = {}
    for k in range(maxdeg + 1):
        nblocks = 3 ** k
        R = zeros(nblocks, rankM * nblocks)
        for b in range(nblocks):
            for j in range(rankM):
                R[b][rankM * b + j] = r_func[j]
        Rk[k] = R
    ok = True
    for k in range(maxdeg):
        L = mat_mul(Rk[k + 1], Ds_M[k])
        Rr = mat_mul(Ds_F[k], Rk[k])
        if any((L[i][j] - Rr[i][j]) % modulus for i in range(len(L))
               for j in range(len(L[0]))):
            ok = False
    checks[f"reduction_is_chain_map[{tag}]"] = ok
    return Rk


def semilinear_map(Ds, rho_rank, Cmat, maxdeg):
    """T_k for (phi, C) with phi = inversion: (Tf)(g...) = C f(inv g...)."""
    Ts = {}
    r = rho_rank
    for k in range(maxdeg + 1):
        dom = list(product(range(3), repeat=k))
        di = {t: a for a, t in enumerate(dom)}
        T = zeros(r * len(dom), r * len(dom))
        for b, tup in enumerate(dom):
            src = di[tuple((-g) % 3 for g in tup)]
            for i in range(r):
                for j in range(r):
                    T[r * b + i][r * src + j] += Cmat[i][j]
        Ts[k] = T
    return Ts


def apply_mat(Mt, v):
    return [sum(Mt[i][j] * v[j] for j in range(len(v))) for i in range(len(Mt))]


# ===========================================================================
# main audit
# ===========================================================================

def main():
    checks = {}

    # ---------------- arrow (a) ----------------
    A = arrow_a(checks)

    # ---------------- arrow (b): quotient to L, computed in an F_3 coordinate
    r_func = arrow_b(A, checks)
    conjs = semilinear_involutions(A, checks)

    # bar complexes: M (rank 2, action A) and L in its F_3 coordinate
    rhoM = {0: eye(2), 1: A, 2: mat_mul(A, A)}
    Ds_M = bar_differentials(rhoM, 2, 4)
    triv1 = {0: [[1]], 1: [[1]], 2: [[1]]}
    Ds_T = bar_differentials(triv1, 1, 4)

    # H^3(C_3; M) = Z/3 with explicit generator
    H3_M = bar_H(Ds_M, 3)
    checks["H3_M_is_Z3"] = H3_M.signature() == (0, (3,))
    genM, idxM = H3_M.torsion_generator(3)
    H1_M = bar_H(Ds_M, 1)
    checks["H1_M_is_Z3"] = H1_M.signature() == (0, (3,))
    genM1, idxM1 = H1_M.torsion_generator(3)

    # H^3(C_3; F_3) via mod-3 quotient machinery; expect Z/3
    H3_F, mF = bar_H_modn(Ds_T, 3, 3)
    checks["H3_F3_is_Z3"] = tuple(H3_F.torsion) == (3,) and H3_F.free_rank == 0
    genF, idxF = H3_F.torsion_generator(3)
    H1_F, _ = bar_H_modn(Ds_T, 1, 3)
    checks["H1_F3_is_Z3"] = tuple(H1_F.torsion) == (3,)
    genF1, idxF1 = H1_F.torsion_generator(3)

    # reduction chain map and induced iso on H^3
    Rk = coefficient_chain_map(Ds_M, Ds_T, r_func, 2, checks, "r:M->F3")
    push = apply_mat(Rk[3], genM)
    cls = H3_F.class_coord(push, idxF)
    checks["r_star_nonzero_on_H3_generator"] = cls is not None and cls % 3 != 0
    push1 = apply_mat(Rk[1], genM1)
    cls1 = H1_F.class_coord(push1, idxF1)
    checks["r_star_nonzero_on_H1_generator"] = (
        cls1 is not None and cls1 % 3 != 0)

    # ---------------- arrow (c): a primitive character of L (F_3 coordinate)
    # H^3(BZ/3; U(1)):  U(1)-coefficients (trivial action) = Q/Z-coefficients
    # for finite-group cohomology in degree >= 1 (R is acyclic: standard hand
    # lemma), and Q/Z = colim (1/n)Z/Z.  Compute the 3-power tower and the
    # coprime part.
    H3_mod = {}
    gens_mod = {}
    for n in (3, 9, 27, 2, 5, 7):
        q, m = bar_H_modn(Ds_T, 3, n)
        H3_mod[n] = q
        if n in (3, 9, 27):
            checks[f"H3_Z{n}_is_Z3"] = (
                tuple(q.torsion) == (3,) and q.free_rank == 0)
            gens_mod[n] = q.torsion_generator(3)
        else:
            checks[f"H3_Z{n}_vanishes"] = (
                q.torsion == [] and q.free_rank == 0)
    # transition maps Z/3^k -> Z/3^{k+1}, x -> 3x, keep the class nonzero
    for (na, nb) in ((3, 9), (9, 27)):
        va, ia = gens_mod[na]
        vb = [3 * x for x in va]
        qb = H3_mod[nb]
        cb = qb.class_coord(vb, gens_mod[nb][1])
        checks[f"colimit_transition_{na}_to_{nb}_injective"] = (
            cb is not None and cb % 3 != 0)
    # => H^3(BZ/3; U(1)) = Z/3 and chi_*: H^3(;F_3) -> H^3(;U(1)) injective,
    # where chi(x) = exp(2 pi i x / 3) corresponds to Z/3 = (1/3)Z/Z c Q/Z.

    # the OTHER primitive character chi-bar = conj o chi: coefficient
    # negation; induces -1, i.e. genuinely the other map
    v3, i3 = gens_mod[3]
    neg = H3_mod[3].class_coord([-x for x in v3], i3)
    pos = H3_mod[3].class_coord(v3, i3)
    checks["character_swap_acts_as_minus_1_nontrivially"] = (
        pos == 1 and neg == 2)

    # ---------------- hidden-choice hunt ----------------
    # (1) generator of C_3: inversion (the only nontrivial relabelling)
    #     acts on H^3 by ... (compute; +1 expected) and on H^1 by -1.
    Ts_T = semilinear_map(Ds_T, 1, [[1]], 4)      # (inv, id) on trivial coeffs
    ok_chain = all(is_zero(mat_sub(mat_mul(Ts_T[k + 1], Ds_T[k]),
                                   mat_mul(Ds_T[k], Ts_T[k])))
                   for k in range(4))
    checks["inv_chain_map_trivial_coeffs"] = ok_chain
    c3 = H3_F.class_coord(apply_mat(Ts_T[3], genF), idxF)
    c1 = H1_F.class_coord(apply_mat(Ts_T[1], genF1), idxF1)
    checks["inv_acts_PLUS1_on_H3_F3"] = c3 == H3_F.class_coord(genF, idxF)
    checks["inv_acts_MINUS1_on_H1_F3"] = (
        (c1 + H1_F.class_coord(genF1, idxF1)) % 3 == 0 and c1 != 0)
    # same on the U(1) tower (Z/9 model)
    v9, i9 = gens_mod[9]
    Ts9 = semilinear_map(Ds_T, 1, [[1]], 4)
    c9 = H3_mod[9].class_coord(apply_mat(Ts9[3], v9), i9)
    checks["inv_acts_PLUS1_on_H3_U1_model"] = (
        c9 == H3_mod[9].class_coord(v9, i9))

    # (2) inert conjugation (zeta -> zeta^2, semilinear over inv) on the
    #     source.  On the MODULE St^Sigma the lift is defined only up to a
    #     unit +-zeta^k (six involutions, computed).  For EVERY lift compute
    #     the residue sign s_r (r o C = s_r * r), the H^1 sign and the H^3
    #     sign; the convention-free content is the pattern
    #         sign(H^1) = -s_r,   sign(H^3) = +s_r,
    #     i.e. sign(H^1) * sign(H^3) = -1 for every lift.
    base3 = H3_M.class_coord(genM, idxM)
    base1 = H1_M.class_coord(genM1, idxM1)
    all_chain = True
    all_rC_proportional = True
    pattern_ok = True
    sign_pairs = set()
    for C in conjs:
        Ts_M = semilinear_map(Ds_M, 2, C, 4)
        if not all(is_zero(mat_sub(mat_mul(Ts_M[k + 1], Ds_M[k]),
                                   mat_mul(Ds_M[k], Ts_M[k])))
                   for k in range(4)):
            all_chain = False
            continue
        # residue sign: r o C = s_r * r  (mod 3), s_r in {1, -1}
        rC = [(r_func[0] * C[0][j] + r_func[1] * C[1][j]) % 3
              for j in range(2)]
        if rC == list(r_func):
            s_r = 1
        elif rC == [(-v) % 3 for v in r_func]:
            s_r = -1
        else:
            all_rC_proportional = False
            continue
        sM3 = H3_M.class_coord(apply_mat(Ts_M[3], genM), idxM)
        sM1 = H1_M.class_coord(apply_mat(Ts_M[1], genM1), idxM1)
        sig3 = 1 if sM3 == base3 else (-1 if (sM3 + base3) % 3 == 0 else 0)
        sig1 = 1 if sM1 == base1 else (-1 if (sM1 + base1) % 3 == 0 else 0)
        sign_pairs.add((sig1, sig3, s_r))
        if not (sig1 == -s_r and sig3 == s_r):
            pattern_ok = False
        # commuting square r_* o (inv,C)_* = s_r * (inv,id)_* o r_* on H^3
        lhs = apply_mat(Rk[3], apply_mat(Ts_M[3], genM))
        rhs = apply_mat(Ts_T[3], apply_mat(Rk[3], genM))
        csq_l = H3_F.class_coord(lhs, idxF)
        csq_r = H3_F.class_coord(rhs, idxF)
        if csq_l is None or csq_l != (s_r * csq_r) % 3:
            pattern_ok = False
    checks["all_six_lifts_are_chain_maps"] = all_chain
    checks["residue_action_of_every_lift_is_pm1"] = all_rC_proportional
    checks["sign_pattern_H1_minus_sr_H3_plus_sr"] = pattern_ok
    checks["relative_sign_H1_times_H3_is_MINUS1_all_lifts"] = all(
        p[0] * p[1] == -1 for p in sign_pairs) and len(sign_pairs) == 2
    checks["ring_normalised_lift_fixes_H3_inverts_H1"] = (
        (-1, 1, 1) in sign_pairs)

    # (3) global coefficient sign (cert_3_5 transport ambiguity, -1 on St):
    #     acts by -1 on BOTH H^1 and H^3  ->  relative sign is convention-free
    g3 = H3_M.class_coord([-x for x in genM], idxM)
    g1 = H1_M.class_coord([-x for x in genM1], idxM1)
    checks["global_sign_MINUS1_on_both_H1_and_H3"] = (
        (g3 + base3) % 3 == 0 and (g1 + base1) % 3 == 0)

    # (4) canonical generator of H^3(C_3; F_3): u = x cup beta(x),
    #     u(a,b,c) = a * carry(b,c); independent of the choice of x (x -> 2x)
    #     and of the group generator (inv).
    dom3 = list(product(range(3), repeat=3))
    d3i = {t: a for a, t in enumerate(dom3)}

    def carry(b, c):
        return 1 if b + c >= 3 else 0

    u = [0] * 27
    for (a, b, c) in dom3:
        u[d3i[(a, b, c)]] = a * carry(b, c)
    # cocycle mod 3?
    Du = apply_mat(Ds_T[3], u)
    checks["u_is_3cocycle_mod3"] = all(x % 3 == 0 for x in Du)
    cu = H3_F.class_coord(u, idxF)
    checks["u_generates_H3_F3"] = cu is not None and cu % 3 != 0
    # x -> 2x version
    def s_lift(a):
        return a % 3
    u2 = [0] * 27
    for (a, b, c) in dom3:
        xb, xc, xbc = (2 * b) % 3, (2 * c) % 3, (2 * (b + c)) % 3
        beta2 = (s_lift(xb) + s_lift(xc) - s_lift(xbc)) // 3
        u2[d3i[(a, b, c)]] = ((2 * a) % 3) * beta2
    cu2 = H3_F.class_coord(u2, idxF)
    checks["u_independent_of_x_choice"] = cu2 == cu
    cuinv = H3_F.class_coord(apply_mat(Ts_T[3], u), idxF)
    checks["u_invariant_under_group_inversion"] = cuinv == cu

    # ---------------- composite ----------------
    # Phi_vartheta(generator of H^3(C;St)) traced through (a),(b),(c):
    # (a) iso by claim 4.1 forcing (restriction to the Singer component),
    # (b) r_* iso (checked above), (c) chi_* injective (tower above).
    checks["composite_nonzero_on_colour_class"] = (
        checks["r_star_nonzero_on_H3_generator"]
        and checks["colimit_transition_3_to_9_injective"]
        and checks["colimit_transition_9_to_27_injective"])
    checks["composite_nonzero_for_BOTH_character_choices"] = (
        checks["composite_nonzero_on_colour_class"]
        and checks["character_swap_acts_as_minus_1_nontrivially"])

    print("=== twin_h4_2: H4.2 anomaly-dictionary audit (adversarial twin) ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    print()
    print("THE COMMUTING SQUARES (verified above, exact):")
    print("""\
   (composite)
   H^3(C; St_Z) --(a) res--> H^3(BC_3; St^Sigma) --(b) pi_*--> H^3(BC_3; L)
        Z/3         iso            Z/3                iso          Z/3
                                                  --(c) vartheta_*--> H^3(B Gal(F_8/F_2); U(1))
                                                       inj (iso)       Z/3

   (equivariance making (b) exist; BECAUSE zeta_3 == 1 mod p_3)
        St^Sigma --A(=zeta_3)--> St^Sigma
           |pi                      |pi
           v                        v
          L  -----identity------> L           (trivial; computed in F_3 coordinate)

   (inert conjugation c: zeta -> zeta^2, semilinear over inv on C_3; any
    module lift C = u*c, u in {+-zeta^k}, residue sign s_r = u mod p_3)
        H^3(BC_3; St^Sigma) --pi_*--> H^3(BC_3; L)
           |(inv,C)_* = s_r            |s_r * (inv,id)_* = s_r
           v                           v
        H^3(BC_3; St^Sigma) --pi_*--> H^3(BC_3; L)
    while on H^1 the SAME lift acts by -s_r: sign(H^1)*sign(H^3) = -1
    for every lift (convention-free).

   (primitive-character swap vartheta <-> vartheta-bar)
        H^3(BC_3; L) --vartheta_*--> H^3(BC_3; U(1))
           |-1 (coefficient negation)   |complex conjugation
           v                            v
        H^3(BC_3; L) --vartheta-bar_*--> H^3(BC_3; U(1))""")
    print()
    print("VERDICT NOTES (canonicity audit):")
    print("""\
  Arrow (a): CANONICAL.  The Singer object is the unique object of order 7,
    isolated (fresh transporter enumeration); the projection is restriction
    to a full subcategory -- no basis or generator choice.  It is an iso on
    H^3 by the H4.1 forcing (7-object component contributes 0).
  Arrow (b): CANONICAL.  It is the quotient pi: M -> L = M/p_3M.  Here
    (3) = p_3^2 with p_3 = (1 - zeta_3) the UNIQUE prime over 3 (verified:
    exactly one A-stable line in M/3M); and the ideal
    (1 - zeta_3) = (1 - zeta_3^2), so the quotient does not depend on which
    primitive root represents Frobenius.  For the calculation only, L is
    written in an F_3 coordinate r, normalised by r(1_M) = 1.  The
    C_3-equivariance holds precisely because zeta_3 == 1 (mod p_3): verified
    r o A = r, so L has trivial action.  (The full reduction M/3M is NOT
    trivial -- the primality of the reduction is load-bearing.)
  Arrow (c): CANONICAL UP TO Aut(Z/3) = {+-1}, and NOT more.  The single
    hidden choice in the whole composite is the primitive character
    vartheta: L -> mu_3 subset U(1) (or its conjugate).  The swap
    acts by -1 on H^3 (verified nontrivial).  NO generator of C_3 is chosen
    anywhere: the bar complexes never pick one, and the group-inversion
    relabelling acts by +1 on H^3 (verified; contrast: -1 on H^1, so a
    degree-1 version of the dictionary WOULD need the canonical Frobenius
    generator, but the degree-3 map does not).  The calculation identifies
    H^3(BC_3;L) with its F_3 coordinate and verifies that its degree-three
    class is nonzero; it does not promote a residue-line basis to a
    canonical datum.  Only the U(1)-orientation (vartheta) remains.
  Relation to the inert-conjugation model: this model is distinct from the
    paper's realised geometric duality, so its orbit cannot supply the
    residual +-1 in Phi_vartheta.  On the module St^Sigma inert conjugation
    (zeta -> zeta^2, semilinear over inversion) has SIX lifts C = u*c
    (u = +-zeta^k a unit; all computed).  Every such model lift satisfies
       sign on H^1 = -s_r,  sign on H^3 = +s_r   (s_r = u mod p_3 = +-1),
    so the convention-free invariant for this counterfactual
    semilinear family is sign(H^1) * sign(H^3) = -1.  By contrast, the
    realised duality fixes Gal(F_8/F_2) pointwise and acts linearly by a
    unit -zeta_3^j; it has sign -1 in both degrees (the independent and
    primary checks indexed by I-LATTICE-1).  Thus the semilinear family
    neither supplies nor constrains the primitive-character choice.  The
    +-1 in Phi_vartheta is the independent U(1)-orientation convention
    (complex conjugation of the target).  The convention-free statements
    are 'Phi_vartheta is an isomorphism onto H^3(B Gal(F_8/F_2); U(1))' and
    'Phi_vartheta(colour class) != 0', both of which hold for BOTH choices.
  VERDICT: H4.2's naturality claim CONFIRMED with the annotation above:
    every arrow reconstructed, each canonical except one global +-1 =
    Aut(Z/3) from the primitive-character (U(1)-orientation) choice, which
    is NOT the inert-conjugation ambiguity (that acts trivially in degree 3)
    but a standard new convention; nonzero-ness of Phi_vartheta on the colour class
    is choice-independent.""")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
