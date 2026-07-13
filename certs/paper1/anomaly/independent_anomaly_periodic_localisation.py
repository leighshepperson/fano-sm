#!/usr/bin/env python3
"""ADVERSARIAL TWIN for claim 4.1 (localisation of H^3 = Z/3 on the Galois component).

Written against the STATEMENT only (status_board.md claim 4.1); the primary investigation 4 scripts
were NOT read.  All linear algebra below is fresh code on Python integers /
Fractions (no sympy, no shared investigation helpers).  The paper's read-only core is
imported ONLY for the group PSL(2,7) = GL(3,F2) and its Heawood edge action
(group.py primitives); every derived object (Steinberg lattice, Singer fixed
lattice, normaliser, Frobenius matrix, transporters) is recomputed here from
those primitives.

CLAIMS TESTED
  (1) H^k(C_3; Z[zeta_3]) for k = 0..4 is 0, Z/3, 0, Z/3, 0 (exact SNF),
      with the norm operator N = 1 + A + A^2 identically zero, on TWO
      independent module presentations:
        A_comp = companion matrix of x^2 + x + 1  = [[0,-1],[1,-1]]
        A_frob = the paper's Frobenius matrix on St^Sigma = [[-1,1],[-1,0]]
      plus a THIRD presentation A_St computed here from scratch on the actual
      Singer-fixed Steinberg sublattice.
  (2) The periodic resolution used is itself certified exact (regular
      representation of C_3), and the answers are cross-checked against a
      completely independent inhomogeneous bar-complex computation of
      H^0..H^4 (degree-4 included: needs d^4 on a 486x162 matrix).
  (3) Component argument: isolated Singer object + certified total
      H^3(C; St_Z) = Z/3 forces the 7-object component's H^3 to vanish.
      The precise theorem-status of that argument is stated in the printed
      VERDICT NOTES at the end.

Run:  python3 independent_anomaly_periodic_localisation.py    (cwd = this directory)
"""
from __future__ import annotations

import os
import sys
from fractions import Fraction

_PC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "spectral_core")
sys.path.insert(0, _PC)
sys.path.insert(0, os.path.join(_PC, "core"))

# paper core, read-only: group primitives only (no category.build, no certs)
from group import (G, ID, INV, PERM, EDGES, POINTS, LINES, matmul,  # noqa: E402
                   order_of, fixed_sector_subgroups)


# ===========================================================================
# fresh exact integer linear algebra (lists of lists of Python ints)
# ===========================================================================

def eye(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def zeros(m, n):
    return [[0] * n for _ in range(m)]


def mat_mul(A, B):
    m, k, n = len(A), len(B), len(B[0])
    assert len(A[0]) == k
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


def mat_add(A, B):
    return [[a + b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def mat_sub(A, B):
    return [[a - b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def mat_neg(A):
    return [[-a for a in row] for row in A]


def is_zero(A):
    return all(a == 0 for row in A for a in row)


def transpose(A):
    return [list(col) for col in zip(*A)]


def ext_gcd(a, b):
    """g, x, y with a x + b y = g = gcd(a,b) >= 0."""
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
    """Saturated basis (list of columns) of ker(A) over Z, A given as rows.

    Unimodular column operations bring A to column echelon form; the
    transform columns matching zero columns of A form a complete saturated
    kernel basis (V unimodular => the basis spans ker A (x) Q intersected
    with Z^n and extends to a basis of Z^n)."""
    m = len(A)
    n = len(A[0]) if m else 0
    M = [row[:] for row in A]
    V = eye(n)

    def colop(j0, j1, x, y, u, v):
        # (col j0, col j1) <- (x*c0 + y*c1, u*c0 + v*c1); det = xv - yu = +-1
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
    # columns r..n-1 of A*V are zero
    for j in range(r, n):
        assert all(M[i][j] == 0 for i in range(m))
    return [[V[i][j] for i in range(n)] for j in range(r, n)], r  # cols, rank


def hnf_of_columns(cols, n):
    """Canonical (column-style Hermite) basis of the lattice spanned by cols
    in Z^n; returns tuple-of-tuples for direct equality comparison."""
    if not cols:
        return ()
    M = [[c[i] for c in cols] for i in range(n)]  # n x k
    k = len(cols)

    def colop(j0, j1, x, y, u, v):
        for i in range(n):
            c0, c1 = M[i][j0], M[i][j1]
            M[i][j0] = x * c0 + y * c1
            M[i][j1] = u * c0 + v * c1

    r = 0
    pivots = []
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
            # reduce entries of row i in earlier pivot columns mod pivot
            p = M[i][r]
            for j in range(r):
                q = M[i][j] // p
                if q:
                    for ii in range(n):
                        M[ii][j] -= q * M[ii][r]
            pivots.append(i)
            r += 1
    return tuple(tuple(M[i][j] for i in range(n)) for j in range(r))


def snf_with_transforms(A):
    """U, S, V with U*A*V = S = diag(invariant factors), U, V unimodular."""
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

    def addmul_row(dst, src, q):        # row dst += q * row src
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
        # find nonzero entry at or after (t,t)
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
            # clear column t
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
    # enforce divisibility chain
    k = min(m, n)
    changed = True
    while changed:
        changed = False
        for i in range(k - 1):
            a, b = S[i][i], S[i + 1][i + 1]
            if a and b and b % a != 0:
                # standard fix: add col i+1 to col i, redo 2x2 block
                addmul_col(i, i + 1, 1)
                g, x, y = ext_gcd(S[i][i], S[i + 1][i])
                # S[i][i] = a, S[i+1][i] = b now
                aa, bb = S[i][i] // g, S[i + 1][i] // g
                ri = [x * p + y * q for p, q in zip(S[i], S[i + 1])]
                rj = [-bb * p + aa * q for p, q in zip(S[i], S[i + 1])]
                ui = [x * p + y * q for p, q in zip(U[i], U[i + 1])]
                uj = [-bb * p + aa * q for p, q in zip(U[i], U[i + 1])]
                S[i], S[i + 1], U[i], U[i + 1] = ri, rj, ui, uj
                # clear the created off-diagonals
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
    """Solve sum x_j * Kcols[j] = b over Q; return list of Fractions or None.
    Kcols must be linearly independent columns."""
    n = len(b)
    k = len(Kcols)
    # build augmented [K | b] with Fractions, row-reduce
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
    # consistency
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
    """H = (lattice with saturated basis Kcols in Z^n) / span(imcols)."""

    def __init__(self, Kcols, imcols, n):
        self.n = n
        self.K = Kcols
        k = len(Kcols)
        if imcols:
            X = []
            for c in imcols:
                x = solve_exact(Kcols, c)
                assert x is not None, "image not inside kernel"
                assert all(f.denominator == 1 for f in x), \
                    "image not integral in saturated kernel coords"
                X.append([int(f) for f in x])
            Xmat = [[X[j][i] for j in range(len(X))] for i in range(k)]
        else:
            Xmat = [[0] for _ in range(k)] if k else [[0]]
            if k == 0:
                Xmat = []
        if k == 0:
            self.facs = []
            self.U = []
            self.free_rank = 0
            self.torsion = []
            return
        U, S, V = snf_with_transforms(Xmat)
        facs = [S[i][i] for i in range(min(len(S), len(S[0]))) if S[i][i]]
        self.U = U
        self.facs = facs
        self.free_rank = k - len(facs)
        self.torsion = [f for f in facs if f > 1]
        # inverse of U over Q (U unimodular -> integer inverse)
        k2 = len(U)
        Uinv = []
        for j in range(k2):
            e = [1 if i == j else 0 for i in range(k2)]
            col = solve_exact([[U[i][t] for i in range(k2)]
                               for t in range(k2)], e)
            Uinv.append([int(f) for f in col])
        # Uinv[j] is column j of U^{-1}
        self.Uinv_cols = Uinv

    def torsion_generator(self, factor=3):
        """ambient vector generating the Z/factor summand."""
        idx = next(i for i, f in enumerate(self.facs) if f == factor)
        coords = self.Uinv_cols[idx]          # K-coordinates
        vec = [0] * self.n
        for j, c in enumerate(coords):
            if c:
                for i in range(self.n):
                    vec[i] += c * self.K[j][i]
        return vec, idx

    def class_coord(self, w, idx):
        """coordinate of [w] in the invariant-factor-idx summand (mod fac)."""
        x = solve_exact(self.K, w)
        assert x is not None and all(f.denominator == 1 for f in x)
        y = [int(f) for f in x]
        z = sum(self.U[idx][t] * y[t] for t in range(len(y)))
        return z % self.facs[idx]

    def signature(self):
        return (self.free_rank, tuple(self.torsion))


def group_signature(q):
    fr, tors = q.signature()
    if fr == 0 and not tors:
        return "0"
    parts = [f"Z^{fr}"] if fr else []
    parts += [f"Z/{t}" for t in tors]
    return " + ".join(parts)


# ===========================================================================
# 1. the two stated presentations + norm operator
# ===========================================================================

A_COMP = [[0, -1], [1, -1]]          # companion matrix of x^2 + x + 1
A_FROB = [[-1, 1], [-1, 0]]          # the paper's Frobenius on St^Sigma

I2 = eye(2)


def presentation_checks(A, tag, checks):
    A2 = mat_mul(A, A)
    A3 = mat_mul(A2, A)
    N = mat_add(mat_add(I2, A), A2)
    checks[f"order_3_nontrivial[{tag}]"] = (A3 == I2 and A != I2)
    checks[f"norm_operator_identically_zero[{tag}]"] = is_zero(N)
    AmI = mat_sub(A, I2)
    det = AmI[0][0] * AmI[1][1] - AmI[0][1] * AmI[1][0]
    checks[f"det_A_minus_I_is_pm3[{tag}]"] = abs(det) == 3
    return N, AmI


# ===========================================================================
# 2. exactness of the periodic resolution (regular representation of C_3)
# ===========================================================================

def resolution_exactness(checks):
    T = [[0, 0, 1], [1, 0, 0], [0, 1, 0]]           # t acting on Z[C_3]
    TmI = mat_sub(T, eye(3))
    Nreg = mat_add(mat_add(eye(3), T), mat_mul(T, T))
    aug = [[1, 1, 1]]
    # ker(aug) = im(T - 1)
    kaug, _ = kernel_basis(aug)
    imTmI = [ [TmI[i][j] for i in range(3)] for j in range(3) ]
    checks["resolution_exact_at_deg0_ker_aug_eq_im_Tminus1"] = (
        hnf_of_columns(kaug, 3) == hnf_of_columns(imTmI, 3))
    # ker(T - 1) = im(N)
    kT, _ = kernel_basis(TmI)
    imN = [[Nreg[i][j] for i in range(3)] for j in range(3)]
    checks["resolution_exact_ker_Tminus1_eq_im_N"] = (
        hnf_of_columns(kT, 3) == hnf_of_columns(imN, 3))
    # ker(N) = im(T - 1)
    kN, _ = kernel_basis(Nreg)
    checks["resolution_exact_ker_N_eq_im_Tminus1"] = (
        hnf_of_columns(kN, 3) == hnf_of_columns(imTmI, 3))
    # composites vanish
    checks["resolution_composites_zero"] = (
        is_zero(mat_mul(Nreg, TmI)) and is_zero(mat_mul(TmI, Nreg))
        and is_zero(mat_mul(aug, TmI)))


# ===========================================================================
# 3. periodic-resolution cohomology H^0..H^4
# ===========================================================================

def periodic_cohomology(A, tag, checks):
    """cochain complex M --(A-I)--> M --N--> M --(A-I)--> M --N--> M --(A-I)-->"""
    N, AmI = presentation_checks(A, tag, checks)
    diffs = [AmI, N, AmI, N, AmI]     # d^0 .. d^4
    cols = lambda B: [[B[i][j] for i in range(2)] for j in range(2)]
    results = []
    for k in range(5):
        ker, _ = kernel_basis(diffs[k])
        im = cols(diffs[k - 1]) if k >= 1 else []
        q = Quotient(ker, im, 2)
        results.append(q.signature())
    expected = [(0, ()), (0, (3,)), (0, ()), (0, (3,)), (0, ())]
    checks[f"periodic_H0_to_H4_is_0_Z3_0_Z3_0[{tag}]"] = results == expected
    return results


# ===========================================================================
# 4. independent bar-complex cross-check, H^0..H^4 (needs d^0..d^4)
# ===========================================================================

def bar_differentials(rho, maxdeg):
    """Inhomogeneous bar complex of C_3 = {0,1,2} with coefficient matrices
    rho[g] (2x2).  Returns D[k]: C^k -> C^{k+1} for k = 0..maxdeg.
    Basis of C^k: (tuple g_1..g_k, coeff index i); dim = 2 * 3^k."""
    from itertools import product
    r = 2
    Ds = []
    for k in range(maxdeg + 1):
        dom = list(product(range(3), repeat=k))
        cod = list(product(range(3), repeat=k + 1))
        di = {t: a for a, t in enumerate(dom)}
        D = zeros(r * len(cod), r * len(dom))
        for b, tup in enumerate(cod):
            g1, rest = tup[0], tup[1:]
            # rho(g1) * f(g2..g_{k+1})
            col0 = di[rest]
            for i in range(r):
                for j in range(r):
                    D[r * b + i][r * col0 + j] += rho[g1][i][j]
            # middle terms
            for t in range(1, k + 1):
                merged = tup[:t - 1] + ((tup[t - 1] + tup[t]) % 3,) + tup[t + 1:]
                sgn = -1 if t % 2 == 1 else 1
                cm = di[merged]
                for i in range(r):
                    D[r * b + i][r * cm + i] += sgn
            # last term
            sgn = -1 if (k + 1) % 2 == 1 else 1
            cl = di[tup[:k]]
            for i in range(r):
                D[r * b + i][r * cl + i] += sgn
        Ds.append(D)
    return Ds


def bar_cohomology(A, tag, checks, maxH=4):
    A2 = mat_mul(A, A)
    rho = {0: I2, 1: A, 2: A2}
    Ds = bar_differentials(rho, maxH)          # D[0]..D[maxH]
    ok_dd = all(is_zero(mat_mul(Ds[k + 1], Ds[k])) for k in range(maxH))
    checks[f"bar_d_next_d_zero[{tag}]"] = ok_dd
    results = []
    for k in range(maxH + 1):
        ker, _ = kernel_basis(Ds[k])
        n = len(Ds[k][0]) if Ds[k] else 0
        # HNF-reduce the (saturated) kernel basis: same lattice, small entries
        ker = [list(c) for c in hnf_of_columns(ker, n)]
        if k >= 1:
            Dprev = Ds[k - 1]
            im = [[Dprev[i][j] for i in range(len(Dprev))]
                  for j in range(len(Dprev[0]))]
        else:
            im = []
        q = Quotient(ker, im, n)
        results.append(q.signature())
    expected = [(0, ()), (0, (3,)), (0, ()), (0, (3,)), (0, ())]
    checks[f"bar_H0_to_H4_is_0_Z3_0_Z3_0[{tag}]"] = results == expected
    return results


# ===========================================================================
# 5. GL(2,Z)-equivalence of the presentations
# ===========================================================================

def gl2z_conjugacy(checks):
    found = {}
    rng = range(-2, 3)
    A2F = mat_mul(A_FROB, A_FROB)
    for p in rng:
        for q in rng:
            for r_ in rng:
                for s in rng:
                    if p * s - q * r_ not in (1, -1):
                        continue
                    P = [[p, q], [r_, s]]
                    L = mat_mul(P, A_COMP)
                    if L == mat_mul(A_FROB, P) and "frob" not in found:
                        found["frob"] = P
                    if L == mat_mul(A2F, P) and "frob2" not in found:
                        found["frob2"] = P
    checks["presentations_GL2Z_conjugate"] = bool(found)
    return found


# ===========================================================================
# 6. the actual Galois component, rebuilt from group primitives
# ===========================================================================

def actual_component(checks):
    # ---- Steinberg lattice: cycle lattice of the Heawood graph ----
    # vertices: 7 points then 7 lines; boundary(edge (p,L)) = L - p
    pt_idx = {p: i for i, p in enumerate(POINTS)}
    ln_idx = {frozenset(L): 7 + i for i, L in enumerate(LINES)}
    bnd = zeros(14, 21)
    for e, (p, L) in enumerate(EDGES):
        bnd[pt_idx[p]][e] -= 1
        bnd[ln_idx[frozenset(L)]][e] += 1
    St_cols, rk = kernel_basis(bnd)
    checks["steinberg_lattice_rank_8"] = (len(St_cols) == 8 and rk == 13)

    # ---- Singer subgroup Sigma (any order-7 subgroup; all conjugate) ----
    s = next(g for g in G if order_of(g) == 7)
    Sigma = [ID]
    x = ID
    for _ in range(6):
        x = matmul(x, s)
        Sigma.append(x)
    checks["sigma_is_C7"] = len(set(Sigma)) == 7

    # ---- normaliser / centraliser, field-automorphism exponents ----
    Sset = frozenset(Sigma)
    N = [g for g in G
         if frozenset(matmul(matmul(g, c), INV[g]) for c in Sigma) == Sset]
    C = [g for g in N if all(matmul(g, c) == matmul(c, g) for c in Sigma)]
    checks["normaliser_order_21_centraliser_sigma"] = (
        len(N) == 21 and sorted(C) == sorted(Sigma))
    spow = {}
    x = ID
    for k in range(7):
        spow[x] = k
        x = matmul(x, s)

    def spower(k):
        y = ID
        for _ in range(k % 7):
            y = matmul(y, s)
        return y

    expo = {}
    gen_indep = True
    for nrm in N:
        m = spow[matmul(matmul(nrm, s), INV[nrm])]
        expo[nrm] = m
        for k in range(7):
            if matmul(matmul(nrm, spower(k)), INV[nrm]) != spower((k * m) % 7):
                gen_indep = False
    checks["exponents_in_frobenius_orbit_124"] = set(expo.values()) == {1, 2, 4}
    checks["exponent_generator_independent"] = gen_indep

    # ---- isolation: transporters between C7 and every other object empty --
    subs = fixed_sector_subgroups()
    orders = sorted(len(subs[nm]) for nm in subs)
    checks["object_orders"] = orders == [2, 3, 4, 4, 4, 6, 7, 8]
    iso_ok = True
    for nm, A in subs.items():
        if len(A) == 7:
            continue
        # Hom(other -> C7): g A g^-1 <= Sigma needs |A| | 7
        t1 = [g for g in G if all(
            matmul(matmul(g, a), INV[g]) in Sset for a in A)]
        # Hom(C7 -> other)
        Aset = frozenset(A)
        t2 = [g for g in G if all(
            matmul(matmul(g, c), INV[g]) in Aset for c in Sigma)]
        if t1 or t2:
            iso_ok = False
    checks["singer_object_isolated_fresh_transporters"] = iso_ok

    # ---- Hom(C7,C7) = N, three cosets, cyclic composition ----
    trans = [g for g in G if all(
        matmul(matmul(g, c), INV[g]) in Sset for c in Sigma)]
    checks["endo_transporter_is_normaliser"] = sorted(trans) == sorted(N)
    cosets = set(frozenset(matmul(x_, g) for x_ in Sigma) for g in trans)
    checks["three_endomorphisms"] = len(cosets) == 3

    # ---- St^Sigma: fixed sublattice, rank 2, saturated ----
    Ps = PERM[s]
    PmI = zeros(21, 21)
    for i in range(21):
        PmI[Ps[i]][i] += 1
        PmI[i][i] -= 1
    stacked = bnd + PmI
    B_cols, _ = kernel_basis(stacked)
    checks["St_sigma_rank_2"] = len(B_cols) == 2
    # B_cols inside Steinberg lattice: each is a cycle vector fixed by s

    # ---- Frobenius matrix on St^Sigma, from EVERY exponent-2 element ----
    frob_mats = set()
    for n0 in [g for g in N if expo[g] == 2]:
        p0 = PERM[n0]
        cols = []
        for bcol in B_cols:
            v = [0] * 21
            for i in range(21):
                v[p0[i]] = bcol[i]
            sol = solve_exact(B_cols, v)
            assert sol is not None and all(f.denominator == 1 for f in sol)
            cols.append([int(f) for f in sol])
        Ast = [[cols[j][i] for j in range(2)] for i in range(2)]
        frob_mats.add(tuple(map(tuple, Ast)))
    checks["frobenius_wellDefined_on_cosets"] = len(frob_mats) == 1
    Ast = [list(r) for r in next(iter(frob_mats))]
    A2st = mat_mul(Ast, Ast)
    checks["frobenius_eisenstein_on_actual_lattice"] = (
        is_zero(mat_add(mat_add(I2, Ast), A2st)))

    # GL(2,Z)-conjugate to the paper's stated matrix (or its square, i.e. the
    # other primitive root -- both present Z[zeta_3])
    conj_found = None
    rng = range(-3, 4)
    for p in rng:
        for q in rng:
            for r_ in rng:
                for s_ in rng:
                    if p * s_ - q * r_ not in (1, -1):
                        continue
                    P = [[p, q], [r_, s_]]
                    L = mat_mul(P, Ast)
                    if L == mat_mul(A_FROB, P):
                        conj_found = ("A_frob", P)
                    elif L == mat_mul(mat_mul(A_FROB, A_FROB), P):
                        conj_found = conj_found or ("A_frob^2", P)
    checks["actual_frobenius_conjugate_to_stated"] = conj_found is not None
    return Ast, conj_found


# ===========================================================================
# main
# ===========================================================================

def main():
    checks = {}

    resolution_exactness(checks)

    res_comp = periodic_cohomology(A_COMP, "companion", checks)
    res_frob = periodic_cohomology(A_FROB, "paper-frobenius", checks)

    bar_comp = bar_cohomology(A_COMP, "companion", checks)
    bar_frob = bar_cohomology(A_FROB, "paper-frobenius", checks)

    checks["periodic_equals_bar_both_presentations"] = (
        res_comp == bar_comp == res_frob == bar_frob)

    conj = gl2z_conjugacy(checks)

    Ast, conj_found = actual_component(checks)
    res_st = periodic_cohomology(Ast, "actual-St-sigma", checks)
    bar_st = bar_cohomology(Ast, "actual-St-sigma", checks)
    checks["actual_component_same_cohomology"] = (
        res_st == bar_st == res_comp)

    print("=== twin_h4_1: H4.1 localisation (adversarial twin) ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    print()
    print(f"  H^0..H^4 (periodic, companion)      : {res_comp}")
    print(f"  H^0..H^4 (periodic, paper Frobenius): {res_frob}")
    print(f"  H^0..H^4 (bar,      companion)      : {bar_comp}")
    print(f"  H^0..H^4 (bar,      paper Frobenius): {bar_frob}")
    print(f"  H^0..H^4 (both,     actual St^Sigma): {res_st}")
    print(f"  actual Frobenius matrix on fresh St^Sigma basis: {Ast}")
    print(f"  GL(2,Z) conjugacies found: comp~frob {conj};"
          f" actual~stated {conj_found}")
    print()
    print("VERDICT NOTES (component argument):")
    print("""\
  Claim: splitting + certified total H^3 = Z/3 forces the 7-object
  component's H^3 to vanish.  Status: THEOREM given the paper's certs
  PLUS one elementary formal lemma, as follows.
    (i)   cert_3_3 certifies Hom(C7, X) = Hom(X, C7) = 0 for all X != C7
          (reproduced here by fresh transporter enumeration; it is also
          forced by Lagrange since the other object orders 2,3,4,4,4,6,8
          are not divisible by / do not divide 7).
    (ii)  FORMAL LEMMA (hand-provable, no computation): if a category is a
          disjoint union C = C' ⊔ C'' (no morphisms either way), every
          composable k-chain lies wholly in one part, so the functor-
          cohomology cochain complex splits as a direct sum IN EVERY
          DEGREE, and H^k(C) = H^k(C') (+) H^k(C'') for all k.  NOTE: the
          paper's certs only check block-splitting of d^0, d^1, d^2; the
          degree-3 additivity needs d^3 to split as well, which is exactly
          what this lemma supplies from (i).  Nothing further is needed.
    (iii) cert_3_4 certifies H^3(C; St_Z) = Z/3 exactly: the nonzero
          invariant factors of d^2 are (1^1055, 3) (exact, all primes) and
          the free rank is squeezed to 0 by rank_P(d^3) = 6964 (a LOWER
          bound for rank_Q d^3 valid at any prime) + im d^2 <= ker d^3
          + rank d^2 = 1056 = 8020 - 6964.
    (iv)  the Singer component is the one-object groupoid BC_3 = B Gal(F_8/F_2)
          with coefficient module (St^Sigma, Frobenius); its functor
          cohomology is group cohomology H^*(C_3; Z[zeta_3]) -- verified here
          DIRECTLY by the bar complex (no comparison theorem needed), giving
          H^3 = Z/3 exactly on three presentations of the module.
    (v)   Z/3 = Z/3 (+) X with X finitely generated forces X = 0
          (free rank 0 + order count 3 = 3*|X|).
  Hence H^3(7-object component) = 0 and the total class is carried by
  the Galois component, where it is explicit: H^3(C_3; Z[zeta_3]) =
  coker(zeta_3 - 1) = Z[zeta_3]/(1 - zeta_3) = Z/3 (norm operator == 0).""")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
