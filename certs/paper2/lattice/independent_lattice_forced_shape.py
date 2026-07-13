#!/usr/bin/env python3
"""ADVERSARIAL TWIN for claim 1.4 — part (1): FORCED SHAPE of the trace-lifted form.

Fresh code written against the STATEMENT only.  The primary scripts
cert_lattice_forced_gram.py / cert_lattice_salem_deformation.py were NOT read.  The 36
charged Coxeter returns are reconstructed from the paper's cert_7_1
construction (three unit attachments to the forced affine A2 form,
conjugated by J = diag(1,-1,1,1); all 24 Coxeter words per attachment).
No project helpers are imported; everything below is self-contained
exact integer / Fraction arithmetic.

STATEMENT UNDER TEST (pre-registered, from the twin brief):

  For each charged Coxeter return M with source Cartan C, put
  X = M + M^{-1}.  Then X is an integer matrix with X^2 = X + 5, so
  (Z^4, X) is a module over O = Z[z], z = (1+sqrt21)/2, and Q^4 is a
  2-dimensional vector space over F0 = Q(sqrt21) (z acts as X).

  (1a) THREE-LINE LEMMA.  There is a UNIQUE F0-bilinear form theta on
       Q^4 with Tr_{F0/Q} o theta = C.  Proof shape being verified:
         L1  the trace pairing (x,y) -> Tr_{F0/Q}(xy) on F0 is
             nondegenerate: Gram in {1, z} is [[2,1],[1,11]], det 21 != 0
             (Tr 1 = 2, Tr z = 1, Tr z^2 = Tr(z+5) = 11);
         L2  hence theta(u,w) = a(u,w) + b(u,w) z is pinned pointwise by
             2a + b = C(u,w)  and  a + 11b = C(Xu,w)
             (the second line is the trace condition applied to (Xu,w),
             using F0-bilinearity theta(Xu,w) = z theta(u,w));
         L3  writing theta = A + Bz (A,B rational matrices), the
             constraints read  2A + B = C,  X^T A = 5B,  X^T B = A + B,
             which force (X^T + 10 I) A = 5 C; det(X^T + 10I) =
             N_{F0/Q}(z+10)^2 = 105^2 != 0, so A (hence B) is unique.
       Symmetry and M-invariance of theta are NOT imposed: they FOLLOW
       (from C = C^T, X^T C = C X, M^T C M = C, MX = XM) and are checked.

  (1b) SHAPE.  For ANY v such that {v, Mv} is an F0-basis of Q^4, the
       Gram matrix of theta in {v, Mv} is gamma_v * [[2, z], [z, 2]]
       (i.e. theta(Mv,Mv) = theta(v,v) and 2 theta(v,Mv) = z theta(v,v)).

  (1c) UNIFORM gamma.  For each of the 36 returns there is a lattice
       O-basis {v, Mv} of (Z^4, X) (i.e. {v, Xv, Mv, XMv} is a Z-basis)
       with gamma_v = gamma* = (13 - 5z)/21, and the stated identity
       sqrt21 * gamma* = -1/eps holds, eps = (5+sqrt21)/2 = 2 + z
       (equivalently (2z-1) gamma* = z - 3 and (2+z)(3-z) = 1).

Run:
  python3 independent_lattice_forced_shape.py    (cwd = this directory)
"""
from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction

N = 4

# ---------------------------------------------------------------- matrices
def mm(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(N))
                       for j in range(N)) for i in range(N))


def mv(A, v):
    return tuple(sum(A[i][k] * v[k] for k in range(N)) for i in range(N))


def tp(A):
    return tuple(tuple(A[j][i] for j in range(N)) for i in range(N))


def madd(A, B):
    return tuple(tuple(A[i][j] + B[i][j] for j in range(N)) for i in range(N))


def sm(c, A):
    return tuple(tuple(c * A[i][j] for j in range(N)) for i in range(N))


IDN = tuple(tuple(1 if i == j else 0 for j in range(N)) for i in range(N))


def det4(A):
    tot = 0
    for perm in itertools.permutations(range(N)):
        inv = sum(1 for i in range(N) for j in range(i + 1, N)
                  if perm[i] > perm[j])
        term = A[0][perm[0]] * A[1][perm[1]] * A[2][perm[2]] * A[3][perm[3]]
        tot += -term if inv % 2 else term
    return tot


def charpoly(A):
    """Faddeev-LeVerrier; returns [1, c1, c2, c3, c4] exactly."""
    Mcur = IDN
    cs = []
    for k in range(1, N + 1):
        AM = mm(A, Mcur)
        ck = Fraction(-sum(AM[i][i] for i in range(N)), k)
        cs.append(ck)
        Mcur = madd(AM, sm(ck, IDN))
    return [1] + cs


def qf(A, u, w):
    return sum(u[i] * A[i][j] * w[j] for i in range(N) for j in range(N))


def cols(*vs):
    return tuple(tuple(v[i] for v in vs) for i in range(N))


def inv_frac(A):
    n = N
    W = [[Fraction(A[i][j]) for j in range(n)]
         + [Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if W[r][col] != 0)
        W[col], W[piv] = W[piv], W[col]
        pv = W[col][col]
        W[col] = [x / pv for x in W[col]]
        for r in range(n):
            if r != col and W[r][col] != 0:
                f = W[r][col]
                W[r] = [a - f * b for a, b in zip(W[r], W[col])]
    return tuple(tuple(W[i][n + j] for j in range(n)) for i in range(n))


# ------------------------------------------------- F0 = Q(z), z^2 = z + 5
# elements are pairs (a, b) meaning a + b z
def f0_mul(x, y):
    a, b = x
    c, d = y
    return (a * c + 5 * b * d, a * d + b * c + b * d)


def f0_z_times(x):
    a, b = x
    return (5 * b, a + b)


# ------------------------------------------------- cert_7_1 construction
def build_cartans():
    J = tuple(tuple((-1 if (i == 1 and j == 1) else (1 if i == j else 0))
                    for j in range(N)) for i in range(N))
    carts = []
    for i in range(3):
        C = [[2, -1, -1, 0], [-1, 2, -1, 0], [-1, -1, 2, 0], [0, 0, 0, 2]]
        C[i][3] = -1
        C[3][i] = -1
        Ct = tuple(tuple(r) for r in C)
        carts.append(mm(mm(J, Ct), J))
    return carts


def reflections(C):
    out = []
    for i in range(N):
        S = [[1 if a == b else 0 for b in range(N)] for a in range(N)]
        for j in range(N):
            S[i][j] -= C[i][j]
        out.append(tuple(tuple(r) for r in S))
    return out


SALEM = [1, -1, -3, -1, 1]  # t^4 - t^3 - 3t^2 - t + 1


def main():
    checks = {}

    carts = build_cartans()
    checks["three_attachment_cartans_det_-3"] = all(
        det4(C) == -3 for C in carts)
    checks["reflections_preserve_cartan"] = all(
        mm(mm(tp(S), C), S) == C for C in carts for S in reflections(C))

    ordered = []
    for ci, C in enumerate(carts):
        refs = reflections(C)
        for order in itertools.permutations(range(N)):
            M = IDN
            for i in order:
                M = mm(M, refs[i])
            ordered.append((ci, M))
    checks["72_ordered_returns"] = len(ordered) == 72

    distinct_mats = Counter(M for _, M in ordered)
    checks["36_distinct_matrices"] = len(distinct_mats) == 36
    checks["multiplicity_profile_12_12_12"] = (
        dict(Counter(distinct_mats.values())) == {1: 12, 2: 12, 3: 12})

    # incidences = distinct (source-Cartan, matrix) pairs
    incid = sorted(set(ordered))
    checks["incidences_count_36_one_source_cartan_each"] = (
        len(incid) == 36
        and len(set(M for _, M in incid)) == 36)

    ok_cart = ok_poly = ok_det1 = True
    ok_X = ok_comm = ok_selfadj = True
    for ci, M in incid:
        C = carts[ci]
        if mm(mm(tp(M), C), M) != C:
            ok_cart = False
        if charpoly(M) != SALEM:
            ok_poly = False
        if det4(M) != 1:
            ok_det1 = False
        # inverse from f(M)=0:  M^{-1} = -M^3 + M^2 + 3M + I
        M2 = mm(M, M)
        M3 = mm(M2, M)
        Minv = madd(madd(sm(-1, M3), M2), madd(sm(3, M), IDN))
        if mm(M, Minv) != IDN:
            ok_det1 = False
        X = madd(M, Minv)
        if mm(X, X) != madd(X, sm(5, IDN)):
            ok_X = False
        if mm(M, X) != mm(X, M):
            ok_comm = False
        if mm(tp(X), C) != mm(C, X):
            ok_selfadj = False
    checks["returns_preserve_source_cartan"] = ok_cart
    checks["salem_charpoly_all_36"] = ok_poly
    checks["det_1_and_poly_inverse_all_36"] = ok_det1
    checks["X_integral_X^2=X+5_all_36"] = ok_X
    checks["MX=XM_all_36"] = ok_comm
    checks["X_C-selfadjoint_all_36"] = ok_selfadj

    # ---------------- three-line lemma: L1 (nondegenerate trace pairing)
    # Tr 1 = 2, Tr z = 1, Tr z^2 = 11; Gram [[2,1],[1,11]], det 21
    checks["L1_trace_pairing_gram_det_21"] = (2 * 11 - 1 * 1) == 21

    # ---------------- per return: build theta = A + B z and verify lemma
    gamma_star = (Fraction(13, 21), Fraction(-5, 21))       # (13 - 5z)/21
    two_gamma = (Fraction(26, 21), Fraction(-10, 21))
    z_gamma = f0_z_times(gamma_star)                        # (8z - 25)/21

    # identity  sqrt21 * gamma* = -1/eps  in exact F0 arithmetic:
    sqrt21 = (-1, 2)                # 2z - 1
    eps = (2, 1)                    # 2 + z
    checks["sqrt21_squared_is_21"] = f0_mul(sqrt21, sqrt21) == (21, 0)
    checks["eps_times_(3-z)_is_1"] = f0_mul(eps, (3, -1)) == (1, 0)
    checks["sqrt21_gamma_star_equals_minus_inv_eps"] = (
        f0_mul(sqrt21, gamma_star) == (-3, 1))              # z - 3 = -(3-z)

    ok_lemma = True
    ok_shape = True
    found_v = {}
    shape_samples = 0
    for ci, M in incid:
        C = carts[ci]
        M2 = mm(M, M)
        M3 = mm(M2, M)
        Minv = madd(madd(sm(-1, M3), M2), madd(sm(3, M), IDN))
        X = madd(M, Minv)
        Xt = tp(X)

        # L3: unique solution
        D = madd(Xt, sm(10, IDN))
        if det4(D) != 11025:                    # 105^2
            ok_lemma = False
        A = mm(inv_frac(D), sm(Fraction(5), C))
        B = madd(sm(Fraction(1), C), sm(Fraction(-2), A))
        # trace condition, F0-bilinearity in BOTH slots
        if madd(sm(2, A), B) != tuple(tuple(Fraction(x) for x in r)
                                      for r in C):
            ok_lemma = False
        if mm(Xt, A) != sm(Fraction(5), B) or mm(Xt, B) != madd(A, B):
            ok_lemma = False
        if mm(A, X) != sm(Fraction(5), B) or mm(B, X) != madd(A, B):
            ok_lemma = False
        # symmetry + M-invariance are CONSEQUENCES; verify
        if tp(A) != A or tp(B) != B:
            ok_lemma = False
        if mm(mm(tp(M), A), M) != A or mm(mm(tp(M), B), M) != B:
            ok_lemma = False

        # ---- (1b) shape for ALL F0-bases {v, Mv} from a sample box
        for v in itertools.product(range(-1, 2), repeat=N):
            if v == (0, 0, 0, 0):
                continue
            Xv, Mvv = mv(X, v), mv(M, v)
            XMv = mv(X, Mvv)
            if det4(cols(v, Xv, Mvv, XMv)) == 0:
                continue        # {v, Mv} not an F0-basis
            tvv = (qf(A, v, v), qf(B, v, v))
            tvM = (qf(A, v, Mvv), qf(B, v, Mvv))
            tMM = (qf(A, Mvv, Mvv), qf(B, Mvv, Mvv))
            if tMM != tvv:
                ok_shape = False
            if (2 * tvM[0], 2 * tvM[1]) != f0_z_times(tvv):
                ok_shape = False
            shape_samples += 1

        # ---- (1c) uniform gamma: search a lattice O-basis with gamma*
        # integer filters:  Tr theta(v,v) = v^T C v = 2
        #                   Tr z theta(v,v) = v^T C X v = -4
        got = None
        for r in (2, 3, 4):
            for v in itertools.product(range(-r, r + 1), repeat=N):
                if v == (0, 0, 0, 0):
                    continue
                if qf(C, v, v) != 2:
                    continue
                Xv = mv(X, v)
                if qf(C, v, Xv) != -4:
                    continue
                Mvv = mv(M, v)
                XMv = mv(X, Mvv)
                if det4(cols(v, Xv, Mvv, XMv)) not in (1, -1):
                    continue
                tvv = (qf(A, v, v), qf(B, v, v))
                tvM = (qf(A, v, Mvv), qf(B, v, Mvv))
                tMM = (qf(A, Mvv, Mvv), qf(B, Mvv, Mvv))
                if tvv == two_gamma and tMM == two_gamma and tvM == z_gamma:
                    got = v
                    break
            if got:
                break
        found_v[(ci, tuple(map(tuple, M)))] = got

    checks["L2_L3_theta_unique_symmetric_M-invariant_all_36"] = ok_lemma
    checks["shape_gamma_v_[[2,z],[z,2]]_all_bases_sampled"] = (
        ok_shape and shape_samples > 0)
    checks["uniform_gamma_star_O-basis_found_all_36"] = all(
        v is not None for v in found_v.values())

    print("=== independent_lattice_forced_shape (adversarial, fresh) ===")
    print(f"    shape-lemma F0-bases sampled exactly: {shape_samples}")
    ex = [(k[0], v) for k, v in list(found_v.items())[:6]]
    print(f"    example (cartan_idx, v) with gamma_v = gamma*: {ex}")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
