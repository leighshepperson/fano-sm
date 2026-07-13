#!/usr/bin/env python3
"""Adversarial fresh re-verification of v9_galois.py.

Imports ONLY the complex (transporter_category.build) and the primitive
geometry (v1_geometry, EDGES). All Galois logic, all integer linear algebra
(kernel, SNF-with-transforms, integer solving) is rebuilt from scratch here,
with a different SNF pivot path than intlinalg.py.
"""
from __future__ import annotations

import itertools
import random
import sys
import time

import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from group import all_gl3f2, matmul, apply, ID, order_of, EDGES, EDGE_INDEX
from category import build

random.seed(20260710)
T0 = time.time()
checks = {}


def ck(name, val):
    checks[name] = bool(val)
    print(f"  [{'PASS' if val else 'FAIL'}] {name}   (t={time.time()-T0:.0f}s)", flush=True)


# =====================================================================
# fresh integer linear algebra
# =====================================================================
def kernel_int(A):
    """Z-basis (sympy n x k) of the full integer kernel {x in Z^n : A x = 0}.

    Row-reduce [A^T | I] over Z with unimodular row ops; rows whose A^T-part
    is zero give the kernel basis. The integer kernel is saturated by nature.
    """
    m, n = A.shape
    AL = A.tolist()
    R = [[int(AL[i][j]) for i in range(m)] for j in range(n)]  # R[j] = col_j(A)
    T = [[1 if i == j else 0 for i in range(n)] for j in range(n)]
    used = set()
    for col in range(m):
        rows = [r for r in range(n) if r not in used and R[r][col] != 0]
        if not rows:
            continue
        while len(rows) > 1:
            rows.sort(key=lambda r: abs(R[r][col]))
            r0 = rows[0]
            p = R[r0][col]
            for r in rows[1:]:
                q = R[r][col] // p
                if q:
                    Rr, R0 = R[r], R[r0]
                    R[r] = [a - q * b for a, b in zip(Rr, R0)]
                    Tr, Tt0 = T[r], T[r0]
                    T[r] = [a - q * b for a, b in zip(Tr, Tt0)]
            rows = [r for r in rows if R[r][col] != 0]
        used.add(rows[0])
    free = [r for r in range(n) if r not in used]
    assert all(all(v == 0 for v in R[r]) for r in free), "kernel rows not clean"
    if not free:
        return sp.zeros(n, 0)
    return sp.Matrix([[T[r][i] for r in free] for i in range(n)])


def snf_t(Ain):
    """Fresh SNF with transforms: U*A*V = S, U,V unimodular.

    Pivot choice: LAST occurrence of the minimal-absolute entry, reversed
    clearing order (a deliberately different path from intlinalg.py).
    """
    A = [[int(x) for x in row] for row in sp.Matrix(Ain).tolist()]
    m = len(A)
    n = len(A[0]) if m else 0
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    V = [[1 if i == j else 0 for j in range(n)] for i in range(n)]

    def row_add(i, j, q):
        A[i] = [a + q * b for a, b in zip(A[i], A[j])]
        U[i] = [a + q * b for a, b in zip(U[i], U[j])]

    def col_add(i, j, q):
        for r in range(m):
            A[r][i] += q * A[r][j]
        for r in range(n):
            V[r][i] += q * V[r][j]

    def row_swap(i, j):
        A[i], A[j] = A[j], A[i]
        U[i], U[j] = U[j], U[i]

    def col_swap(i, j):
        for r in range(m):
            A[r][i], A[r][j] = A[r][j], A[r][i]
        for r in range(n):
            V[r][i], V[r][j] = V[r][j], V[r][i]

    t = 0
    while t < min(m, n):
        best = None
        for i in range(m - 1, t - 1, -1):
            for j in range(n - 1, t - 1, -1):
                v = A[i][j]
                if v and (best is None or abs(v) < abs(A[best[0]][best[1]])):
                    best = (i, j)
        if best is None:
            break
        while True:
            bi, bj = best
            if bi != t:
                row_swap(t, bi)
            if bj != t:
                col_swap(t, bj)
            piv = A[t][t]
            for i in range(m - 1, t, -1):
                if A[i][t]:
                    row_add(i, t, -(A[i][t] // piv))
            for j in range(n - 1, t, -1):
                if A[t][j]:
                    col_add(j, t, -(A[t][j] // piv))
            resid = [(i, t) for i in range(t + 1, m) if A[i][t]] + \
                    [(t, j) for j in range(t + 1, n) if A[t][j]]
            if resid:
                best = min(resid, key=lambda ij: abs(A[ij[0]][ij[1]]))
                continue
            bad = None
            for i in range(t + 1, m):
                for j in range(t + 1, n):
                    if A[i][j] % A[t][t] != 0:
                        bad = (i, j)
                        break
                if bad:
                    break
            if bad is None:
                break
            row_add(t, bad[0], 1)
            best = (t, t)
        if A[t][t] < 0:
            A[t] = [-x for x in A[t]]
            U[t] = [-x for x in U[t]]
        t += 1
    return sp.Matrix(U), sp.Matrix(A), sp.Matrix(V)


def smith_factors(Amat):
    _, S, _ = snf_t(Amat)
    return [int(S[i, i]) for i in range(min(S.shape)) if S[i, i] != 0]


def int_solve(A, b):
    """One integer solution x of A x = b, or None if no integral solution.

    Via the integer kernel of [A | -b]: a solution corresponds to a kernel
    vector with last coordinate 1; exists iff gcd of last coords is 1.
    """
    n = A.cols
    M = A.row_join(-b)
    K = kernel_int(M)
    if K.cols == 0:
        return sp.zeros(n, 1) if b.is_zero_matrix else None
    g = 0
    w = sp.zeros(n + 1, 1)
    for j in range(K.cols):
        lj = int(K[n, j])
        if lj == 0:
            continue
        u, v, gn = sp.gcdex(g, lj)
        w = int(u) * w + int(v) * K[:, j]
        g = int(gn)
        if abs(g) == 1:
            break
    if g == 0:
        return sp.zeros(n, 1) if b.is_zero_matrix else None
    if abs(g) != 1:
        return None
    if g == -1:
        w = -w
    assert w[n, 0] == 1
    x = w[:n, :]
    assert (A * x - b).is_zero_matrix
    return x


# self-test of the fresh SNF against sympy's smith_normal_form
def _selftest():
    for trial in range(6):
        m, n = random.choice([(4, 6), (6, 4), (5, 5)])
        M = sp.Matrix([[random.randint(-4, 4) for _ in range(n)] for _ in range(m)])
        U, S, V = snf_t(M)
        assert U * M * V == S
        assert abs(U.det()) == 1 and abs(V.det()) == 1
        mine = [abs(int(S[i, i])) for i in range(min(m, n)) if S[i, i] != 0]
        ref = smith_normal_form(M, domain=sp.ZZ)
        theirs = [abs(int(ref[i, i])) for i in range(min(ref.shape)) if ref[i, i] != 0]
        assert sorted(mine) == sorted(theirs), (mine, theirs)
        # kernel test
        K = kernel_int(M)
        assert (M * K).is_zero_matrix
        assert K.cols == n - M.rank()


_selftest()
print("fresh linear algebra self-test OK", flush=True)

# =====================================================================
# build the complex (imported machinery -- the claim is about THIS complex)
# =====================================================================
data = build()
sub, basis, dim, morph = data["sub"], data["basis"], data["dim"], data["morph"]
d0, d1 = data["d0"], data["d1"]
NAMES = data["names"]
C0, C1, C2, C1i = data["C0"], data["C1"], data["C2"], data["C1i"]
print(f"complex built: d0 {d0.shape}, d1 {d1.shape}  (t={time.time()-T0:.0f}s)", flush=True)

ck("shapes_d0_164x16_d1_1200x164", d0.shape == (164, 16) and d1.shape == (1200, 164))

# fresh d1*d0 == 0 check (list arithmetic)
d0L = [[int(x) for x in row] for row in d0.tolist()]
d1L = [[int(x) for x in row] for row in d1.tolist()]
ok = True
for row in d1L:
    nz = [(j, v) for j, v in enumerate(row) if v]
    for c in range(16):
        if sum(v * d0L[j][c] for j, v in nz) != 0:
            ok = False
            break
    if not ok:
        break
ck("d1_compose_d0_is_zero", ok)

G = all_gl3f2()
ck("group_order_168", len(G) == 168)
INVm = {}
for g in G:
    x, o = ID, order_of(g)
    for _ in range(o - 1):
        x = matmul(x, g)
    INVm[g] = x
ck("fresh_inverses_ok", all(matmul(g, INVm[g]) == ID for g in G))

# =====================================================================
# (1) Singer normaliser: order 21, powers {1,2,4}, canonicity
# =====================================================================
Sigma = set(sub["C7 Singer"])
ck("Sigma_order_7_all_gens", len(Sigma) == 7 and all(order_of(s) == 7 for s in Sigma if s != ID))
N = [g for g in G if {matmul(matmul(g, c), INVm[g]) for c in Sigma} == Sigma]
Cz = [g for g in N if all(matmul(g, c) == matmul(c, g) for c in Sigma)]
ck("normaliser_order_21", len(N) == 21)
ck("centraliser_equals_Sigma", sorted(Cz) == sorted(Sigma))

gens = [s for s in Sigma if s != ID]


def powmap(s):
    spow, x = {}, ID
    for k in range(7):
        spow[x] = k
        x = matmul(x, s)
    return {n: spow[matmul(matmul(n, s), INVm[n])] for n in N}


maps = [powmap(s) for s in gens]
nu = maps[0]
ck("power_map_independent_of_generator_all6", all(mp == nu for mp in maps))
ck("powers_exactly_1_2_4", set(nu.values()) == {1, 2, 4})
ck("nu_is_homomorphism", all(
    nu[matmul(n1, n2)] == (nu[n1] * nu[n2]) % 7 for n1 in N for n2 in N))
ck("kernel_nu_is_Sigma", sorted(n for n in N if nu[n] == 1) == sorted(Sigma))
# {1,2,4} is THE unique order-3 subgroup of (Z/7)^* (canonicity of Gal target)
subs3 = [frozenset(pow(a, k, 7) for k in range(3)) for a in range(1, 7)
         if pow(a, 3, 7) == 1 and a != 1]
ck("unique_order3_subgroup_of_F7star_is_124", set(subs3) == {frozenset({1, 2, 4})})

# a conjugate Singer subgroup behaves identically (independence of the torus)
g0 = next(g for g in G if g not in N)
Sigma2 = {matmul(matmul(g0, c), INVm[g0]) for c in Sigma}
N2 = [g for g in G if {matmul(matmul(g, c), INVm[g]) for c in Sigma2} == Sigma2]
s2 = next(s for s in Sigma2 if s != ID)
spow2, x = {}, ID
for k in range(7):
    spow2[x] = k
    x = matmul(x, s2)
nu2 = {n: spow2[matmul(matmul(n, s2), INVm[n])] for n in N2}
ck("conjugate_singer_same_galois_powers", len(N2) == 21 and set(nu2.values()) == {1, 2, 4})

# =====================================================================
# (2) Frobenius on St^Sigma: integral, coset-constant, Eisenstein
# =====================================================================
B = basis["C7 Singer"]
ck("St_Sigma_rank_2", B.shape == (21, 2))


def eperm(g):
    return [EDGE_INDEX[(apply(g, p), frozenset(apply(g, q) for q in L))]
            for (p, L) in EDGES]


def act(h):
    """Matrix of v -> P_h v on the column lattice of B; None if not integral."""
    pe = eperm(h)
    cols = []
    for k in range(2):
        w = sp.zeros(21, 1)
        for i in range(21):
            w[pe[i], 0] = B[i, k]
        sol, params = B.gauss_jordan_solve(w)
        if params.rows > 0:
            return None
        if any(sp.Rational(x).q != 1 for x in sol):
            return None
        cols.append(sol)
    return sp.Matrix.hstack(*cols)


Amap = {n: act(n) for n in N}
ck("action_integral_for_all_21_normaliser_elements", all(v is not None for v in Amap.values()))
ck("Sigma_acts_trivially_on_fixed_lattice", all(Amap[s] == sp.eye(2) for s in Sigma))
by_pow = {}
coset_const = True
for n in N:
    m = nu[n]
    if m in by_pow and by_pow[m] != Amap[n]:
        coset_const = False
    by_pow[m] = Amap[n]
ck("matrix_depends_only_on_frobenius_power", coset_const)
ck("three_distinct_matrices", len({tuple(by_pow[m]) for m in (1, 2, 4)}) == 3)
ck("power1_gives_identity", by_pow[1] == sp.eye(2))
A2m, A4m = by_pow[2], by_pow[4]
I2 = sp.eye(2)
ck("eisenstein_A2", (A2m ** 2 + A2m + I2).is_zero_matrix and A2m ** 3 == I2 and A2m != I2)
ck("eisenstein_A4", (A4m ** 2 + A4m + I2).is_zero_matrix and A4m ** 3 == I2 and A4m != I2)
ck("A4_is_A2_squared", A4m == A2m ** 2 and (A2m * A4m) == I2)
ck("action_is_homomorphism_N_to_GL2Z",
   all(Amap[matmul(n1, n2)] == Amap[n1] * Amap[n2] for n1 in N for n2 in N))

# the three CATEGORICAL morphisms give exactly {I, A, A^2} (contravariant F(g)=act(g^-1))
smors = morph[("C7 Singer", "C7 Singer")]
ck("Hom_C7_C7_has_3_morphisms", len(smors) == 3 and len(N) // len(Sigma) == 3)
Ffresh = {g: act(INVm[g]) for g in smors}
ck("coset_reps_give_I_A_A2",
   {tuple(Ffresh[g]) for g in smors} == {tuple(I2), tuple(A2m), tuple(A4m)})
# every element of each coset gives the same F (coset-representative independence)
rep_indep = True
for g in smors:
    coset = [matmul(b_, g) for b_ in Sigma]
    if any(act(INVm[x]) != Ffresh[g] for x in coset):
        rep_indep = False
ck("F_independent_of_coset_representative", rep_indep)

A = A2m  # "the" Frobenius matrix (nu=2)
ck("det_A_minus_I_is_pm3", abs(int((A - I2).det())) == 3)
ck("snf_A_minus_I_is_1_3", smith_factors(A - I2) == [1, 3])
ck("no_fixed_vectors_H0_0", kernel_int(A - I2).cols == 0)
Nrm = I2 + A + A ** 2
ck("norm_element_acts_as_zero", Nrm.is_zero_matrix)
# St^Sigma is a FREE rank-1 Z[zeta_3]-module: some v with {v, Av} unimodular
free_ok = any(
    abs(int(sp.Matrix.hstack(sp.Matrix([a, b]), A * sp.Matrix([a, b])).det())) == 1
    for a in range(-3, 4) for b in range(-3, 4))
ck("St_Sigma_free_rank1_over_Z_zeta3", free_ok)

# =====================================================================
# (3) Singer subcomplex: direct summand, matches bar complex, H^1 = Z/3
# =====================================================================
sing0 = [i for i, (a, _) in enumerate(C0) if a == "C7 Singer"]
other0 = [i for i in range(len(C0)) if i not in sing0]
sing1 = [i for i, (m, _) in enumerate(C1) if m[0] == "C7 Singer" and m[1] == "C7 Singer"]
other1 = [i for i in range(len(C1)) if i not in sing1]
sing2 = [i for i, (pair, _) in enumerate(C2)
         if pair[0][0] == pair[0][1] == pair[1][1] == "C7 Singer"]
other2 = [i for i in range(len(C2)) if i not in sing2]
ck("block_sizes_2_6_18", (len(sing0), len(sing1), len(sing2)) == (2, 6, 18))

# Singer is a CONNECTED COMPONENT of the category: no cross morphisms at all
ck("no_morphisms_into_singer", all(
    len(morph[(a, "C7 Singer")]) == 0 for a in NAMES if a != "C7 Singer"))
ck("no_morphisms_out_of_singer", all(
    len(morph[("C7 Singer", b)]) == 0 for b in NAMES if b != "C7 Singer"))
# hence BOTH off-diagonal blocks vanish: inclusion AND projection are chain maps
ck("d0_block_sing_rows_other_cols_zero",
   all(d0L[r][j] == 0 for r in sing1 for j in other0))
ck("d0_block_other_rows_sing_cols_zero",
   all(d0L[r][j] == 0 for r in other1 for j in sing0))
ck("d1_block_sing_rows_other_cols_zero",
   all(d1L[r][j] == 0 for r in sing2 for j in other1))
ck("d1_block_other_rows_sing_cols_zero",
   all(d1L[r][j] == 0 for r in other2 for j in sing1))

d0s = d0.extract(sing1, sing0)
d1s = d1.extract(sing2, sing1)

# structural identity: extracted subcomplex IS the unnormalized bar complex
pos0 = {c: k for k, c in enumerate(sing0)}
pos1 = {c: k for k, c in enumerate(sing1)}
C0i = {t: n for n, t in enumerate(C0)}


def comp_rep(g1, g2):
    """Fresh composite representative: the rep of the coset Sigma*(g2 g1)."""
    key = frozenset(matmul(x, matmul(g2, g1)) for x in Sigma)
    for g in smors:
        if frozenset(matmul(x, g) for x in Sigma) == key:
            return g
    raise RuntimeError("no composite rep")


exp_d0s = sp.zeros(len(sing1), 2)
for rp, c1idx in enumerate(sing1):
    (a, b, g), i = C1[c1idx]
    F = Ffresh[g]
    for j in range(2):
        exp_d0s[rp, pos0[C0i[(b, j)]]] += F[i, j]
    exp_d0s[rp, pos0[C0i[(a, i)]]] += -1
ck("d0s_matches_bar_formula_Fg_minus_I", exp_d0s == d0s)

exp_d1s = sp.zeros(len(sing2), 6)
for rp, c2idx in enumerate(sing2):
    (pair, i) = C2[c2idx]
    (a, b, g1), (_, c, g2) = pair
    F1 = Ffresh[g1]
    for j in range(2):
        exp_d1s[rp, pos1[C1i[((b, c, g2), j)]]] += F1[i, j]
    exp_d1s[rp, pos1[C1i[((a, c, comp_rep(g1, g2)), i)]]] += -1
    exp_d1s[rp, pos1[C1i[((a, b, g1), i)]]] += 1
ck("d1s_matches_bar_formula", exp_d1s == d1s)

# subcomplex cohomology, fresh linear algebra
ck("sub_H0_zero", kernel_int(d0s).cols == 0)
Ks = kernel_int(d1s)
solMs, prmMs = Ks.gauss_jordan_solve(d0s)
assert prmMs.rows == 0
ck("Ms_integral", all(sp.Rational(x).q == 1 for x in solMs))
Ms = solMs
facs_s = smith_factors(Ms)
ck("sub_H1_is_Z3_no_free_part", facs_s == [1, 3] and Ks.cols == 2)

# abstract group cohomology H^1(C3; Z[zeta_3]) via my own bar complex of C3
E = [I2, A, A ** 2]


def eidx(Mx):
    return next(k for k in range(3) if E[k] == Mx)


mul3 = {(g, h): eidx(E[g] * E[h]) for g in range(3) for h in range(3)}
dbar0 = sp.Matrix.vstack(*[E[g] - I2 for g in range(3)])
dbar1 = sp.zeros(18, 6)
r = 0
for g in range(3):
    for h in range(3):
        for i in range(2):
            for j in range(2):
                dbar1[r, 2 * h + j] += E[g][i, j]
            dbar1[r, 2 * mul3[(g, h)] + i] += -1
            dbar1[r, 2 * g + i] += 1
            r += 1
ck("bar_d1_d0_zero", (dbar1 * dbar0).is_zero_matrix)
Kb = kernel_int(dbar1)
Mb, prb = Kb.gauss_jordan_solve(dbar0)
assert prb.rows == 0
ck("abstract_bar_H1_C3_Zzeta3_is_Z3", smith_factors(Mb) == [1, 3] and Kb.cols == 2)
ck("abstract_bar_H0_zero", kernel_int(dbar0).cols == 0)
ck("abstract_H1_coker_A_minus_I_Z3", smith_factors(A - I2) == [1, 3])

# =====================================================================
# (4) KEY: big torsion class localises to the Singer block
# =====================================================================
print("computing integer kernel of d1 (1200x164)...", flush=True)
K = kernel_int(d1)
print(f"ker(d1) rank = {K.cols}  (t={time.time()-T0:.0f}s)", flush=True)
ck("big_H0_zero", kernel_int(d0).cols == 0)
solM, prmM = K.gauss_jordan_solve(d0)
assert prmM.rows == 0
ck("M_integral", all(sp.Rational(x).q == 1 for x in solM))
M = solM  # K.cols x 16
U_, S_, V_ = snf_t(M)
dfac = [int(S_[i, i]) for i in range(min(S_.shape)) if S_[i, i] != 0]
ck("big_H1_invariant_factors_1x15_3", dfac == [1] * 15 + [3])
freerank = K.cols - len(dfac)
print(f"H^1 free rank = {freerank}", flush=True)
idx3 = next(i for i in range(len(dfac)) if dfac[i] == 3)
# torsion generator WITHOUT inverting U: t = M V e_idx / 3  (= U^{-1} e_idx)
w = M * V_[:, idx3]
ck("MVcol_divisible_by_3", all(int(x) % 3 == 0 for x in w))
t_vec = w / 3
t_vec = sp.Matrix([[int(x)] for x in t_vec])
ck("torsion_gen_not_in_imM_order_exactly_3", int_solve(M, t_vec) is None)
t_c1 = K * t_vec
ck("torsion_rep_is_integral_cocycle",
   all(sp.Rational(x).q == 1 for x in t_c1) and (d1 * t_c1).is_zero_matrix)

A_o = d0.extract(other1, list(range(d0.cols)))
b_o = t_c1.extract(other1, [0])
s_gauge = int_solve(A_o, b_o)
ck("localising_gauge_exists_integrally", s_gauge is not None)
t_loc = t_c1 - d0 * s_gauge
ck("localised_rep_supported_on_singer_block",
   all(t_loc[j, 0] == 0 for j in other1))
t_sub = t_loc.extract(sing1, [0])
ck("restricted_rep_is_subcomplex_cocycle", (d1s * t_sub).is_zero_matrix)
x_sub = int_solve(Ks, t_sub)
ck("restricted_rep_in_kernel_lattice", x_sub is not None)
U2, S2, V2 = snf_t(Ms)
fac2 = [int(S2[i, i]) for i in range(min(S2.shape)) if S2[i, i] != 0]
jdx3 = next(i for i in range(len(fac2)) if fac2[i] == 3)
y = U2 * x_sub
ck("restriction_hits_generator_of_sub_H1", int(y[jdx3]) % 3 != 0)

# gauge-independence: shift gauge by a kernel vector of A_o, class unchanged
KAo = kernel_int(A_o)
if KAo.cols > 0:
    s2g = s_gauge + KAo[:, 0]
    t_loc2 = t_c1 - d0 * s2g
    ok2 = all(t_loc2[j, 0] == 0 for j in other1)
    x2 = int_solve(Ks, t_loc2.extract(sing1, [0]))
    ck("gauge_freedom_does_not_change_class",
       ok2 and x2 is not None and int_solve(Ms, x2 - x_sub) is not None)
else:
    ck("gauge_freedom_does_not_change_class", True)

# different cocycle representative of the same class: gauge still exists
z = sp.Matrix([[random.randint(-2, 2)] for _ in range(16)])
t2_vec = t_vec + M * z
t2_c1 = K * t2_vec
s2b = int_solve(A_o, t2_c1.extract(other1, [0]))
ok_alt = s2b is not None
if ok_alt:
    t2_loc = t2_c1 - d0 * s2b
    ok_alt = all(t2_loc[j, 0] == 0 for j in other1)
    x2b = int_solve(Ks, t2_loc.extract(sing1, [0]))
    ok_alt = ok_alt and x2b is not None and int(( U2 * x2b )[jdx3]) % 3 != 0
ck("alternative_representative_also_localises_to_generator", ok_alt)

# the OTHER generator (2t) also localises and hits a generator
t3_c1 = 2 * t_c1
s3 = int_solve(A_o, t3_c1.extract(other1, [0]))
ok3 = s3 is not None
if ok3:
    t3_loc = t3_c1 - d0 * s3
    ok3 = all(t3_loc[j, 0] == 0 for j in other1)
    x3 = int_solve(Ks, t3_loc.extract(sing1, [0]))
    ok3 = ok3 and x3 is not None and int((U2 * x3)[jdx3]) % 3 != 0
ck("other_generator_2t_also_localises", ok3)

# complementary (rest) complex has TORSION-FREE H^1  =>  restriction of the
# torsion subgroup to the Singer summand is a canonical isomorphism
d0r = d0.extract(other1, other0)
d1r = d1.extract(other2, other1)
print("computing integer kernel of rest d1 ...", flush=True)
Kr = kernel_int(d1r)
solMr, prmr = Kr.gauss_jordan_solve(d0r)
assert prmr.rows == 0
facs_r = smith_factors(solMr)
ck("rest_complex_H1_torsion_free", all(f == 1 for f in facs_r))
ck("direct_sum_decomposition_consistent",
   len(facs_r) + len(facs_s) == len(dfac) and Kr.cols + Ks.cols == K.cols)

# =====================================================================
# (5) WEAK sector: model-independence over all irreducible quadratics
# =====================================================================
def weak_model(c, d):
    """F_9 = F_3[x]/(x^2 - c x - d). Returns dict of results + the torus."""
    res = {}

    def fmul(z, w):
        (a, b), (e, f) = z, w
        return ((a * e + b * f * d) % 3, (a * f + b * e + b * f * c) % 3)

    def fpow(z, k):
        out = (1, 0)
        for _ in range(k):
            out = fmul(out, z)
        return out

    def mat(z):
        a, b = z
        return (a % 3, (b * d) % 3, b % 3, (a + b * c) % 3)

    def mmul3(m, n):
        return ((m[0] * n[0] + m[1] * n[2]) % 3, (m[0] * n[1] + m[1] * n[3]) % 3,
                (m[2] * n[0] + m[3] * n[2]) % 3, (m[2] * n[1] + m[3] * n[3]) % 3)

    I3 = (1, 0, 0, 1)

    def det3(m):
        return (m[0] * m[3] - m[1] * m[2]) % 3

    Fs = [(a, b) for a in range(3) for b in range(3) if (a, b) != (0, 0)]
    res["units_8"] = len(Fs) == 8
    res["embedding_hom"] = all(
        mat(fmul(z, w)) == mmul3(mat(z), mat(w)) for z in Fs for w in Fs)
    res["embedding_injective"] = len({mat(z) for z in Fs}) == 8

    def frob(z):
        return fpow(z, 3)

    res["frobenius_is_automorphism_order2"] = all(
        frob(frob(z)) == z for z in Fs) and any(frob(z) != z for z in Fs)

    def norm(z):
        nz = fmul(z, frob(z))
        return nz

    res["norm_lands_in_F3"] = all(norm(z)[1] == 0 for z in Fs)
    res["det_equals_norm"] = all(det3(mat(z)) == norm(z)[0] % 3 for z in Fs)

    Tz = [z for z in Fs if norm(z) == (1, 0)]
    T = [mat(z) for z in Tz]
    z_of = {mat(z): z for z in Tz}
    res["norm_one_torus_order_4"] = len(T) == 4

    SL23 = [m for m in itertools.product(range(3), repeat=4) if det3(m) == 1]
    res["SL23_order_24"] = len(SL23) == 24
    res["T_in_SL23"] = all(t in set(SL23) for t in T)

    def inv3(m):
        x = m
        while mmul3(x, m) != I3:
            x = mmul3(x, m)
        return x

    NT = [g for g in SL23
          if frozenset(mmul3(mmul3(g, t), inv3(g)) for t in T) == frozenset(T)]
    CT = [g for g in NT if all(mmul3(g, t) == mmul3(t, g) for t in T)]
    res["NT_order_8"] = len(NT) == 8
    res["CT_is_T"] = sorted(CT) == sorted(T)
    # conjugation by N\T is EXACTLY the field Frobenius on the torus
    res["conjugation_is_frobenius"] = all(
        mmul3(mmul3(g, t), inv3(g)) == mat(frob(z_of[t]))
        for g in NT if g not in T for t in T)
    res["frobenius_is_inversion_on_T"] = all(mat(frob(z_of[t])) == inv3(t) for t in T)

    centre = [m for m in SL23 if all(mmul3(m, x) == mmul3(x, m) for x in SL23)]
    negI = (2, 0, 0, 2)
    TGal = [t for t in T if mat(frob(z_of[t])) == t]
    res["centre_pm_I"] = sorted(centre) == sorted([I3, negI])
    res["T_Gal_equals_centre"] = sorted(TGal) == sorted(centre)
    res["norm_map_trivial_on_T"] = all(mmul3(t, mat(frob(z_of[t]))) == I3 for t in T)
    res["Tate_H0_is_mu2"] = len(TGal) == 2
    T2 = {mmul3(t, t) for t in T}
    res["Tate_H1_T_mod_T2_Z2"] = len(set(T)) // len(T2) == 2
    return res, frozenset(T), SL23


irr = [(c, d) for c in range(3) for d in range(3)
       if all((a * a - c * a - d) % 3 != 0 for a in range(3))]
ck("three_irreducible_monic_quadratics", len(irr) == 3 and (0, 2) in irr)
results, tori = {}, {}
for (c, d) in irr:
    res, T, SL23 = weak_model(c, d)
    results[(c, d)] = res
    tori[(c, d)] = T
    ck(f"weak_model_x2-{c}x-{d}_all_pass", all(res.values()))
ck("weak_results_model_independent",
   len({tuple(sorted(r.items())) for r in results.values()}) == 1)


# tori from different models are conjugate in SL2(F3)
def mmul3g(m, n):
    return ((m[0] * n[0] + m[1] * n[2]) % 3, (m[0] * n[1] + m[1] * n[3]) % 3,
            (m[2] * n[0] + m[3] * n[2]) % 3, (m[2] * n[1] + m[3] * n[3]) % 3)


def inv3g(m):
    x = m
    while mmul3g(x, m) != (1, 0, 0, 1):
        x = mmul3g(x, m)
    return x


_, _, SL23 = weak_model(*irr[0])
tlist = list(tori.values())
conj_ok = all(
    any(frozenset(mmul3g(mmul3g(g, t), inv3g(g)) for t in tlist[0]) == tlist[k]
        for g in SL23)
    for k in range(len(tlist)))
ck("tori_of_all_models_conjugate_in_SL23", conj_ok)

# Catalan numerology (trivial but claimed)
ck("catalan_8_9", 2 ** 3 == 8 and 3 ** 2 == 9 and 9 - 8 == 1)

# =====================================================================
print()
npass = sum(checks.values())
print(f"=== fresh adversarial verification: {npass}/{len(checks)} checks pass ===")
for k, v in checks.items():
    if not v:
        print(f"  FAILED: {k}")
print(f"A (Frobenius, nu=2 convention) = {A.tolist()}")
print(f"big H^1 invariant factors: {dfac}, free rank {freerank}")
print(f"ALL_CHECKS_PASSED = {all(checks.values())}")
