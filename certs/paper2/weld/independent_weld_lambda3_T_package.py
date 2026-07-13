#!/usr/bin/env python3
"""the lambda3 unit adversarial twin - part 1: the rank-8 lattice T package (claims 1-5, 8).

Everything is built from scratch:
  T = simply-laced diagram: affine E6 (hub + three arms of length 2)
      plus one extra pendant node on the hub.  Nodes:
        0 = hub, arms (1,2), (3,4), (5,6) [1,3,5 adjacent to hub],
        7 = pendant on hub.
      Gram G = 2*I - adjacency.
  w = product of the 8 simple reflections; the S3-symmetric ordering is
      [0, 7, 1, 3, 5, 2, 4, 6]  (the blocks {1,3,5} and {2,4,6} consist of
      pairwise non-adjacent nodes, so each block is an S3-orbit of pairwise
      commuting reflections; hence sigma w sigma^-1 = w for the diagram S3).
  Vectors are COLUMN vectors; w acts as x -> w x; reflections
      s_i = I - e_i (row_i of G), integer matrices with s^T G s = G.

Exactness: python ints / Fraction via lib_weld_lambda3_twin.py (fresh SNF/HNF/kernel code),
self-tested here against sympy on random instances.  The exhaustive 8!-scan
of reflection orderings uses numpy int64 with an explicit overflow guard
(entries monitored < 2^25 before every product, so all arithmetic is exact),
PLUS exact sympy cross-checks on 60 random orderings.

Claim 8 hermitian form convention (derived, then verified):
  On K_c, w satisfies w^2 + w + 1 = 0, so zeta := w gives a Z[zeta_3]-module.
  h is sesquilinear, LINEAR in the SECOND slot (h(x, zeta y) = zeta h(x,y)),
  conjugate-linear in the first, with trace compatibility
      B(x,y) = Tr_{Q(zeta_3)/Q} h(x,y).
  Writing h = u + v*zeta, the two conditions Tr(h) = B(x,y) and
  Tr(zeta h) = B(x, w y) force
      u = (B(x,y) - B(x,wy))/3,   v = (-B(x,y) - 2 B(x,wy))/3,
  and integrality of (u, v) on a Z-basis is CHECKED, not assumed.
"""
import itertools
import json
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import lib_weld_lambda3_twin as il
from fractions import Fraction

import numpy as np
import sympy as sp

t = sp.symbols('t')

CHECKS = []


def check(name, ok, extra=""):
    CHECKS.append((name, bool(ok)))
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                         ("  -- " + extra) if extra else ""))


# =====================================================================
# 0. self-tests of the fresh linear algebra against sympy
# =====================================================================
rng = random.Random(20260711)
ok_snf = ok_det = ok_hnf = True
for trial in range(12):
    m = rng.randint(2, 6)
    n = rng.randint(2, 6)
    A = [[rng.randint(-9, 9) for _ in range(n)] for _ in range(m)]
    U, S, V = il.snf_with_transforms(A)
    mine = [S[i][i] for i in range(min(m, n))]
    from sympy.matrices.normalforms import smith_normal_form
    ref = smith_normal_form(sp.Matrix(A))
    theirs = [abs(int(ref[i, i])) for i in range(min(m, n))]
    if mine != theirs:
        ok_snf = False
    sq = [[rng.randint(-9, 9) for _ in range(5)] for _ in range(5)]
    if il.mat_det_frac(sq) != Fraction(int(sp.Matrix(sq).det())):
        ok_det = False
    # HNF sanity: row lattice unchanged under random unimodular left mult
    B = [[rng.randint(-5, 5) for _ in range(4)] for _ in range(3)]
    L = sp.Matrix(3, 3, lambda i, j: 1 if i == j else (rng.randint(-2, 2) if i > j else 0))
    B2 = il.mat_mul([[int(L[i, j]) for j in range(3)] for i in range(3)], B)
    if il.row_hnf(B) != il.row_hnf(B2):
        ok_hnf = False
check("selftest_snf_vs_sympy", ok_snf)
check("selftest_det_vs_sympy", ok_det)
check("selftest_hnf_unimodular_invariance", ok_hnf)

# =====================================================================
# claim 1: the lattice T and its Coxeter element
# =====================================================================
N = 8
edges = [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6), (0, 7)]
G = [[2 if i == j else 0 for j in range(N)] for i in range(N)]
for i, j in edges:
    G[i][j] = -1
    G[j][i] = -1

# diagram degree profile: hub has degree 4, arms are paths => sanity
deg = [sum(1 for j in range(N) if G[i][j] == -1) for i in range(N)]
check("c1_diagram_shape", sorted(deg) == [1, 1, 1, 1, 2, 2, 2, 4],
      "degrees=%s" % deg)

check("c1_detG_minus27", il.mat_det_frac(G) == -27,
      "det=%s" % il.mat_det_frac(G))
sig = il.signature_sym(G)
check("c1_signature_7_1", sig == (7, 1, 0), "sig=%s" % (sig,))


def reflection(i):
    S = il.eye(N)
    for j in range(N):
        S[i][j] -= G[i][j]
    return S

REFS = [reflection(i) for i in range(N)]
ok = all(il.mat_eq(il.mat_mul(il.mat_mul(il.transpose(S), G), S), G)
         for S in REFS)
check("c1_reflections_preserve_G", ok)


def cox(order):
    w = il.eye(N)
    for i in order:
        w = il.mat_mul(w, REFS[i])
    return w

ORDER_S3 = [0, 7, 1, 3, 5, 2, 4, 6]
w = cox(ORDER_S3)

# S3 diagram automorphisms (permutation matrices, columns convention)
def permmat(images):
    P = il.zeros(N, N)
    for i in range(N):
        P[images[i]][i] = 1
    return P

rho = permmat([0, 3, 4, 5, 6, 1, 2, 7])   # arm1->arm2->arm3->arm1
tau = permmat([0, 3, 4, 1, 2, 5, 6, 7])   # swap arm1, arm2
ok = (il.mat_eq(il.mat_mul(il.mat_mul(il.transpose(rho), G), rho), G) and
      il.mat_eq(il.mat_mul(il.mat_mul(il.transpose(tau), G), tau), G))
check("c1_S3_preserves_G", ok)
rho_inv = il.mat_inv_int(rho)
tau_inv = il.mat_inv_int(tau)
ok = (il.mat_eq(il.mat_mul(il.mat_mul(rho, w), rho_inv), w) and
      il.mat_eq(il.mat_mul(il.mat_mul(tau, w), tau_inv), w))
check("c1_w_is_S3_symmetric", ok)

# target polynomial f * Phi3^2
f_expr = t**4 - t**3 - 3 * t**2 - t + 1
phi3 = t**2 + t + 1
target = sp.Poly(sp.expand(f_expr * phi3**2), t)
target_coeffs = [int(c) for c in target.all_coeffs()]
cp_w = il.charpoly_int(w)
check("c1_charpoly_S3_ordering", cp_w == target_coeffs,
      "charpoly=%s" % (cp_w,))

# exhaustive scan over ALL 8! = 40320 orderings, numpy int64 + overflow guard
perms = np.array(list(itertools.permutations(range(N))), dtype=np.int64)
R = np.array(REFS, dtype=np.int64)
T = np.broadcast_to(np.eye(N, dtype=np.int64), (perms.shape[0], N, N)).copy()
GUARD = 1 << 25
overflow_ok = True
for step in range(N):
    if max(np.abs(T).max(), np.abs(R).max()) >= GUARD:
        overflow_ok = False
        break
    T = np.matmul(T, R[perms[:, step]])
check("c1_exhaustive_no_overflow_products", overflow_ok,
      "max |entry| of all 40320 Coxeter matrices = %d" % np.abs(T).max())

# batched Faddeev-LeVerrier (exact in int64; guarded)
Mk = np.broadcast_to(np.eye(N, dtype=np.int64), T.shape).copy()
coefs = [np.ones(T.shape[0], dtype=np.int64)]
fl_ok = True
for k in range(1, N + 1):
    if max(np.abs(T).max(), np.abs(Mk).max()) >= GUARD:
        fl_ok = False
        break
    AM = np.matmul(T, Mk)
    tr = np.trace(AM, axis1=1, axis2=2)
    if not (tr % k == 0).all():
        fl_ok = False
        break
    ck = -(tr // k)
    coefs.append(ck)
    Mk = AM + ck[:, None, None] * np.eye(N, dtype=np.int64)[None, :, :]
fl_ok = fl_ok and (np.abs(Mk).max() == 0)  # Cayley-Hamilton residual
allsame = fl_ok and all(
    (coefs[k] == target_coeffs[k]).all() for k in range(N + 1))
check("c1_charpoly_all_40320_orderings", bool(fl_ok and allsame),
      "every ordering gives f*Phi3^2")

# exact (pure-int Faddeev-LeVerrier) cross-check on 60 random orderings
ok = True
for _ in range(60):
    p = list(range(N))
    rng.shuffle(p)
    if il.charpoly_int(cox(p)) != target_coeffs:
        ok = False
        break
check("c1_charpoly_random60_exact", ok)

# minimal polynomial f * Phi3 (semisimple)
f_coeffs = [1, -1, -3, -1, 1]
phi3_coeffs = [1, 1, 1]
fw = il.poly_at_matrix(f_coeffs, w)
p3w = il.poly_at_matrix(phi3_coeffs, w)
check("c1_minpoly_f_phi3_semisimple",
      il.is_zero(il.mat_mul(fw, p3w)) and not il.is_zero(fw)
      and not il.is_zero(p3w),
      "f(w)*Phi3(w)=0, f(w)!=0, Phi3(w)!=0")

# w is an isometry of infinite order (sanity)
check("c1_w_isometry",
      il.mat_eq(il.mat_mul(il.mat_mul(il.transpose(w), G), w), G))

# =====================================================================
# claim 2: the two saturated kernel lattices
# =====================================================================
p3w_sq = il.mat_mul(p3w, p3w)
Bf = il.int_kernel_cols(fw)        # K_f = sat ker f(w), columns
Bc = il.int_kernel_cols(p3w_sq)    # K_c = sat ker Phi3(w)^2, columns
Bc1 = il.int_kernel_cols(p3w)      # ker Phi3(w) -- should be the same lattice
check("c2_ranks_4_4", len(Bf[0]) == 4 and len(Bc[0]) == 4)
check("c2_Kc_phi3_equals_phi3sq", il.same_col_lattice(Bc, Bc1))

BfT = il.transpose(Bf)
BcT = il.transpose(Bc)
cross = il.mat_mul(il.mat_mul(BfT, G), Bc)
check("c2_mutually_orthogonal", il.is_zero(cross))

Gf = il.mat_mul(il.mat_mul(BfT, G), Bf)
Gc = il.mat_mul(il.mat_mul(BcT, G), Bc)
check("c2_Kf_gram_det_minus27", il.mat_det_frac(Gf) == -27,
      "det=%s" % il.mat_det_frac(Gf))
check("c2_Kf_gram_SNF_1_3_3_3", il.snf_diag(Gf) == [1, 3, 3, 3],
      "snf=%s" % il.snf_diag(Gf))
check("c2_Kf_signature_3_1", il.signature_sym(Gf) == (3, 1, 0))
check("c2_Kc_positive_definite", il.is_pos_def(Gc))
check("c2_Kc_det_81", il.mat_det_frac(Gc) == 81)

sv = il.short_vectors(Gc, 4)
norms = sorted(set(nm for _, nm in sv))
mins = [x for x, nm in sv if nm == 4]
check("c2_Kc_no_vectors_norm_le_3", norms == [4],
      "norms found <=4: %s" % norms)
check("c2_Kc_exactly_18_minimal_vectors", len(mins) == 18,
      "count=%d (complete enumeration incl. +-)" % len(mins))

# index of K_f + K_c in T
P = [Bf[i] + Bc[i] for i in range(N)]   # 8x8, columns = both bases
dP = il.mat_det_frac(P)
check("c2_index_9", abs(dP) == 9, "det of stacked basis = %s" % dP)

# =====================================================================
# claim 3: K_f = fixed lattice of S3;  K_c = its orthogonal complement
# =====================================================================
rmI = il.mat_sub(rho, il.eye(N))
tmI = il.mat_sub(tau, il.eye(N))
stack = rmI + tmI                       # 16x8
Bfix = il.int_kernel_cols(stack)
check("c3_Kf_equals_S3_fixed_lattice", il.same_col_lattice(Bf, Bfix))

# orthogonal complement of the fixed lattice inside T
orth = il.int_kernel_cols(il.mat_mul(il.transpose(Bfix), G))
check("c3_Kc_equals_orthocomplement", il.same_col_lattice(Bc, orth))

# =====================================================================
# claim 4: discriminant groups: T vs C + A2 + A2
# =====================================================================
snf_T = il.snf_diag(G)
disc_T = [d for d in snf_T if d != 1]
check("c4_T_disc_SNF_3_9", disc_T == [3, 9], "disc(T)=%s" % (disc_T,))

# fresh reconstruction of the registered Cartan C (investigation 1 / cert 7.1 recipe):
# affine-A2 Gram + unit attachment at node 0, conjugated by J=diag(1,-1,1,1)
Catt = [[2, -1, -1, -1], [-1, 2, -1, 0], [-1, -1, 2, 0], [-1, 0, 0, 2]]
J = [[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
C = il.mat_mul(il.mat_mul(J, Catt), J)
check("c4_C_det_minus3_sig_3_1",
      il.mat_det_frac(C) == -3 and il.signature_sym(C) == (3, 1, 0))

A2 = [[2, -1], [-1, 2]]
DS = il.zeros(8, 8)
for i in range(4):
    for j in range(4):
        DS[i][j] = C[i][j]
for b in range(2):
    for i in range(2):
        for j in range(2):
            DS[4 + 2 * b + i][4 + 2 * b + j] = A2[i][j]
snf_DS = il.snf_diag(DS)
disc_DS = [d for d in snf_DS if d != 1]
check("c4_CplusA2A2_disc_3_3_3", disc_DS == [3, 3, 3],
      "disc=%s" % (disc_DS,))
same_coarse = (il.mat_det_frac(DS) == il.mat_det_frac(G)
               and il.signature_sym(DS) == il.signature_sym(G))
check("c4_same_det_and_signature", same_coarse,
      "det=-27, sig=(7,1) for both; disc groups differ")
check("c4_T_not_isometric_to_CplusA2A2", disc_T != disc_DS,
      "Z/3+Z/9 vs (Z/3)^3 -- disc group is an isometry invariant")

# =====================================================================
# claim 5: glue group T/(K_f + K_c) and the induced actions
# =====================================================================
Uq, Sq, Vq = il.snf_with_transforms(P)
diagq = [Sq[i][i] for i in range(N)]
check("c5_glue_group_Z3_Z3", diagq == [1, 1, 1, 1, 1, 1, 3, 3],
      "SNF of stacked basis = %s" % (diagq,))
idx = [i for i in range(N) if diagq[i] > 1]
Uq_inv = il.mat_inv_int(Uq)


def glue_action(F):
    """Induced action of x -> F x on T/(K_f+K_c), in SNF coordinates
    y = Uq x.  Verifies stability and well-definedness."""
    # F must preserve the sublattice: F*P columns must lie in col span of P
    coords = il.mat_mul(il.mat_inv_frac(P), il.mat_mul(F, P))
    assert il.is_integral(coords), "F does not preserve K_f + K_c"
    Q = il.mat_mul(il.mat_mul(Uq, F), Uq_inv)
    # well-definedness: Q[i][j] = 0 mod 3 for i in idx, j not in idx
    for i in idx:
        for j in range(N):
            if j not in idx:
                assert Q[i][j] % 3 == 0, "glue action ill-defined"
    return [[Q[i][j] % 3 for j in idx] for i in idx]


def glue_order(Ablock):
    Mx = [row[:] for row in Ablock]
    Iden = [[1, 0], [0, 1]]
    for k in range(1, 100):
        if Mx == Iden:
            return k
        Mx = [[sum(Mx[i][l] * Ablock[l][j] for l in range(2)) % 3
               for j in range(2)] for i in range(2)]
    return None

Aw = glue_action(w)
Ar = glue_action(rho)
At = glue_action(tau)
ow, orr, ot = glue_order(Aw), glue_order(Ar), glue_order(At)
check("c5_w_glue_action_order_3", ow == 3,
      "w on glue = %s, order %s (nontrivial)" % (Aw, ow))
check("c5_S3_glue_action_trivial", orr == 1 and ot == 1,
      "rho order %s, tau order %s" % (orr, ot))

# =====================================================================
# claim 8: Z[zeta_3]-structure on K_c with hermitian Gram [[2,-1],[-1,2]]
# =====================================================================
# restriction of w to K_c (in the Bc basis): w Bc = Bc wc, solved exactly
# via the normal equations (Bc has full column rank), then re-verified.
def restrict(op, Bcols):
    BT = il.transpose(Bcols)
    Msol = il.mat_mul(il.mat_inv_frac(il.mat_mul(BT, Bcols)),
                      il.mat_mul(BT, il.mat_mul(op, Bcols)))
    Msol = il.int_cast(Msol)
    assert il.mat_eq(il.mat_mul(op, Bcols), il.mat_mul(Bcols, Msol))
    return Msol

wc = restrict(w, Bc)
check("c8_wc_integral_and_phi3_zero",
      il.is_zero(il.poly_at_matrix([1, 1, 1], wc)),
      "wc^2 + wc + 1 = 0 on K_c")

# zeta arithmetic: pair (u, v) represents u + v*zeta
def zmul(a, b):
    (u1, v1), (u2, v2) = a, b
    # (u1+v1 z)(u2+v2 z), z^2 = -1-z
    return (u1 * u2 - v1 * v2, u1 * v2 + v1 * u2 - v1 * v2)


def zconj(a):
    u, v = a
    return (u - v, -v)


def bil(x, y):
    return sum(x[i] * Gc[i][j] * y[j] for i in range(4) for j in range(4))


def wapply(x):
    return tuple(sum(wc[i][j] * x[j] for j in range(4)) for i in range(4))


def herm(x, y):
    b1 = bil(x, y)
    b2 = bil(x, wapply(y))
    assert (b1 - b2) % 3 == 0 and (-b1 - 2 * b2) % 3 == 0, \
        "h not Z[zeta]-valued"
    return ((b1 - b2) // 3, (-b1 - 2 * b2) // 3)

E4 = [tuple(1 if i == k else 0 for i in range(4)) for k in range(4)]
ok_int = ok_tr = ok_lin = ok_conjlin = ok_herm = True
for x in E4:
    for y in E4:
        try:
            u, v = herm(x, y)
        except AssertionError:
            ok_int = False
            continue
        if 2 * u - v != bil(x, y):                       # Tr(u+vz)=2u-v
            ok_tr = False
        if herm(x, wapply(y)) != zmul((0, 1), (u, v)):   # h(x,zy)=z h
            ok_lin = False
        if herm(wapply(x), y) != zmul(zconj((0, 1)), (u, v)):
            ok_conjlin = False                           # h(zx,y)=zbar h
        if herm(y, x) != zconj((u, v)):
            ok_herm = False
check("c8_h_takes_values_in_Z_zeta3", ok_int)
check("c8_h_trace_compatible_with_Gram", ok_tr)
check("c8_h_sesquilinear", ok_lin and ok_conjlin)
check("c8_h_hermitian_symmetric", ok_herm)

ok = all(herm(v, v) == (2, 0) for v in mins)
check("c8_minimal_vectors_h_norm_2", ok,
      "all 18 minimal vectors satisfy h(v,v)=2")

# search for a unit-index Z[zeta]-basis with hermitian Gram [[2,-1],[-1,2]]
found = []
for a in mins:
    wa = wapply(a)
    for b in mins:
        wb = wapply(b)
        Mb = il.transpose([list(a), list(wa), list(b), list(wb)])
        if abs(il.mat_det_frac(Mb)) != 1:
            continue
        if herm(a, b) == (-1, 0):
            found.append((a, b))
check("c8_exact_A2_hermitian_gram_basis_exists", len(found) > 0,
      "%d ordered pairs (v1,v2) of minimal vectors with "
      "{v1,zv1,v2,zv2} a Z-basis and h-Gram [[2,-1],[-1,2]]" % len(found))

if found:
    v1, v2 = found[0]
    Hm = [[herm(v1, v1), herm(v1, v2)], [herm(v2, v1), herm(v2, v2)]]
    ok = Hm == [[(2, 0), (-1, 0)], [(-1, 0), (2, 0)]]
    # explicit re-verification of trace compatibility on the found Z-basis
    zbasis = [v1, wapply(v1), v2, wapply(v2)]
    ok2 = all(2 * herm(x, y)[0] - herm(x, y)[1] == bil(x, y)
              for x in zbasis for y in zbasis)
    check("c8_certificate_verified", ok and ok2,
          "v1=%s v2=%s (K_c coords)" % (v1, v2))
else:
    check("c8_certificate_verified", False)

# =====================================================================
# hand-off data for part 2 (claim 7 needs K_f with its Gram and operator)
# =====================================================================
wf = restrict(w, Bf)
check("handoff_wf_integral_charpoly_f",
      il.charpoly_int(wf) == [1, -1, -3, -1, 1])
with open(os.path.join(HERE, "kf_data.json"), "w") as fh:
    json.dump({"Bf": Bf, "Gf": Gf, "wf": wf, "C_registered": C}, fh)
print("wrote kf_data.json")

# =====================================================================
bad = [n for n, ok in CHECKS if not ok]
print()
print("checks: %d passed, %d failed" % (len(CHECKS) - len(bad), len(bad)))
if bad:
    print("FAILED:", bad)
    sys.exit(1)
print("ALL_CHECKS_PASSED")
