#!/usr/bin/env python3
"""Broad-line / hypercharge-residue probe.

Formalized candidates, computed from scratch in OUR verified framework:

(A) S = sublattice of Pi_cap classes admitting a cocycle representative
    supported on the C2->S3 Hom-block ("small" subspace).  Computed
    integrally.  Expect rank 3, duality-stable, S_+ rank 1.
(B) phi = primitive functional on F = Z^4 (Smith free coords) vanishing on
    the saturation of S; d_plus = [Z : phi(F_+)] for the duality-even
    eigenlattice F_+.  CANDIDATE: d_plus = 6.
(C) Q_S = canonical integral quadratic form on S from the Steinberg edge
    metric evaluated on the distinguished C2->S3-supported representatives
    (single Hom-block => canonical up to one positive scalar; normalize
    primitive).  CANDIDATE: Q_S ~ affine A2 Cartan (rank 2, radical = S_+,
    binary quotient = A2).
(D) Residues: b in F_+ with phi(b) = d_plus (defined mod S_+).
    If 3 | d_plus: b mod 3 lies in S x F_3; value Qbar_3(b) well defined if
    S_+ mod 3 is in the radical.  CANDIDATE: Qbar_3(b) = 2 mod 3.
    If 2 | d_plus: q_2 = (Q_S/2) mod 2; CANDIDATE Arf(q_2 on S/rad) = 1 and
    q_2(b) = 1 mod 2.
(E) Metric ("harmonic") pinning of the broad line inside F_+ and its
    robustness under independent positive rescaling of the Hom-block metrics
    (tests whether an actual canonical LINE exists, vs only the coset b+S_+).
"""
from __future__ import annotations

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "lib", "core"))

import random
import sympy as sp

from group import POINTS, LINES, all_gl3f2, apply, matmul, ID, order_of
from group import find_objects, EDGES, EDGE_INDEX
from category import build, INV, PERM, NAMES
from intlinalg import saturated_kernel, snf_with_transforms

G = all_gl3f2()
out = {}


def dot(a, b):
    return (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) % 2


def sigma_point(p):
    return frozenset(q for q in POINTS if dot(q, p) == 0)


def sigma_line(L):
    for p in POINTS:
        if all(dot(q, p) == 0 for q in L):
            return p
    raise RuntimeError


def sigma_edge_perm():
    perm = [0] * len(EDGES)
    for i, (p, L) in enumerate(EDGES):
        perm[i] = EDGE_INDEX[(sigma_line(L), sigma_point(p))]
    return perm


def conj_by_sigma(g):
    def act(p):
        Lp = sigma_point(p)
        gL = frozenset(apply(g, q) for q in Lp)
        return sigma_line(gL)
    return tuple(act(e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))


print("== building category / complex ==", flush=True)
data = build()
sub, basis, dim, morph = data["sub"], data["basis"], data["dim"], data["morph"]
d0, d1 = data["d0"], data["d1"]
C0, C1, C1i = data["C0"], data["C1"], data["C1i"]
mor1 = [(a, b, g) for a in NAMES for b in NAMES for g in morph[(a, b)]]

print("== duality chain map (v7 pipeline) ==", flush=True)
sperm = sigma_edge_perm()
conj = {g: conj_by_sigma(g) for g in G}


def type_of(H):
    for nm in NAMES:
        A = sub[nm]
        if len(A) != len(H):
            continue
        for x in G:
            if frozenset(matmul(matmul(x, h), INV[x]) for h in H) == A:
                return nm, x
    return None, None


typemap, hmap = {}, {}
for nm in NAMES:
    Hs = frozenset(conj[g] for g in sub[nm])
    nm2, x = type_of(Hs)
    typemap[nm] = nm2
    hmap[nm] = x

SIGN = -1


def phi_matrix(nm):
    nm2 = typemap[nm]
    Ba, Bb = basis[nm], basis[nm2]
    hp = PERM[hmap[nm]]
    pp = [hp[sperm[i]] for i in range(21)]
    cols = []
    for k in range(dim[nm]):
        u = Ba[:, k]
        v = sp.zeros(21, 1)
        for i in range(21):
            v[pp[i], 0] = SIGN * u[i, 0]
        sol, _ = Bb.gauss_jordan_solve(v)
        cols.append(sol)
    return sp.Matrix.hstack(*cols)


Phi = {nm: phi_matrix(nm) for nm in NAMES}


def morph_image(a, b, g):
    a2, b2 = typemap[a], typemap[b]
    g2 = matmul(hmap[b], matmul(conj[g], INV[hmap[a]]))
    key = frozenset(matmul(x, g2) for x in sub[b2])
    for gg in morph[(a2, b2)]:
        if frozenset(matmul(x, gg) for x in sub[b2]) == key:
            return (a2, b2, gg)
    raise RuntimeError


T1 = sp.zeros(len(C1), len(C1))
for (a, b, g) in mor1:
    m2 = morph_image(a, b, g)
    Pm = Phi[a]
    for i in range(dim[a]):
        for j in range(dim[m2[0]]):
            T1[C1i[(m2, j)], C1i[((a, b, g), i)]] += Pm[j, i]

K = saturated_kernel(d1)                    # 164 x 20
TK = T1 * K
X = sp.Matrix.hstack(*[K.gauss_jordan_solve(TK[:, j])[0] for j in range(K.cols)])
out["X_integral"] = all(sp.Rational(X[i, j]).q == 1 for i in range(20) for j in range(20))

M = sp.Matrix.hstack(*[K.gauss_jordan_solve(d0[:, j])[0] for j in range(d0.shape[1])])
U, Sm, Vt = snf_with_transforms(M)
dfac = [int(Sm[i, i]) for i in range(min(Sm.shape))]
out["smith_1_15_3"] = dfac == [1] * 15 + [3]
Uinv = U.inv()
D20 = U * X * Uinv
out["torsion_action"] = int(D20[15, 15]) % 3
F_dual = D20[16:20, 16:20]
eigs = sorted(int(k) for k, v in F_dual.eigenvals().items() for _ in range(v))
out["free_eigs"] = eigs

# ---------------- (A) the small subspace S ----------------
print("== (A) small subspace S ==", flush=True)
P_idx = [n for n, (m, i) in enumerate(C1) if m[0] == "C2 involution" and m[1] == "S3 flag"]
out["n_C2S3_coords"] = len(P_idx)
out["n_C2S3_morphs"] = len(morph[("C2 involution", "S3 flag")])
nonP = [i for i in range(len(C1)) if i not in set(P_idx)]
K_nonP = K[nonP, :]
Lx = saturated_kernel(K_nonP)               # x in Z^20 with Kx supported on P
out["Lx_rank"] = Lx.cols
# coboundaries supported on P:
d0_nonP = d0[nonP, :]
cobP = saturated_kernel(d0_nonP)
out["P_supported_coboundaries_rank"] = cobP.cols

YL = U * Lx                                 # classes of the L-generators
tor_comps = [int(YL[15, j]) % 3 for j in range(Lx.cols)]
out["L_torsion_components_mod3"] = tor_comps
S_gens = YL[16:20, :]                       # free parts, 4 x rank
out["S_free_rank"] = S_gens.rank()
US_, SS_, VS_ = snf_with_transforms(S_gens)
sdiag = [int(SS_[i, i]) for i in range(min(SS_.shape)) if SS_[i, i] != 0]
out["S_gens_smith"] = sdiag                 # index of image lattice in its saturation
# saturation basis: first r columns of Uinv_s
S_sat = US_.inv()[:, : len(sdiag)] if len(sdiag) else None

# duality stability of L (x-space): X*Lx columns in col-lattice of Lx?
stab = True
DS_cols = []
for j in range(Lx.cols):
    sol, params = Lx.gauss_jordan_solve(X * Lx[:, j])
    if any(sp.Rational(e).q != 1 for e in sol):
        stab = False
    DS_cols.append(sol)
out["S_duality_stable_integrally"] = stab
DS = sp.Matrix.hstack(*DS_cols)             # duality on L basis
out["DS_eigs"] = sorted(int(k) for k, v in DS.eigenvals().items() for _ in range(v))

# S_+ inside S (duality-even part of L):
Splus_L = saturated_kernel(DS - sp.eye(Lx.cols))
Sminus_L = saturated_kernel(DS + sp.eye(Lx.cols))
out["S_plus_rank"] = Splus_L.cols
out["S_minus_rank"] = Sminus_L.cols
Splus_free = S_gens * Splus_L               # in Z^4 free coords

# ---------------- (B) phi and the index d ----------------
print("== (B) index of the duality-even part over S ==", flush=True)
# primitive functional vanishing on S (use saturation):
phi_row = US_[len(sdiag):, :]               # rows of US_ beyond rank kill S_gens
out["phi_rows"] = phi_row.tolist()
phi = phi_row[0, :]                         # 1 x 4
assert (phi * S_gens).is_zero_matrix

Fplus = saturated_kernel(F_dual - sp.eye(4))
Fminus = saturated_kernel(F_dual + sp.eye(4))
out["Fplus_rank"] = Fplus.cols
out["Fminus_rank"] = Fminus.cols
vals_plus = [int((phi * Fplus[:, j])[0, 0]) for j in range(Fplus.cols)]
vals_minus = [int((phi * Fminus[:, j])[0, 0]) for j in range(Fminus.cols)]
out["phi_on_Fplus_gens"] = vals_plus
out["phi_on_Fminus_gens"] = vals_minus
d_plus = sp.igcd(*vals_plus) if len(vals_plus) > 1 else abs(vals_plus[0])
d_minus = (sp.igcd(*vals_minus) if len(vals_minus) > 1 else
           (abs(vals_minus[0]) if vals_minus else 0))
out["d_plus"] = int(d_plus)
out["d_minus"] = int(d_minus)
# whole-lattice sanity: phi(F) = Z
out["phi_primitive"] = sp.igcd(*[int(phi[0, j]) for j in range(4)]) == 1

# b in F_+ with phi(b) = d_plus:
import itertools
b = None
for c in itertools.product(range(-6, 7), repeat=Fplus.cols):
    v = sum((c[j] * Fplus[:, j] for j in range(Fplus.cols)), sp.zeros(4, 1))
    if int((phi * v)[0, 0]) == d_plus:
        b = v
        break
out["b_free_coords"] = [int(e) for e in b]

# ---------------- (C) canonical form Q_S on S ----------------
print("== (C) canonical quadratic form on S ==", flush=True)
# Gram of the C2 fixed-lattice basis in edge coordinates:
Gram_C2 = basis["C2 involution"].T * basis["C2 involution"]
dC2 = dim["C2 involution"]
# cocycle vectors z_j = K * Lx[:,j], supported on P coords; group P coords by morphism
z = [K * Lx[:, j] for j in range(Lx.cols)]
# check support claim exactly:
supp_ok = all(all(z[j][i, 0] == 0 for i in nonP) for j in range(Lx.cols))
out["L_support_check"] = supp_ok
morphs_P = morph[("C2 involution", "S3 flag")]
QS = sp.zeros(Lx.cols, Lx.cols)
for jj in range(Lx.cols):
    for kk in range(jj, Lx.cols):
        val = 0
        for g in morphs_P:
            base = C1i[((("C2 involution", "S3 flag", g)), 0)]
            u = sp.Matrix([z[jj][base + t, 0] for t in range(dC2)])
            w = sp.Matrix([z[kk][base + t, 0] for t in range(dC2)])
            val += (u.T * Gram_C2 * w)[0, 0]
        QS[jj, kk] = val
        QS[kk, jj] = val
gcdQ = sp.igcd(*[int(QS[i, j]) for i in range(Lx.cols) for j in range(Lx.cols) if QS[i, j] != 0])
QSp = QS / gcdQ
out["QS_raw"] = QS.tolist()
out["QS_gcd"] = int(gcdQ)
out["QS_primitive"] = QSp.tolist()
out["QS_rank"] = QSp.rank()
radQ = saturated_kernel(QSp)
out["QS_radical_rank"] = radQ.cols
# radical vs S_+ :
if radQ.cols == 1 and Splus_L.cols == 1:
    r0 = radQ[:, 0]
    s0 = Splus_L[:, 0]
    out["radical_equals_S_plus"] = (r0 == s0) or (r0 == -s0)
# binary quotient form: complement basis
if radQ.cols == 1:
    Ur, Sr, Vr = snf_with_transforms(radQ.T)   # 1x3
    # columns of Vr beyond first span complement? use rows of inverse:
    W = Ur  # not needed; build complement via snf of radQ (3x1)
    U2, S2, V2 = snf_with_transforms(radQ)
    comp = U2.inv()[:, 1:]                     # 3x2 complement of radical (saturated)
    Q2f = (comp.T * QSp * comp)
    out["Q_binary"] = Q2f.tolist()
    out["Q_binary_det"] = int(Q2f.det())
    out["Q_binary_even"] = all(int(Q2f[i, i]) % 2 == 0 for i in range(2))
    out["Q_binary_posdef"] = Q2f[0, 0] > 0 and Q2f.det() > 0

# duality isometry on S:
out["duality_isometry_on_QS"] = (DS.T * QS * DS - QS).is_zero_matrix

# ---------------- (D) residues ----------------
print("== (D) residues of b against Q_S ==", flush=True)
res = {}
# mod 3: solve S_gens * c = b  (mod 3)
def solve_mod(p):
    A = sp.Matrix(S_gens)
    rows = []
    aug = A.row_join(b)
    # gaussian elimination mod p
    Aa = [[int(aug[i, j]) % p for j in range(aug.cols)] for i in range(aug.rows)]
    n, m = len(Aa), len(Aa[0])
    r = 0
    piv = []
    for c_ in range(m - 1):
        pr = next((i for i in range(r, n) if Aa[i][c_] % p != 0), None)
        if pr is None:
            continue
        Aa[r], Aa[pr] = Aa[pr], Aa[r]
        ip = pow(Aa[r][c_], -1, p)
        Aa[r] = [(x * ip) % p for x in Aa[r]]
        for i in range(n):
            if i != r and Aa[i][c_] % p:
                f = Aa[i][c_]
                Aa[i] = [(Aa[i][j] - f * Aa[r][j]) % p for j in range(m)]
        piv.append(c_)
        r += 1
    # consistency
    for i in range(r, n):
        if Aa[i][m - 1] % p:
            return None
    c = [0] * (m - 1)
    for i, c_ in enumerate(piv):
        c[c_] = Aa[i][m - 1] % p
    return c

c3 = solve_mod(3)
res["b_in_S_mod3"] = c3 is not None
if c3 is not None:
    cv = sp.Matrix(c3)
    q3 = int((cv.T * QSp * cv)[0, 0]) % 3
    res["Q3_value_on_b"] = q3
    # well-definedness: radical mod 3 contains S_+ and ambiguity directions
    rad3 = solve_rad3 = None
    QS3 = sp.Matrix(Lx.cols, Lx.cols, lambda i, j: int(QSp[i, j]) % 3)
    res["QS_mod3_rank"] = _r3 = QS3.rank(iszerofunc=lambda v: v % 3 == 0)
    # ambiguity: b defined mod S_+; S_+ in radical mod 3?
    sv = Splus_L[:, 0]
    res["Splus_in_rad3"] = all(int((QS3 * sv)[i, 0]) % 3 == 0 for i in range(Lx.cols))
    # also invariance under solution ambiguity: kernel of S_gens mod 3 should be in rad3
    kerS3 = solve_mod  # placeholder
c2 = solve_mod(2)
res["b_in_S_mod2"] = c2 is not None
if c2 is not None:
    cv = sp.Matrix(c2)
    # half form
    half_ok = all(int(QSp[i, i]) % 2 == 0 for i in range(Lx.cols))
    res["QS_even_diagonal"] = half_ok
    q2val = 0
    for i in range(Lx.cols):
        q2val += (int(QSp[i, i]) // 2) * int(cv[i]) ** 2
        for j in range(i + 1, Lx.cols):
            q2val += int(QSp[i, j]) * int(cv[i]) * int(cv[j])
    res["q2_value_on_b"] = q2val % 2
    sv = Splus_L[:, 0]
    # q2 vanishes on S_+ and S_+ is in the mod-2 radical of the polar form?
    q2s = 0
    for i in range(Lx.cols):
        q2s += (int(QSp[i, i]) // 2) * int(sv[i]) ** 2
        for j in range(i + 1, Lx.cols):
            q2s += int(QSp[i, j]) * int(sv[i]) * int(sv[j])
    res["q2_on_Splus"] = q2s % 2
    pol = sp.Matrix(Lx.cols, Lx.cols, lambda i, j: int(QSp[i, j]) % 2 if i != j else 0)
    res["Splus_in_polar_radical_mod2"] = all(int((pol * sv)[i, 0]) % 2 == 0
                                             for i in range(Lx.cols))
    # Arf invariant of q2 on S/rad (2-dim): values on 3 nonzero classes
    if radQ.cols == 1:
        vals = []
        for a1 in range(2):
            for a2 in range(2):
                if a1 == a2 == 0:
                    continue
                w = comp[:, 0] * a1 + comp[:, 1] * a2
                qv = 0
                for i in range(Lx.cols):
                    qv += (int(QSp[i, i]) // 2) * int(w[i]) ** 2
                    for j in range(i + 1, Lx.cols):
                        qv += int(QSp[i, j]) * int(w[i]) * int(w[j])
                vals.append(qv % 2)
        res["q2_values_on_nonzero_classes"] = vals
        res["Arf_is_1_anisotropic"] = vals == [1, 1, 1]
out["residues"] = res

# ---------------- (E) metric pinning + robustness ----------------
print("== (E) harmonic pinning of the broad line ==", flush=True)
# Gram on C1, block diagonal per morphism, with optional per-Hom-block scalars
GramO = {a: basis[a].T * basis[a] for a in NAMES}


def gram_K(lams):
    # Gram on the 20-dim kernel lattice K: sum over morphism blocks
    GK = sp.zeros(20, 20)
    for (a, bb, g) in mor1:
        lam = lams[(a, bb)]
        base = C1i[((a, bb, g), 0)]
        Kblk = K[base:base + dim[a], :]
        GK += lam * (Kblk.T * GramO[a] * Kblk)
    return GK


def pinned_line(lams):
    GK = gram_K(lams)
    # harmonic complement of im d0 (= col M) in Q^20: h with M^T GK h = 0
    H = (M.T * GK).nullspace()               # 4 rational vectors in Q^20
    Hm = sp.Matrix.hstack(*H)
    # free-coordinate projection: y = (U x)[16:20]
    Pfree = U[16:20, :]
    A = Pfree * Hm                            # 4x4 invertible
    # metric on free coords: pull back GK through harmonic section Hm * A^{-1}
    sec = Hm * A.inv()
    Gfree = sec.T * GK * sec                  # 4x4 rational, form on F tensor Q
    # broad line: orthogonal complement of S_free span inside Fplus span
    # solve for v = Fplus * t with (S_gens)^T Gfree v = 0
    Ssp = S_gens
    Mt = Ssp.T * Gfree * Fplus                # 3 x 2
    t = Mt.nullspace()
    if len(t) != 1:
        return None, Gfree
    v = Fplus * t[0]
    den = sp.ilcm(*[sp.Rational(e).q for e in v])
    v = v * den
    gg = sp.igcd(*[int(e) for e in v])
    v = v / gg
    return v, Gfree


lam1 = {(a, bb): 1 for a in NAMES for bb in NAMES}
v_std, Gfree_std = pinned_line(lam1)
out["pinned_line_std"] = [int(e) for e in v_std] if v_std is not None else None
out["phi_of_pinned_std"] = int((phi * v_std)[0, 0]) if v_std is not None else None
out["Gfree_std"] = [[sp.nsimplify(Gfree_std[i, j]) for j in range(4)] for i in range(4)]

random.seed(7)
moves = []
for trial in range(3):
    lam = {(a, bb): random.choice([1, 2, 3, 5, 7]) for a in NAMES for bb in NAMES}
    v_t, _ = pinned_line(lam)
    if v_t is None:
        moves.append("degenerate")
    else:
        same = (v_t == v_std) or (v_t == -v_std)
        moves.append([int(e) for e in v_t] if not same else "same")
out["pinned_line_robustness"] = moves

print()
print("================ RESULTS ================")
for k, v in out.items():
    print(f"{k}: {v}")
