#!/usr/bin/env python3
"""Round 2: canonical invariants of the duality-even broad coset + the
integral scalar-complex linking pairing (the only surviving canonical-pairing
candidate).

PART I  (lattice invariants in Pi_cap):
  - coboundary direction inside L, duality parity of it
  - Z3_S = S_sat / im(L)  (index-3 quotient) and its duality character
  - lattice indices: [F : F_+ + F_-], [F : S_sat + F_+]
  - descended canonical form Q_desc on im(L) (orthogonal projection off the
    P-supported coboundary line), primitive integral model, dets, mod 2/3
  - metric-pinned line B_pin = orthocomplement of S_+ inside F_+ under the
    harmonic Gram; robustness under random per-Hom-block rescalings
PART II (scalar metric cup / torsion linking):
  - scalar (constant-Z) bar complex of C in degrees 0..2 (+ cocycle check
    via triples); metric cup z_u . z_w for the four H^1 generators
  - rational exactness, denominator primes of a rational primitive,
    mod-p membership in im(d1_s) for each obstruction prime
  => values of the canonical linking pairing H^1 x H^1 -> tors H^2_s if any
"""
from __future__ import annotations

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "lib", "core"))

import os
import pickle
import random
import itertools
import sympy as sp

from group import POINTS, LINES, all_gl3f2, apply, matmul, ID, order_of
from group import find_objects, EDGES, EDGE_INDEX
from category import build, INV, PERM, NAMES
from intlinalg import saturated_kernel, snf_with_transforms

CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bl_cache.pkl")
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


if os.path.exists(CACHE):
    print("== loading cache ==", flush=True)
    with open(CACHE, "rb") as fh:
        C = pickle.load(fh)
    data = build()   # cheap enough relative to duality; needed for morph objects
else:
    C = None
    data = build()

sub, basis, dim, morph = data["sub"], data["basis"], data["dim"], data["morph"]
d0, d1 = data["d0"], data["d1"]
C0, C1, C1i = data["C0"], data["C1"], data["C1i"]
mor1 = [(a, b, g) for a in NAMES for b in NAMES for g in morph[(a, b)]]

if C is None:
    print("== duality chain map ==", flush=True)
    sperm = [0] * len(EDGES)
    for i, (p, L_) in enumerate(EDGES):
        sperm[i] = EDGE_INDEX[(sigma_line(L_), sigma_point(p))]
    conj = {}
    for g in G:
        def act(p, g=g):
            Lp = sigma_point(p)
            gL = frozenset(apply(g, q) for q in Lp)
            return sigma_line(gL)
        conj[g] = tuple(act(e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))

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
                v[pp[i], 0] = -u[i, 0]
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

    K = saturated_kernel(d1)
    X = sp.Matrix.hstack(*[K.gauss_jordan_solve((T1 * K)[:, j])[0] for j in range(K.cols)])
    M = sp.Matrix.hstack(*[K.gauss_jordan_solve(d0[:, j])[0] for j in range(d0.shape[1])])
    U, Sm, Vt = snf_with_transforms(M)
    C = {"K": K, "X": X, "M": M, "U": U, "typemap": typemap}
    with open(CACHE, "wb") as fh:
        pickle.dump(C, fh)
    print("== cache written ==", flush=True)

K, X, M, U = C["K"], C["X"], C["M"], C["U"]
typemap = C["typemap"]
D20 = U * X * U.inv()
F_dual = D20[16:20, 16:20]

# ---------- PART I ----------
print("== PART I: lattice invariants ==", flush=True)
P_idx = [n for n, (m, i) in enumerate(C1) if m[0] == "C2 involution" and m[1] == "S3 flag"]
nonP = [i for i in range(len(C1)) if i not in set(P_idx)]
Lx = saturated_kernel(K[nonP, :])
YL = U * Lx
S_gens = YL[16:20, :]

DS_cols = []
for j in range(Lx.cols):
    sol, _ = Lx.gauss_jordan_solve(X * Lx[:, j])
    DS_cols.append(sol)
DS = sp.Matrix.hstack(*DS_cols)

# coboundary direction: kernel of L -> Pi_cap (torsion known 0 on L)
ker_cls = saturated_kernel(sp.Matrix.vstack(S_gens, sp.Matrix([[int(YL[15, j]) for j in range(Lx.cols)]])))
out["L_to_class_kernel_rank"] = ker_cls.cols
e_c = ker_cls[:, 0]
out["e_c"] = [int(v) for v in e_c]
sol, _ = ker_cls.gauss_jordan_solve(DS * e_c)
out["coboundary_duality_eigen"] = [sp.nsimplify(v) for v in sol]

# S_sat and the Z/3 quotient
US_, SS_, VS_ = snf_with_transforms(S_gens)
sdiag = [int(SS_[i, i]) for i in range(min(SS_.shape)) if SS_[i, i] != 0]
out["S_gens_smith"] = sdiag
Uinv_ = US_.inv()
S_sat = Uinv_[:, :3]                        # basis of saturation (columns, Z^4)
phi = US_[3, :]                             # primitive functional vanishing on S
out["phi"] = [int(v) for v in phi]

# generator of S_sat/im(L): v with 3v in im(L), v not in im(L)
# im(L) lattice basis in Z^4: columns of S_gens (rank 3): HNF via snf
# v = column of S_sat with invariant factor 3: from U,S,V: S_gens = US_^-1 * SS_ * VS_^-1
v3 = Uinv_[:, 2] if sdiag[2] == 3 else None
out["v3"] = [int(x) for x in v3]
# check 3*v3 in imL, v3 not in imL
_snf_cache = {}
def in_lattice(B, v):
    """Integral membership of v in the column lattice of B, via Smith."""
    key = id(B)
    if key not in _snf_cache:
        _snf_cache[key] = snf_with_transforms(B)
    U_, S_, V_ = _snf_cache[key]
    w = U_ * v
    r = sum(1 for i in range(min(S_.shape)) if S_[i, i] != 0)
    ok = all(int(w[i]) % int(S_[i, i]) == 0 for i in range(r)) and \
        all(w[i] == 0 for i in range(r, B.rows))
    y = sp.zeros(B.cols, 1)
    for i in range(r):
        y[i, 0] = sp.Rational(w[i], S_[i, i])
    return ok, V_ * y
ok3, _ = in_lattice(S_gens, 3 * v3)
ok1, _ = in_lattice(S_gens, v3)
out["v3_checks"] = (ok3, not ok1)
# duality on Z3_S: D v3 = eps v3 mod imL ?
Dv3 = F_dual * v3
okd, sol = in_lattice(S_gens, Dv3 - v3)
eps = None
if okd:
    eps = 1
else:
    okd2, _ = in_lattice(S_gens, Dv3 + v3)
    if okd2:
        eps = -1
out["duality_on_Z3S"] = eps

# eigenlattices and indices
Fplus = saturated_kernel(F_dual - sp.eye(4))
Fminus = saturated_kernel(F_dual + sp.eye(4))
pm = sp.Matrix.hstack(Fplus, Fminus)
out["index_F_over_Fplus_plus_Fminus"] = abs(int(pm.det()))
sf = sp.Matrix.hstack(S_sat, Fplus)
US2, SS2, VS2 = snf_with_transforms(sf)
out["smith_S_sat_plus_Fplus"] = [int(SS2[i, i]) for i in range(4)]
vals_plus = [int((phi * Fplus[:, j])[0, 0]) for j in range(2)]
out["phi_on_Fplus"] = vals_plus
out["d_plus"] = sp.igcd(*vals_plus)
out["Fminus_in_S_sat"] = all(in_lattice(S_sat, Fminus[:, j])[0] for j in range(2))
# S_plus (even class direction) in Z^4:
Splus_L = saturated_kernel(DS - sp.eye(Lx.cols))
out["Splus_L_rank"] = Splus_L.cols
splus_class = S_gens * Splus_L[:, 0]
g_ = sp.igcd(*[int(x) for x in splus_class])
splus_class = splus_class / g_
out["Splus_class"] = [int(x) for x in splus_class]

# descended canonical form on im(L): project off e_c under the block Gram
Gram_C2 = basis["C2 involution"].T * basis["C2 involution"]
dC2 = dim["C2 involution"]
morphs_P = morph[("C2 involution", "S3 flag")]
z = [K * Lx[:, j] for j in range(Lx.cols)]
QS = sp.zeros(Lx.cols, Lx.cols)
for jj in range(Lx.cols):
    for kk in range(jj, Lx.cols):
        val = 0
        for g in morphs_P:
            base = C1i[(("C2 involution", "S3 flag", g), 0)]
            u = sp.Matrix([z[jj][base + t, 0] for t in range(dC2)])
            w = sp.Matrix([z[kk][base + t, 0] for t in range(dC2)])
            val += (u.T * Gram_C2 * w)[0, 0]
        QS[jj, kk] = val
        QS[kk, jj] = val
# choose class-basis: columns of Lx mapping to S_gens; complement of e_c:
# use snf to get complement of e_c inside Z^4 of L-coords
Ue, Se, Ve = snf_with_transforms(e_c)
comp_ec = Ue.inv()[:, 1:]                    # 4x3 complement basis
# Q_desc(u) = Q(u - (Q(u,e_c)/Q(e_c,e_c)) e_c) on complement
qec = (e_c.T * QS * e_c)[0, 0]
Qd = sp.zeros(3, 3)
for i in range(3):
    for j in range(3):
        ui, uj = comp_ec[:, i], comp_ec[:, j]
        Qd[i, j] = (ui.T * QS * uj)[0, 0] - (ui.T * QS * e_c)[0, 0] * (e_c.T * QS * uj)[0, 0] / qec
den = sp.ilcm(*[sp.Rational(Qd[i, j]).q for i in range(3) for j in range(3)])
Qdi = Qd * den
gcdq = sp.igcd(*[int(Qdi[i, j]) for i in range(3) for j in range(3) if Qdi[i, j] != 0])
Qdi = Qdi / gcdq
out["Q_desc_primitive"] = Qdi.tolist()
out["Q_desc_det"] = int(Qdi.det())
out["Q_desc_denominator"] = int(den)
# class coordinates of the complement basis (in Z^4 free coords):
cls_basis = S_gens * comp_ec                 # 4x3, basis of im(L) (check rank 3)
out["cls_basis_rank"] = cls_basis.rank()
# duality matrix on im(L) in this basis:
Dcols = []
okall = True
for j in range(3):
    okj, sol = in_lattice(cls_basis, F_dual * cls_basis[:, j])
    okall = okall and okj
    Dcols.append(sol)
Dimg = sp.Matrix.hstack(*Dcols)
out["imL_duality_stable"] = okall
out["Q_desc_duality_isometry"] = sp.simplify(Dimg.T * Qdi * Dimg - Qdi) == sp.zeros(3, 3)
# mod 3 / mod 2 structure of Q_desc
Q3 = sp.Matrix(3, 3, lambda i, j: int(Qdi[i, j]) % 3)
out["Q_desc_mod3"] = Q3.tolist()
out["Q_desc_mod3_det"] = int(Qdi.det()) % 3
Q2m = sp.Matrix(3, 3, lambda i, j: int(Qdi[i, j]) % 2)
out["Q_desc_mod2"] = Q2m.tolist()
# S_+ coordinates in cls_basis and Q values:
oksp, spc = in_lattice(cls_basis, splus_class)
out["Q_desc_on_Splus"] = None
if oksp:
    out["Q_desc_on_Splus"] = int((spc.T * Qdi * spc)[0, 0])
    out["Splus_cls_coords"] = [sp.nsimplify(x) for x in spc]

# harmonic pinning, corrected robustness
print("== PART I(e): harmonic pinning ==", flush=True)
GramO = {a: basis[a].T * basis[a] for a in NAMES}


def gram_K(lams):
    GK = sp.zeros(20, 20)
    for (a, bb, g) in mor1:
        lam = lams[(a, bb)]
        base = C1i[((a, bb, g), 0)]
        Kblk = K[base:base + dim[a], :]
        GK += lam * (Kblk.T * GramO[a] * Kblk)
    return GK


def gfree(lams):
    GK = gram_K(lams)
    H = (M.T * GK).nullspace()
    Hm = sp.Matrix.hstack(*H)
    A = U[16:20, :] * Hm
    sec = Hm * A.inv()
    return sec.T * GK * sec


def pin(lams):
    Gf = gfree(lams)
    # line in F_+ orthogonal to S_+ (single condition)
    cond = (splus_class.T * Gf * Fplus)      # 1x2
    t = cond.T.nullspace() if cond.rows == 1 else None
    t = sp.Matrix([[-cond[0, 1]], [cond[0, 0]]])
    v = Fplus * t
    den = sp.ilcm(*[sp.Rational(e).q for e in v])
    v = v * den
    gg = sp.igcd(*[int(e) for e in v])
    return v / gg, Gf


lam1 = {(a, bb): 1 for a in NAMES for bb in NAMES}
v_std, Gf_std = pin(lam1)
out["B_pin_std"] = [int(e) for e in v_std]
out["phi_B_pin"] = int((phi * v_std)[0, 0])
random.seed(11)
rob = []
for trial in range(4):
    lam = {(a, bb): random.choice([1, 2, 3, 5, 7, 11]) for a in NAMES for bb in NAMES}
    v_t, _ = pin(lam)
    same = (v_t == v_std) or (v_t == -v_std)
    rob.append("same" if same else [int(e) for e in v_t])
out["B_pin_robust_general_lambda"] = rob
# duality-symmetric lambdas
rob2 = []
for trial in range(3):
    lam = {}
    for a in NAMES:
        for bb in NAMES:
            key = tuple(sorted([(a, bb), (typemap[a], typemap[bb])]))
            random.seed(hash(key) % 100000 + trial)
            lam[(a, bb)] = random.choice([1, 2, 3, 5, 7])
    v_t, _ = pin(lam)
    same = (v_t == v_std) or (v_t == -v_std)
    rob2.append("same" if same else [int(e) for e in v_t])
out["B_pin_robust_duality_sym_lambda"] = rob2
out["Gf_std_on_B_pin"] = sp.nsimplify((v_std.T * Gf_std * v_std)[0, 0])
out["Gf_std_on_Splus"] = sp.nsimplify((splus_class.T * Gf_std * splus_class)[0, 0])

for k, v in out.items():
    print(f"{k}: {v}", flush=True)

# ---------- PART II ----------
print("== PART II: scalar complex and metric cup ==", flush=True)
out2 = {}
n1 = len(mor1)
m1i = {m: i for i, m in enumerate(mor1)}
mor2 = [(m1, m2) for m1 in mor1 for m2 in mor1 if m1[1] == m2[0]]
n2 = len(mor2)
m2i = {p: i for i, p in enumerate(mor2)}
out2["n_objects"] = len(NAMES)
out2["n_morphisms"] = n1
out2["n_composable_pairs"] = n2

# compose lookup
def compose_rep(a, g1, b, g2, c):
    gcomp = matmul(g2, g1)
    key = frozenset(matmul(x, gcomp) for x in sub[c])
    for g in morph[(a, c)]:
        if frozenset(matmul(x, g) for x in sub[c]) == key:
            return g
    raise RuntimeError


comp_cache = {}
for (m1, m2) in mor2:
    a, b, g1 = m1
    _, c, g2 = m2
    comp_cache[(m1, m2)] = (a, c, compose_rep(a, g1, b, g2, c))

# scalar d1_s: rows = mor2, cols = mor1: z(m2) - z(comp) + z(m1)
rows_d1s = []
for (m1, m2) in mor2:
    r = {}
    r[m1i[m2]] = r.get(m1i[m2], 0) + 1
    mc = comp_cache[(m1, m2)]
    r[m1i[mc]] = r.get(m1i[mc], 0) - 1
    r[m1i[m1]] = r.get(m1i[m1], 0) + 1
    rows_d1s.append(r)

# metric cup for cocycles zc (in C1 coords, 164): value on pair (m1, m2):
# <z(m1), F_{m1} z(m2)> in St^{a}, F_{m1}: St^b -> St^a restriction matrix
# rebuild restriction matrices (same as transporter build)
def restriction(g, a, b):
    Ba, Bb = basis[a], basis[b]
    pj = PERM[INV[g]]
    cols = []
    for k in range(dim[b]):
        u = Bb[:, k]
        gu = sp.zeros(21, 1)
        for i in range(21):
            gu[pj[i], 0] = u[i, 0]
        sol, _ = Ba.gauss_jordan_solve(gu)
        cols.append(sol)
    return sp.Matrix.hstack(*cols) if cols else sp.zeros(dim[a], 0)


Fmat = {(a, b, g): restriction(g, a, b) for (a, b, g) in mor1}


def block(zc, m):
    a = m[0]
    base = C1i[(m, 0)]
    return sp.Matrix([zc[base + t, 0] for t in range(dim[a])])


def metric_cup(zu, zw):
    cup = [0] * n2
    for idx, (m1, m2) in enumerate(mor2):
        a = m1[0]
        u = block(zu, m1)
        w = block(zw, m2)
        val = (u.T * GramO[a] * (Fmat[m1] * w))[0, 0]
        cup[idx] = int(val)
    return cup


# cocycle check for a scalar 2-cochain: (d2 c)(m1,m2,m3) =
#   c(m2,m3) - c(m1m2? ...) standard bar: c(m2,m3) - c(m2m1?..)
# convention consistent with d1_s above:
# (d2 c)(m1,m2,m3) = c(m2,m3) - c(comp(m1,m2),m3) + c(m1,comp(m2,m3)) - c(m1,m2)
def d2_eval(c):
    bad = 0
    for m1 in mor1:
        for m2 in mor1:
            if m1[1] != m2[0]:
                continue
            c12 = comp_cache[(m1, m2)]
            for m3 in mor1:
                if m2[1] != m3[0]:
                    continue
                c23 = comp_cache[(m2, m3)]
                v = (c[m2i[(m2, m3)]] - c[m2i[(c12, m3)]]
                     + c[m2i[(m1, c23)]] - c[m2i[(m1, m2)]])
                if v != 0:
                    bad += 1
    return bad


# representative cocycles: four class generators: 3 small (im(L) basis) + broad
x_cls = [Lx * comp_ec[:, j] for j in range(3)]            # small classes
# broad: x in Z^20 with class = B_pin (free part), torsion 0:
target = sp.zeros(20, 1)
for i in range(4):
    target[16 + i, 0] = v_std[i, 0]
x_b = U.inv() * target
assert all(sp.Rational(e).q == 1 for e in x_b)
zs = [K * x for x in x_cls] + [K * x_b]
labels = ["small1", "small2", "small3", "broad(B_pin)"]

# sparse mod-p membership solver: is vec in column span of d1_s^T layout?
# we need: cup (in Z^{n2}) in image of d1_s applied to xi in Z^{n1}:
# cup = d1_s xi. Solve rationally first with sympy on the sparse system via
# least-structure: build d1_s as sympy Matrix only once (n2 x n1).
print(f"building d1_s ({n2} x {n1}) ...", flush=True)
d1s = sp.zeros(n2, n1)
for i, r in enumerate(rows_d1s):
    for j, v in r.items():
        d1s[i, j] = v

def mod_p_in_image(Arows, vec, p):
    """Gaussian elimination mod p for A xi = vec, A given as list of dict rows."""
    n = len(Arows)
    m_ = n1
    A = [[0] * (m_ + 1) for _ in range(n)]
    for i, r in enumerate(Arows):
        for j, v in r.items():
            A[i][j] = v % p
        A[i][m_] = vec[i] % p
    r = 0
    for c_ in range(m_):
        piv = next((i for i in range(r, n) if A[i][c_] % p), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        ip = pow(A[r][c_], -1, p)
        A[r] = [(x * ip) % p for x in A[r]]
        for i in range(n):
            if i != r and A[i][c_] % p:
                f = A[i][c_]
                Ai, Ar = A[i], A[r]
                A[i] = [(Ai[k] - f * Ar[k]) % p for k in range(m_ + 1)]
        r += 1
        if r == n:
            break
    for i in range(r, n):
        if A[i][m_] % p:
            return False
    return True


cups = {}
cups_broad_raw = None
for iu, zu in enumerate(zs):
    for iw, zw in enumerate(zs):
        if iu > iw and False:
            continue
        cup = metric_cup(zu, zw)
        if iu == 3 and iw == 3:
            cups_broad_raw = cup
        nz = sum(1 for v in cup if v != 0)
        rec = {"support": nz}
        if nz:
            bad = d2_eval(cup)
            rec["cocycle"] = (bad == 0)
            vb = sp.Matrix(cup)
            try:
                sol, params = d1s.gauss_jordan_solve(vb)
                if params.rows:
                    sol = sol.subs({pp: 0 for pp in params})
                dens = 1
                for e in sol:
                    dens = sp.ilcm(dens, sp.Rational(e).q)
                rec["rational_exact"] = True
                rec["denominator"] = int(dens)
            except ValueError:
                rec["rational_exact"] = False
                dens = 1
            for p in {2, 3} | set(sp.factorint(int(dens)).keys()):
                rec[f"in_image_mod_{p}"] = mod_p_in_image(rows_d1s, cup, p)
        cups[(labels[iu], labels[iw])] = rec
        print(f"cup {labels[iu]} x {labels[iw]}: {rec}", flush=True)
out2["cups"] = {f"{a}|{b}": v for (a, b), v in cups.items()}

# representative-independence of the mod-3 obstruction for broad x broad:
zb = zs[3]
shift_results = []
for jcol in (0, 5, 11):
    zshift = zb + d0[:, jcol]
    cup1 = metric_cup(zshift, zb)
    diff = [cup1[i] - cups_broad_raw[i] for i in range(n2)]
    shift_results.append(mod_p_in_image(rows_d1s, diff, 3))
    cup2 = metric_cup(zb, zshift)
    diff2 = [cup2[i] - cups_broad_raw[i] for i in range(n2)]
    shift_results.append(mod_p_in_image(rows_d1s, diff2, 3))
out2["broad_cup_shift_invariance_mod3"] = shift_results

print("================ PART II RESULTS ================", flush=True)
for k, v in out2.items():
    print(f"{k}: {v}", flush=True)
