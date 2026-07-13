#!/usr/bin/env python3
"""Round 3: metric-free characterization of B_pin, integral scalar H^1/H^2,
larger robustness sweep."""
from __future__ import annotations

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "lib", "core"))

import os
import pickle
import random
import sympy as sp

from category import build, INV, PERM, NAMES
from intlinalg import saturated_kernel, snf_with_transforms

CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bl_cache.pkl")
with open(CACHE, "rb") as fh:
    C = pickle.load(fh)
K, X, M, U, typemap = C["K"], C["X"], C["M"], C["U"], C["typemap"]
data = build()
sub, basis, dim, morph = data["sub"], data["basis"], data["dim"], data["morph"]
d0, d1 = data["d0"], data["d1"]
C1, C1i = data["C1"], data["C1i"]
mor1 = [(a, b, g) for a in NAMES for b in NAMES for g in morph[(a, b)]]
out = {}

D20 = U * X * U.inv()
F_dual = D20[16:20, 16:20]
out["F_dual"] = F_dual.tolist()

# norm lattices
Np = (F_dual + sp.eye(4))    # image = (1+D)F
Nm = (F_dual - sp.eye(4))
def col_lattice_basis(A):
    U_, S_, V_ = snf_with_transforms(A)
    r = sum(1 for i in range(min(S_.shape)) if S_[i, i] != 0)
    Ui = U_.inv()
    return sp.Matrix.hstack(*[Ui[:, i] * S_[i, i] for i in range(r)])
Bp = col_lattice_basis(Np)
Bm = col_lattice_basis(Nm)
out["norm_plus_lattice"] = Bp.T.tolist()
out["norm_minus_lattice"] = Bm.T.tolist()

B_pin = sp.Matrix([0, 0, 1, 1])
Splus = sp.Matrix([1, 1, 0, 0])
v3 = sp.Matrix([0, 0, -1, 1])

_snf_cache = {}
def in_lattice(B, v):
    key = id(B)
    if key not in _snf_cache:
        _snf_cache[key] = snf_with_transforms(B)
    U_, S_, V_ = _snf_cache[key]
    w = U_ * v
    r = sum(1 for i in range(min(S_.shape)) if S_[i, i] != 0)
    ok = all(int(w[i]) % int(S_[i, i]) == 0 for i in range(r)) and \
        all(w[i] == 0 for i in range(r, B.rows))
    return ok

out["B_pin_in_normplus"] = in_lattice(Bp, B_pin)
out["Splus_in_normplus"] = in_lattice(Bp, Splus)
out["2Splus_in_normplus"] = in_lattice(Bp, 2 * Splus)
out["v3_in_normminus"] = in_lattice(Bm, v3)
# Smith of [B_pin Splus] vs norm-plus lattice: index
idx = sp.Matrix.hstack(Bp, B_pin).rank() == 2
UU, SS, VV = snf_with_transforms(Bp)
# express norm_plus in terms of B_pin, Splus:
cmb = sp.Matrix.hstack(B_pin, Splus)
sols = []
for j in range(Bp.cols):
    s, params = cmb.gauss_jordan_solve(Bp[:, j])
    sols.append([sp.nsimplify(x) for x in s])
out["normplus_in_terms_of_Bpin_Splus"] = sols

# --------- scalar complex integral H^1, H^2 ---------
print("== scalar complex integral cohomology ==", flush=True)
n1 = len(mor1)
m1i = {m: i for i, m in enumerate(mor1)}
mor2 = [(m1, m2) for m1 in mor1 for m2 in mor1 if m1[1] == m2[0]]
n2 = len(mor2)
m2i = {p: i for i, p in enumerate(mor2)}

from group import matmul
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

d0s = sp.zeros(n1, len(NAMES))
oi = {nm: i for i, nm in enumerate(NAMES)}
for (a, b, g) in mor1:
    r = m1i[(a, b, g)]
    d0s[r, oi[b]] += 1
    d0s[r, oi[a]] += -1
d1s = sp.zeros(n2, n1)
for (m1, m2) in mor2:
    i = m2i[(m1, m2)]
    d1s[i, m1i[m2]] += 1
    d1s[i, m1i[comp_cache[(m1, m2)]]] += -1
    d1s[i, m1i[m1]] += 1

K1s = saturated_kernel(d1s)          # scalar 1-cocycles
M1s = sp.Matrix.hstack(*[K1s.gauss_jordan_solve(d0s[:, j])[0] for j in range(d0s.cols)])
U1, S1, V1 = snf_with_transforms(M1s)
diag1 = [int(S1[i, i]) for i in range(min(S1.shape))]
out["scalar_H1_invariants"] = diag1
out["scalar_H1_free_rank"] = K1s.cols - sum(1 for d in diag1 if d != 0)

# H^2: need ker d2s. Build d2s rows over composable triples.
mor3 = [(m1, m2, m3) for (m1, m2) in mor2 for m3 in mor1 if m2[1] == m3[0]]
print(f"n3 (triples) = {len(mor3)}", flush=True)
rows = []
for (m1, m2, m3) in mor3:
    r = {}
    def add(p, v):
        r[m2i[p]] = r.get(m2i[p], 0) + v
    add((m2, m3), 1)
    add((comp_cache[(m1, m2)], m3), -1)
    add((m1, comp_cache[(m2, m3)]), 1)
    add((m1, m2), -1)
    rows.append(r)
d2s = sp.zeros(len(mor3), n2)
for i, r in enumerate(rows):
    for j, v in r.items():
        d2s[i, j] = v
print("computing ker d2s ...", flush=True)
K2s = saturated_kernel(d2s)
print(f"ker d2s rank = {K2s.cols}", flush=True)
M2s = sp.Matrix.hstack(*[K2s.gauss_jordan_solve(d1s[:, j])[0] for j in range(n1)])
U2, S2, V2 = snf_with_transforms(M2s)
diag2 = [int(S2[i, i]) for i in range(min(S2.shape))]
out["scalar_H2_invariants"] = [d for d in diag2 if d not in (0,)]
out["scalar_H2_free_rank"] = K2s.cols - sum(1 for d in diag2 if d != 0)
out["scalar_H2_torsion"] = [d for d in diag2 if d not in (0, 1)]

# --------- robustness sweep (20 draws) ---------
print("== robustness sweep ==", flush=True)
GramO = {a: basis[a].T * basis[a] for a in NAMES}
def gram_K(lams):
    GK = sp.zeros(20, 20)
    for (a, bb, g) in mor1:
        base = C1i[((a, bb, g), 0)]
        Kblk = K[base:base + dim[a], :]
        GK += lams[(a, bb)] * (Kblk.T * GramO[a] * Kblk)
    return GK

Fplus = saturated_kernel(F_dual - sp.eye(4))
def pin(lams):
    GK = gram_K(lams)
    H = (M.T * GK).nullspace()
    Hm = sp.Matrix.hstack(*H)
    A = U[16:20, :] * Hm
    sec = Hm * A.inv()
    Gf = sec.T * GK * sec
    cond = (Splus.T * Gf * Fplus)
    t = sp.Matrix([[-cond[0, 1]], [cond[0, 0]]])
    v = Fplus * t
    den = 1
    for e in v:
        den = sp.ilcm(den, sp.Rational(e).q)
    v = v * den
    gg = sp.igcd(*[int(e) for e in v])
    return v / gg

random.seed(2026)
diffs = 0
for _ in range(20):
    lam = {(a, bb): random.choice([1, 2, 3, 5, 7, 11, 13]) for a in NAMES for bb in NAMES}
    v_t = pin(lam)
    if not (v_t == B_pin or v_t == -B_pin):
        diffs += 1
        print("MOVED:", [int(e) for e in v_t], flush=True)
out["pin_sweep_20_moved"] = diffs

for k, v in out.items():
    print(f"{k}: {v}", flush=True)
