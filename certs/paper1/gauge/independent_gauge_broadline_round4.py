#!/usr/bin/env python3
"""Round 4: the COMPLETE metric-cup pairing  Pi_cap x Pi_cap -> H^2_scalar(Z) = Z/3.

Basis: e16..e19 (full free basis, Smith coords) and the torsion class tau (e15).
For each ordered pair: metric cup as scalar 2-cochain; cocycle check; integral/
mod-3 exactness; if nonzero mod 3, its Z/3 value against the Smith generator of
H^2_scalar; coboundary-shift invariance."""
from __future__ import annotations

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "lib", "core"))

import os
import pickle
import sympy as sp

from group import matmul
from category import build, INV, PERM, NAMES
from intlinalg import saturated_kernel, snf_with_transforms

CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bl_cache.pkl")
with open(CACHE, "rb") as fh:
    C = pickle.load(fh)
K, X, M, U = C["K"], C["X"], C["M"], C["U"]
data = build()
sub, basis, dim, morph = data["sub"], data["basis"], data["dim"], data["morph"]
d0 = data["d0"]
C1, C1i = data["C1"], data["C1i"]
mor1 = [(a, b, g) for a in NAMES for b in NAMES for g in morph[(a, b)]]
n1 = len(mor1)
m1i = {m: i for i, m in enumerate(mor1)}
mor2 = [(m1, m2) for m1 in mor1 for m2 in mor1 if m1[1] == m2[0]]
n2 = len(mor2)
m2i = {p: i for i, p in enumerate(mor2)}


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

rows_d1s = []
for (m1, m2) in mor2:
    r = {}
    for key, v in ((m1i[m2], 1), (m1i[comp_cache[(m1, m2)]], -1), (m1i[m1], 1)):
        r[key] = r.get(key, 0) + v
    rows_d1s.append(r)
d1s = sp.zeros(n2, n1)
for i, r in enumerate(rows_d1s):
    for j, v in r.items():
        d1s[i, j] = v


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
GramO = {a: basis[a].T * basis[a] for a in NAMES}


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
        cup[idx] = int((u.T * GramO[a] * (Fmat[m1] * w))[0, 0])
    return cup


def d2_bad(c):
    bad = 0
    for (m1, m2) in mor2:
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


def mod_p_in_image(vec, p):
    n = len(rows_d1s)
    A = [[0] * (n1 + 1) for _ in range(n)]
    for i, r in enumerate(rows_d1s):
        for j, v in r.items():
            A[i][j] = v % p
        A[i][n1] = vec[i] % p
    r = 0
    for c_ in range(n1):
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
                A[i] = [(Ai[k2] - f * Ar[k2]) % p for k2 in range(n1 + 1)]
        r += 1
    return all(A[i][n1] % p == 0 for i in range(r, n))


Uinv = U.inv()
reps = {}
for lab, coord in (("e16", 16), ("e17", 17), ("e18", 18), ("e19", 19), ("tau", 15)):
    t = sp.zeros(20, 1)
    t[coord, 0] = 1
    x = Uinv * t
    reps[lab] = K * x

# sanity: 3*tau is a coboundary (torsion order 3)
xt = Uinv[:, 15] * 3
sol, params = M.gauss_jordan_solve(xt)
if params.rows:
    sol = sol.subs({pp: 0 for pp in params})
print("3*tau_is_coboundary:", all(sp.Rational(e).q == 1 for e in sol), flush=True)

labs = ["e16", "e17", "e18", "e19", "tau"]
table = {}
nonzero_cups = {}
for a_ in labs:
    for b_ in labs:
        cup = metric_cup(reps[a_], reps[b_])
        nz = sum(1 for v in cup if v)
        rec = {"support": nz}
        if nz:
            rec["cocycle"] = d2_bad(cup) == 0
            vb = sp.Matrix(cup)
            sol, params = d1s.gauss_jordan_solve(vb)
            if params.rows:
                sol = sol.subs({pp: 0 for pp in params})
            dens = 1
            for e in sol:
                dens = sp.ilcm(dens, sp.Rational(e).q)
            rec["denominator"] = int(dens)
            rec["exact_mod3"] = mod_p_in_image(cup, 3)
            if not rec["exact_mod3"]:
                nonzero_cups[(a_, b_)] = cup
        table[(a_, b_)] = rec
        print(f"cup {a_} x {b_}: {rec}", flush=True)

if nonzero_cups:
    print("== evaluating nonzero classes in H^2_s = Z/3 ==", flush=True)
    mor3 = [(m1, m2, m3) for (m1, m2) in mor2 for m3 in mor1 if m2[1] == m3[0]]
    d2s = sp.zeros(len(mor3), n2)
    for i, (m1, m2, m3) in enumerate(mor3):
        c12 = comp_cache[(m1, m2)]
        c23 = comp_cache[(m2, m3)]
        for p_, v in (((m2, m3), 1), ((c12, m3), -1), ((m1, c23), 1), ((m1, m2), -1)):
            d2s[i, m2i[p_]] += v
    K2s = saturated_kernel(d2s)
    M2s = sp.Matrix.hstack(*[K2s.gauss_jordan_solve(d1s[:, j])[0] for j in range(n1)])
    U2, S2, V2 = snf_with_transforms(M2s)
    tor_row = None
    for i in range(min(S2.shape)):
        if S2[i, i] == 3:
            tor_row = i
    print("torsion smith row:", tor_row, flush=True)
    for (a_, b_), cup in nonzero_cups.items():
        y, params = K2s.gauss_jordan_solve(sp.Matrix(cup))
        if params.rows:
            y = y.subs({pp: 0 for pp in params})
        w = U2 * y
        print(f"[cup {a_} x {b_}] Z/3 value = {int(w[tor_row]) % 3}", flush=True)

    # shift invariance mod 3 for a nonzero case
    (a_, b_), cup0 = next(iter(nonzero_cups.items()))
    shifts = []
    for jcol in (0, 7):
        z1 = reps[a_] + d0[:, jcol]
        c1 = metric_cup(z1, reps[b_])
        shifts.append(mod_p_in_image([c1[i] - cup0[i] for i in range(n2)], 3))
        z2 = reps[b_] + d0[:, jcol]
        c2 = metric_cup(reps[a_], z2)
        shifts.append(mod_p_in_image([c2[i] - cup0[i] for i in range(n2)], 3))
    print("shift_invariance_mod3:", shifts, flush=True)
print("DONE", flush=True)
