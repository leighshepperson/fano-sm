#!/usr/bin/env python3
"""Adversarial re-verification of v10_klein_a2pp.py, written from scratch.

Part 1: Chevalley-Weil for the (0;2,3,7) Hurwitz action of G = GL(3,2) = PSL(2,7)
        - fresh eigenvalue-multiplicity code (numeric, 40-digit, rounded+asserted)
        - BOTH eigenvalue conventions (zeta^a vs zeta^-a) and BOTH order-7 classes
        - calibration of the formula on an explicit cyclic curve y^3 = x^4 - 1
          where H^0(Omega) is written down by hand
        - independent cross-check via holomorphic Lefschetz: tr(g|H^1) = 2 - #Fix(g)
        - Hurwitz-triple existence for both order-7 classes
Part 2: A_2^++ Coxeter/Salem
        - fresh charpoly by det-interpolation (NOT Newton traces) for headline checks
        - full sweep over ALL integer GCMs (symmetric AND non-symmetric),
          off-diag entries in {0,-1,-2,-3}, via exact int64 numpy batch
        - paw-count 12 = 24/|Aut(paw)| checked independently
Part 3: nerve scalar cohomology of the 8-object transporter category
        - own composable pairs/triples, own coboundaries, associativity check
        - H^0, H^1, H^2 over Z via SNF of small matrices + a rigorous rank
          argument for the big d2 (im d1 <= ker d2 gives the upper bound,
          mod-p rank gives the matching lower bound)
"""
import sys, time, itertools, cmath
from fractions import Fraction

import os
VER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core")
sys.path.insert(0, VER)

import numpy as np
import sympy as sp

RESULTS = {}
def check(name, ok, extra=""):
    RESULTS[name] = bool(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({extra})" if extra else ""))
    sys.stdout.flush()

T0 = time.time()
def tick(msg):
    print(f"-- {msg}  [t={time.time()-T0:.1f}s]"); sys.stdout.flush()

# ===================================================================
# PART 1 : Chevalley-Weil / Klein quartic
# ===================================================================
tick("Part 1: group, classes, character table (via v1_geometry, allowed)")
from group import (conjugacy_classes, class_multiplication_and_table,
                   order_of, matmul, ID, G)

classes, inv = conjugacy_classes()
reps, sizes, inv_class, table = class_multiplication_and_table(classes, inv)
k = len(reps)
idc = next(i for i in range(k) if sizes[i] == 1)
ecl = {g: i for i, c in enumerate(classes) for g in c}

# numeric character table, 40 digits
CT = [[complex(sp.N(chi[i], 40)) for i in range(k)] for chi in table]
degs = [round(CT[r][idc].real) for r in range(k)]
check("irrep degrees {1,3,3,6,7,8}", sorted(degs) == [1, 3, 3, 6, 7, 8])
triv_rows = [r for r in range(k) if degs[r] == 1]
check("exactly one linear character (so det of ANY irrep is trivial)",
      len(triv_rows) == 1 and all(abs(CT[triv_rows[0]][i] - 1) < 1e-25 for i in range(k)))
u_rows = [r for r in range(k) if degs[r] == 3]
check("the two degree-3 rows are complex conjugates of each other",
      all(abs(CT[u_rows[0]][i] - CT[u_rows[1]][i].conjugate()) < 1e-20 for i in range(k)))

def gpow(g, n):
    x = ID
    for _ in range(n):
        x = matmul(x, g)
    return x

c2 = next(i for i in range(k) if order_of(reps[i]) == 2)
c3 = next(i for i in range(k) if order_of(reps[i]) == 3)
c7s = [i for i in range(k) if order_of(reps[i]) == 7]
assert len(c7s) == 2

# Riemann-Hurwitz for (0;2,3,7): 2g-2 = 168*(1 - 1/2 - 1/3 - 1/7)
gX = Fraction(168) * (1 - Fraction(1,2) - Fraction(1,3) - Fraction(1,7)) / 2 + 1
check("Riemann-Hurwitz genus 3, Hurwitz bound attained",
      gX == 3 and 84 * (int(gX) - 1) == 168)

def eig_mult(row, ci, m, a):
    """Fresh: multiplicity of eigenvalue e^{2 pi i a/m} of rho(g), g in class ci."""
    g = reps[ci]
    s = sum(CT[row][ecl[gpow(g, t)]] * cmath.exp(-2j * cmath.pi * a * t / m)
            for t in range(m)) / m
    r = round(s.real)
    assert abs(s - r) < 1e-12, (row, ci, m, a, s)
    return r

# spectral consistency: sum_a N = deg, sum_a N zeta^a = chi(g)
spec_ok = True
for row in range(k):
    for (ci, m) in [(c2, 2), (c3, 3), (c7s[0], 7), (c7s[1], 7)]:
        Ns = [eig_mult(row, ci, m, a) for a in range(m)]
        spec_ok &= (sum(Ns) == degs[row])
        rec = sum(Ns[a] * cmath.exp(2j * cmath.pi * a / m) for a in range(m))
        spec_ok &= abs(rec - CT[row][ci]) < 1e-10
check("eigenvalue multiplicities: sum = deg and reconstruct chi(g)", spec_ok)

# order-3 class: N_{3,1} == N_{3,2} for every irrep  ->  the 2- and 3-branch
# contributions are identical under BOTH eigenvalue conventions; only the
# order-7 branch is convention-sensitive.
check("order-3 eigenvalue mults symmetric (2,3 branches convention-independent)",
      all(eig_mult(r, c3, 3, 1) == eig_mult(r, c3, 3, 2) for r in range(k)))

def chevalley_weil(c7, sign):
    """N_rho = deg*(g0-1) + sum_i sum_{a=1}^{m-1} (a/m) N_{i,a}, g0 = 0,
    N_{i,a} = mult of eigenvalue zeta^{sign*a} of rho(g_i). Trivial rho -> g0 = 0."""
    out = []
    for row in range(k):
        if degs[row] == 1:
            out.append(0)
            continue
        N = Fraction(-degs[row])
        for (ci, m) in [(c2, 2), (c3, 3), (c7, 7)]:
            for a in range(1, m):
                N += Fraction(a, m) * eig_mult(row, ci, m, (sign * a) % m)
        assert N.denominator == 1, (row, N)
        out.append(int(N))
    return out

scen = {}
shape_ok, total_ok = True, True
for c7 in c7s:
    for sign in (1, -1):
        v = chevalley_weil(c7, sign)
        scen[(c7, sign)] = v
        nz = [(degs[r], v[r]) for r in range(k) if v[r] != 0]
        shape_ok &= (nz == [(3, 1)])
        total_ok &= (sum(degs[r] * v[r] for r in range(k)) == 3)
check("CW: EVERY convention choice yields exactly one deg-3 irrep, mult 1", shape_ok)
check("CW: total dim = genus = 3 in every convention", total_ok)

def picked_row(v):
    nz = [r for r in range(k) if v[r] != 0]
    return nz[0] if len(nz) == 1 else None

pA = picked_row(scen[(c7s[0], 1)])
check("CW: flipping eigenvalue convention (zeta^a -> zeta^-a) swaps U <-> U-bar",
      picked_row(scen[(c7s[0], -1)]) == (u_rows[0] if pA == u_rows[1] else u_rows[1])
      and picked_row(scen[(c7s[0], -1)]) != pA)
check("CW: swapping which order-7 class is the branch monodromy ALSO swaps U <-> U-bar",
      picked_row(scen[(c7s[1], 1)]) != pA and picked_row(scen[(c7s[1], -1)]) == pA)
check("CW: the OTHER deg-3 irrep gets multiplicity 0 (in each convention)",
      all(sum(1 for r in u_rows if scen[key][r] != 0) == 1 for key in scen))

# v10's exact choice: first order-7 class in the deterministic class order, sign=+1
v10_vec = scen[(c7s[0], 1)]
check("v10's own convention reproduces mult vector: one (3,1), rest 0",
      [(degs[r], v10_vec[r]) for r in range(k) if v10_vec[r] != 0] == [(3, 1)])

# ---- independent cross-check: holomorphic Lefschetz  tr(g|H^1) = 2 - #Fix(g)
tick("Part 1: Lefschetz fixed-point cross-check")
H2s = {ID, reps[c2]}
H3s = {gpow(reps[c3], t) for t in range(3)}
H7s = {gpow(reps[c7s[0]], t) for t in range(7)}

def fixcount(g):
    tot = 0
    for H in (H2s, H3s, H7s):
        cnt = sum(1 for x in G if matmul(matmul(inv[x], g), x) in H)
        assert cnt % len(H) == 0
        tot += cnt // len(H)
    return tot

fixes = {i: (None if sizes[i] == 1 else fixcount(reps[i])) for i in range(k)}
chiH1 = [6.0 if sizes[i] == 1 else 2.0 - fixes[i] for i in range(k)]
lef = []
for row in range(k):
    s = sum(sizes[i] * chiH1[i] * CT[row][i].conjugate() for i in range(k)) / 168
    r = round(s.real)
    assert abs(s - r) < 1e-10
    lef.append(r)
check("Lefschetz: H^1(X,C) = U + U-bar exactly (both deg-3 irreps once, rest 0)",
      all(lef[r] == (1 if r in u_rows else 0) for r in range(k)),
      f"Fix counts by class order {[order_of(reps[i]) for i in range(k)]}: "
      f"{[fixes[i] for i in range(k)]}")
for c7 in c7s:
    pass
check("CW consistency: mults(zeta^a) + mults(zeta^-a) == Lefschetz H^1 decomposition",
      all([scen[(c7s[0], 1)][r] + scen[(c7s[0], -1)][r] == lef[r] for r in range(k)])
      and all([scen[(c7s[0], 1)][r] + scen[(c7s[1], 1)][r] == lef[r] for r in range(k)]))

# ---- Hurwitz triples with third entry in 7A and in 7B both exist
tick("Part 1: Hurwitz triple search")
found = {}
for a in classes[c2]:
    for b in classes[c3]:
        c = matmul(a, b)
        if order_of(c) != 7:
            continue
        cls = ecl[inv[c]]           # class of (ab)^{-1}, the third monodromy
        if cls in found:
            continue
        elems, frontier = {ID}, [ID]
        while frontier:
            x = frontier.pop()
            for gen in (a, b):
                y = matmul(x, gen)
                if y not in elems:
                    elems.add(y); frontier.append(y)
        if len(elems) == 168:
            found[cls] = (a, b)
        if len(found) == 2:
            break
    if len(found) == 2:
        break
check("generating (2,3,7)-triples exist with third class 7A AND with 7B "
      "(so which triplet is 'the' Hodge piece depends on the chosen triple)",
      set(found) == set(c7s))

# ---- calibration on an explicit curve: X: y^3 = x^4 - 1, G = Z/3
# sigma(x,y) = (x, zeta y), zeta = e^{2 pi i/3}.
# genus: RH for (0;3,3,3,3,3): 2g-2 = 3*(-2) + 5*2 = 4, g = 3.
# H^0(Omega) basis: dx/y, dx/y^2, x dx/y^2   (superelliptic basis, 3 = g).
# (sigma^{-1})^* (x^a dx / y^j) = zeta^{+j} x^a dx/y^j, so under the left action
# rho(g) = (g^{-1})^*, rho(sigma) has eigenvalues zeta^1, zeta^2, zeta^2:
#   mult(chi_1) = 1, mult(chi_2) = 2   [chi_k(sigma) = zeta^k]   <-- ground truth
# Under rho(g) = g^* instead: mult(chi_1) = 2, mult(chi_2) = 1.
# Branch data: 4 roots of x^4-1 (local uniformizer t = y, sigma: t -> zeta t,
# distinguished exponent 1) and infinity (x = w^-3, y = w^-4 u(w); y -> zeta y
# forces w -> zeta^2 w, distinguished exponent 2). Product of monodromies:
# sigma^(4*1+2) = sigma^6 = 1. OK.
gcal = Fraction(3 * (-2) + 5 * 2, 2) + 1
check("calibration curve genus 3 = #basis differentials", gcal == 3)
branch_exponents = [1, 1, 1, 1, 2]
check("calibration monodromy product trivial", sum(branch_exponents) % 3 == 0)
cal = {}
for sign in (1, -1):
    got = {}
    for kk in (1, 2):
        N = Fraction(-1)
        for j in branch_exponents:
            a_eig = (j * kk) % 3            # rho(g_i) = zeta^{j k}: eigenvalue exponent
            N += Fraction((sign * a_eig) % 3, 3)
        assert N.denominator == 1
        got[kk] = int(N)
    cal[sign] = got
check("calibration: zeta^{+a} convention reproduces the hand-computed "
      "H^0(Omega) = chi_1 + 2 chi_2 for rho(g) = (g^{-1})^*",
      cal[1] == {1: 1, 2: 2})
check("calibration: zeta^{-a} convention gives the rho(g) = g^* answer "
      "(2 chi_1 + chi_2): the two conventions are the two action conventions",
      cal[-1] == {1: 2, 2: 1})

# ===================================================================
# PART 2 : A_2^++ / Salem sweep
# ===================================================================
tick("Part 2: A2pp exact checks (det-interpolation charpoly)")
SALEM = (1, -1, -3, -1, 1)
A2pp = ((2, -1, -1, 0), (-1, 2, -1, 0), (-1, -1, 2, -1), (0, 0, -1, 2))
P24 = list(itertools.permutations(range(4)))

def psign(p):
    s = 1
    for i in range(4):
        for j in range(i + 1, 4):
            if p[i] > p[j]:
                s = -s
    return s

PS = [(p, psign(p)) for p in P24]

def det4(M):
    return sum(sgn * M[0][p[0]] * M[1][p[1]] * M[2][p[2]] * M[3][p[3]]
               for p, sgn in PS)

def charpoly4(M):
    """Monic charpoly of integer 4x4 by exact interpolation of det(tI - M)."""
    def p_at(t):
        return det4([[ (t if i == j else 0) - M[i][j] for j in range(4)]
                     for i in range(4)])
    c0 = p_at(0)
    p1, pm1, p2 = p_at(1), p_at(-1), p_at(2)
    c2_, rem = divmod(p1 + pm1 - 2 - 2 * c0, 2)
    assert rem == 0
    d_ = p1 - pm1                    # = 2 c3 + 2 c1
    e_ = p2 - 16 - 4 * c2_ - c0      # = 8 c3 + 2 c1
    c3_, rem = divmod(e_ - d_, 6)
    assert rem == 0
    c1_, rem = divmod(d_ - 2 * c3_, 2)
    assert rem == 0
    assert p_at(-2) == 16 - 8 * c3_ + 4 * c2_ - 2 * c1_ + c0   # 5th point check
    return (1, c3_, c2_, c1_, c0)

def reflections(C):
    R = []
    for i in range(4):
        S = [[1 if a == b else 0 for b in range(4)] for a in range(4)]
        for j in range(4):
            S[i][j] -= C[i][j]
        R.append(S)
    return R

def mm4(A, B):
    return [[sum(A[i][t] * B[t][j] for t in range(4)) for j in range(4)]
            for i in range(4)]

def cox_polys_exact(C):
    R = reflections(C)
    out = set()
    for p in P24:
        M = R[p[0]]
        for i in p[1:]:
            M = mm4(M, R[i])
        out.add(charpoly4(M))
    return out

check("A2pp: ALL 24 reflection orderings give the Salem charpoly "
      "t^4 - t^3 - 3t^2 - t + 1", cox_polys_exact([list(r) for r in A2pp]) == {SALEM})

t = sp.symbols("t"); z = sp.symbols("z")
f = t**4 - t**3 - 3*t**2 - t + 1
check("f irreducible over Q", sp.Poly(f, t).is_irreducible)
check("f reciprocal", sp.expand(t**4 * f.subs(t, 1/t) - f) == 0)
check("trace polynomial z^2 - z - 5 (disc 21 = 3*7)",
      sp.expand((z**2 - z - 5).subs(z, t + 1/t) * t**2 - f) == 0 and 1 + 20 == 21)
rts = np.roots([1, -1, -3, -1, 1])
lam = max(abs(r) for r in rts)
on_circle = [r for r in rts if abs(abs(r) - 1) < 1e-9 and abs(r.imag) > 1e-9]
inside = [r for r in rts if abs(r) < 1 - 1e-9]
check("f is genuinely Salem: one root >1, one inside, conjugate pair on |t|=1",
      lam > 1 + 1e-9 and len(on_circle) == 2 and len(inside) == 1
      and abs(lam - 1/abs(inside[0])) < 1e-9,
      f"lambda = {lam:.6f}")
detA = det4([list(r) for r in A2pp])
eigsA = np.linalg.eigvalsh(np.array(A2pp, dtype=float))
check("A2pp: det = -3, signature (3,1)",
      detA == -3 and (eigsA > 1e-9).sum() == 3 and (eigsA < -1e-9).sum() == 1)

# paw combinatorics
paw_relabelings = set()
autcount = 0
for p in P24:
    img = tuple(tuple(A2pp[p.index(i)][p.index(j)] for j in range(4)) for i in range(4))
    # img = P A2pp P^T with (P v)_i = v_{p^{-1}(i)}
    paw_relabelings.add(img)
    if img == A2pp:
        autcount += 1
check("|Aut(paw)| = 2 and #labelled paws = 24/2 = 12",
      autcount == 2 and len(paw_relabelings) == 12)
# count connected labelled graphs on 4 vertices honestly
EDGE_PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
def edges_connected(subset):
    adj = {i: set() for i in range(4)}
    ne = 0
    for b, (i, j) in enumerate(EDGE_PAIRS):
        if subset >> b & 1:
            adj[i].add(j); adj[j].add(i); ne += 1
    seen, st = {0}, [0]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y); st.append(y)
    return (len(seen) == 4), ne

conn_graphs = [(s, ne) for s in range(64) for ok, ne in [edges_connected(s)] if ok]
sym_count_formula = sum(3 ** ne for _, ne in conn_graphs)
nonsym_count_formula = sum(9 ** ne for _, ne in conn_graphs)
check("38 connected labelled 4-vertex graphs; predicted sweep sizes "
      "3834 (symmetric) / %d (general)" % nonsym_count_formula,
      len(conn_graphs) == 38 and sym_count_formula == 3834)

# ---- the big sweep: ALL integer GCMs (a_ij = 0 <=> a_ji = 0), off-diag in {0,-1,-2,-3}
tick("Part 2: full GCM sweep (symmetric AND non-symmetric), 10^6 candidates")
OPTS = [(0, 0)] + [(a, b) for a in (-1, -2, -3) for b in (-1, -2, -3)]
oa = np.array([o[0] for o in OPTS], dtype=np.int64)
ob = np.array([o[1] for o in OPTS], dtype=np.int64)
idx_all = np.stack(np.meshgrid(*([np.arange(10)] * 6), indexing="ij"),
                   axis=-1).reshape(-1, 6)
n_connected = 0
n_connected_sym = 0
hit_matrices = set()
CHUNK = 100000
for start in range(0, len(idx_all), CHUNK):
    idx = idx_all[start:start + CHUNK]
    n = len(idx)
    C = np.zeros((n, 4, 4), dtype=np.int64)
    for d in range(4):
        C[:, d, d] = 2
    for kk, (i, j) in enumerate(EDGE_PAIRS):
        C[:, i, j] = oa[idx[:, kk]]
        C[:, j, i] = ob[idx[:, kk]]
    A = (C != 0).astype(np.int64)          # diagonal nonzero acts as +I
    M2 = A @ A
    M4 = M2 @ M2
    conn = (M4[:, 0, :] > 0).all(axis=1)
    C = C[conn]
    n_connected += len(C)
    sym = (C == C.transpose(0, 2, 1)).all(axis=(1, 2))
    n_connected_sym += int(sym.sum())
    I4 = np.eye(4, dtype=np.int64)
    R = np.empty((4, len(C), 4, 4), dtype=np.int64)
    for i in range(4):
        R[i] = np.broadcast_to(I4, (len(C), 4, 4)).copy()
        R[i][:, i, :] -= C[:, i, :]
    hit = np.zeros(len(C), dtype=bool)
    for p in P24:
        W = R[p[0]] @ R[p[1]]
        W = W @ R[p[2]]
        W = W @ R[p[3]]
        t1 = np.trace(W, axis1=1, axis2=2)
        W2 = W @ W
        t2 = np.trace(W2, axis1=1, axis2=2)
        t3 = np.einsum("nij,nji->n", W2, W)
        t4 = np.einsum("nij,nji->n", W2, W2)
        e1 = t1
        e2 = (e1 * t1 - t2) // 2
        e3 = (e2 * t1 - e1 * t2 + t3) // 3
        e4 = (e3 * t1 - e2 * t2 + e1 * t3 - t4) // 4
        hit |= (e1 == 1) & (e2 == -3) & (e3 == 1) & (e4 == 1)
    for w in np.nonzero(hit)[0]:
        hit_matrices.add(tuple(tuple(int(x) for x in row) for row in C[w]))

check("sweep totals match combinatorial prediction",
      n_connected == nonsym_count_formula and n_connected_sym == 3834,
      f"connected: {n_connected}, symmetric connected: {n_connected_sym}")

sym_hits = {M for M in hit_matrices
            if all(M[i][j] == M[j][i] for i in range(4) for j in range(4))}
nonsym_hits = hit_matrices - sym_hits

# exact re-verification of every hit with the independent interpolation charpoly
exact_ok = True
all24_status = {}
for M in sorted(hit_matrices):
    polys = cox_polys_exact([list(r) for r in M])
    exact_ok &= (SALEM in polys)
    all24_status[M] = (polys == {SALEM})
check("every numpy hit confirmed exactly (interpolation charpoly)", exact_ok)
check("symmetric hits: exactly the 12 labelled paws (= relabelings of A2pp)",
      sym_hits == paw_relabelings and len(sym_hits) == 12)
check("all 12 symmetric hits have ALL 24 orderings Salem",
      all(all24_status[M] for M in sym_hits))
print(f"  non-symmetric hits: {len(nonsym_hits)}")
for M in sorted(nonsym_hits):
    print(f"    {M}  all24={all24_status[M]}")
RESULTS["nonsym_hits_exist"] = len(nonsym_hits) > 0
check("full-range correction: exactly 24 non-symmetric Salem realisers occur "
      "in the entry range (their path shape is checked below)",
      len(nonsym_hits) == 24,
      f"{len(nonsym_hits)} non-symmetric hits found")

# characterise the non-symmetric hits: expect 4-vertex PATHS with edge
# products (1,3,1) (middle edge a G2-type (-1,-3) pair): 12 labelled paths
# x 2 orientations of the product-3 edge = 24, all symmetrizable trees.
def hit_shape(M):
    edges = [(i, j, M[i][j] * M[j][i]) for (i, j) in EDGE_PAIRS
             if M[i][j] != 0]
    degcnt = [0] * 4
    for (i, j, _) in edges:
        degcnt[i] += 1; degcnt[j] += 1
    prods = sorted(p for (_, _, p) in edges)
    is_path = sorted(degcnt) == [1, 1, 2, 2] and len(edges) == 3
    # middle edge = the one between the two degree-2 vertices
    mid = [p for (i, j, p) in edges if degcnt[i] == 2 and degcnt[j] == 2]
    return is_path, prods, mid
check("all 24 non-symmetric hits are labelled 4-paths with edge products "
      "(1,3,1), product-3 edge in the middle",
      len(nonsym_hits) == 24 and all(
          hit_shape(M) == (True, [1, 1, 3], [3]) for M in nonsym_hits))

# ===================================================================
# PART 3 : nerve scalar cohomology
# ===================================================================
tick("Part 3: building the transporter category (heavy)")
from category import build
data = build()
NAMES, morph, sub = data["names"], data["morph"], data["sub"]
mor = [(a, b, g) for a in NAMES for b in NAMES for g in morph[(a, b)]]

def keyfun(c, g):
    return frozenset(matmul(x, g) for x in sub[c])

rep_by_key = {(a, c): {keyfun(c, g): (a, c, g) for g in morph[(a, c)]}
              for a in NAMES for c in NAMES}

def comp(m1, m2):
    a, b, g1 = m1
    b2, c, g2 = m2
    assert b == b2
    return rep_by_key[(a, c)][keyfun(c, matmul(g2, g1))]

idm = {}
for a in NAMES:
    m = rep_by_key[(a, a)].get(keyfun(a, ID))
    assert m is not None
    idm[a] = m
check("identity morphisms present and neutral",
      all(comp(idm[m[0]], m) == m and comp(m, idm[m[1]]) == m for m in mor))

pairs = [(m1, m2) for m1 in mor for m2 in mor if m1[1] == m2[0]]
triples = [(m1, m2, m3) for (m1, m2) in pairs for m3 in mor if m2[1] == m3[0]]
check("nerve sizes 8 / 56 / 370 / 2380",
      (len(NAMES), len(mor), len(pairs), len(triples)) == (8, 56, 370, 2380))
check("category is associative (all 2380 triples)",
      all(comp(comp(m1, m2), m3) == comp(m1, comp(m2, m3))
          for (m1, m2, m3) in triples))

# connectivity of the underlying (undirected) Hom graph
parent = list(range(8))
def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]; x = parent[x]
    return x
oi = {a: i for i, a in enumerate(NAMES)}
for a in NAMES:
    for b in NAMES:
        if morph[(a, b)]:
            ra, rb = find(oi[a]), find(oi[b])
            parent[ra] = rb
comps = {}
for i in range(8):
    comps.setdefault(find(i), []).append(NAMES[i])
ncomp = len(comps)
print(f"  components: {sorted(comps.values(), key=len)}")
# discovery: C7 Singer is an isolated object -- verify its Hom sets directly
c7_isolated = all(not morph[("C7 Singer", b)] and not morph[(b, "C7 Singer")]
                  for b in NAMES if b != "C7 Singer")
check("category is NOT connected: 2 components, C7 Singer isolated "
      "(Hom(C7,B) = Hom(B,C7) = {} for every other object B)",
      ncomp == 2 and c7_isolated,
      f"|End(C7 Singer)| = {len(morph[('C7 Singer', 'C7 Singer')])}")

tick("Part 3: coboundaries and exact cohomology")
mi = {m: i for i, m in enumerate(mor)}
pi = {p: i for i, p in enumerate(pairs)}
ti = {tr: i for i, tr in enumerate(triples)}
D0 = np.zeros((56, 8), dtype=np.int64)
for m in mor:
    D0[mi[m], oi[m[1]]] += 1
    D0[mi[m], oi[m[0]]] -= 1
D1 = np.zeros((370, 56), dtype=np.int64)
for (m1, m2) in pairs:
    r = pi[(m1, m2)]
    D1[r, mi[m2]] += 1
    D1[r, mi[comp(m1, m2)]] -= 1
    D1[r, mi[m1]] += 1
D2 = np.zeros((2380, 370), dtype=np.int64)
for (m1, m2, m3) in triples:
    r = ti[(m1, m2, m3)]
    D2[r, pi[(m2, m3)]] += 1
    D2[r, pi[(comp(m1, m2), m3)]] -= 1
    D2[r, pi[(m1, comp(m2, m3))]] += 1
    D2[r, pi[(m1, m2)]] -= 1
check("d1 o d0 = 0 and d2 o d1 = 0", (D1 @ D0 == 0).all() and (D2 @ D1 == 0).all())

def rank_mod_p(Anp, p):
    A = (Anp % p).astype(np.int64)
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
        piv_inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * piv_inv) % p
        below = np.nonzero(A[r + 1:, c])[0] + r + 1
        if below.size:
            A[below] = (A[below] - np.outer(A[below, c], A[r])) % p
        r += 1
        if r == rows:
            break
    return r

from sympy.matrices.normalforms import smith_normal_form
S0 = smith_normal_form(sp.Matrix(D0.tolist()), domain=sp.ZZ)
inv0 = sorted(abs(int(S0[i, i])) for i in range(min(S0.shape)) if S0[i, i] != 0)
rank0 = len(inv0)
tick(f"SNF(d0) done: rank {rank0}, invariants {inv0}")
S1 = smith_normal_form(sp.Matrix(D1.tolist()), domain=sp.ZZ)
inv1 = sorted(abs(int(S1[i, i])) for i in range(min(S1.shape)) if S1[i, i] != 0)
rank1 = len(inv1)
tick(f"SNF(d1) done: rank {rank1}, invariants (>1): {[x for x in inv1 if x > 1]}")
r2a = rank_mod_p(D2, 1000003)
r2b = rank_mod_p(D2, 999983)
tick(f"rank(d2) mod 1000003 = {r2a}, mod 999983 = {r2b}")

# H^0 = ker d0 = Z^{#components}: with 2 components this is Z^2, NOT Z
check("rank d0 = 8 - #components = 6", rank0 == 8 - ncomp == 6)
check("H^0 = Z^2 (locally-constant functions; category NOT connected)",
      rank0 == 6 and ncomp == 2)
# H^1 = ker d1 / im d0: free rank = (56 - rank d1) - rank d0;
# torsion = torsion(C^1/im d0) since ker d1 is saturated (C^1/ker d1 -> C^2 torsion-free)
b1 = (56 - rank1) - rank0
tors1 = [x for x in inv0 if x > 1]
check("H^1 = 0 (free rank 0, no torsion)", b1 == 0 and tors1 == [])
# H^2 = ker d2 / im d1: torsion = nontrivial invariant factors of d1
# (ker d2 saturated); free rank = (370 - rank d2) - rank d1 with
# rank d2 <= 370 - rank d1 (since im d1 <= ker d2)  and  rank d2 >= mod-p rank.
tors2 = [x for x in inv1 if x > 1]
upper = 370 - rank1
check("rank d2 pinned exactly: mod-p lower bound meets im d1 <= ker d2 upper bound",
      r2a == r2b == upper, f"rank d2 = {upper}")
b2 = (370 - upper) - rank1
check("H^2 = Z/3 exactly (torsion [3], free rank 0)", tors2 == [3] and b2 == 0,
      f"invariant factors of d1 > 1: {tors2}, b2 = {b2}")

# ---- which component carries the Z/3?
def component_cohomology(objs):
    morc = [m for m in mor if m[0] in objs and m[1] in objs]
    pc = [(m1, m2) for m1 in morc for m2 in morc if m1[1] == m2[0]]
    tc = [(m1, m2, m3) for (m1, m2) in pc for m3 in morc if m2[1] == m3[0]]
    mic = {m: i for i, m in enumerate(morc)}
    pic = {p: i for i, p in enumerate(pc)}
    E1 = np.zeros((len(pc), len(morc)), dtype=np.int64)
    for (m1, m2) in pc:
        r = pic[(m1, m2)]
        E1[r, mic[m2]] += 1
        E1[r, mic[comp(m1, m2)]] -= 1
        E1[r, mic[m1]] += 1
    E2 = np.zeros((len(tc), len(pc)), dtype=np.int64)
    tic = {tr: i for i, tr in enumerate(tc)}
    for (m1, m2, m3) in tc:
        r = tic[(m1, m2, m3)]
        E2[r, pic[(m2, m3)]] += 1
        E2[r, pic[(comp(m1, m2), m3)]] -= 1
        E2[r, pic[(m1, comp(m2, m3))]] += 1
        E2[r, pic[(m1, m2)]] -= 1
    Sc = smith_normal_form(sp.Matrix(E1.tolist()), domain=sp.ZZ)
    invc = [abs(int(Sc[i, i])) for i in range(min(Sc.shape)) if Sc[i, i] != 0]
    rk1 = len(invc)
    rk2a = rank_mod_p(E2, 1000003)
    up = len(pc) - rk1
    b2c = (len(pc) - up) - rk1 if rk2a == up else None
    return {"nmor": len(morc), "npairs": len(pc), "ntriples": len(tc),
            "rank1": rk1, "tors": [x for x in invc if x > 1],
            "rank2_pinned": rk2a == up, "b2": (len(pc) - rk2a) - rk1}

big = [a for a in NAMES if a != "C7 Singer"]
res_big = component_cohomology(big)
res_c7 = component_cohomology(["C7 Singer"])
print(f"  big component (7 objects): {res_big}")
print(f"  C7 component: {res_c7}")
# End(C7) should be the group N_G(C7)/C7 = C3, so that component is B(Z/3)
end7 = morph[("C7 Singer", "C7 Singer")]
grp = all(any(comp((("C7 Singer", "C7 Singer", g1)),
               ("C7 Singer", "C7 Singer", g2)) == idm["C7 Singer"]
           for g2 in end7) for g1 in end7)
check("End(C7 Singer) is a GROUP of order 3 (= N_G(C7)/C7), its component is B(Z/3)",
      len(end7) == 3 and grp)
check("the Z/3 lives ENTIRELY on the isolated C7 object: H^2(C7 comp) = Z/3, "
      "H^2(big 7-object component) = 0",
      res_c7["tors"] == [3] and res_c7["rank2_pinned"] and res_c7["b2"] == 0
      and res_big["tors"] == [] and res_big["rank2_pinned"] and res_big["b2"] == 0)

# ===================================================================
print()
print("=" * 70)
allok = all(RESULTS.values())
nfail = sum(1 for v in RESULTS.values() if not v)
print(f"TOTAL: {len(RESULTS)} checks, {nfail} failures. ALL_OK = {allok}")
print(f"non-symmetric Salem hits: {len(nonsym_hits)}")
print(f"total time {time.time()-T0:.1f}s")
if not allok:
    raise SystemExit(1)
print("ALL_CHECKS_PASSED")
