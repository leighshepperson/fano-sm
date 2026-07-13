"""the generation suite enumeration engine.

Strategy (deliberately not naive charge brute-force):
 1. SHAPES: multisets of slots (p,q,d2) with sum dim3*d2 <= Dmax, enumerated by
    canonical DFS; cross-checked against a generating-function count.
 2. Shape-level exact filters (y-independent):
      (i)   [SU(3)]^3 : sum d2*A3 over X == -A3(W) == -1   (sign-convention free:
            global A-flip negates both sides of a homogeneous condition)
      (vi)  Witten    : sum dim3 over slots with d2 = 2 mod 4 == 1 mod 2
      E2-presence     : [SU(2)]^2-U(1) needs a d2>=2 slot (else 0 != 3/2)
      E1-presence     : [SU(3)]^2-U(1) needs an SU(3)-charged slot (else 0 != -1)
 3. Y-SOLVE per shape: unknown y_i per slot. mu6 fixes y_i mod 6 -> y_i = 6u_i + r_i.
    Linear layers (integer-cleared):
      E1: sum 2*d2*T3*y  = -2      E2: sum dim3*d2*(d2^2-1)*y = 18      E3: sum dim3*d2*y = 0
    Solve 6M u = c over Z by Smith normal form with transforms ->
    y(t) = y0 + 6*B*t, t in Z^k (complete integer solution set of linear+congruence).
 4. PIN-STAGE kill: any coordinate with zero B-row is pinned for ALL solutions;
    pinned conjugation clashes (vs W or other pinned members, or self-conj) kill
    the whole shape rigorously.
 5. Cubic layer on the residual lattice: k=0 direct; k=1 exact univariate rational
    root finding (finite unless polynomial is identically zero -> infinite-family
    flag); k>=2 escalated (mod-m pruning + report; must be resolved manually).
Every emitted solution is INDEPENDENTLY re-verified through anomaly_report.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_generation_twin import *
from fractions import Fraction
from itertools import product
import sympy as sp

# ---------- slot types ----------

def su3_reps_upto(dmax):
    reps = []
    p = 0
    while dim3(p, 0) <= dmax:
        q = 0
        while dim3(p, q) <= dmax:
            reps.append((p, q))
            q += 1
        p += 1
    return reps

def slot_types(dmax):
    out = []
    for (p, q) in su3_reps_upto(dmax):
        d2 = 1
        while dim3(p, q) * d2 <= dmax:
            out.append((p, q, d2))
            d2 += 1
    return sorted(out)

def slot_dim(s):
    p, q, d2 = s
    return dim3(p, q) * d2

# ---------- shape enumeration (canonical DFS) ----------

def shapes_upto(dmax, count_nodes=False):
    """All nonempty multisets of slot types with total dim <= dmax, as sorted tuples.
    If count_nodes, also return number of DFS nodes (every nonempty prefix multiset)."""
    types = slot_types(dmax)
    shapes = []
    nodes = 0
    def rec(start, cur, dim):
        nonlocal nodes
        for i in range(start, len(types)):
            d = slot_dim(types[i])
            if dim + d > dmax:
                continue
            cur.append(types[i])
            nodes += 1
            shapes.append(tuple(cur))
            rec(i, cur, dim + d)
            cur.pop()
    rec(0, [], 0)
    return (shapes, nodes) if count_nodes else shapes

def gf_shape_count(dmax):
    """Independent count of nonempty multisets with total dim <= dmax via the
    generating function prod_types 1/(1 - x^dim), truncated."""
    coeffs = [0] * (dmax + 1)
    coeffs[0] = 1
    for s in slot_types(dmax):
        d = slot_dim(s)
        for e in range(d, dmax + 1):
            coeffs[e] += coeffs[e - d]
    return sum(coeffs) - 1  # exclude empty

# ---------- shape filters ----------

def shape_filter_report(shape):
    su3cube = sum(d2 * A3(p, q) for (p, q, d2) in shape)
    witten = sum(dim3(p, q) for (p, q, d2) in shape if witten_charged(d2)) % 2
    has_su2 = any(d2 >= 2 for (p, q, d2) in shape)
    has_su3 = any((p, q) != (0, 0) for (p, q, d2) in shape)
    return su3cube, witten, has_su2, has_su3

def shape_admissible(shape):
    su3cube, witten, has_su2, has_su3 = shape_filter_report(shape)
    return su3cube == -1 and witten == 1 and has_su2 and has_su3

# ---------- Smith normal form with transforms (exact, small matrices) ----------

def snf_with_transforms(Mrows):
    """M: list of rows (ints). Return (S, U, V) with U*M*V = S, U,V unimodular,
    S diagonal (list of rows). Pure python exact."""
    import copy
    M = [list(r) for r in Mrows]
    m = len(M)
    n = len(M[0]) if m else 0
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    V = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    def swap_rows(i, j):
        M[i], M[j] = M[j], M[i]; U[i], U[j] = U[j], U[i]
    def swap_cols(i, j):
        for r in M: r[i], r[j] = r[j], r[i]
        for r in V: r[i], r[j] = r[j], r[i]
    def addmul_row(dst, src, c):
        M[dst] = [a + c * b for a, b in zip(M[dst], M[src])]
        U[dst] = [a + c * b for a, b in zip(U[dst], U[src])]
    def addmul_col(dst, src, c):
        for r in M: r[dst] += c * r[src]
        for r in V: r[dst] += c * r[src]
    def neg_row(i):
        M[i] = [-a for a in M[i]]; U[i] = [-a for a in U[i]]
    t = 0
    while t < min(m, n):
        # find pivot: smallest nonzero abs value in M[t:][t:]
        piv = None
        for i in range(t, m):
            for j in range(t, n):
                if M[i][j] != 0 and (piv is None or abs(M[i][j]) < abs(M[piv[0]][piv[1]])):
                    piv = (i, j)
        if piv is None:
            break
        swap_rows(t, piv[0]); swap_cols(t, piv[1])
        done = False
        while not done:
            done = True
            for i in range(t + 1, m):
                if M[i][t] != 0:
                    qq = M[i][t] // M[t][t]
                    addmul_row(i, t, -qq)
                    if M[i][t] != 0:
                        swap_rows(t, i); done = False
            for j in range(t + 1, n):
                if M[t][j] != 0:
                    qq = M[t][j] // M[t][t]
                    addmul_col(j, t, -qq)
                    if M[t][j] != 0:
                        swap_cols(t, j); done = False
        if M[t][t] < 0:
            neg_row(t)
        t += 1
    # enforce divisibility chain (not needed for solving; skip for speed)
    return M, U, V

def solve_integer_linear(Mrows, b):
    """Solve M u = b over Z. Return (None, None) if no solution, else (u0, basis)
    with basis = list of independent integer vectors spanning the kernel."""
    m = len(Mrows)
    n = len(Mrows[0]) if m else 0
    S, U, V = snf_with_transforms(Mrows)
    c = [sum(U[i][j] * b[j] for j in range(m)) for i in range(m)]
    z = [0] * n
    r = 0
    for i in range(min(m, n)):
        if S[i][i] != 0:
            r = i + 1
    for i in range(m):
        sii = S[i][i] if i < n else 0
        if i < r and sii != 0:
            if c[i] % sii != 0:
                return None, None
            z[i] = c[i] // sii
        else:
            if c[i] != 0:
                return None, None
    u0 = [sum(V[i][j] * z[j] for j in range(n)) for i in range(n)]
    basis = []
    for j in range(r, n):
        basis.append([V[i][j] for i in range(n)])
    return u0, basis

# ---------- per-shape solver ----------

W_LIST = list(W_ANCHOR)

def linear_data(shape, use_mu6=True, mu6_sign=+1):
    """Return (M, c, r) for 6M u = c after y = 6u + r substitution (or y = u if
    use_mu6 False, then returns (M, b, zeros))."""
    n = len(shape)
    rows = []
    # E1: sum 2*d2*T3*y = -2
    rows.append([int(2 * d2 * T3(p, q)) for (p, q, d2) in shape])
    # E2 (x12): sum dim3*d2*(d2^2-1)*y = 18
    rows.append([dim3(p, q) * d2 * (d2 * d2 - 1) for (p, q, d2) in shape])
    # E3: sum dim3*d2*y = 0
    rows.append([dim3(p, q) * d2 for (p, q, d2) in shape])
    b = [-2, 18, 0]
    if not use_mu6:
        return rows, b, [0] * n
    r = [mu6_residue(p, q, d2, mu6_sign) for (p, q, d2) in shape]
    c = [b[i] - sum(rows[i][j] * r[j] for j in range(n)) for i in range(3)]
    # need c divisible structure handled by solving rows6 = 6*rows
    rows6 = [[6 * a for a in row] for row in rows]
    return rows6, c, r

def cubic_value(shape, y):
    return sum(dim3(p, q) * d2 * yy ** 3 for (p, q, d2), yy in zip(shape, y)) - 30

def full_candidate_check(shape, y, use_mu6=True, mu6_sign=+1, chiral=True):
    """Independent re-verification of a candidate X."""
    X = [(p, q, d2, yy) for (p, q, d2), yy in zip(shape, y)]
    full = W_LIST + X
    if use_mu6 and not all(mu6_ok(p, q, d2, yy, mu6_sign) for (p, q, d2, yy) in X):
        return None
    if chiral and not totally_chiral(full):
        return None
    if not all_anomalies_vanish(full):
        return None
    return tuple(sorted(X))

def pinned_kill(shape, y0, B):
    """If coordinates pinned across the whole solution family already violate
    chirality (vs W, vs each other, or self-conj), the shape is dead. Returns
    True if killed."""
    n = len(shape)
    pinned = [i for i in range(n) if all(Bv[i] == 0 for Bv in B)] if B else list(range(n))
    mem = {}
    for i in pinned:
        p, q, d2 = shape[i]
        mem[i] = (p, q, d2, y0[i])
    labels = set(W_LIST) | set(mem.values())
    for lab in mem.values():
        if conj(lab) in labels:
            return True
    return False

def solve_shape(shape, use_mu6=True, mu6_sign=+1, escalate_log=None, chiral=True):
    """Return (solutions_set, status) where status in
    {'dead-linear','dead-pinned-chirality','ok','infinite-family','escalate-k>=2'}."""
    n = len(shape)
    M, c, r = linear_data(shape, use_mu6, mu6_sign)
    u0, kerbasis = solve_integer_linear(M, c)
    if u0 is None:
        return set(), "dead-linear"
    scale = 6 if use_mu6 else 1
    y0 = [scale * u0[i] + r[i] for i in range(n)]
    B = [[scale * v[i] for i in range(n)] for v in kerbasis]  # each B row is a lattice direction in y-space
    if chiral and pinned_kill(shape, y0, B):
        return set(), "dead-pinned-chirality"
    k = len(B)
    sols = set()
    if k == 0:
        cand = full_candidate_check(shape, y0, use_mu6, mu6_sign, chiral)
        if cand is not None and cubic_value(shape, y0) == 0:
            sols.add(cand)
        return sols, "ok"
    if k == 1:
        t = sp.Symbol('t', integer=True)
        yt = [y0[i] + B[0][i] * t for i in range(n)]
        Q = sp.expand(sum(dim3(p, q) * d2 * yt[i] ** 3
                          for i, (p, q, d2) in enumerate(shape)) - 30)
        poly = sp.Poly(Q, t)
        if poly.is_zero:
            # infinite family at linear+cubic level; chirality removes only
            # finitely many t per clash condition unless identically non-chiral
            return set(), "infinite-family"
        roots = sp.Poly(Q, t).ground_roots()
        for root, mult in roots.items():
            if root.is_integer:
                tv = int(root)
                y = [y0[i] + B[0][i] * tv for i in range(n)]
                cand = full_candidate_check(shape, y, use_mu6, mu6_sign, chiral)
                if cand is not None:
                    assert cubic_value(shape, y) == 0
                    sols.add(cand)
        return sols, "ok"
    # k >= 2: should have been killed earlier at D<=10; escalate
    if escalate_log is not None:
        escalate_log.append((shape, y0, B))
    return set(), "escalate-k>=2"
