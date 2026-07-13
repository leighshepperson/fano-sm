#!/usr/bin/env python
"""the dictionary unit step 3 — T1 infrastructure: normalized bar cochain ring of C3 with
Alexander-Whitney cup products through degree 6 (and 7 for coboundaries),
coefficients Z, F_3, Q/Z. Exact integer / rational arithmetic only.

Named checks (registered):
    beta(x cup beta x) = y^2 ;  Phi~ = y^2 up to unit ;  D = +/- y^3 != 0 ;
    res c_1(fund) = res c_2(fund) = 0 , res c_3(fund) = y^3.
Rider (registered): pullback by mu_3-inversion acts +1 on H^4 = <y^2> and
-1 on H^6 = <y^3> (and -1 on H^2 = <y>, sanity), verified on explicit
degree-4 and degree-6 cocycles.

Model: G = Z/3 = {0,1,2}. Normalized bar cochains C^n(G;A) = functions
G^n -> A vanishing when any argument is 0; determined by values on
{1,2}^n. Trivial G-action on all coefficient modules.
Coboundary: (df)(g0..gn) = f(g1..gn) + sum_i (-1)^i f(..,g_{i-1}+g_i,..)
            + (-1)^{n+1} f(g0..g_{n-1}).
Cup (AW):  (f cup g)(x_1..x_{p+q}) = f(front) * g(back).
Bockstein beta: 0 -> Z -3-> Z -> F3 -> 0 : beta(c) = d(lift)/3.
Bockstein Bock: 0 -> Z -> Q -> Q/Z -> 0 : Bock(w) = d(rational lift).
"""
from fractions import Fraction
from itertools import product as iproduct

# ---------------------------------------------------------------- machinery
def tuples(n):
    return list(iproduct((1, 2), repeat=n)) if n > 0 else [()]

def zero(n):
    return {t: 0 for t in tuples(n)}

def ev(f, tup):
    if any(g == 0 for g in tup):
        return 0
    return f.get(tup, 0)

def delta(f, n, ring):
    """Coboundary C^n -> C^{n+1}; ring in {'Z','F3','QZ'}."""
    out = {}
    for t in tuples(n + 1):
        v = ev(f, t[1:])
        for i in range(1, n + 1):
            merged = t[:i - 1] + (((t[i - 1] + t[i]) % 3),) + t[i + 1:]
            v += (-1) ** i * ev(f, merged)
        v += (-1) ** (n + 1) * ev(f, t[:-1])
        if ring == 'F3':
            v %= 3
        elif ring == 'QZ':
            v = Fraction(v) % 1
        out[t] = v
    return out

def cup(f, p, g, q, ring):
    out = {}
    for t in tuples(p + q):
        v = ev(f, t[:p]) * ev(g, t[p:])
        if ring == 'F3':
            v %= 3
        elif ring == 'QZ':
            v = Fraction(v) % 1
        out[t] = v
    return out

def scal(c, f, ring):
    out = {}
    for t, v in f.items():
        w = c * v
        if ring == 'F3':
            w %= 3
        elif ring == 'QZ':
            w = Fraction(w) % 1
        out[t] = w
    return out

def add(f, g, ring):
    out = {}
    for t in set(f) | set(g):
        v = f.get(t, 0) + g.get(t, 0)
        if ring == 'F3':
            v %= 3
        elif ring == 'QZ':
            v = Fraction(v) % 1
        out[t] = v
    return out

def sub(f, g, ring):
    return add(f, scal(-1, g, ring), ring)

def is_zero(f):
    return all(v == 0 for v in f.values())

def lift_F3_to_Z(f):
    return {t: v % 3 for t, v in f.items()}          # values in {0,1,2}

def bockstein_F3(f, n):
    """beta: H^n(;F3) -> H^{n+1}(;Z) via d(lift)/3."""
    d = delta(lift_F3_to_Z(f), n, 'Z')
    assert all(v % 3 == 0 for v in d.values()), "beta divisibility fails"
    return {t: v // 3 for t, v in d.items()}

def iota(f, o):
    """iota_o : F3 -> Q/Z, a |-> o*a/3 (o = +/-1). Cochain map."""
    return {t: (Fraction(o * (v % 3), 3)) % 1 for t, v in f.items()}

def bockstein_QZ(f, n):
    """Bock: H^n(;Q/Z) -> H^{n+1}(;Z): lift to Q, take d (values must be in Z)."""
    lift = {t: Fraction(v) for t, v in f.items()}    # canonical lift in [0,1)
    d = delta(lift, n, 'Z')                          # 'Z' ring: no reduction
    assert all(Fraction(v).denominator == 1 for v in d.values()), "Bock lift fails"
    return {t: int(v) for t, v in d.items()}

def vec(f, n):
    return [f.get(t, 0) for t in tuples(n)]

def pullback_inv(f, n):
    """Pullback along inversion g |-> -g (an automorphism of Z/3)."""
    out = {}
    for t in tuples(n):
        src = tuple((-g) % 3 for g in t)
        out[t] = ev(f, src)
    return out

# --------------------------------------------- exact integer lattice tools
def col_hnf_pivots(cols):
    """Column-echelon pivots for the integer column lattice.
    Returns list of (pivot_row, column_vector)."""
    cols = [list(c) for c in cols if any(c)]
    m = len(cols[0]) if cols else 0
    pivots = []
    for r in range(m):
        active = [c for c in cols if c[r] != 0]
        if not active:
            continue
        rest = [c for c in cols if c[r] == 0]
        while len(active) > 1:
            active.sort(key=lambda c: abs(c[r]))
            base = active[0]
            newact = [base]
            for c in active[1:]:
                k = c[r] // base[r]
                c2 = [ci - k * bi for ci, bi in zip(c, base)]
                (newact if c2[r] != 0 else rest).append(c2)
            if len(newact) == 1 and len(active) == len(newact):
                break
            active = newact
        piv = active[0]
        if piv[r] < 0:
            piv = [-v for v in piv]
        pivots.append((r, piv))
        cols = rest
    return pivots

def in_lattice(pivots, v):
    """Is integer vector v in the column lattice given by col_hnf_pivots?"""
    v = list(v)
    for r, p in pivots:
        if v[r] % p[r] != 0:
            return False
        k = v[r] // p[r]
        v = [vi - k * pi for vi, pi in zip(v, p)]
    return all(vi == 0 for vi in v)

def coboundary_matrix_cols(n, ring='Z'):
    """Columns of delta: C^{n-1} -> C^n on the normalized basis."""
    cols = []
    for t0 in tuples(n - 1):
        f = zero(n - 1); f[t0] = 1
        cols.append(vec(delta(f, n - 1, ring), n))
    return cols

def snf_invariants(cols, m):
    """Invariant factors of the integer matrix with given columns (m rows)."""
    import sympy as sp
    from sympy.matrices.normalforms import smith_normal_form
    if not cols:
        return []
    M = sp.Matrix([[c[i] for c in cols] for i in range(m)])
    S = smith_normal_form(M)
    return [S[i, i] for i in range(min(S.shape)) if S[i, i] != 0]

# ------------------------------------------------------------------ checks
checks = []
def check(name, ok, detail=""):
    checks.append((name, ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" — {detail}" if detail else ""))

def run_T1():
    # reference cochains
    x = {(1,): 1, (2,): 2}                       # F3 1-cocycle, x(g^a) = a
    y = bockstein_F3(x, 1)                        # y = beta(x) in C^2(;Z)
    check("T1_Y_IS_COCYCLE", is_zero(delta(y, 2, 'Z')))
    ybar = {t: v % 3 for t, v in y.items()}       # y mod 3

    # integral cohomology structure H^1..H^6
    import sympy as sp
    # build D_n matrices: D_n : C^n -> C^{n+1}, columns indexed by C^n basis
    D = {}
    for n in range(0, 7):
        cols = []
        for t0 in tuples(n):
            f = zero(n); f[t0] = 1
            cols.append(vec(delta(f, n, 'Z'), n + 1))
        D[n] = cols
    rank = {n: (sp.Matrix([[c[i] for c in D[n]] for i in range(2 ** (n + 1))]).rank()
                if D[n] else 0) for n in range(0, 7)}
    hstruct = {}
    for n in range(1, 7):
        nullity = 2 ** n - rank[n]
        free = nullity - rank[n - 1]
        tors = [d for d in snf_invariants(D[n - 1], 2 ** n) if d not in (1, -1)]
        hstruct[n] = (free, tors)
    ok_struct = (hstruct[1] == (0, []) and hstruct[3] == (0, []) and hstruct[5] == (0, [])
                 and hstruct[2] == (0, [3]) and hstruct[4] == (0, [3])
                 and hstruct[6] == (0, [3]))
    check("T1_H_STRUCTURE_1_TO_6", ok_struct,
          f"H^n (free,tors): {hstruct} — expect Z/3 in even, 0 in odd")

    # membership pivots for coboundary lattices B^2, B^4, B^6
    B = {n: col_hnf_pivots(D[n - 1]) for n in (2, 3, 4, 5, 6)}

    def same_class(f, g, n):
        return in_lattice(B[n], vec(sub(f, g, 'Z'), n))

    # y generates H^2
    check("T1_Y_GENERATOR", (not in_lattice(B[2], vec(y, 2)))
          and in_lattice(B[2], vec(scal(3, y, 'Z'), 2)),
          "y not a coboundary; 3y is")

    # u = x cup (beta x mod 3) in C^3(;F3);  beta(u) vs y^2 = y cup y
    u = cup(x, 1, ybar, 2, 'F3')
    check("T1_U_IS_F3_COCYCLE", is_zero(delta(u, 3, 'F3')))
    bu = bockstein_F3(u, 3)
    check("T1_BU_IS_COCYCLE", is_zero(delta(bu, 4, 'Z')))
    y2 = cup(y, 2, y, 2, 'Z')
    check("T1_Y2_IS_COCYCLE", is_zero(delta(y2, 4, 'Z')))
    eq_plus = same_class(bu, y2, 4)
    eq_minus = same_class(bu, scal(-1, y2, 'Z'), 4)
    check("T1_BETA_XCUPBETAX_EQ_Y2", eq_plus and not eq_minus,
          f"beta(x cup beta x) = +y^2 exactly (unit +1); [-y^2]? {eq_minus}")

    # Phi~ : coherent integral lift o * Bock(iota_o(u)) — both orientations
    phi_plus = scal(+1, bockstein_QZ(iota(u, +1), 3), 'Z')
    phi_minus = scal(-1, bockstein_QZ(iota(u, -1), 3), 'Z')
    check("T1_PHI_COHERENT_LIFT_ORIENTATION_INDEP",
          same_class(phi_plus, phi_minus, 4),
          "[o*Bock(iota_o(u))] same CLASS for o = +/-1 (cochain reps differ by a "
          "coboundary: the canonical [0,1)-lift of -a/3 is 1 - a/3)")
    check("T1_PHI_LIFT_EQ_BETA_ROUTE", is_zero(sub(phi_plus, bu, 'Z')),
          "coherent U(1)-route lift == integral Bockstein route, cochain-level")
    naive_minus = bockstein_QZ(iota(u, -1), 3)     # naive partial flip (no o factor)
    check("T1_NAIVE_PARTIAL_FLIP_NEGATES", same_class(naive_minus, scal(-1, y2, 'Z'), 4),
          "naive (incoherent) lift flips sign — quarantined bookkeeping row")
    phi = phi_plus
    check("T1_PHI_EQ_Y2_UP_TO_UNIT", same_class(phi, y2, 4),
          "[Phi~] = +[y^2] (unit recorded: +1)")

    # D = Phi~ cup beta(x_col), reference convention x_col = x
    y_col = bockstein_F3(x, 1)
    Dcls = cup(phi, 4, y_col, 2, 'Z')
    y3 = cup(y2, 4, y, 2, 'Z')
    check("T1_Y3_IS_COCYCLE", is_zero(delta(y3, 6, 'Z')))
    check("T1_Y3_NONZERO_IN_H6", not in_lattice(B[6], vec(y3, 6)),
          "y^3 generates H^6 = Z/3")
    dp = same_class(Dcls, y3, 6); dm = same_class(Dcls, scal(-1, y3, 'Z'), 6)
    check("T1_D_EQ_PM_Y3_NONZERO", (dp != dm) and (dp or dm)
          and not in_lattice(B[6], vec(Dcls, 6)),
          f"[D] = {'+' if dp else '-'}y^3, nonzero")

    # res c_i of the fundamental: three lines of charge 1 => c_1(L) = y each
    c1 = scal(3, y, 'Z')                          # e_1(y,y,y)
    c2 = scal(3, y2, 'Z')                         # e_2(y,y,y)
    c3 = y3                                       # e_3(y,y,y)
    check("T1_RES_C1_FUND_0", in_lattice(B[2], vec(c1, 2)),
          "3y = delta(x lift) exactly: class 0")
    check("T1_RES_C2_FUND_0", in_lattice(B[4], vec(c2, 4)), "3y^2 exact: class 0")
    check("T1_RES_C3_FUND_Y3", same_class(c3, y3, 6) and not in_lattice(B[6], vec(c3, 6)),
          "res c_3(fund) = +y^3 (pins the declared charge convention)")

    # ------------------------------------------------------------- rider
    iy = pullback_inv(y, 2)
    iy2 = pullback_inv(y2, 4)
    iy3 = pullback_inv(y3, 6)
    check("RIDER_H2_MINUS", same_class(iy, scal(-1, y, 'Z'), 2)
          and not same_class(iy, y, 2), "inv* y = -y (sanity)")
    check("RIDER_H4_PLUS", same_class(iy2, y2, 4)
          and not same_class(iy2, scal(-1, y2, 'Z'), 4),
          "inv* y^2 = +y^2 on the explicit degree-4 cocycle")
    check("RIDER_H6_MINUS", same_class(iy3, scal(-1, y3, 'Z'), 6)
          and not same_class(iy3, y3, 6),
          "inv* y^3 = -y^3 on the explicit degree-6 cocycle (refute clause avoided)")
    iphi = pullback_inv(phi, 4)
    iD = pullback_inv(Dcls, 6)
    check("RIDER_ON_PHI_PLUS", same_class(iphi, phi, 4), "inv* Phi~ = +Phi~")
    check("RIDER_ON_D_MINUS", same_class(iD, scal(-1, Dcls, 'Z'), 6), "inv* D = -D")

    # beta of an integrally-liftable class is zero (sanity used in E1b notes)
    bybar = bockstein_F3(ybar, 2)
    check("T1_BETA_YBAR_ZERO", in_lattice(B[3], vec(bybar, 3)),
          "beta(reduction of integral y) = 0 in H^3")

    return {"x": x, "y": y, "y2": y2, "y3": y3, "u": u, "phi": phi, "D": Dcls, "B": B}

if __name__ == "__main__":
    objs = run_T1()
    ok = all(o for _, o in checks)
    print("\nALL_CHECKS_PASSED" if ok else "\nSOME_CHECKS_FAILED")
