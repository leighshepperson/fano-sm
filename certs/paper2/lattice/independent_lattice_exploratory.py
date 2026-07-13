#!/usr/bin/env python3
"""ADVERSARIAL TWIN — investigation 1 EXPLORATORY claims (verification only; these
claims stay EXPLORATORY / feed claim 1.4 — nothing here upgrades them).

Fresh code; primary h1_*.py neither read nor imported.  Returns rebuilt from
the paper's cert_7_1_deck_conductor.py construction.

Claims checked:
  E1  the 36 distinct charged Coxeter returns give exactly 18 distinct
      operators X = M + M^{-1}  (report the M-per-X profile).
  E2  epsilon = (5+sqrt21)/2 = z + 2 is a unit of O = Z[z] (N = 1) and is
      the FUNDAMENTAL unit (brute bound: any unit u with 1 < u < epsilon
      would have u = (a+b sqrt21)/2, a^2 - 21 b^2 = +-4, |a| <= 5, b = 1 —
      exhaustive check leaves only epsilon itself).
  E3  gamma := -1/(sqrt21 * epsilon) lies in F0: gamma = (13 - 5z)/21, and
      sqrt21 * gamma * epsilon = -1 exactly (mod z^2 - z - 5), i.e.
      sqrt21*gamma = -1/epsilon.
  E4  Gram claim.  Because X is C-self-adjoint (twin_h1_3), the Cartan C is
      the F0/Q trace form of a unique F0-BILINEAR (untwisted) symmetric form
      theta on Q^4 viewed as an F0-plane:
          theta(x,y) = a + b z with
          2a +  b = C(x,y)          (Tr 1 = 2, Tr z = 1)
           a + 11b = C(Xx,y)        (Tr z = 1, Tr z^2 = Tr(z+5) = 11).
      Claim: for every return there is an O-basis (v,w) of Z^4 with
          Gram_theta(v,w) = gamma * [[2, z], [z, 2]],
      with the SAME gamma of E3 for all 36.  Equivalent integer conditions
      (multiply out; denominators 21 cancel):
          C(v,v) = C(w,w) = 2,  C(Xv,v) = C(Xw,w) = -4,
          C(v,w) = -2,          C(Xv,w) = 3,
      plus det[v | Xv | w | Xw] = +-1.
      We search vectors with coordinates in [-3,3] for each return.
  E5  consistency: theta is F0-bilinear (theta(Xx,y) = z theta(x,y)) and
      symmetric; Tr theta = C on the found basis; det Gram = gamma^2*(4-z^2)
      = -gamma^2 (z+1).

Run:  python3 independent_lattice_exploratory.py    (cwd = this directory)
"""
from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction

import sympy as sp

z = sp.symbols("z")
ZMIN = z**2 - z - 5


def red(e):
    return sp.rem(sp.expand(e), ZMIN, z)


# ------------------------------------------------------------ reconstruction
def charged_cartans():
    J = sp.diag(1, -1, 1, 1)
    out = []
    for i in range(3):
        C = sp.Matrix([[2, -1, -1, 0],
                       [-1, 2, -1, 0],
                       [-1, -1, 2, 0],
                       [0, 0, 0, 2]])
        C[i, 3] = -1
        C[3, i] = -1
        out.append(J * C * J)
    return out


def simple_reflections(C):
    refs = []
    for i in range(4):
        S = sp.eye(4)
        for j in range(4):
            S[i, j] = S[i, j] - C[i, j]
        refs.append(S)
    return refs


def build_distinct_returns():
    carts = charged_cartans()
    sources = {}
    mats = {}
    for ci, C in enumerate(carts):
        refs = simple_reflections(C)
        for order in itertools.permutations(range(4)):
            M = sp.eye(4)
            for i in order:
                M = M * refs[i]
            key = tuple(int(v) for v in M)
            sources.setdefault(key, set()).add(ci)
            mats[key] = M
    return [(mats[k], sources[k]) for k in mats], carts


# ------------------------------------------------------------- fast int core
def mat_to_rows(M):
    return [[int(M[i, j]) for j in range(4)] for i in range(4)]


def mv(A, v):
    return tuple(sum(A[i][j] * v[j] for j in range(4)) for i in range(4))


def dot(u, C, v):
    Cv = mv(C, v)
    return sum(u[i] * Cv[i] for i in range(4))


def det4(cols):
    return int(sp.Matrix(4, 4, lambda i, j: cols[j][i]).det())


def gram_search(Crows, Xrows, bound=3):
    """Find (v, w) with C(v,v)=C(w,w)=2, C(Xv,v)=C(Xw,w)=-4, C(v,w)=-2,
    C(Xv,w)=3, det[v Xv w Xw] = +-1."""
    rng = range(-bound, bound + 1)
    cands = []
    for c in itertools.product(rng, repeat=4):
        if not any(c):
            continue
        if dot(c, Crows, c) == 2 and dot(mv(Xrows, c), Crows, c) == -4:
            cands.append(c)
    for v in cands:
        Xv = mv(Xrows, v)
        for w in cands:
            if dot(v, Crows, w) != -2:
                continue
            Xw = mv(Xrows, w)
            if dot(Xv, Crows, w) != 3:
                continue
            if abs(det4([v, Xv, w, Xw])) == 1:
                return v, w
    return None


def theta(Crows, Xrows, u, v):
    """theta(u,v) = a + b z as (Fraction a, Fraction b)."""
    c0 = dot(u, Crows, v)
    c1 = dot(mv(Xrows, u), Crows, v)
    return Fraction(11 * c0 - c1, 21), Fraction(2 * c1 - c0, 21)


def run():
    checks = {}
    info = {}
    distinct, carts = build_distinct_returns()
    checks["reconstruction_36_distinct"] = len(distinct) == 36

    # ---- E1: 18 distinct X
    xs = {}
    for M, src in distinct:
        X = M + M.inv()
        xs.setdefault(tuple(int(v) for v in X), []).append((M, src))
    checks["E1_18_distinct_X"] = len(xs) == 18
    info["E1_M_per_X_profile"] = dict(
        Counter(len(v) for v in xs.values()))

    # ---- E2: epsilon = z + 2 fundamental unit
    checks["E2_epsilon_is_z_plus_2"] = red((5 + (2*z - 1)) / 2 - (z + 2)) == 0
    # N(z+2) = (z+2)(3-z) = 1  (conjugate of z is 1-z)
    checks["E2_norm_1"] = red((z + 2) * (3 - z) - 1) == 0
    # fundamentality: u = (a + b sqrt21)/2 unit, 1 < u < eps ~ 4.79
    # => |u+ubar| = |a| < eps + 1 < 6.8 and b*sqrt21 = u - ubar in (0, eps+1)
    # => b = 1 (b >= 2 gives 2 sqrt21 > 9 > eps+1); a^2 - 21 = +-4
    sols = []
    for aa in range(-6, 7):
        for bb in (1,):
            if aa * aa - 21 * bb * bb in (4, -4) and (aa - bb) % 2 == 0:
                val = (aa + bb * sp.sqrt(21)) / 2
                if sp.simplify(val - 1).is_positive:
                    sols.append((aa, bb))
    checks["E2_fundamental_unit"] = sols == [(5, 1)]

    # ---- E3: gamma = (13 - 5z)/21 and sqrt21 * gamma * epsilon = -1
    gamma = (13 - 5*z) / 21
    checks["E3_sqrt21_gamma_eps_minus1"] = red(
        sp.expand((2*z - 1) * gamma * (z + 2)) + 1) == 0

    # target Gram entries: 2*gamma = (26 - 10 z)/21 ; gamma*z = (8z - 25)/21
    checks["E3_target_entries"] = (
        red(2*gamma - (26 - 10*z)/21) == 0
        and red(sp.expand(gamma*z) - (8*z - 25)/21) == 0)

    # ---- E4: Gram = gamma [[2, z], [z, 2]] via integer conditions
    ok_gram = True
    found = []
    theta_bilinear_ok = True
    det_gram_ok = True
    # det target: gamma^2 (4 - z^2) reduced
    det_target = red(sp.expand(gamma**2 * (4 - z**2)))
    for M, src in distinct:
        X = M + M.inv()
        Xrows = mat_to_rows(X)
        got = None
        for ci in sorted(src):
            Crows = mat_to_rows(carts[ci])
            got = gram_search(Crows, Xrows)
            if got:
                break
        if got is None:
            ok_gram = False
            found.append(None)
            continue
        v, w = got
        found.append((v, w))
        # E5 consistency on this return/Cartan
        for u1, u2 in ((v, v), (v, w), (w, w)):
            a0, b0 = theta(Crows, Xrows, u1, u2)
            aX, bX = theta(Crows, Xrows, mv(Xrows, u1), u2)
            # theta(Xu1,u2) = z * theta(u1,u2) = (a0 + b0 z) z
            #             = 5 b0 + (a0 + b0) z
            if not (aX == 5 * b0 and bX == a0 + b0):
                theta_bilinear_ok = False
            # trace form recovers C
            if 2 * a0 + b0 != dot(u1, Crows, u2):
                theta_bilinear_ok = False
        # det Gram check: entries as sympy exprs
        g11 = theta(Crows, Xrows, v, v)
        g12 = theta(Crows, Xrows, v, w)
        g22 = theta(Crows, Xrows, w, w)
        det_g = red(sp.expand(
            (sp.Rational(g11[0]) + sp.Rational(g11[1])*z)
            * (sp.Rational(g22[0]) + sp.Rational(g22[1])*z)
            - (sp.Rational(g12[0]) + sp.Rational(g12[1])*z)**2))
        if red(det_g - det_target) != 0:
            det_gram_ok = False
    checks["E4_gram_gamma_2z_z2_all_36"] = ok_gram
    checks["E5_theta_F0_bilinear_and_trace_C"] = theta_bilinear_ok
    checks["E5_det_gram_matches"] = det_gram_ok
    info["E4_sample_bases"] = found[:3]

    return checks, info


def main():
    checks, info = run()
    print("=== independent_lattice_exploratory: EXPLORATORY claims (NOT upgraded) ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    for k, v in info.items():
        print(f"  {k}: {v}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    print("STATUS NOTE: these remain EXPLORATORY (H1.4 territory); this twin")
    print("verifies the arithmetic only and does not upgrade any state.")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
