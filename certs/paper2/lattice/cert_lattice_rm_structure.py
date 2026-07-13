#!/usr/bin/env python3
"""investigation 1 / claim 1.1 — real multiplication on the free layer by O = Z[(1+sqrt21)/2].

Reconstructs the charged Coxeter returns EXACTLY as the paper's cert does
(imports the construction functions from cert_7_1_deck_conductor: three
attachment Cartans J*C*J with det -3, all 24 reflection orderings each,
72 ordered returns, 36 distinct integer matrices M in the representative
basis).  Then, per the pre-registered claim 1.1 criteria:

  (a) det M = +1 for every return (f(0) = 1, and the charpoly is the Salem
      f(t) = t^4 - t^3 - 3t^2 - t + 1), hence M^{-1} is integral;
  (b) X = M + M^{-1} is an INTEGER matrix with minimal polynomial
      x^2 - x - 5 (disc 21), for each of the 36 distinct returns;
  (c) hence Z^4 becomes a module over O = Z[omega], omega = (1+sqrt21)/2,
      via omega |-> X; torsion-free of O-rank 2 (4 = 2*[F0:Q], min poly
      irreducible);
  (d) h(Q(sqrt21)) = 1 by the Minkowski bound done by hand (checked here
      step by step: bound = sqrt(21)/2 < 3, and 2 is INERT because
      x^2 - x - 5 is irreducible mod 2);
  (e) Z^4 is FREE as an O-module: an explicit O-basis {v1, v2} (i.e.
      {v1, X v1, v2, X v2} is a Z-basis, determinant +-1) is exhibited for
      EACH of the 36 distinct returns.

Success criterion (status board): integrality + minimal polynomial + torsion-free
rank 2 + module class determined (free).  All checks print PASS/FAIL and the
script exits nonzero on any failure.
"""
from __future__ import annotations

import itertools
import os
import sys
from collections import Counter, defaultdict

CERTS = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     "..", "..", "lib", "spectral_core")
sys.path.insert(0, CERTS)

import sympy as sp  # noqa: E402

import cert_7_1_deck_conductor as cert71  # noqa: E402  (read-only reuse)


def build_returns():
    """72 ordered returns exactly as cert_7_1 builds them; returns
    (list_of_72, dict distinct_matrix_key -> (Matrix, set_of_cartan_indices)),
    plus the three Cartans."""
    carts = cert71.attachment_cartans()
    ordered = []
    distinct = {}
    for ci, C in enumerate(carts):
        refs = cert71.simple_reflections(C)
        for order in itertools.permutations(range(4)):
            M = sp.eye(4)
            for i in order:
                M = M * refs[i]
            ordered.append((ci, M))
            key = tuple(int(v) for v in M)
            if key not in distinct:
                distinct[key] = (M, set())
            distinct[key][1].add(ci)
    return ordered, distinct, carts


def main():
    checks = {}
    t = sp.symbols("t")
    x = sp.symbols("x")
    SALEM = sp.Poly(t**4 - t**3 - 3*t**2 - t + 1, t)

    ordered, distinct, carts = build_returns()
    checks["72_ordered_returns"] = len(ordered) == 72
    checks["36_distinct_returns"] = len(distinct) == 36
    mult = Counter()
    for ci, M in ordered:
        mult[tuple(int(v) for v in M)] += 1
    checks["multiplicity_profile_12_12_12"] = (
        dict(Counter(mult.values())) == {1: 12, 2: 12, 3: 12})
    checks["cartans_det_minus3"] = all(int(C.det()) == -3 for C in carts)

    # ---- (a) det M = +1; note f(0) = 1 so det = f(0)*(-1)^4 ... verify both
    checks["salem_f0_equals_1"] = SALEM.eval(0) == 1
    dets = {int(M.det()) for M, _ in distinct.values()}
    checks["all_dets_plus_1"] = dets == {1}
    checks["all_charpoly_salem"] = all(
        sp.Poly(M.charpoly(t).as_expr(), t) == SALEM
        for M, _ in distinct.values())

    # ---- (b) X = M + M^{-1} integral, min poly x^2 - x - 5
    Xs = {}
    ok_int = ok_min = ok_not_scalar = True
    for key, (M, cs) in distinct.items():
        Minv = M.inv()
        if any(sp.Rational(v).q != 1 for v in Minv):
            ok_int = False
        X = M + Minv
        if any(sp.Rational(v).q != 1 for v in X):
            ok_int = False
        # X satisfies x^2 - x - 5 and is not scalar => min poly is exactly
        # x^2 - x - 5 (irreducible over Q: disc 21 is not a square)
        if not (X*X - X - 5*sp.eye(4)).is_zero_matrix:
            ok_min = False
        if X == X[0, 0]*sp.eye(4):
            ok_not_scalar = False
        Xs[key] = X
    checks["Minv_and_X_integral"] = ok_int
    checks["X_satisfies_x2_minus_x_minus_5"] = ok_min
    checks["X_not_scalar_so_minpoly_exact"] = ok_not_scalar
    checks["disc_21_not_square"] = not sp.sqrt(21).is_rational
    n_distinct_X = len({tuple(int(v) for v in X) for X in Xs.values()})
    print(f"  [info] distinct X = M + M^-1 among the 36 returns: {n_distinct_X}")

    # ---- (c) O-module structure: rank computation
    # Q^4 is a vector space over F0 = Q[X]/(x^2-x-5) of dimension 4/2 = 2;
    # Z^4 is torsion-free (it is Z^4); O = Z[omega] IS the maximal order
    # since disc(x^2 - x - 5) = 21 is squarefree.
    checks["disc_x2_x_5_is_21"] = sp.discriminant(x**2 - x - 5, x) == 21
    checks["21_squarefree"] = sp.factorint(21) == {3: 1, 7: 1}

    # ---- (d) class number h(Q(sqrt 21)) = 1 via Minkowski, by hand:
    # real quadratic, disc d = 21, Minkowski bound = (n!/n^n)(4/pi)^r2 sqrt d
    #   = (2/4) * 1 * sqrt(21) = sqrt(21)/2.  sqrt(21)/2 < 3  <=>  21 < 36.
    checks["minkowski_bound_below_3"] = 21 < 36
    # bound also >= 2 (21 >= 16), so the ONLY prime to examine is p = 2:
    checks["minkowski_bound_at_least_2"] = 21 >= 16
    # 2 inert  <=>  x^2 - x - 5 irreducible mod 2 (degree 2: no root in F2)
    vals_mod2 = {a: (a*a - a - 5) % 2 for a in (0, 1)}
    checks["x2_x_5_irreducible_mod_2"] = all(v == 1 for v in vals_mod2.values())
    # => no ideal of norm 2 exists; every class contains an ideal of norm
    #    <= 2, i.e. of norm 1, i.e. trivial  =>  h = 1.
    print("  [info] Minkowski bound = sqrt(21)/2 =",
          sp.sqrt(21).evalf(6)/2, "< 3; p=2 inert; h(Q(sqrt21)) = 1")

    # ---- (e) explicit O-basis for each of the 36 modules (freeness witness)
    ebasis = [sp.Matrix([1 if i == k else 0 for i in range(4)]) for k in range(4)]
    small = [sp.Matrix(v) for v in itertools.product((-1, 0, 1), repeat=4)
             if any(v)]
    found = {}
    for key, X in Xs.items():
        got = None
        # try standard-basis pairs first, then small vectors
        for pool in (ebasis, small):
            for v1, v2 in itertools.combinations(pool, 2):
                T = sp.Matrix.hstack(v1, X*v1, v2, X*v2)
                d = int(T.det())
                if abs(d) == 1:
                    got = (v1, v2, d)
                    break
            if got:
                break
        found[key] = got
    checks["explicit_O_basis_for_all_36"] = all(v is not None for v in found.values())
    # how many succeed with standard basis vectors alone
    n_std = 0
    for key, X in Xs.items():
        ok = False
        for v1, v2 in itertools.combinations(ebasis, 2):
            if abs(int(sp.Matrix.hstack(v1, X*v1, v2, X*v2).det())) == 1:
                ok = True
                break
        if ok:
            n_std += 1
    print(f"  [info] O-basis from standard basis vectors alone: {n_std}/36")
    ex_key = sorted(found)[0]
    v1, v2, d = found[ex_key]
    print(f"  [info] example: first return (row-major) {ex_key}")
    print(f"         O-basis v1={list(v1)}, v2={list(v2)}, det[v1,Xv1,v2,Xv2]={d}")

    print("=== cert_lattice_rm_structure: H1.1 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    if ok:
        print("H1.1 VERDICT: COMPUTED-supported. X = M + M^-1 integral with "
              "min poly x^2 - x - 5 for all 36 returns; O = Z[(1+sqrt21)/2] is "
              "the maximal order (disc 21 squarefree); h(Q(sqrt21)) = 1 "
              "(Minkowski bound sqrt21/2 < 3, 2 inert); Z^4 is FREE of rank 2 "
              "as an O-module, with an explicit O-basis for each return.")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
