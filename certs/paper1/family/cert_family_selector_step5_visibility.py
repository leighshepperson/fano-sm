#!/usr/bin/env python3
"""the selector unit / T5 — visibility calibration: res_{B mu_p} c_3 = C(p,3) y^3, zero
mod p iff p != 3.

SETUP (hand facts, standard):
  * H^*(B Z/p; Z) = Z[y]/(p y), |y| = 2 (even degrees; odd vanish).
  * The centre mu_p c SU(p) acts on the standard p-dimensional
    representation by the scalar character chi, so the restriction is
    chi (+) chi (+) ... (+) chi (p copies) = L_y^{(+) p}, and by Whitney
      res c(std) = (1 + y)^p in Z[y]/(p y).
    Hence res c_k = C(p,k) y^k; in particular res c_3 = C(p,3) y^3 (the
    degree-6 class that a (3+1)d matter dictionary needs).
  * det(std restricted) = chi^p = trivial: consistent with c_1 = p y = 0.

REGISTERED CLAIM: C(p,3) == 0 (mod p) iff p != 3, for odd p <= 13, and
p = 2 is excluded too (C(2,3) = 0 identically: degree reasons).
So the degree-6 dictionary is VISIBLE on the centre only at p = 3 — the
Fano/colour case — and at p = 5 the first nonvanishing restriction is
c_5 |-> y^5 in degree 10 (H^10(B C_5; Z)).

Shared calibration with the dictionary unit's D3 (recorded; same binomial table).

All arithmetic is exact sympy polynomial expansion; no floats.
"""
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp  # noqa: E402
import lib_family_selector as L  # noqa: E402

y = sp.Symbol("y")


def main():
    checks = {}
    primes = [3, 5, 7, 11, 13]

    table = {}
    for p in primes:
        total = sp.expand((1 + y) ** p)
        poly = sp.Poly(total, y)
        coeffs = {k: int(poly.coeff_monomial(y ** k)) for k in range(p + 1)}
        # Whitney consistency: coefficient k is C(p,k)
        checks["whitney_binomials_p%d" % p] = all(
            coeffs[k] == sp.binomial(p, k) for k in range(p + 1))
        table[p] = {k: coeffs[k] % p for k in range(p + 1)}
        # c_1 = p y = 0 in Z[y]/(py): determinant/centre consistency
        checks["c1_vanishes_p%d" % p] = table[p][1] == 0

    print("res c_k = C(p,k) y^k mod p:")
    for p in primes:
        print("  p = %2d : " % p, {k: table[p][k] for k in range(1, p + 1)})

    checks["c3_visible_iff_p_eq_3"] = all(
        (table[p][3] != 0) == (p == 3) for p in primes)
    checks["p2_excluded_c3_degree_reason"] = int(sp.binomial(2, 3)) == 0

    # p = 5 profile: c_1..c_4 all invisible, c_5 -> y^5 in degree 10
    checks["p5_c1_to_c4_invisible"] = all(
        table[5][k] == 0 for k in range(1, 5))
    checks["p5_first_visible_is_c5_y5_degree_10"] = (
        table[5][5] == 1 and 2 * 5 == 10)

    # explicit exact values C(p,3) for the record
    vals = {p: int(sp.binomial(p, 3)) for p in primes}
    print("C(p,3):", vals, " (mod p:", {p: vals[p] % p for p in primes}, ")")
    checks["c_p_3_values_exact"] = vals == {3: 1, 5: 10, 7: 35, 11: 165,
                                            13: 286}

    return L.print_checks("B5 / step5: visibility calibration "
                          "(Whitney, C(p,3) mod p, y^5 in degree 10)",
                          checks)


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
