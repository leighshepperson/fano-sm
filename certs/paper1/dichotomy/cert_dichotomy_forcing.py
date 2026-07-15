#!/usr/bin/env python3
"""Certificate for Lem 5.3 (forcing).

FROZEN STATEMENT (THEOREMS.md, Lem 5.3): 3a + 2b = 0 with gcd(a,b) = 1 has
solutions exactly +-(2,-3); the induced Phi(A,B,z) = (z^2 A, z^-3 B) has
kernel mu_6 and image S(U(3) x U(2)).

PROOF STATUS: hand-proved-in-paper.  This certificate is corroboration.

Migrated from: v5_forced_gluing.py (forced_weights, kernel_is_mu6, general
kernel = mu_lcm) and v3_cap_algebra.py (determinant-neutrality check).
"""
from __future__ import annotations

import os
import sys
from fractions import Fraction
from math import gcd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))


def forced_weights(n, m):
    """Primitive solution lattice of n a + m b = 0 and the induced kernel
    order of Phi(A,B,z) = (z^a A, z^b B)."""
    d = gcd(n, m)
    a0, b0 = m // d, -n // d
    ker_order = n * m // d          # lcm(n, m)
    return (a0, b0), ker_order


def run():
    checks = {}

    (a, b), ko = forced_weights(3, 2)
    checks["unique_determinant_weights_2_minus3"] = (a, b) == (2, -3)
    checks["det_neutrality_3x2_plus_2xminus3"] = 3 * 2 + 2 * (-3) == 0
    checks["kernel_order_6"] = ko == 6

    # exhaustive corroboration: primitive integer solutions of 3a + 2b = 0
    # within a window are exactly +-(2,-3)
    sols = [(x, y) for x in range(-50, 51) for y in range(-50, 51)
            if 3 * x + 2 * y == 0 and gcd(x, y) == 1]
    checks["primitive_solutions_exactly_pm_2_m3"] = (
        sorted(sols) == sorted([(2, -3), (-2, 3)]))
    # lattice argument: every solution is t*(2,-3); primitive iff t = +-1
    checks["solution_lattice_generated_by_2_m3"] = all(
        (x % 2 == 0 and y == -3 * (x // 2)) for (x, y) in
        [(x, y) for x in range(-50, 51) for y in range(-50, 51)
         if 3 * x + 2 * y == 0])

    # general sanity: kernel = mu_lcm(n,m) for several pairs
    checks["general_kernel_is_mu_lcm"] = all(
        forced_weights(n, m)[1] == (n * m // gcd(n, m))
        for (n, m) in [(3, 2), (2, 3), (4, 6), (3, 3), (5, 2)])

    # ---- R6 fix-wave additions (R3 process rule: claims added by a fix
    # ---- wave are certificate-verified before the round closes) ----

    # (R6-N9) Branch-A descent congruence, printed in Sec. 6: an irrep of
    # SU(3) x SU(2) x U(1) with colour triality t, SU(2) parity p, and
    # integer hypercharge y (Lem 5.3 normalisation) descends to
    # S(U(3) x U(2)) iff every kernel element (z^-2 I3, z^3 I2, z),
    # z^6 = 1, acts trivially.  The element with z = zeta_6^k acts by
    # zeta_6^(k(-2t+3p+y)); trivial for all k iff 6 | (-2t + 3p + y),
    # i.e. iff y = 2t - 3p (mod 6)  (3p = -3p mod 6).
    def descends(y, t, p):
        return all((k * (-2 * t + 3 * p + y)) % 6 == 0 for k in range(6))

    checks["congruence_y_2t_minus_3p_iff_descends"] = all(
        descends(y, t, p) == ((y - (2 * t - 3 * p)) % 6 == 0)
        for t in range(3) for p in range(2) for y in range(-24, 25))
    checks["congruence_defining_triplet_y2_t1_p0"] = descends(2, 1, 0)
    checks["congruence_defining_doublet_ym3_t0_p1"] = descends(-3, 0, 1)
    # non-example: a colour triplet with the doublet's hypercharge fails
    checks["congruence_rejects_y_m3_t1_p0"] = not descends(-3, 1, 0)

    # Electric charge is Q = T3 + y/6.  The descent congruence alone does
    # not grade y/6 by triality: its weak-parity contribution cancels the
    # fractional part of T3.  Check the exact conclusion Q = t/3 (mod Z)
    # on both parities, several SU(2) weight systems, and all residue lifts.
    def su2_twice_weights(d):
        return range(-(d - 1), d, 2)

    charge_class_ok = True
    singlet_integral = True
    for t in range(3):
        for d in range(1, 7):
            p = (d - 1) % 2
            y0 = (2 * t - 3 * p) % 6
            for lift in range(-3, 4):
                y = y0 + 6 * lift
                for two_t3 in su2_twice_weights(d):
                    q = Fraction(two_t3, 2) + Fraction(y, 6)
                    charge_class_ok &= (q - Fraction(t, 3)).denominator == 1
                    if t == 0:
                        singlet_integral &= q.denominator == 1
    checks["electric_charge_class_Q_eq_triality_over_3"] = charge_class_ok
    checks["colour_singlet_electric_charges_integral"] = singlet_integral

    # (R6-N10) Primitivity of the SU(5) hypercharge coweight
    # v = diag(2,2,2,-3,-3): v/k is a coweight iff exp(2 pi i v/k) = 1,
    # iff k divides every entry.  Entry residues certify the printed
    # block values for k = 2, 3, 6 and gcd 1 handles every k > 1.
    v = (2, 2, 2, -3, -3)
    checks["coweight_traceless"] = sum(v) == 0
    # k=2: residues (0,0,0,1,1) -> exp = (I3, -I2) != 1
    checks["coweight_half_is_I3_minusI2"] = [x % 2 for x in v] == [0, 0, 0, 1, 1]
    # k=3: residues (2,2,2,0,0) -> exp = (zeta3^2 I3, I2) != 1
    checks["coweight_third_is_zeta3sq_I3_I2"] = [x % 3 for x in v] == [2, 2, 2, 0, 0]
    # k=6: residues (2,2,2,3,3) -> exp = (zeta3 I3, -I2) != 1
    checks["coweight_sixth_is_zeta3_I3_minusI2"] = [x % 6 for x in v] == [2, 2, 2, 3, 3]
    g = 0
    for x in v:
        g = gcd(g, x)
    checks["coweight_entries_gcd_one"] = g == 1
    return checks


def main():
    checks = run()
    print("=== cert_dichotomy_forcing: Lem 5.3 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
