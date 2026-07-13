#!/usr/bin/env python3
"""Certificate for Thm 4.4 (weak centre is Galois-fixed).

FROZEN STATEMENT (THEOREMS.md, Thm 4.4): det(m_x) = Norm_{F_9/F_3}(x); the
norm-one torus T = F_9^(1) (order 4) lies in SL_2(F_3);
N(T)/T = Gal(F_9/F_3) (conjugation = Frobenius x -> x^3);
Z(SL_2(F_3)) = {+-I} = T^Gal = Hhat^0(Gal(F_9/F_3); F_9^(1));
Hhat^1 = T/T^2 ~= Z/2.  Independent of the model of F_9.

PROOF STATUS: hand-proved-in-paper.  This certificate is corroboration.

Migrated from: v9_galois.py (weak part).  Strengthened: the whole chain is
verified for ALL THREE monic irreducible quadratics over F_3 (model
independence checked, not assumed).
"""
from __future__ import annotations

import itertools
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

from group import sl2_elements, sl2_mul, SL2_ID, generic_order  # noqa: E402

mul3 = sl2_mul(3)
ID3 = SL2_ID
NEG3 = (2, 0, 0, 2)


def weak_chain(beta, gamma):
    """Run the Thm 4.4 chain for the model F_9 = F_3[x]/(x^2+beta x+gamma).

    Multiplication matrix of x in basis (1, x): m_x = [[0, -gamma],
    [1, -beta]]; m_{a+bx} = a I + b m_x, stored row-major (a11,a12,a21,a22).
    """
    out = {}
    # irreducibility of the model polynomial over F_3
    out["model_irreducible"] = all(
        (t * t + beta * t + gamma) % 3 != 0 for t in range(3))

    def melt(a, b):
        return (a % 3, (-b * gamma) % 3, b % 3, (a - b * beta) % 3)

    F9star = [melt(a, b) for a, b in itertools.product(range(3), repeat=2)
              if (a, b) != (0, 0)]
    out["F9star_order_8"] = len(F9star) == 8

    def det(m):
        return (m[0] * m[3] - m[1] * m[2]) % 3

    def norm(a, b):
        # Norm(a+bx) = (a+bx)(a+bx^3) = a^2 - ab*beta + b^2*gamma  over F_3
        return (a * a - a * b * beta + b * b * gamma) % 3

    out["det_equals_norm"] = all(
        det(melt(a, b)) == norm(a, b)
        for a, b in itertools.product(range(3), repeat=2) if (a, b) != (0, 0))

    T = [m for m in F9star if det(m) == 1]
    out["norm_one_torus_order_4"] = len(T) == 4

    SL23 = sl2_elements(3)
    out["T_inside_SL2F3"] = all(m in set(SL23) for m in T)

    def inv(m):
        o = generic_order(m, mul3, ID3)
        x = ID3
        for _ in range(o - 1):
            x = mul3(x, m)
        return x

    NT = [g for g in SL23
          if frozenset(mul3(mul3(g, t), inv(g)) for t in T) == frozenset(T)]
    CT = [g for g in NT if all(mul3(g, t) == mul3(t, g) for t in T)]
    out["N_T_order_8"] = len(NT) == 8
    out["C_T_is_T"] = sorted(CT) == sorted(T)
    # conjugation by N \ T is the Frobenius x -> x^3 (= x^{-1} on T)
    out["N_mod_T_is_Gal_F9_F3"] = all(
        all(mul3(mul3(g, t), inv(g)) == inv(t) for t in T)
        for g in NT if g not in T)

    centre = [m for m in SL23 if all(mul3(m, x) == mul3(x, m) for x in SL23)]
    Tfixed = [t for t in T if inv(t) == t]
    out["centre_is_pm_I"] = sorted(centre) == sorted([ID3, NEG3])
    out["T_Gal_equals_centre"] = sorted(Tfixed) == sorted(centre)
    # Tate cohomology: the norm map x sigma(x) = x x^{-1} = 1 is trivial on T
    out["norm_map_trivial_on_T"] = all(mul3(t, inv(t)) == ID3 for t in T)
    out["Hhat0_is_mu2"] = len(Tfixed) == 2
    T2 = sorted(set(mul3(t, t) for t in T))
    out["Hhat1_T_mod_T2_is_Z2"] = len(set(T)) // len(set(T2)) == 2
    return out


def run():
    checks = {}
    # all three monic irreducible quadratics over F_3
    models = [(b, c) for b in range(3) for c in range(3)
              if all((t * t + b * t + c) % 3 != 0 for t in range(3))]
    checks["three_monic_irreducible_quadratics"] = len(models) == 3
    for (b, c) in models:
        out = weak_chain(b, c)
        for k, v in out.items():
            checks[f"model_x2+{b}x+{c}::{k}"] = v
    return checks


def main():
    checks = run()
    print("=== cert_weak_galois_action: Thm 4.4 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
