#!/usr/bin/env python3
"""Certificate for Prop 2.4 (Klein quartic).

FROZEN STATEMENT (THEOREMS.md, Prop 2.4): For the Hurwitz action of G with
signature (0;2,3,7): genus 3, 84(g-1) = |G| attained, and H^0(X, Omega^1) is
exactly one of the two conjugate 3-dim irreducibles with multiplicity one
(Chevalley-Weil); which one is a convention.

PROOF STATUS: hand-proved-in-paper (Riemann-Hurwitz / Chevalley-Weil formula
classical) + cert (the bookkeeping).

Migrated from: v10_klein_a2pp.py, part 1 (dead locals removed).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402

from group import (ID, matmul, order_of, conjugacy_classes,  # noqa: E402
                   class_multiplication_and_table)


def run():
    checks = {}
    classes, inv = conjugacy_classes()
    reps, sizes, _inv_class, table = class_multiplication_and_table(classes, inv)
    idc = next(i for i in range(len(reps)) if sizes[i] == 1)
    ecl = {}
    for i, c in enumerate(classes):
        for g in c:
            ecl[g] = i

    # Riemann-Hurwitz for (0; 2,3,7): 2g - 2 = |G| (1 - 1/2 - 1/3 - 1/7)
    g_curve = sp.Rational(168) * (1 - sp.Rational(1, 2) - sp.Rational(1, 3)
                                  - sp.Rational(1, 7)) / 2 + 1
    checks["riemann_hurwitz_genus_3"] = g_curve == 3
    checks["hurwitz_bound_attained"] = 84 * (int(g_curve) - 1) == 168

    c2 = next(i for i in range(len(reps)) if order_of(reps[i]) == 2)
    c3 = next(i for i in range(len(reps)) if order_of(reps[i]) == 3)
    c7 = next(i for i in range(len(reps)) if order_of(reps[i]) == 7)

    def _pow(g, k):
        x = ID
        for _ in range(k):
            x = matmul(x, g)
        return x

    def eig_mult(chi, ci, m, a):
        """Multiplicity of eigenvalue e^{2 pi i a/m} of rho(g), g in class ci."""
        z = sp.exp(2 * sp.pi * sp.I / m)
        g = reps[ci]
        powers = [ecl[_pow(g, tt)] for tt in range(m)]
        val = sum(chi[powers[tt]] * z ** (-a * tt) for tt in range(m)) / m
        return sp.nsimplify(sp.simplify(val))

    # Chevalley-Weil: genus-0 base, branch orders (2,3,7); for nontrivial rho
    # N_rho = -chi(1) + sum_i sum_{a=1}^{m_i-1} (a/m_i) N_{i,a}
    branch = [(c2, 2), (c3, 3), (c7, 7)]
    mults = []
    for chi in table:
        deg = int(sp.re(chi[idc]))
        if deg == 1:
            mults.append(0)  # trivial rep never appears in H^0(Omega^1), g0=0
            continue
        N = -deg
        for (ci, m) in branch:
            for a in range(1, m):
                N += sp.Rational(a, m) * eig_mult(chi, ci, m, a)
        mults.append(int(sp.nsimplify(sp.simplify(N))))
    degs = [int(sp.re(chi[idc])) for chi in table]
    picked = [(degs[i], mults[i]) for i in range(len(table)) if mults[i] != 0]
    checks["chevalley_weil_H0_is_one_triplet_mult_1"] = picked == [(3, 1)]
    checks["total_dim_equals_genus_3"] = (
        sum(degs[i] * mults[i] for i in range(len(table))) == 3)
    return checks


def main():
    checks = run()
    print("=== cert_gauge_klein_quartic: Prop 2.4 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
