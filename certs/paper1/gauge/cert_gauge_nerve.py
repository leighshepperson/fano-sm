#!/usr/bin/env python3
"""Certificate for Prop 7.3 (nerve).

FROZEN STATEMENT (THEOREMS.md, Prop 7.3): C is disconnected (H^0 = Z^2); the
scalar nerve cohomology has H^1 = 0, H^2 ~= Z/3, carried entirely by the
isolated component B Gal(F_8/F_2): H^2(Gal(F_8/F_2); Z) = Z/3; the 7-object
component has H^2 = 0.

PROOF STATUS: hand-proved-in-paper (component identification, H^2 of B C_3)
              + cert (the 7-object component).

Migrated from: v10_klein_a2pp.py, part 3 (dead index-scan loop removed).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402
from sympy.matrices.normalforms import smith_normal_form  # noqa: E402

from category import build, compose_rep  # noqa: E402
from intlinalg import saturated_kernel  # noqa: E402


def nerve_cohomology(names, morph, data):
    """Scalar (constant-Z) nerve differentials for the full subcategory on
    `names`; returns (sizes, H0_rank, H1_rank, H2_facs, H2_free)."""
    mor1 = [(a, b, g) for a in names for b in names for g in morph[(a, b)]]
    m1i = {m: i for i, m in enumerate(mor1)}
    obj_i = {a: i for i, a in enumerate(names)}

    def comp(m1, m2):
        return (m1[0], m2[1],
                compose_rep(data, m1[0], m1[2], m1[1], m2[2], m2[1]))

    pairs2 = [(m1, m2) for m1 in mor1 for m2 in mor1 if m1[1] == m2[0]]
    p2i = {p: i for i, p in enumerate(pairs2)}
    triples = [(m1, m2, m3) for (m1, m2) in pairs2
               for m3 in mor1 if m2[1] == m3[0]]
    t3i = {tr: i for i, tr in enumerate(triples)}

    d0s = sp.zeros(len(mor1), len(names))
    for m in mor1:
        d0s[m1i[m], obj_i[m[1]]] += 1
        d0s[m1i[m], obj_i[m[0]]] += -1
    d1s = sp.zeros(len(pairs2), len(mor1))
    for (m1, m2) in pairs2:
        r = p2i[(m1, m2)]
        d1s[r, m1i[m2]] += 1
        d1s[r, m1i[comp(m1, m2)]] += -1
        d1s[r, m1i[m1]] += 1
    d2s = sp.zeros(len(triples), len(pairs2))
    for tr in triples:
        m1, m2, m3 = tr
        r = t3i[tr]
        d2s[r, p2i[(m2, m3)]] += 1
        d2s[r, p2i[(comp(m1, m2), m3)]] += -1
        d2s[r, p2i[(m1, comp(m2, m3))]] += 1
        d2s[r, p2i[(m1, m2)]] += -1

    assert (d1s * d0s).is_zero_matrix and (d2s * d1s).is_zero_matrix
    r0 = d0s.rank()
    r1 = d1s.rank()
    H0 = len(names) - r0
    H1 = len(mor1) - r0 - r1
    K2 = saturated_kernel(d2s)
    M2 = sp.Matrix.hstack(*[K2.gauss_jordan_solve(d1s[:, j])[0]
                            for j in range(d1s.cols)])
    S2 = smith_normal_form(M2, domain=sp.ZZ)
    facs = [abs(int(S2[i, i])) for i in range(min(S2.shape)) if S2[i, i] != 0]
    tors = [f for f in facs if f > 1]
    free2 = K2.shape[1] - len(facs)
    sizes = (len(names), len(mor1), len(pairs2), len(triples))
    return sizes, H0, H1, tors, free2


def run():
    checks = {}
    data = build()
    NAMES, morph = data["names"], data["morph"]

    sizes, H0, H1, tors, free2 = nerve_cohomology(NAMES, morph, data)
    checks["nerve_sizes_8_56_370_2380"] = sizes == (8, 56, 370, 2380)
    checks["nerve_H0_is_Z2_two_components"] = H0 == 2
    checks["nerve_H1_rank_0"] = H1 == 0
    checks["nerve_H2_is_Z3"] = tors == [3] and free2 == 0

    # component identification
    checks["singer_object_isolated"] = all(
        len(morph[(a, b)]) == 0 for a in NAMES for b in NAMES
        if (a == "C7 Singer") != (b == "C7 Singer"))
    checks["singer_endos_form_group_C3"] = (
        len(morph[("C7 Singer", "C7 Singer")]) == 3)

    # the 7-object component alone: H^2 = 0
    NAMES7 = [a for a in NAMES if a != "C7 Singer"]
    sizes7, H0_7, H1_7, tors7, free7 = nerve_cohomology(NAMES7, morph, data)
    checks["seven_component_connected_H0_Z"] = H0_7 == 1
    checks["seven_component_H2_zero"] = tors7 == [] and free7 == 0

    # hence the Z/3 is exactly H^2(B Gal(F_8/F_2); Z) of the Singer component
    checks["nerve_Z3_is_galois_H2"] = (
        checks["nerve_H2_is_Z3"] and checks["seven_component_H2_zero"]
        and checks["singer_object_isolated"]
        and checks["singer_endos_form_group_C3"])
    return checks


def main():
    checks = run()
    print("=== cert_gauge_nerve: Prop 7.3 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
