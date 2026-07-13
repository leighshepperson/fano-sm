#!/usr/bin/env python3
"""Certificate for Prop 2.3 (Steinberg & colour triplet).

FROZEN STATEMENT (THEOREMS.md, Prop 2.3): chi_St = (8,0,-1,0,1,1) on the six
classes; <chi_St, chi_St> = 1; V_C ~= End_0(U) for a 3-dim irreducible U with
character (3,-1,0,1,alpha,alphabar), |alpha|^2 = 2, alpha = (-1+i sqrt7)/2;
det U is the trivial character.

PROOF STATUS: hand-proved-in-paper.  This certificate is corroboration.

Migrated from: v1_geometry.py (checks d-g) plus the det-U triviality check of
v6_one_object.py (step 7, exterior-power formula), which belongs to this
statement.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402

from group import (G, ID, POINTS, LINES, apply, matmul, order_of,  # noqa: E402
                   line_image, conjugacy_classes,
                   class_multiplication_and_table, integer_boundary)
from intlinalg import saturated_kernel  # noqa: E402


def fixed_points_on_vertices(g):
    fp = 0
    for p in POINTS:
        if apply(g, p) == p:
            fp += 1
    for L in LINES:
        if line_image(g, L) == L:
            fp += 1
    return fp


def fixed_edges(g):
    fp = 0
    for p in POINTS:
        if apply(g, p) != p:
            continue
        for L in LINES:
            if p in L and line_image(g, L) == L:
                fp += 1
    return fp


def steinberg_char_value(g):
    # 0 -> St -> C_1(edges) -> C_0(vertices) -> H_0(trivial) -> 0
    return fixed_edges(g) - fixed_points_on_vertices(g) + 1


def run():
    checks = {}

    # the Steinberg lattice has rank 8 (saturated integer kernel of boundary)
    St = saturated_kernel(integer_boundary())
    checks["steinberg_lattice_rank_8"] = St.shape[1] == 8

    classes, inv = conjugacy_classes()
    reps = [next(iter(c)) for c in classes]
    sizes = [len(c) for c in classes]
    n = len(G)

    st_by_rep = {r: steinberg_char_value(r) for r in reps}
    order_pairs = sorted(range(len(reps)), key=lambda i: (order_of(reps[i]), i))
    st_vals = [st_by_rep[reps[i]] for i in order_pairs]
    checks["steinberg_char_dim_8"] = st_by_rep[ID] == 8
    checks["steinberg_char_values_8_0_-1_0_1_1"] = (
        sorted(st_vals) == sorted([8, 0, -1, 0, 1, 1]))

    st_vector = [st_by_rep[r] for r in reps]
    ip_st = sp.Rational(sum(sizes[i] * st_vector[i] ** 2 for i in range(len(reps))), n)
    checks["steinberg_irreducible"] = ip_st == 1

    # R6 fix-wave addition (recommended pickup from the R6 calibration; R3
    # process rule): the complementary printed invariant <chi_St, 1> = 0 ---
    # unlike the norm, it is sensitive to the signs of the order-7 values.
    ip_triv = sp.Rational(sum(sizes[i] * st_vector[i] for i in range(len(reps))), n)
    checks["steinberg_orthogonal_to_trivial"] = ip_triv == 0

    dreps, dsizes, _inv_class, table = class_multiplication_and_table(classes, inv)
    id_col = next(i for i in range(len(dreps)) if dsizes[i] == 1)

    def degree(row):
        return sp.nsimplify(row[id_col])

    st_rows = [r for r in table if degree(r) == 8]
    u_rows = [r for r in table if degree(r) == 3]
    checks["one_degree8_irrep"] = len(st_rows) == 1
    checks["two_degree3_irreps"] = len(u_rows) == 2

    # chi_St = |chi_U|^2 - 1, i.e. V_C = End_0(U)
    st_row = st_rows[0]
    lemma_ok = False
    for u in u_rows:
        end0 = [sp.simplify(sp.Abs(u[i]) ** 2 - 1) for i in range(len(dreps))]
        if all(sp.simplify(end0[i] - st_row[i]) == 0 for i in range(len(dreps))):
            lemma_ok = True
    checks["End0_U_equals_Steinberg"] = lemma_ok

    # |alpha|^2 = 2 on the order-7 classes, and alpha = (-1 + i sqrt7)/2
    sevens = [i for i in range(len(dreps)) if order_of(dreps[i]) == 7]
    u = u_rows[0]
    checks["klein_triplet_alpha_norm_2"] = all(
        sp.simplify(sp.Abs(u[i]) ** 2 - 2) == 0 for i in sevens)
    alpha = sp.Rational(-1, 2) + sp.I * sp.sqrt(7) / 2
    alpha_vals = sorted([sp.simplify(u[i]) for i in sevens], key=str)
    want = sorted([sp.simplify(alpha), sp.simplify(sp.conjugate(alpha))], key=str)
    checks["alpha_is_minus1_plus_i_sqrt7_over_2"] = all(
        sp.simplify(a - b) == 0 for a, b in zip(alpha_vals, want))

    # det U trivial on every class, via e3 = (p1^3 - 3 p1 p2 + 2 p3)/6,
    # for BOTH degree-3 rows (the two conjugate triplets)
    ecl = {}
    for i, c in enumerate(classes):
        for g in c:
            ecl[g] = i
    det_ok = True
    for chi in u_rows:
        for i, c in enumerate(classes):
            r = next(iter(c))
            p1 = chi[i]
            p2 = chi[ecl[matmul(r, r)]]
            p3 = chi[ecl[matmul(r, matmul(r, r))]]
            e3 = sp.simplify((p1 ** 3 - 3 * p1 * p2 + 2 * p3) / 6)
            if sp.simplify(e3 - 1) != 0:
                det_ok = False
    checks["det_U_trivial_on_all_classes"] = det_ok
    return checks


def main():
    checks = run()
    print("=== cert_gauge_steinberg_triplet: Prop 2.3 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
