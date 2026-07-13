#!/usr/bin/env python3
"""Certificate for Prop 3.2 (dimensions and rational cohomology).

FROZEN STATEMENT (THEOREMS.md, Prop 3.2): dim C^0..C^4 = 16, 164, 1200, 8020,
51392 (via dim C^n = v^T M^n 1, M the Hom-count matrix).  Rationally:
rank d^0 = 16, rank d^1 = 144, rank d^2 = 1056; H^0 = 0, H^1 ~= Q^4, H^2 = 0,
H^3 = 0.

PROOF STATUS: hand-proved-in-paper (dimension formula, rank-nullity logic)
              + cert-essential (the ranks).

Rank rigour: mod-p rank is a lower bound for the rational rank; the matching
upper bounds are exact (nullity of d^1 from its saturated kernel; d^{n+1}d^n=0
gives rank d^{n+1} <= dim C^{n+1} - rank d^n).  Lower = upper pins each rank.

Migrated from: v2_boundary_probe.py (fixed dims), v2b_transporter_probe.py
(Hom-count dimension formula), v2c_cohomology.py (d1 d0 = 0, ranks 16/144,
H^0, H^1), v2g_higher_cohomology.py (rank d^2 = 1056, H^2 = 0).  The H^3 = 0
rank-d^3 computation is new in this suite (the spine freezes H^3 = 0; the
legacy 16 modules stopped at H^2).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402

from category import build, d2_columns, d3_columns  # noqa: E402
from group import NAMES, find_objects  # noqa: E402
from intlinalg import (to_int_rows, int_matmul, rank_mod,  # noqa: E402
                       sparse_rank_modp, sparse_compose_is_zero,
                       dense_to_sparse_cols)

P = 1000003  # elimination prime for the rank lower bounds


def run():
    checks = {}
    data = build()
    d0, d1, K = data["d0"], data["d1"], data["K"]
    dim, morph = data["dim"], data["morph"]

    # ---- the eight objects and their fixed dimensions ----
    _objs, v4reps = find_objects()
    checks["two_V4_conjugacy_classes"] = len(v4reps) == 2
    fixed = [dim[n] for n in NAMES]
    checks["fixed_dims_4_2_2_2_2_1_2_1"] = fixed == [4, 2, 2, 2, 2, 1, 2, 1]
    checks["fixed_dims_sum_16"] = sum(fixed) == 16

    # ---- dimension formula: dim C^n = v^T M^n 1 ----
    v = sp.Matrix(1, 8, [dim[n] for n in NAMES])
    M8 = sp.Matrix(8, 8, lambda i, j: len(morph[(NAMES[i], NAMES[j])]))
    ones = sp.ones(8, 1)
    formula = [int((v * M8 ** n * ones)[0, 0]) for n in range(5)]
    checks["homcount_formula_16_164_1200_8020_51392"] = (
        formula == [16, 164, 1200, 8020, 51392])

    # ---- explicit cochain dimensions agree with the formula ----
    d2cols, nC3, nC2, _m3 = d2_columns()
    d3cols, nC4, nC3b, _m4 = d3_columns()
    checks["dimC0_16"] = len(data["C0"]) == 16
    checks["dimC1_164"] = len(data["C1"]) == 164
    checks["dimC2_1200"] = len(data["C2"]) == 1200 and nC2 == 1200
    checks["dimC3_8020"] = nC3 == 8020 and nC3b == 8020
    checks["dimC4_51392"] = nC4 == 51392

    # ---- complex property in all built degrees ----
    d0_rows = to_int_rows(d0)
    d1_rows = to_int_rows(d1)
    prod = int_matmul(d1_rows, d0_rows)
    checks["d1_d0_is_zero"] = all(all(x == 0 for x in r) for r in prod)
    d1_cols_sparse = dense_to_sparse_cols(d1_rows, 164)
    checks["d2_d1_is_zero"] = sparse_compose_is_zero(d2cols, d1_cols_sparse)
    checks["d3_d2_is_zero"] = sparse_compose_is_zero(d3cols, d2cols)

    # ---- exact ranks ----
    rank_d0 = d0.rank()
    checks["rank_d0_16"] = rank_d0 == 16

    # rank d1: lower bound mod P; upper bound 164 - 20 from the saturated
    # kernel K (nullity >= 20); equality pins rank_Q d1 = 144
    checks["ker_d1_rank_20"] = K.shape[1] == 20
    r1p = rank_mod(d1_rows, P)
    checks["rank_d1_144"] = (r1p == 144) and (164 - K.shape[1] == 144)

    H0 = 16 - rank_d0
    H1 = 164 - rank_d0 - 144
    checks["H0_is_0"] = H0 == 0
    checks["H1_is_Q4"] = H1 == 4

    # rank d2: lower bound mod P; upper bound 1200 - 144 (since d2 d1 = 0)
    r2p, _pc, _pr = sparse_rank_modp(d2cols, P)
    checks["rank_d2_1056"] = r2p == 1056 and (1200 - 144 == 1056)
    checks["H2_Q_is_0"] = 1200 - 144 - 1056 == 0

    # rank d3: lower bound mod P; upper bound 8020 - 1056 (since d3 d2 = 0)
    r3p, _pc3, _pr3 = sparse_rank_modp(d3cols, P)
    checks["rank_d3_6964"] = r3p == 6964 and (8020 - 1056 == 6964)
    checks["H3_Q_is_0"] = 8020 - 1056 - 6964 == 0
    return checks


def main():
    checks = run()
    print("=== cert_gauge_dimensions: Prop 3.2 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
