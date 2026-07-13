#!/usr/bin/env python3
"""Certificate for Prop 2.1 (Fano/Heawood).

FROZEN STATEMENT (THEOREMS.md, Prop 2.1): 7 points, 7 lines, H bipartite
cubic on 14 vertices, 21 edges, first Betti number 8.

PROOF STATUS: hand-proved-in-paper.  This certificate is corroboration.

Migrated from: v1_geometry.py (checks a, b).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

from group import POINTS, LINES  # noqa: E402


def run():
    checks = {}
    checks["points_is_7"] = len(POINTS) == 7
    checks["lines_is_7"] = len(LINES) == 7
    checks["each_line_3_points"] = all(len(L) == 3 for L in LINES)
    point_line_counts = [sum(1 for L in LINES if p in L) for p in POINTS]
    checks["each_point_on_3_lines"] = all(c == 3 for c in point_line_counts)

    nV = len(POINTS) + len(LINES)
    nE = sum(1 for p in POINTS for L in LINES if p in L)
    checks["heawood_vertices_14"] = nV == 14
    checks["heawood_edges_21"] = nE == 21
    checks["heawood_cubic"] = (point_line_counts == [3] * 7
                               and all(len(L) == 3 for L in LINES))
    # bipartite incidence graph of a connected design; connectivity implicit in
    # Betti computation via the boundary matrix rank (rank 13 <=> connected)
    import group
    D = group.integer_boundary()
    checks["heawood_connected_rank_13"] = D.rank() == 13
    checks["first_betti_8"] = (nE - nV + 1) == 8
    return checks


def main():
    checks = run()
    print("=== cert_gauge_fano_heawood: Prop 2.1 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
