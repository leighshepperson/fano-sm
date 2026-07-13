"""the twist suite Step 5 — control C-T0: twist-trivial rerun reproduces the generation suite's exact
terminal state including kill lists — HARD ABORT on failure.

The twisted engine run with the twist OFF (the generation suite chirality predicate, the generation suite
condition set, registered the generation suite pipeline order (a),(b),(b'),(c),(d)) must
reproduce, node by node, the terminal stage of every node in
generation_step3_nodes.txt (D <= 10) and generation_step4_nodes.txt (D = 11-12), and the
exact solution multisets of the SOLVED nodes.  This code is fresh (shares
no code with lib_generation); the generation suite tables are read only as the diff target.
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib_anomaly_twist import (dim3, A3, twoT3, twoT2, wittenbit, residue, conj,
                     anomaly_vector, W_ANCHOR, completion_targets,
                     enumerate_nodes, shape_dim, solve_affine_lattice,
                     integer_poly_roots, fmt_node, fmt_multiset,
                     check, record, finish)

TARGETS = completion_targets(W_ANCHOR)


def totally_chiral_p1(ms):
    s = set(ms)
    return not any(conj(r) in s for r in ms)


def p1mode_process_node(node, targets, anchor):
    """Fresh implementation of the REGISTERED the generation suite pipeline (twist-trivial)."""
    tgt_c3, tgt_m31, tgt_m21, tgt_cub, tgt_grav, tgt_wit = targets
    n = len(node)
    D = sum(shape_dim(s) for s in node)

    su3cube = sum(A3(a, b) * d for (a, b, d) in node)
    if su3cube != tgt_c3:
        return ("kill-a-su3cube", None)
    wit = sum(dim3(a, b) * wittenbit(d) for (a, b, d) in node) % 2
    if wit != tgt_wit % 2:
        return ("kill-a-witten", None)

    row_m31 = [twoT3(a, b) * d for (a, b, d) in node]
    row_m21 = [dim3(a, b) * twoT2(d) for (a, b, d) in node]
    row_grav = [dim3(a, b) * d for (a, b, d) in node]
    Amat = [row_m31, row_m21, row_grav]
    cvec = [tgt_m31, tgt_m21, tgt_grav]

    r = [residue(a, b, d) for (a, b, d) in node]
    for i in range(3):
        if (cvec[i] - sum(Amat[i][j] * r[j] for j in range(n))) % 6 != 0:
            return ("kill-a-congruence", None)
    cprime = [(cvec[i] - sum(Amat[i][j] * r[j] for j in range(n))) // 6
              for i in range(3)]
    k0, basis = solve_affine_lattice(Amat, cprime)
    if k0 is None:
        return ("kill-b-linear", None)
    y0 = [r[j] + 6 * k0[j] for j in range(n)]
    dirs = [[6 * v[j] for j in range(n)] for v in basis]
    rank = len(dirs)

    # (b') pinned-coordinate chirality kills
    pinned = [j for j in range(n) if all(v[j] == 0 for v in dirs)]
    pinned_members = [(node[j][0], node[j][1], node[j][2], y0[j])
                      for j in pinned]
    anchor_set = set(anchor)
    pm_set = set(pinned_members)
    for pm in pinned_members:
        if conj(pm) in anchor_set:
            return ("kill-b'-pinned", None)
        if conj(pm) in pm_set:
            return ("kill-b'-pinned", None)

    coef = [dim3(a, b) * d for (a, b, d) in node]
    sols_y = []
    if rank == 0:
        if sum(coef[j] * y0[j] ** 3 for j in range(n)) != tgt_cub:
            return ("kill-c-cubic", None)
        sols_y = [tuple(y0)]
    elif rank == 1:
        v = dirs[0]
        c0 = sum(coef[j] * y0[j] ** 3 for j in range(n)) - tgt_cub
        c1 = sum(3 * coef[j] * y0[j] ** 2 * v[j] for j in range(n))
        c2 = sum(3 * coef[j] * y0[j] * v[j] ** 2 for j in range(n))
        c3 = sum(coef[j] * v[j] ** 3 for j in range(n))
        if c0 == c1 == c2 == c3 == 0:
            return ("INFINITE-FAMILY", None)
        roots = integer_poly_roots([c0, c1, c2, c3])
        if not roots:
            return ("kill-c-cubic", None)
        for t in roots:
            sols_y.append(tuple(y0[j] + v[j] * t for j in range(n)))
    else:
        return ("UNDECIDED", None)

    final, seen = [], set()
    for ys in sols_y:
        X = tuple(sorted((node[j][0], node[j][1], node[j][2], ys[j])
                         for j in range(n)))
        if X in seen:
            continue
        seen.add(X)
        assert all(y % 6 == residue(a, b, d) for (a, b, d, y) in X)
        if not totally_chiral_p1(tuple(anchor) + X):
            continue
        av = anomaly_vector(X)
        assert av == tuple(targets[:5]) + (targets[5] % 2,), (X, av)
        final.append(X)
    if not final:
        return ("kill-d-chirality", None)
    return ("SOLVED", tuple(final))


def parse_p1_table(path):
    rows = {}
    for ln in open(path):
        if ln.startswith("#") or not ln.strip():
            continue
        parts = [p.strip() for p in ln.split("|")]
        node_s, D, stage, detail, sols = parts[0], int(parts[1]), parts[2], \
            parts[3], parts[4]
        rows[node_s] = (D, stage, sols)
    return rows


# ------------------------------------------------------------- run both bands
mismatch = []
for band, mindim, table, count in ((10, 1, "generation_step3_nodes.txt", 346),
                                   (12, 11, "generation_step4_nodes.txt", 486)):
    p1rows = parse_p1_table(os.path.join(HERE, "..", "generation", table))
    nodes = enumerate_nodes(band, mindim=mindim)
    check("C-T0 band %d-%d: node census %d matches P1 table rows %d"
          % (mindim, band, len(nodes), len(p1rows)),
          len(nodes) == len(p1rows) == count)
    census = {}
    for nd in nodes:
        stage, sols = p1mode_process_node(nd, TARGETS, W_ANCHOR)
        census[stage] = census.get(stage, 0) + 1
        key = fmt_node(nd)
        if key not in p1rows:
            mismatch.append(("missing", key))
            continue
        D1, stage1, sols1 = p1rows[key]
        if stage != stage1:
            mismatch.append((key, stage, stage1))
        if stage == "SOLVED":
            mine = ";".join(fmt_multiset(X) for X in sols)
            if mine != sols1:
                mismatch.append((key, "solutions", mine, sols1))
    record("C-T0 band %d-%d stage census" % (mindim, band), census)

check("C-T0: HARD-ABORT GATE — twist-trivial rerun reproduces P1's exact "
      "terminal state, node by node, including kill lists and the SOLVED "
      "solution multisets (both bands)", not mismatch,
      mismatch[:5] if mismatch else "exact match, 832 nodes")

# registered kill-census cross-check (the generation suite NOTES): D<=10:
# kill-a-su3cube 297, kill-a-witten 31, kill-a-congruence 0, kill-b-linear 4,
# kill-b'-pinned 13, SOLVED 1
nodes10 = enumerate_nodes(10)
c10 = {}
for nd in nodes10:
    stage, _ = p1mode_process_node(nd, TARGETS, W_ANCHOR)
    c10[stage] = c10.get(stage, 0) + 1
check("C-T0: registered D<=10 kill census (297/31/0/4/13/1) reproduced",
      (c10.get("kill-a-su3cube", 0), c10.get("kill-a-witten", 0),
       c10.get("kill-a-congruence", 0), c10.get("kill-b-linear", 0),
       c10.get("kill-b'-pinned", 0), c10.get("SOLVED", 0))
      == (297, 31, 0, 4, 13, 1), c10)

finish()
