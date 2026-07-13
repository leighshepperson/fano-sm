#!/usr/bin/env python3
"""Certificate for Prop 7.2 (A2^++ / Salem).

FROZEN STATEMENT (THEOREMS.md, Prop 7.2, as corrected by the R7 fix round):
f is Salem (z = t+1/t: z^2-z-5, z = (1+sqrt(21))/2); f is the Coxeter
charpoly of A2^++ for all 24 orderings; unique among the 3834 connected
SYMMETRIC rank-4 GCMs with entries >= -3.  The non-symmetric realisers of f
in the same entry range live on a DIFFERENT diagram, not the paw: they are
exactly the 24 matrices whose underlying diagram is a four-vertex path with
two unit bonds flanking one asymmetric triple bond -- a (-1,-3) pair, 12 per
orientation -- on the middle edge; no non-symmetric matrix with the paw
diagram realises f.

PROOF STATUS: hand-proved-in-paper (the Salem facts) + cert (the orderings,
the symmetric sweep, and the paw/path family sweeps; the paw diagram
contains a cycle so the tree-conjugacy theorem for Coxeter elements does not
apply).

SCOPE OF THIS MODULE (stated honestly): the symmetric sweep is exhaustive
(all 3834 connected symmetric GCMs in the entry range), and the two
non-symmetric family sweeps are exhaustive WITHIN THEIR FAMILIES (all
12 * 9^4 = 78732 connected GCMs with paw diagram; all 12 * 9^3 = 8748 with
path diagram).  The remaining ingredient of the frozen statement -- that
the paw and path families contain ALL realisers of f among the full range
of 995814 connected 4x4 GCMs, symmetric or not -- is carried by the
adversarial twin independent_gauge_klein_fresh (exact int64 batch sweep of the full
range: 36 realisers = 12 symmetric paws + 24 non-symmetric paths), which
was reproduced independently twice in the R7 review round (referee R7B,
who also scanned paw entries down to -8, and the L2 adjudicator); a
pure-Python full-range sweep is too slow for this suite.

Migrated from: v10_klein_a2pp.py, part 2.  New here: the sweep size 3834 of
the frozen statement is checked explicitly.  New in the R7 fix round
(claim R7-M1): the symmetric hits are identified matrix-by-matrix as the
twelve paw labellings (previously only counted), and the paw and path
families are swept exhaustively for the corrected non-symmetric caveat.
"""
from __future__ import annotations

import itertools
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402

SALEM = (1, -1, -3, -1, 1)


def charpoly4(M):
    """Charpoly coefficients of an integer 4x4 via Newton's identities."""
    t1 = sum(M[i][i] for i in range(4))
    M2 = [[sum(M[i][k] * M[k][j] for k in range(4)) for j in range(4)]
          for i in range(4)]
    t2 = sum(M2[i][i] for i in range(4))
    M3 = [[sum(M2[i][k] * M[k][j] for k in range(4)) for j in range(4)]
          for i in range(4)]
    t3 = sum(M3[i][i] for i in range(4))
    M4 = [[sum(M3[i][k] * M[k][j] for k in range(4)) for j in range(4)]
          for i in range(4)]
    t4 = sum(M4[i][i] for i in range(4))
    e1 = t1
    e2 = (e1 * t1 - t2) // 2
    e3 = (e2 * t1 - e1 * t2 + t3) // 3
    e4 = (e3 * t1 - e2 * t2 + e1 * t3 - t4) // 4
    return (1, -e1, e2, -e3, e4)


def coxeter_polys(C):
    refs = []
    for i in range(4):
        S = [[1 if a == b else 0 for b in range(4)] for a in range(4)]
        for j in range(4):
            S[i][j] -= C[i][j]
        refs.append(S)
    out = set()
    for order in itertools.permutations(range(4)):
        M = [[1 if a == b else 0 for b in range(4)] for a in range(4)]
        for i in order:
            M = [[sum(M[a][k] * refs[i][k][b] for k in range(4))
                  for b in range(4)] for a in range(4)]
        out.add(charpoly4(M))
    return out


# ---------------------------------------------------------------------------
# fast realiser test for the family sweeps (R7 fix round)
# ---------------------------------------------------------------------------
# Two exact reductions, both elementary:
#   1. Cyclic rotations of an ordering give conjugate products
#      (s_a X ~ X s_a), hence equal charpolys, and every cyclic class of
#      the 24 orderings contains exactly one ordering starting with s_0;
#      so "some ordered Coxeter product has charpoly f" can be decided on
#      the 6 products s_0 s_a s_b s_c with (a,b,c) a permutation of (1,2,3).
#   2. charpoly(M) = t^4 - e1 t^3 + e2 t^2 - e3 t + e4 with e_k the sum of
#      principal k x k minors (exact integer arithmetic), so f = SALEM is
#      equivalent to (e1, e2, e3, e4) = (1, -3, 1, 1); the minors are
#      computed with early exit (most non-realisers fail already at e1).
# Check "fast_hit_matches_all24_reference_on_sample" below cross-validates
# this routine against the 24-ordering Newton-identity reference
# coxeter_polys() on a deterministic sample and on every found realiser.

PERMS123 = list(itertools.permutations((1, 2, 3)))
PRINCIPAL3 = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))


def det4(M):
    (a, b, c, d), (e, f, g, h), (i, j, k, l), (m, n, o, p) = M
    return (a * (f * (k * p - l * o) - g * (j * p - l * n)
                 + h * (j * o - k * n))
            - b * (e * (k * p - l * o) - g * (i * p - l * m)
                   + h * (i * o - k * m))
            + c * (e * (j * p - l * n) - f * (i * p - l * m)
                   + h * (i * n - j * m))
            - d * (e * (j * o - k * n) - f * (i * o - k * m)
                   + g * (i * n - j * m)))


def salem_hit(C):
    """True iff some ordered Coxeter product of the simple reflections of C
    has characteristic polynomial f (see the reduction notes above)."""
    for (a, b, c) in PERMS123:
        # M = s_0, then right-multiplications by s_a, s_b, s_c; the update
        # (M s_i)[r][j] = M[r][j] - M[r][i] * C[i][j] is rank one.
        M = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
        for j in range(4):
            M[0][j] -= C[0][j]
        for i in (a, b, c):
            Ci = C[i]
            for r in range(4):
                Mr = M[r]
                m = Mr[i]
                if m:
                    for j in range(4):
                        Mr[j] -= m * Ci[j]
        if M[0][0] + M[1][1] + M[2][2] + M[3][3] != 1:  # e1
            continue
        e2 = 0
        for i in range(4):
            Mi = M[i]
            for j in range(i + 1, 4):
                e2 += Mi[i] * M[j][j] - Mi[j] * M[j][i]
        if e2 != -3:
            continue
        e3 = 0
        for (i, j, k) in PRINCIPAL3:
            e3 += (M[i][i] * (M[j][j] * M[k][k] - M[j][k] * M[k][j])
                   - M[i][j] * (M[j][i] * M[k][k] - M[j][k] * M[k][i])
                   + M[i][k] * (M[j][i] * M[k][j] - M[j][j] * M[k][i]))
        if e3 != 1:
            continue
        if det4(M) == 1:  # e4
            return True
    return False


NONZERO_PAIRS = [(a, b) for a in (-1, -2, -3) for b in (-1, -2, -3)]


def family_matrices(edges):
    """All GCMs in the entry range (diagonal 2, off-diagonal entries in
    {0,-1,-2,-3}, C_ij = 0 iff C_ji = 0) whose off-diagonal support is
    exactly the given edge set: 9 nonzero (C_pq, C_qp) pairs per edge."""
    for assign in itertools.product(NONZERO_PAIRS, repeat=len(edges)):
        C = [[2 if i == j else 0 for j in range(4)] for i in range(4)]
        for ((p, q), (x, y)) in zip(edges, assign):
            C[p][q] = x
            C[q][p] = y
        yield C


def paw_edge_sets():
    """The 12 labelled paw graphs on {0,1,2,3}: a triangle on three
    vertices plus a pendant attached to one of them (4 pendant choices
    times 3 attachment choices)."""
    out = []
    for pend in range(4):
        tri = [v for v in range(4) if v != pend]
        for att in tri:
            out.append([(tri[0], tri[1]), (tri[0], tri[2]),
                        (tri[1], tri[2]), (att, pend)])
    return out


def path_vertex_orders():
    """The 12 labelled 4-vertex paths (24 vertex orderings up to
    reversal)."""
    seen = set()
    out = []
    for perm in itertools.permutations(range(4)):
        if perm[::-1] in seen:
            continue
        seen.add(perm)
        out.append(perm)
    return out


def transpose(T):
    return tuple(zip(*T))


def run():
    checks = {}
    t = sp.symbols("t")
    z = sp.symbols("z")
    f = t ** 4 - t ** 3 - 3 * t ** 2 - t + 1

    # A2^++ = affine triangle + pendant node (the "paw")
    A2pp = [[2, -1, -1, 0], [-1, 2, -1, 0], [-1, -1, 2, -1], [0, 0, -1, 2]]
    polys = coxeter_polys(A2pp)
    checks["A2pp_all_24_orderings_salem"] = polys == {SALEM}
    detA = int(sp.Matrix(A2pp).det())
    eigs_num = [complex(v) for v, m in sp.Matrix(A2pp).eigenvals().items()
                for _ in range(m)]
    sig_pos = sum(1 for v in eigs_num if v.real > 1e-9)
    sig_neg = sum(1 for v in eigs_num if v.real < -1e-9)
    checks["A2pp_det_minus3_signature_3_1"] = (
        detA == -3 and sig_pos == 3 and sig_neg == 1)

    checks["salem_irreducible"] = sp.Poly(f, t).is_irreducible
    checks["salem_reciprocal"] = sp.expand(t ** 4 * f.subs(t, 1 / t) - f) == 0
    checks["salem_trace_poly_z2_z_5"] = sp.expand(
        (z ** 2 - z - 5).subs(z, t + 1 / t) * t ** 2 - f) == 0
    # z = (1 + sqrt 21)/2 is the large root of z^2 - z - 5
    zval = (1 + sp.sqrt(21)) / 2
    checks["trace_root_1_plus_sqrt21_over_2"] = sp.simplify(
        zval ** 2 - zval - 5) == 0
    # Salem condition: one real root > 1, one in (0,1), two on the unit circle
    roots = sp.Poly(f, t).nroots(n=30)
    outside = [r for r in roots if abs(r) > 1 + 1e-12]
    inside = [r for r in roots if abs(r) < 1 - 1e-12]
    on_circle = [r for r in roots if abs(abs(r) - 1) <= 1e-12]
    checks["salem_root_profile_1_1_2"] = (
        len(outside) == 1 and len(inside) == 1 and len(on_circle) == 2
        and abs(sp.im(outside[0])) < 1e-20)

    # uniqueness sweep over ALL connected symmetric 4x4 GCMs, entries >= -3
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    sym_hits = set()
    total_connected = 0
    for vals in itertools.product((0, -1, -2, -3), repeat=6):
        C = [[2, 0, 0, 0], [0, 2, 0, 0], [0, 0, 2, 0], [0, 0, 0, 2]]
        for (p, v) in zip(pairs, vals):
            C[p[0]][p[1]] = v
            C[p[1]][p[0]] = v
        adj = {i: set() for i in range(4)}
        for (p, v) in zip(pairs, vals):
            if v != 0:
                adj[p[0]].add(p[1])
                adj[p[1]].add(p[0])
        seen = {0}
        st = [0]
        while st:
            x = st.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    st.append(y)
        if len(seen) != 4:
            continue
        total_connected += 1
        if SALEM in coxeter_polys(C):
            sym_hits.add(tuple(map(tuple, C)))
    checks["sweep_covers_3834_connected_GCMs"] = total_connected == 3834
    checks["salem_gcm_sweep_only_A2pp"] = len(sym_hits) == 12

    # the 12 predicted symmetric paw labellings (all bonds -1)
    predicted_paw = set()
    for edges in paw_edge_sets():
        C = [[2 if i == j else 0 for j in range(4)] for i in range(4)]
        for (p, q) in edges:
            C[p][q] = C[q][p] = -1
        predicted_paw.add(tuple(map(tuple, C)))
    checks["symmetric_hits_are_exactly_the_12_paw_labellings"] = (
        sym_hits == predicted_paw and len(predicted_paw) == 12)

    # ---- R7 fix round (R7-M1): the paw and path families, exhaustively ----
    # (a) paw family: no non-symmetric paw GCM realises f; the realisers
    # within the family are exactly the 12 symmetric labellings above
    paw_realisers = set()
    n_paw = 0
    for edges in paw_edge_sets():
        for C in family_matrices(edges):
            n_paw += 1
            if salem_hit(C):
                paw_realisers.add(tuple(map(tuple, C)))
    checks["paw_family_size_12x9pow4_78732"] = n_paw == 78732
    checks["paw_realisers_are_exactly_the_12_symmetric_labellings"] = (
        paw_realisers == predicted_paw)
    checks["no_nonsymmetric_paw_realiser"] = all(
        transpose(C) == C for C in paw_realisers)

    # (b) path family: exactly 24 realisers -- two unit bonds flanking one
    # asymmetric (-1,-3) triple bond on the middle edge, 12 per orientation
    path_realisers = set()
    n_path = 0
    for order in path_vertex_orders():
        edges = [(order[0], order[1]), (order[1], order[2]),
                 (order[2], order[3])]
        for C in family_matrices(edges):
            n_path += 1
            if salem_hit(C):
                path_realisers.add(tuple(map(tuple, C)))
    checks["path_family_size_12x9pow3_8748"] = n_path == 8748
    predicted_path = set()
    for (a, b, c, d) in path_vertex_orders():
        for (x, y) in ((-1, -3), (-3, -1)):
            C = [[2 if i == j else 0 for j in range(4)] for i in range(4)]
            C[a][b] = C[b][a] = -1
            C[c][d] = C[d][c] = -1
            C[b][c] = x
            C[c][b] = y
            predicted_path.add(tuple(map(tuple, C)))
    checks["path_realisers_exactly_24_unit_unit_middle_13bond"] = (
        path_realisers == predicted_path and len(predicted_path) == 24)
    # transpose-closure without fixed points: the 24 split 12/12 between
    # the two orientations of the middle (-1,-3) bond, and none is symmetric
    checks["path_realisers_nonsymmetric_12_per_orientation"] = (
        len(path_realisers) == 24 and all(
            transpose(C) in path_realisers and transpose(C) != C
            for C in path_realisers))

    # cross-validation of the fast 6-representative realiser test against
    # the 24-ordering reference: every found realiser, plus a deterministic
    # sample across both families (every 97th matrix of two paw graphs and
    # one path graph)
    ref_ok = all(SALEM in coxeter_polys([list(r) for r in R])
                 for R in paw_realisers | path_realisers)
    sample_edge_sets = paw_edge_sets()[:2] + [[(0, 1), (1, 2), (2, 3)]]
    idx = 0
    for edges in sample_edge_sets:
        for C in family_matrices(edges):
            idx += 1
            if idx % 97 == 0:
                ref_ok &= (salem_hit(C) == (SALEM in coxeter_polys(C)))
    checks["fast_hit_matches_all24_reference_on_sample"] = ref_ok
    return checks


def main():
    checks = run()
    print("=== cert_lattice_salem: Prop 7.2 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
