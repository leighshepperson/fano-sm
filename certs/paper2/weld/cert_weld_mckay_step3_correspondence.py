#!/usr/bin/env python3
"""the McKay unit step 3 — claim (a): McKay adjacency of SL2(F3).

Registered rule (VERBATIM, slate the McKay unit): internal edges
a_ij = <rho_i (x) V2, rho_j>. Registered claim (a): McKay(SL2(F3), V2) =
E6^(1), hub = the unique 3-dim irrep rho3, marks = dims, "identical for
all three faithful V2 (mu_3-twist orbit)".

This step computes a_ij (exact Q(zeta_12) AND mod 337, must agree) for
ALL THREE faithful 2-dims W in {V2 (FS = -1, symplectic), V2' = V2 (x) chi,
V2'' = V2 (x) chibar}, on BOTH duality classes, and adjudicates each part
of (a) separately:
  (a1) graph(V2) == E6^(1) exactly (7! iso search), hub = rho3;
  (a2) marks = dims (GCM nullvector proportional to the dimension vector,
       checked nodewise, plus A.d = 2d);
  (a3) the three adjacency matrices identical  <-- registered clause,
       adjudicated honestly whatever comes out.

Canonical node order everywhere: [triv, chi, chibar, V2, V2', V2'', rho3];
every reported matrix is checked invariant under the chi<->chibar bit swap
(1 2)(4 5), so outputs are convention-bit independent.

Run: python cert_weld_mckay_step3_correspondence.py
"""
import sys

import sympy as sp

from lib_weld_mckay import (E6AFF, duality_contexts, graph_isos, h_context,
                    mckay_adjacency)

CHECKS = []


def check(label, ok):
    CHECKS.append((label, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {label}")
    return ok


def pmat(A, name):
    print(f"   {name}:")
    for row in A:
        print("      " + " ".join(f"{x:2d}" for x in row))


def bit_swap(A):
    """Apply the chi<->chibar, V2'<->V2'' relabeling (1 2)(4 5)."""
    perm = [0, 2, 1, 3, 5, 4, 6]
    return [[A[perm[i]][perm[j]] for j in range(7)] for i in range(7)]


def main():
    G, gdG, q8s, hs, ccs, nq_of = duality_contexts()
    outs = {}
    for name, cc in (("A", ccs[0]), ("B", ccs[1])):
        print(f"--- duality class {name} ---")
        hctx = h_context(G, gdG, cc[0])
        degs = [hctx["chars"][i]["deg"] for i in hctx["order"]]
        adj = {w: mckay_adjacency(hctx, w) for w in ("V2", "V2p", "V2pp")}
        for w in ("V2", "V2p", "V2pp"):
            pmat(adj[w], f"a_ij for W = {w} (order triv,chi,chibar,"
                 f"V2,V2',V2'',rho3)")
        A = adj["V2"]
        check(f"{name}_a1_V2_entries_in_01_diag0",
              all(A[i][j] in (0, 1) for i in range(7) for j in range(7))
              and all(A[i][i] == 0 for i in range(7)))
        check(f"{name}_a1_V2_adjacency_symmetric",
              all(A[i][j] == A[j][i] for i in range(7) for j in range(7)))
        gcm = [[2 if i == j else -A[i][j] for j in range(7)] for i in range(7)]
        isos = graph_isos(gcm, E6AFF)
        check(f"{name}_a1_V2_graph_iso_E6_affine (7! search)", len(isos) > 0)
        deg_seq = [sum(A[i]) for i in range(7)]
        check(f"{name}_a1_hub_is_rho3 (unique degree-3 node = rho3)",
              deg_seq[6] == 3 and deg_seq.count(3) == 1)
        # (a2) marks = dims: nullspace of the affine GCM is 1-dim; its
        # primitive integer generator must be the dimension vector nodewise
        ns = sp.Matrix(gcm).nullspace()
        marks_ok = False
        if len(ns) == 1:
            v = ns[0]
            L = sp.ilcm(*[sp.fraction(sp.nsimplify(x))[1] for x in v])
            w = [int(x * L) for x in v]
            g0 = 0
            for x in w:
                g0 = sp.igcd(g0, x)
            w = [abs(x) // g0 for x in w]
            marks_ok = w == degs
        check(f"{name}_a2_marks_equal_dims_nodewise (nullvector = "
              f"{degs})", marks_ok)
        check(f"{name}_a2_A_times_dims_eq_2dims",
              all(sum(A[i][j] * degs[j] for j in range(7)) == 2 * degs[i]
                  for i in range(7)))
        # (a3) the registered "identical for all three faithful V2" clause
        ident = adj["V2"] == adj["V2p"] == adj["V2pp"]
        check(f"{name}_a3_REGISTERED_identical_for_all_three_faithful_V2",
              ident)
        # diagnostics of the actual shape (recorded whatever (a3) says):
        for w in ("V2p", "V2pp"):
            Aw = adj[w]
            sym = all(Aw[i][j] == Aw[j][i] for i in range(7)
                      for j in range(7))
            gcmw = [[2 if i == j else -(1 if (Aw[i][j] or Aw[j][i]) else 0)
                     for j in range(7)] for i in range(7)]
            isosw = graph_isos(gcmw, E6AFF) if sym else []
            print(f"   diagnostic {w}: symmetric={sym}; "
                  f"undirected-support iso to E6aff: "
                  f"{bool(graph_isos(gcmw, E6AFF))}")
        # bit-invariance of all reported matrices
        check(f"{name}_bit_invariance_V2_adjacency",
              bit_swap(adj["V2"]) == adj["V2"])
        check(f"{name}_bit_invariance_twisted_pair_swapped",
              bit_swap(adj["V2p"]) == adj["V2pp"])
        outs[name] = adj
    check("duality_classes_identical_outputs", outs["A"] == outs["B"])

    print()
    ok = all(o for _, o in CHECKS)
    print(f"ALL_CHECKS_PASSED = {ok}")
    n_fail = [l for l, o in CHECKS if not o]
    if n_fail:
        print("FAILED (recorded honestly, see NOTES.md):")
        for l in n_fail:
            print(f"   - {l}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
