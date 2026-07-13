"""the generation suite Step 5 — CONTROLS (necessity/non-necessity of every ingredient
exhibited, not asserted).

C-a (chirality off):  minimal L0+L-Z completion of W with the chirality
    predicate REMOVED.  Prediction: unique Wbar = {(3bar,1)_-2,(1,2)_3} at
    D = 5, integer-pinned; W u Wbar vector-like — chirality is what forbids
    the doubling and the only thing that does.  (Refute clause R8.)
C-b (anchor off):  rank-0 verification of the registered 11-dim colour-blind
    totally chiral witness {(1,2)_3 x3, (1,2)_-9, (1,1)_12, (1,1)_-6 x2}
    against ALL of L0 + L-Z + chirality: the generation is NOT the absolute
    minimum (11 < 15); anchoring at W is load-bearing and is the frame's own
    demand.  (Refute clause R8.)
C-c (congruence/global-form off; audit-demanded):  full C-Z pipeline rerun
    on the simply-connected form SU(3)xSU(2)xU(1) with unconstrained integer
    y.  Prediction: same minimum 10, same unique winner; on confirmation it
    is recorded PLAINLY that L0/mu6 is consistency-compatible but NOT
    load-bearing for C-Z.  (A deviation would NOT refute C-Z: it would be a
    surprise finding upgrading the congruence to load-bearing.)
C-b' (optional, descriptive):  unanchored absolute scan D <= 11 with
    UNDECIDED allowed (no success/refutation weight).

Exact arithmetic only; bands complete by construction as in Step 3.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_generation import (dim3, A3, twoT2, wittenbit, residue, anomaly_vector,
                    conj, totally_chiral, W_ANCHOR, completion_targets,
                    enumerate_nodes, shape_dim, process_node, fmt_node,
                    fmt_multiset, check, finish)

TARGETS = completion_targets(W_ANCHOR)
WINNER = tuple(sorted([(0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 1, 6)]))

# ===================================================================== C-a
print("== C-a: chirality off (L0 + L-Z only), band D <= 6 ==")
nodes6 = enumerate_nodes(6)
res_a = [process_node(nd, TARGETS, W_ANCHOR, use_chirality=False)
         for nd in nodes6]
sols_a = [(r.D, X, r) for r in res_a if r.stage == "SOLVED"
          for X in r.solutions]
und_a = [r for r in res_a if r.stage in ("UNDECIDED", "INFINITE-FAMILY")]
for (D, X, r) in sorted(sols_a):
    print("  D=%d  X = %s (rank %d)" % (D, fmt_multiset(X), r.rank))
check("C-a: no UNDECIDED at D <= 6 with chirality off", not und_a)
WBAR = tuple(sorted([(0, 1, 1, -2), (0, 0, 2, 3)]))
min_a = min(D for (D, X, r) in sols_a) if sols_a else None
mins_a = [(D, X, r) for (D, X, r) in sols_a if D == min_a]
check("C-a: minimal L-Z completion has D = 5", min_a == 5)
check("C-a: unique minimizer", len(mins_a) == 1)
check("C-a: the minimizer is Wbar = {(3bar,1)_-2,(1,2)_3}",
      mins_a[0][1] == WBAR, fmt_multiset(mins_a[0][1]))
check("C-a: Wbar is integer-pinned (linear rank 0)", mins_a[0][2].rank == 0)
check("C-a: W u Wbar is vector-like (fails the chirality predicate) — "
      "chirality alone forbids the doubling",
      not totally_chiral(tuple(W_ANCHOR) + WBAR))
check("C-a: Wbar was NOT a solution of the chiral problem (Step 3 kill "
      "confirmed): conj of every Wbar member lies in W",
      all(conj(m) in set(W_ANCHOR) for m in WBAR))

# ===================================================================== C-b
print("\n== C-b: anchor off — the 11-dim colour-blind exotic witness ==")
WITNESS = ((0, 0, 2, 3), (0, 0, 2, 3), (0, 0, 2, 3), (0, 0, 2, -9),
           (0, 0, 1, 12), (0, 0, 1, -6), (0, 0, 1, -6))
D_wit = sum(dim3(a, b) * d for (a, b, d, y) in WITNESS)
check("C-b: witness D = 11", D_wit == 11)
check("C-b: witness satisfies L0 (every member's y in its descent class)",
      all(y % 6 == residue(a, b, d) for (a, b, d, y) in WITNESS))
v = anomaly_vector(WITNESS)
check("C-b: witness anomaly vector identically zero "
      "(all five integer conditions + Witten): %s" % (v,),
      v == (0, 0, 0, 0, 0, 0))
check("C-b: witness is totally chiral (no conj pair, no real member)",
      totally_chiral(WITNESS))
check("C-b: witness is colour-blind (all colour singlets) and NOT "
      "generation-shaped", all((a, b) == (0, 0) for (a, b, d, y) in WITNESS))
check("C-b: D = 11 < 15 = D(W u X*): the generation is NOT the absolute "
      "minimum; the anchor is load-bearing (disclosed in-registration)",
      D_wit < 15)

# ===================================================================== C-c
print("\n== C-c: simply-connected form SU(3)xSU(2)xU(1), unconstrained y ==")
nodes10 = enumerate_nodes(10)
res_c = [process_node(nd, TARGETS, W_ANCHOR, use_congruence=False)
         for nd in nodes10]
by_stage_c = {}
for r in res_c:
    by_stage_c.setdefault(r.stage, []).append(r)
print("kill/survival census (congruence off):")
for stage in ["kill-a-su3cube", "kill-a-witten", "kill-b-linear",
              "kill-b'-pinned", "kill-c-cubic", "kill-d-chirality",
              "INFINITE-FAMILY", "UNDECIDED", "SOLVED"]:
    n = len(by_stage_c.get(stage, []))
    if n:
        print("  %-18s %d" % (stage, n))
sols_c = [(r.D, X, r) for r in by_stage_c.get("SOLVED", [])
          for X in r.solutions]
und_c = by_stage_c.get("UNDECIDED", []) + by_stage_c.get("INFINITE-FAMILY", [])
for (D, X, r) in sorted(sols_c):
    print("  D=%d  X = %s (node %s, rank %d)"
          % (D, fmt_multiset(X), fmt_node(r.node), r.rank))
check("C-c: zero UNDECIDED at D <= 10 on the simply-connected form",
      not und_c, "; ".join(fmt_node(r.node) for r in und_c))
check("C-c: no solution with D <= 9", all(D >= 10 for (D, X, r) in sols_c))
check("C-c: exactly one solution at D = 10",
      len([1 for (D, X, r) in sols_c if D == 10]) == 1)
check("C-c: same unique winner {(3bar,2)_1,(3,1)_-4,(1,1)_6}",
      sorted(sols_c)[0][1] == WINNER if sols_c else False)
check("C-c: every solution's y-vector HAPPENS to satisfy the descent "
      "congruence (consistency-compatible)",
      all(all(y % 6 == residue(a, b, d) for (a, b, d, y) in X)
          for (D, X, r) in sols_c))
print("   RECORDED PLAINLY (registered wording): the L0/mu6 congruence is "
      "consistency-compatible but NOT load-bearing for C-Z; the program's "
      "load-bearing inputs are W, the anchor demand, and the forced group; "
      "the forcing engine is the imported integer layer.")

# =================================================================== C-b'
print("\n== C-b' (optional, descriptive): unanchored scan D <= 11, "
      "UNDECIDED allowed ==")
ZERO_TARGETS = (0, 0, 0, 0, 0, 0)
nodes11 = enumerate_nodes(11)
res_b = [process_node(nd, ZERO_TARGETS, (), use_congruence=True,
                      use_chirality=True) for nd in nodes11]
by_stage_b = {}
for r in res_b:
    by_stage_b.setdefault(r.stage, []).append(r)
print("kill/survival census (unanchored, D <= 11):")
for stage in ["kill-a-su3cube", "kill-a-witten", "kill-a-congruence",
              "kill-b-linear", "kill-b'-pinned", "kill-c-cubic",
              "kill-d-chirality", "INFINITE-FAMILY", "UNDECIDED", "SOLVED"]:
    n = len(by_stage_b.get(stage, []))
    if n:
        print("  %-18s %d" % (stage, n))
sols_b = [(r.D, X, r) for r in by_stage_b.get("SOLVED", [])
          for X in r.solutions]
und_b = by_stage_b.get("UNDECIDED", []) + by_stage_b.get("INFINITE-FAMILY", [])
for (D, X, r) in sorted(sols_b):
    print("  DECIDED solution: D=%d  X = %s" % (D, fmt_multiset(X)))
print("  UNDECIDED nodes: %d (smallest D = %s)"
      % (len(und_b), min((r.D for r in und_b), default=None)))
for r in sorted(und_b, key=lambda r: (r.D, r.node))[:12]:
    print("    D=%d %s [%s]" % (r.D, fmt_node(r.node), r.detail))
check("C-b' descriptive record entered: decided unanchored solutions at "
      "D <= 11: %d; UNDECIDED pockets recorded (why the unanchored arena "
      "was rejected as primary)" % len(sols_b), True)

finish()
