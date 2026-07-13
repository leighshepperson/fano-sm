"""the generation suite Step 3 — CLAIM C-Z (headline, binding): load-bearing band D <= 10.

Among finite multisets X over Irr(G), G = S(U(3)xU(2)), with W u X totally
chiral and satisfying L0 (descent congruence) + L-Z (complete integer
anomaly layer for this global form), the claim: min D(X) = 10, attained by
exactly ONE solution in the fixed anchor:
    X = {(3bar,2)_1, (3,1)_-4, (1,1)_6}
with y pinned by the linear layer (rank 0) and the cubic automatic.

Pipeline per node, in the REGISTERED order:
 (a) shape kills: total [SU(3)]^3 = -1 exactly (y-independent); Witten
     parity 1; congruence feasibility (mod-6 shadow of the linear rows);
 (b) exact linear solve for the y-vector over the mod-6 residue lattice
     from [SU(3)]^2 U(1) = -2, [SU(2)]^2 U(1) = +3, grav = 0 (integer
     column-echelon/HNF solve, exact);
 (b') pinned-coordinate chirality kills BEFORE any UNDECIDED marking;
 (c) impose U(1)^3 = +30 on the residual affine lattice (rank 0 evaluate;
     rank 1 univariate cubic with exact integer-root finding and degree
     fall-through; identically-30 cubic on a line => infinite family;
     surviving rank >= 2 => UNDECIDED);
 (d) full chirality filter on W u X;
 (e) collect solutions;
 (f) EXTERIOR IDENTITY: independently construct Lambda^odd W minus det W by
     exact exterior-power decomposition (subset weight systems) and compare
     literally with the winner.

Node census cross-checked against an independent generating-function count
(registered: 346 nodes at D <= 10; 18 shape-kill survivors).
Completeness of the band: any X with D(X) <= 10 uses only shapes of
dim <= 10, all of which are enumerated with all fitting multiplicities —
the band IS the search space of the claim (min = 10, unique, D <= 9 empty).
Success clauses S1, S2, S5; refute clauses R1-R4.  Exact arithmetic only.
"""
import sys, os
from itertools import combinations
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_generation import (dim3, A3, twoT3, twoT2, wittenbit, residue,
                    anomaly_vector, conj, totally_chiral, W_ANCHOR,
                    completion_targets, enumerate_nodes, gf_node_count,
                    shape_dim, process_node, fmt_node, fmt_multiset,
                    check, finish)

TARGETS = completion_targets(W_ANCHOR)
print("completion targets for X: su3cube=%d, su3sqU1=%d, su2sqU1=%d, "
      "U1cube=%d, grav=%d, witten=%d (mod 2)" % TARGETS)
check("targets equal the registered negatives of W's vector "
      "(-1,-2,+3,+30,0,1)", TARGETS == (-1, -2, 3, 30, 0, 1))

# ---------------------------------------------------------------- node census
nodes = enumerate_nodes(10)
gf = gf_node_count(10)
check("node census D<=10: direct enumeration = %d" % len(nodes),
      len(nodes) == 346)
check("node census D<=10: generating-function count agrees = %d" % gf,
      gf == 346 and gf == len(nodes))

# ---------------------------------------------------------------- pipeline
results = [process_node(nd, TARGETS, W_ANCHOR) for nd in nodes]

by_stage = {}
for r in results:
    by_stage.setdefault(r.stage, []).append(r)

print("\nkill/survival census (registered order):")
for stage in ["kill-a-su3cube", "kill-a-witten", "kill-a-congruence",
              "kill-b-linear", "kill-b'-pinned", "kill-c-cubic",
              "kill-d-chirality", "INFINITE-FAMILY", "UNDECIDED", "SOLVED"]:
    n = len(by_stage.get(stage, []))
    if n:
        print("  %-18s %d" % (stage, n))

shape_survivors = [r for r in results
                   if not r.stage.startswith("kill-a")]
check("shape-kill survivors at D<=10 = 18 (design-census cross-check)",
      len(shape_survivors) == 18,
      "got %d" % len(shape_survivors))

undecided = by_stage.get("UNDECIDED", []) + by_stage.get("INFINITE-FAMILY", [])
check("S5: zero UNDECIDED (and no infinite family) at D <= 10",
      len(undecided) == 0,
      "; ".join(fmt_node(r.node) for r in undecided) or "")

solved = by_stage.get("SOLVED", [])
solutions = []
for r in solved:
    for X in r.solutions:
        solutions.append((r.D, X, r))

print("\nall decided consistent totally chiral completions at D <= 10:")
for (D, X, r) in sorted(solutions):
    print("  D=%d  X = %s  (node %s, linear rank %d)"
          % (D, fmt_multiset(X), fmt_node(r.node), r.rank))

check("S1: no consistent totally chiral completion with D <= 9 "
      "(every node decided)",
      all(D >= 10 for (D, X, r) in solutions) and len(undecided) == 0)
check("S1: at D = 10 exactly one solution in the fixed anchor",
      len([1 for (D, X, r) in solutions if D == 10]) == 1)

WINNER = tuple(sorted([(0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 1, 6)]))
got = sorted(solutions)[0] if solutions else None
check("S1: the unique D=10 solution equals {(3bar,2)_1,(3,1)_-4,(1,1)_6}",
      got is not None and got[0] == 10 and got[1] == WINNER,
      fmt_multiset(got[1]) if got else "none")
check("S1: winner's y-vector is integer-pinned by the linear layer "
      "(rank 0 at the winning node)", got is not None and got[2].rank == 0)
# cubic automatic at the pinned point: verify U(1)^3 of winner = +30 exactly
check("S1: cubic holds automatically at the rank-0 pinned point "
      "(U(1)^3(X) = +30)",
      got is not None and anomaly_vector(got[1])[3] == 30)

# W u X is one SM generation: 15 left Weyl states, 6Y = (2,-3,1,-4,6)
if got:
    total = tuple(W_ANCHOR) + got[1]
    nstates = sum(dim3(a, b) * d for (a, b, d, y) in total)
    ys = tuple(sorted(y for (a, b, d, y) in total))
    check("W u X has 15 left Weyl states", nstates == 15)
    check("W u X hypercharges 6Y = {2,-3,1,-4,6} = (d^c, L, Q, u^c, e^c) "
          "(conjugate-orientation writing)", ys == (-4, -3, 1, 2, 6))
    check("W u X totally chiral (no vector-like pair, no real member)",
          totally_chiral(total))
    check("no nu_R: (1,1)_0 not a member (definitional cap: real and "
          "charge-null, excluded a priori — recorded, not derived)",
          (0, 0, 1, 0) not in total)

# ------------------------------------------------- (f) EXTERIOR IDENTITY
# Independent exact construction of Lambda^odd W minus det W.
# W = U + H with U = colour fundamental (y=2), H = SU(2) doublet (y=-3).
# Weights: U has 3 distinct GL(3)-weight lines e1,e2,e3; H has 2 lines f1,f2.
# Lambda^a U: weights = sums of a-subsets of {e1,e2,e3} (distinct lines =>
# subset construction is the full exterior power); identify the SU(3) irrep
# by its weight multiset.  Lambda^b H likewise for SU(2).
# y-charge of Lambda^a U ox Lambda^b H = 2a - 3b.

def su3_weights_of_irrep(a, b):
    # Dynkin-coordinate weight multiset via GT patterns (as in step 0/1)
    l1, l2, l3 = a + b, b, 0
    wts = []
    for m1 in range(l2, l1 + 1):
        for m2 in range(l3, l2 + 1):
            for k in range(m2, m1 + 1):
                w = (k, m1 + m2 - k, l1 + l2 + l3 - m1 - m2)
                wts.append((w[0] - w[1], w[1] - w[2]))
    return sorted(wts)

def identify_su3_from_weights(wmultiset):
    """Identify (a,b) from an exact weight multiset (searching small a,b)."""
    wm = sorted(wmultiset)
    for a in range(0, 5):
        for b in range(0, 5):
            if len(wm) == dim3(a, b) and su3_weights_of_irrep(a, b) == wm:
                return (a, b)
    raise ValueError("unidentified weight system %s" % wm)

# fundamental weight lines (Dynkin coordinates of the 3 of SU(3)):
E = su3_weights_of_irrep(1, 0)         # [e1,e2,e3] as Dynkin pairs
F = [1, -1]                            # SU(2) doublet weights (2j values)

def lam_U(k):
    if k == 0:
        return (0, 0)
    ws = []
    for c in combinations(range(3), k):
        w = (sum(E[i][0] for i in c), sum(E[i][1] for i in c))
        ws.append(w)
    return identify_su3_from_weights(ws)

def lam_H(k):
    if k == 0:
        return 1
    ws = sorted(sum(F[i] for i in c) for c in combinations(range(2), k))
    # identify SU(2) irrep content: for k=1 -> doublet, k=2 -> {0} singlet
    if ws == [-1, 1]:
        return 2
    if ws == [0]:
        return 1
    raise ValueError(ws)

check("(f) exterior sanity: Lam^1 U = (1,0), Lam^2 U = (0,1), "
      "Lam^3 U = (0,0)",
      lam_U(1) == (1, 0) and lam_U(2) == (0, 1) and lam_U(3) == (0, 0))
check("(f) exterior sanity: Lam^1 H = doublet, Lam^2 H = singlet "
      "(det H trivial)", lam_H(1) == 2 and lam_H(2) == 1)

lam_odd = []
for k in (1, 3, 5):
    for a in range(0, min(k, 3) + 1):
        b = k - a
        if b < 0 or b > 2:
            continue
        ab = lam_U(a)
        d2 = lam_H(b)
        y = 2 * a - 3 * b
        lam_odd.append((ab[0], ab[1], d2, y))
lam_odd = tuple(sorted(lam_odd))
detW = (0, 0, 1, 2 * 3 - 3 * 2)  # Lam^3 U ox Lam^2 H: y = 0
check("(f) Lam^5 W = det W is the frame-trivialized line (0,0;1;y=0)",
      detW in lam_odd and detW == (0, 0, 1, 0))
lam_odd_minus_det = tuple(sorted(m for m in lam_odd if m != detW))

if got:
    total = tuple(sorted(tuple(W_ANCHOR) + got[1]))
    check("S2: EXTERIOR IDENTITY W u X = Lambda^odd W - det W "
          "(literal label-by-label match)",
          lam_odd_minus_det == total,
          "Lam^odd-detW = %s vs WuX = %s" % (fmt_multiset(lam_odd_minus_det),
                                             fmt_multiset(total)))
    # the dictionary unit chi/chibar bit as exterior parity (descriptive, recorded):
    print("   exterior parity note: members from odd Lambda^a U (a=1: U, "
          "y=2a-3b) carry the fundamental orientation; even a carry the "
          "conjugate — the dictionary's single chi/chibar bit realised as "
          "exterior parity (verification target met above).")

# ---------------------------------------------------------- canonical output
outpath = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "generation_step3_nodes.txt")
with open(outpath, "w") as f:
    f.write("# P1 Step 3 canonical node table, D <= 10, registered order\n")
    f.write("# node | D | stage | detail | solutions\n")
    for r in results:
        f.write("%s | %d | %s | %s | %s\n"
                % (fmt_node(r.node), r.D, r.stage, r.detail,
                   ";".join(fmt_multiset(X) for X in r.solutions)))
print("canonical node table written: %s" % outpath)

finish()
