"""the generation suite Step 6 — convention audit: full rerun under the flipped conjugation
convention.

The registered convention lemma (Step 1(v)) says Xi INTERTWINES the
W-anchored and Wbar-anchored problems; solutions are counted as Xi-orbits of
anchored pairs (W, X) ~ (Wbar, Xi X), implemented by this flipped rerun.
The terminal solution sets must map EXACTLY onto each other under Xi; any
asymmetry is a finding (refute clause R5, process alarm; cross-ref the dictionary unit's E2
sign table).

Flipped problem: anchor Wbar = {(3bar,1)_-2, (1,2)_3}; targets = the
negatives of Wbar's anomaly vector = (+1, +2, -3, -30, 0, 1 mod 2).
We verify, node by node over the complete D <= 10 band:
  - the node set is Xi-stable and the terminal stage of node N in the
    flipped run equals the stage of Xi(N) in the original run;
  - the flipped solution set is exactly Xi(original solution set);
  - flipped C-R and flipped C-a terminal sets are the Xi-images.
Exact arithmetic only.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_generation import (dim3, A3, wittenbit, residue, anomaly_vector, conj,
                    xi_multiset, W_ANCHOR, WBAR_ANCHOR, completion_targets,
                    enumerate_nodes, shape_dim, process_node, fmt_node,
                    fmt_multiset, check, finish)
from math import comb

T_W = completion_targets(W_ANCHOR)
T_WB = completion_targets(WBAR_ANCHOR)
check("flipped targets = (+1,+2,-3,-30,0,1)", T_WB == (1, 2, -3, -30, 0, 1))

nodes = enumerate_nodes(10)

def xi_node(nd):
    return tuple(sorted((b, a, d) for (a, b, d) in nd))

check("the D<=10 node set is Xi-stable (as a set)",
      set(nodes) == {xi_node(nd) for nd in nodes})

orig = {nd: process_node(nd, T_W, W_ANCHOR) for nd in nodes}
flip = {nd: process_node(nd, T_WB, WBAR_ANCHOR) for nd in nodes}

# stage-by-stage Xi-correspondence
mismatch = []
for nd in nodes:
    r_f = flip[nd]
    r_o = orig[xi_node(nd)]
    if r_f.stage != r_o.stage:
        mismatch.append((nd, r_f.stage, r_o.stage))
check("terminal stage of every flipped node equals the stage of its "
      "Xi-image in the original run (full kill-list correspondence, "
      "%d nodes)" % len(nodes), not mismatch,
      "; ".join("%s: %s vs %s" % (fmt_node(a), b, c)
                for (a, b, c) in mismatch[:5]))

sols_o = sorted((r.D, X) for r in orig.values() if r.stage == "SOLVED"
                for X in r.solutions)
sols_f = sorted((r.D, X) for r in flip.values() if r.stage == "SOLVED"
                for X in r.solutions)
print("original solutions: %s" % [(D, fmt_multiset(X)) for (D, X) in sols_o])
print("flipped  solutions: %s" % [(D, fmt_multiset(X)) for (D, X) in sols_f])
check("flipped C-Z solution set = Xi(original solution set), literally",
      sols_f == sorted((D, xi_multiset(X)) for (D, X) in sols_o))
check("flipped winner is unique at D = 10 and equals "
      "Xi{(3bar,2)_1,(3,1)_-4,(1,1)_6} = {(3,2)_-1,(3bar,1)_4,(1,1)_-6}",
      len(sols_f) == 1 and sols_f[0][0] == 10 and
      sols_f[0][1] == tuple(sorted([(1, 0, 2, -1), (0, 1, 1, 4),
                                    (0, 0, 1, -6)])))
check("zero UNDECIDED in the flipped run at D <= 10",
      not any(r.stage in ("UNDECIDED", "INFINITE-FAMILY")
              for r in flip.values()))

# ---- flipped C-R (shape layer): target = -(residue class of sigma(Wbar))
def residue_class(node):
    m3 = sum(d * comb(dim3(a, b), 3) * (a - b) for (a, b, d) in node) % 3
    m2 = sum(dim3(a, b) * wittenbit(d) for (a, b, d) in node) % 2
    return (m3, m2)

wbar_shapes = tuple(sorted((a, b, d) for (a, b, d, y) in WBAR_ANCHOR))
tgt_flip = ((-residue_class(wbar_shapes)[0]) % 3,
            (-residue_class(wbar_shapes)[1]) % 2)
check("flipped C-R target = (1 mod 3, 1 mod 2)", tgt_flip == (1, 1))
passing = [nd for nd in nodes if residue_class(nd) == tgt_flip]
Dmin = min(sum(shape_dim(s) for s in nd) for nd in passing)
minimizers = [nd for nd in passing if sum(shape_dim(s) for s in nd) == Dmin]
check("flipped C-R: min 5, unique, = sigma(W) = {(3,1),(1,2)} "
      "(the Xi-image of the original mirror)",
      Dmin == 5 and len(minimizers) == 1 and
      tuple(sorted(minimizers[0])) == ((0, 0, 2), (1, 0, 1)))

# ---- flipped C-a (chirality off, D <= 6)
nodes6 = enumerate_nodes(6)
res_a = [process_node(nd, T_WB, WBAR_ANCHOR, use_chirality=False)
         for nd in nodes6]
sols_a = sorted((r.D, X) for r in res_a if r.stage == "SOLVED"
                for X in r.solutions)
min_a = sols_a[0][0] if sols_a else None
mins_a = [(D, X) for (D, X) in sols_a if D == min_a]
check("flipped C-a: unique minimal L-Z completion of Wbar at D = 5 is W "
      "itself = Xi(original C-a answer)",
      min_a == 5 and len(mins_a) == 1 and
      mins_a[0][1] == tuple(sorted(W_ANCHOR)))

print("   audit conclusion: the two anchored problems are exchanged exactly "
      "by Xi at every terminal set (C-Z stages, solutions, C-R, C-a); "
      "within the fixed anchor the raw solution is unique, and solutions "
      "counted as Xi-orbits of anchored pairs give exactly ONE orbit "
      "(registered counting convention).  No B2-E2-type sign asymmetry.")

finish()
