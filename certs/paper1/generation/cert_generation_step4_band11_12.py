"""the generation suite Step 4 — descriptive band D = 11-12 (non-load-bearing landscape map).

Same machinery as Step 3; UNDECIDED permitted and recorded.  Registered
cross-check: 832 nodes total at D <= 12 (generating-function count agrees).
Step-4 outcomes carry NO success or refutation weight (fixed in the
registration's non-refutation clause); recorded for the landscape map and
the twin diff.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_generation import (enumerate_nodes, gf_node_count, shape_dim, process_node,
                    completion_targets, W_ANCHOR, fmt_node, fmt_multiset,
                    check, finish)

TARGETS = completion_targets(W_ANCHOR)

nodes12 = enumerate_nodes(12)
gf12 = gf_node_count(12)
check("node census D<=12: direct enumeration = 832", len(nodes12) == 832,
      "got %d" % len(nodes12))
check("node census D<=12: generating-function count agrees", gf12 == 832
      and gf12 == len(nodes12))

band = [nd for nd in nodes12 if 11 <= sum(shape_dim(s) for s in nd) <= 12]
print("descriptive band 11 <= D <= 12: %d nodes" % len(band))

results = [process_node(nd, TARGETS, W_ANCHOR) for nd in band]

by_stage = {}
for r in results:
    by_stage.setdefault(r.stage, []).append(r)
print("kill/survival census on the 11-12 band:")
for stage in ["kill-a-su3cube", "kill-a-witten", "kill-a-congruence",
              "kill-b-linear", "kill-b'-pinned", "kill-c-cubic",
              "kill-d-chirality", "INFINITE-FAMILY", "UNDECIDED", "SOLVED"]:
    n = len(by_stage.get(stage, []))
    if n:
        print("  %-18s %d" % (stage, n))

print("\nsolutions in the 11-12 band (descriptive):")
nsol = 0
for r in by_stage.get("SOLVED", []):
    for X in r.solutions:
        nsol += 1
        print("  D=%d  X = %s  (node %s, rank %d)"
              % (r.D, fmt_multiset(X), fmt_node(r.node), r.rank))
if nsol == 0:
    print("  none")

print("\nUNDECIDED nodes in the 11-12 band (permitted, recorded):")
nund = 0
for r in by_stage.get("UNDECIDED", []) + by_stage.get("INFINITE-FAMILY", []):
    nund += 1
    print("  D=%d  %s  [%s: %s]" % (r.D, fmt_node(r.node), r.stage, r.detail))
if nund == 0:
    print("  none")

check("descriptive record entered (no success/refutation weight)", True,
      "%d solutions, %d UNDECIDED at D=11-12" % (nsol, nund))

outpath = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "generation_step4_nodes.txt")
with open(outpath, "w") as f:
    f.write("# P1 Step 4 canonical node table, 11 <= D <= 12\n")
    for r in results:
        f.write("%s | %d | %s | %s | %s\n"
                % (fmt_node(r.node), r.D, r.stage, r.detail,
                   ";".join(fmt_multiset(X) for X in r.solutions)))
print("canonical node table written: %s" % outpath)

finish()
