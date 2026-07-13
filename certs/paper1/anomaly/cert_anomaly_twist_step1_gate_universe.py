"""the twist suite Step 1 — gate, spine, and universe verification.

Registered clauses covered:
  GATE: execution admissible only after the generation suite reaches CONFIRMED (twin);
        pinned to paper spine 8fd2042; void if the generation suite twin fails.
  UNIVERSE: Irr(G) x {q} decorated multisets — 45,754 nodes at D <= 12
        verified against the generation suite engine (registered point prediction; the
        census convention this pins is per-member-slot q in {1,3}, i.e.
        sum over shape nodes of 2^(#slots)).
  DISCLOSURE bookkeeping: the registration says twist_feasibility.py is
        archived under the investigation's design-sanity/ — its presence or
        absence is RECORDED here exactly (a disclosure fact, not a check).
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib_anomaly_twist import (enumerate_nodes, gf_node_count, decorated_node_count,
                     shape_dim, check, record, finish)

CERTS_ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PIN = "8fd2042f61c3bc0a95b4db291e84a843b392f97d"

# ------------------------------------------------------------------- gate
ledger = open(os.path.join(CERTS_ROOT, "lib", "data", "status_board.md")).read()
p1_row = [ln for ln in ledger.splitlines()
          if ln.strip().startswith("| P1 |")]
check("gate: LEDGER status board has a P1 row", len(p1_row) == 1)
check("gate: P1 state is CONFIRMED (twin reproduced) — W2-a gate open",
      "CONFIRMED" in p1_row[0])
check("gate: P1 additionally PROVEN (cert_generation_suite.py recorded)",
      "PROVEN" in p1_row[0])
check("gate: P1 twin did not fail (registration void-clause not triggered)",
      "REPRODUCED 61/61" in p1_row[0])

# ------------------------------------------------------------------- spine
head = open(os.path.join(CERTS_ROOT, "lib", "data",
                         "spine_commit.txt")).read().strip()
check("spine: vendored spine-commit record equals pinned commit 8fd2042...", head == PIN,
      head)

# ---------------------------------------------------------------- the generation suite engine
p1dir = os.path.join(CERTS_ROOT, "paper1", "generation")
check("P1 engine present (lib_generation.py, node tables)",
      all(os.path.exists(os.path.join(p1dir, f)) for f in
          ("lib_generation.py", "generation_step3_nodes.txt", "generation_step4_nodes.txt")))

# fresh enumeration cross-checked against the generation suite engine's node censuses
nodes10 = enumerate_nodes(10)
nodes12 = enumerate_nodes(12)
check("fresh shape-node census D<=10 = 346 (P1 registered census)",
      len(nodes10) == 346, len(nodes10))
check("fresh shape-node census D<=12 = 832 (P1 registered census)",
      len(nodes12) == 832, len(nodes12))
check("generating-function cross-count agrees (D<=10, D<=12)",
      gf_node_count(10) == 346 and gf_node_count(12) == 832)

# cross-check against the generation suite engine itself (allowed prior artifact)
sys.path.insert(0, p1dir)
import lib_generation
check("fresh node set identical to P1 engine node set (D<=12)",
      nodes12 == tuple(lib_generation.enumerate_nodes(12))
      or list(nodes12) == list(lib_generation.enumerate_nodes(12)))

# ------------------------------------------------- decorated universe census
dec12 = decorated_node_count(12)
dec10 = decorated_node_count(10)
check("REGISTERED POINT PREDICTION: decorated universe census at D<=12 "
      "= 45,754 (sum of 2^slots over the 832 shape nodes)",
      dec12 == 45754, dec12)
record("decorated census D<=10 (descriptive)", dec10)
record("census convention pinned by the registered number: per-member-slot "
       "q in {1,3} assignments (2^n per shape node); the anchor W's two "
       "slots are NOT counted — consistent with the canonical anchor twist "
       "q_W = (1,1) of the L-T1 corollary")

# --------------------------------------------------------------- disclosure
tf = os.path.join(HERE, "design-sanity", "twist_feasibility.py")
record("DISCLOSURE DEVIATION" if not os.path.exists(tf) else "disclosure",
       "twist_feasibility.py %s under design-sanity/ — the registration "
       "describes it as archived; %s. Confirmation weight rests on the "
       "blind twin + fresh transcription regardless (per the registration's "
       "own anti-smuggle clause)." %
       (("is ABSENT", "recorded as a disclosure deviation, zero effect on "
         "this fresh primary") if not os.path.exists(tf)
        else ("is present", "probe archive found")))

finish()
