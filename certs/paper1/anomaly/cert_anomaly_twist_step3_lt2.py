"""the twist suite Step 3 — pre-lemma L-T2 (parity collapse), hand + cert.

Registered claim: every odd-q Weyl contributes an odd Z16 class, so the generation suite
winner (15 states) fails EVERY Spin-Z4-type twist, and minimal twisted
completions have odd D.

Structure of the cert (hand proof in anomaly_twist_notes.md):
 (i)  the Z16 leg's per-STATE contribution is eps(q) = +-1, odd, for both
      q in {1,3} and both indicator conventions;
 (ii) hence nu(content) = (total state count) mod 2 — parity is decoration-
      independent and y-independent;
 (iii) the generation suite winner W u X_P1 has 15 states (odd), so nu is odd, so
      nu != 0 mod 16 for ALL 2^5 member decorations under BOTH conventions
      (exhaustive), independent of every other condition in the list;
 (iv) corollary: any twisted completion X must have D(X) odd
      (5 + D(X) even), used by the headline pipeline as the parity pre-kill.
"""
import os
import sys
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib_anomaly_twist import (member_dim, eps, t1_member, W_ANCHOR, check, record,
                     finish)

# (i) per-state oddness
ok = all(eps(q, c) in (1, -1) for q in (1, 3) for c in ("A", "B"))
check("L-T2(i): per-state Z16 contribution eps(q) is +-1 (odd) for "
      "q in {1,3}, both conventions", ok)

# (ii) parity identity on random multisets: nu mod 2 = state count mod 2
import random
random.seed(0)
ok = True
for _ in range(300):
    n = random.randint(1, 8)
    ms = [(random.randint(0, 2), random.randint(0, 2),
           random.randint(1, 3), 0) for _ in range(n)]
    qs = [random.choice((1, 3)) for _ in range(n)]
    for conv in ("A", "B"):
        nu = sum(t1_member(r, q, conv) for r, q in zip(ms, qs))
        if nu % 2 != sum(member_dim(r) for r in ms) % 2:
            ok = False
check("L-T2(ii): nu = total state count mod 2 (decoration-independent; "
      "300 random multisets, both conventions)", ok)

# (iii) the generation suite winner fails every Spin-Z4-type twist
X_P1 = ((0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 1, 6))
total = tuple(W_ANCHOR) + X_P1
nstates = sum(member_dim(r) for r in total)
check("P1 winner: W u X = 15 Weyl states", nstates == 15)
fails = True
witness = None
for conv in ("A", "B"):
    for qs in product((1, 3), repeat=len(total)):
        nu = sum(t1_member(r, q, conv) for r, q in zip(total, qs)) % 16
        if nu == 0:
            fails = False
            witness = (conv, qs)
check("L-T2(iii): the P1 winner fails EVERY Spin-Z4-type twist — "
      "nu != 0 mod 16 for all 2^5 decorations, both conventions "
      "(exhaustive; the kill needs ONLY the Z16 leg, so it is valid for "
      "the full twisted list regardless of the B1 cap)", fails, witness)

# (iv) corollary: minimal twisted completions have odd D
# anchor W has 5 states (odd); nu(W u X) even requires state(X) odd; and
# state count = D (complex dimension = number of left Weyl states).
check("L-T2(iv): anchor W has 5 states (odd), so any X with nu = 0 mod 16 "
      "has D(X) odd — minimal twisted completions have odd D",
      sum(member_dim(r) for r in W_ANCHOR) == 5)
record("pipeline consequence", "every even-D(X) node dies by Z16 parity "
       "alone (y-, q- and mixed-leg-independent); in particular the whole "
       "D = 10 and D = 12 bands die wholesale, including the P1 winner "
       "at D = 10")

finish()
