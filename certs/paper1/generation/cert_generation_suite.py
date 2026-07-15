#!/usr/bin/env python
"""cert_generation_suite.py — PROVEN-track certificate for program item the generation suite:
the generation-forcing theorem.

THEOREM (the generation suite, registration certs/lib/data/registered_targets_1.md, primary 119/119,
adversarial twin 61/61). Let G = S(U(3)xU(2)) and let W = (3,1)_2 + (1,2)_{-3}
be the Fano-derived multiplet (paper spine 8fd2042: U from Chevalley-Weil,
H the unique det-trivial doublet of SL(2,3) in SL(2,7); one-multiplet
branch of Theorem B). Among finite multisets X over Irr(G) such that
W u X is totally chiral and anomaly-consistent (descent congruence
y = 2t - 3p~ mod 6; [SU(3)]^3, [SU(3)]^2 U(1), [SU(2)]^2 U(1), U(1)^3,
grav^2 U(1) over Z; Witten mod 2), the minimum of D(X) = total complex
dimension is 10, attained by EXACTLY ONE X in the fixed anchor:

    X = {(3bar,2)_1, (3,1)_{-4}, (1,1)_6},

whose hypercharges are pinned by the LINEAR conditions alone (rank drop
to 0) with the cubic automatic. W u X is precisely one Standard-Model
generation: 15 left Weyl states, 6Y = (2,-3,1,-4,6) = (d^c, L, Q, u^c,
e^c), no nu_R (definitional: nu_R = (1,1)_0 is anomaly-invisible to
every anomaly layer but self-conjugate, so the chirality predicate excludes it). Moreover
W u X = Lambda^odd(W) minus det W, literally as label multisets.

PROOF MATERIAL (hand components; full versions in
investigations/p1/NOTES.md and twins/p1/NOTES.md):
- Completeness: any X with D(X) <= B uses only shapes of total dimension
  <= B, a finite explicitly enumerated set (346 nodes at B = 10, census
  confirmed independently by DFS and generating function in BOTH the
  primary and the adversarial twin); per shape, the hypercharge space is decided
  exactly (mu6 congruence + SNF lattice + pinned-coordinate chirality +
  exact cubic roots) — no bounded search anywhere.
- Structural lemma (the operative exclusion, found independently by both
  parties): in every sub-10 shape the linear layers pin the lone 3bar to
  y = -2, exactly the anchor's vector-like partner, so total chirality —
  not the cubic — kills it.
- Controls: C-R (the program's internal mod-3/mod-2 arithmetic alone
  forces only the mirror Wbar at D = 5 — the honest cap); C-a (chirality
  off: unique completion Wbar, vector-like doubling); C-b (anchor off: an
  11-dim colour-blind exotic wins — the anchor is load-bearing and is the
  frame's own consistency demand, disclosed); C-c (simply-connected form:
  same winner — the mu6 congruence is consistency-compatible but not
  load-bearing).
- Margin (twin bonus): no further solutions at D = 11 or 12.
- Cardinality-primary view: min |X| = 3 proven outright (card 2 excluded
  by a divisor-bound finiteness argument); same unique winner.

This cert re-executes the COMPLETE primary suite and the COMPLETE blind
twin suite; failure detection is by bracketed [FAIL] markers, missing
ALL_CHECKS_PASSED banner, a False banner, or nonzero exit only.
"""
import subprocess, sys, time
from pathlib import Path

PRIZE = Path(__file__).resolve().parent
PY = sys.executable

SUITES = {
    "generation-primary": [PRIZE / "cert_generation_run_all.py"],
    "generation-twin": [PRIZE / s for s in (
        "independent_generation_t0_libtest.py", "independent_generation_t1_main.py", "independent_generation_t2_crosscheck.py", "independent_generation_t3_controls.py",
        "independent_generation_t4_exterior.py", "independent_generation_t5_cardinality.py", "independent_generation_t6_margin.py")],
}

failures = []
for suite, scripts in SUITES.items():
    for script in scripts:
        t0 = time.time()
        proc = subprocess.run([PY, script.name], cwd=script.parent,
                              capture_output=True, text=True, timeout=3600)
        out = proc.stdout + proc.stderr
        ok = proc.returncode == 0 and "ALL_CHECKS_PASSED" in out \
            and "[FAIL]" not in out \
            and "ALL_CHECKS_PASSED = False" not in out \
            and "ALL_CHECKS_PASSED=False" not in out
        tag = "PASS" if ok else "FAIL"
        print(f"  [{tag}] {suite}: {script.name} ({time.time()-t0:.0f}s)")
        if not ok:
            failures.append(f"{suite}/{script.name}")
            print(out[-2000:])

print()
if failures:
    print("FAILED:", failures)
    print("ALL_CHECKS_PASSED = False")
    sys.exit(1)
print("cert_generation_suite: primary + blind twin suites all passed")
print("ALL_CHECKS_PASSED = True")
