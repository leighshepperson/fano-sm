"""
the eta suite final scoped check -- STEP 1: six-g-menu / g11 pin audit.

Mechanical file audit (no derivation): search the two firewall-allowed
files for any concrete definition of the six flat-holonomy elements g
(or the single fallback g11) needed to evaluate K_g(content) =
sum_m A(R,q_twist;g).

Allowed files:
  A = certs/lib/data/registered_targets_3.md  (section the eta suite only, extracted below)
  B = certs/paper1/anomaly/anomaly_twist_notes.md

Both are read fresh here (paths hard-coded, contents pasted as literal
strings extracted by grep in the shell -- see companion NOTES.md for the
exact grep commands run). This script just re-checks, mechanically, that
none of the required tokens appear.
"""
import os
import re

TARGETS_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "data", "registered_targets_3.md")
TWIST_NOTES_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "anomaly_twist_notes.md")

def extract_w3a_section(text):
    # Section runs from '## the eta suite' to the next '## the regulator suite'
    m = re.search(r"## W3-a(.*?)## W3-b", text, re.S)
    assert m, "W3-a section not found"
    return m.group(1)

with open(TARGETS_PATH) as f:
    wave3_full = f.read()
w3a = extract_w3a_section(wave3_full)

with open(TWIST_NOTES_PATH) as f:
    w2a_notes = f.read()

checks = []

def check(name, cond):
    checks.append((name, bool(cond)))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}")

# Tokens that WOULD have to appear for the six-g menu or g11 to be pinnable.
required_tokens = ["g11", "colour flux", "color flux", "weak flux", "diag(i^",
                    "holonomy pairing", "(0,0,0,2,2)", "(2,2,2,0,0)", "(1,1,2,2,2)"]

found_in_w3a = {tok: (tok in w3a) for tok in required_tokens}
found_in_notes = {tok: (tok in w2a_notes) for tok in required_tokens}

for tok, present in found_in_w3a.items():
    check(f"W3-a section does NOT contain generator token {tok!r}", not present)
for tok, present in found_in_notes.items():
    check(f"w2a/NOTES.md does NOT contain generator token {tok!r}", not present)

# The explicit the lambda3 unit admission that the Z4-leg per-irrep functional is the
# named MISSING ingredient -- this is the documentary basis for BLOCKED.
b1_phrase = "UNPINNED / NAMED MISSING INGREDIENT"
check("w2a/NOTES.md explicitly names the Z4-leg per-irrep functional as the missing ingredient",
      b1_phrase in w2a_notes)

crux_phrase = "THE CRUX"
check("registered_targets_3.md W3-a names Route A-odd (the six-g construction) as THE CRUX / BL-1, still open",
      crux_phrase in w3a and "BL-1" in w3a)

# y-family closed-form parametrization / period, needed for claim C's grid test
period_tokens = ["y-family", "period 12", "period 24", "closed form", "parametriz", "parametris"]
for tok in period_tokens:
    check(f"w2a/NOTES.md does NOT give a y-family closed form / period token {tok!r}",
          tok not in w2a_notes)

# The one directly-quotable fact bearing on claim C (candidate-functional reading)
candidate_fact = "members of both even pass the candidate functional"
check("w2a/NOTES.md explicitly records BOTH singlet-free families passing the candidate functional at some members",
      candidate_fact in w2a_notes)

n_pass = sum(1 for _, ok in checks if ok)
print(f"\n{n_pass}/{len(checks)} checks passed")
if n_pass == len(checks):
    print("ALL_CHECKS_PASSED")
else:
    print("SOME_CHECKS_FAILED")
