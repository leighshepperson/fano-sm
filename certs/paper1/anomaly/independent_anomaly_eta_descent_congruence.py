"""
the eta suite final scoped check -- STEP 2: descent congruence (mechanical, fully
pinnable part; no g-elements needed).

y = 2t - 3*ptilde (mod 6), t = (p-q) mod 3, ptilde = (d2-1) mod 2.

(1) Sanity: verify every member of the winner content W u X satisfies its
    own descent congruence (uses only the GIVEN content + GIVEN formula).
(2) Derive the FORCED per-member residue class (mod 6) for the two
    singlet-free D=11 families listed in the twist suite/NOTES.md line ~215-216 --
    this is as far as "the condition" can be evaluated mechanically from
    the two allowed files, since NOTES.md gives shapes + ONE witness per
    family but no general y(n) closed form / period (checked in step 1:
    tokens 'y-family','period 12','period 24','closed form','parametriz'
    all ABSENT from the twist suite/NOTES.md). Building "the full residue grid mod
    the family period" (periods 12, 24) for claim (C) is therefore not
    reproducible from the firewall-permitted excerpt.
(3) Cross-check the forced residues against the ONE witness NOTES.md does
    give verbatim (quarantine item 1): family2 witness y=(3,-2,-2,2) on
    shape {(1,2),(3bar,1),(3bar,1),(3,1)}.
"""
from fractions import Fraction as F

def dynkin_of(shape):
    # map (dim3-label, d2) -> (p,q)
    d3, d2 = shape
    table = {1: (0,0), 3: (1,0), "3bar": (0,1)}
    return table[d3], d2

def descent_residue(p,q,d2):
    t = (p - q) % 3
    ptilde = (d2 - 1) % 2
    return (2*t - 3*ptilde) % 6

checks = []
def check(name, cond):
    checks.append((name, bool(cond)))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}")

# ---- (1) winner content sanity ----
winner = [ (1,0,1,2), (0,0,2,-3), (0,1,2,1), (1,0,1,-4), (0,0,1,6), (0,0,1,0) ]
for (p,q,d2,y) in winner:
    r = descent_residue(p,q,d2)
    check(f"winner member (p={p},q={q},d2={d2},y={y}) satisfies y={r} (mod 6)", y % 6 == r)

# ---- (2) forced residue classes for the two singlet-free families ----
family1_shapes = [(1,2), (1,3), (1,3), ("3bar",1)]
family2_shapes = [(1,2), ("3bar",1), ("3bar",1), (3,1)]

def forced_residues(shapes):
    out = []
    for s in shapes:
        (p,q), d2 = dynkin_of(s)
        out.append(descent_residue(p,q,d2))
    return out

fam1_res = forced_residues(family1_shapes)
fam2_res = forced_residues(family2_shapes)
print(f"family1 {family1_shapes} forced y residues mod 6: {fam1_res}")
print(f"family2 {family2_shapes} forced y residues mod 6: {fam2_res}")
check("family1 residues computed (mechanical, no g needed)", len(fam1_res) == 4)
check("family2 residues computed (mechanical, no g needed)", len(fam2_res) == 4)

# ---- (3) cross-check against NOTES.md quarantine-item-1 witness ----
witness_y = [3, -2, -2, 2]   # family2 witness, verbatim from the twist suite/NOTES.md quarantine item 1
witness_ok = all((y % 6) == r for y, r in zip(witness_y, fam2_res))
check("family2 NOTES.md witness y=(3,-2,-2,2) matches forced residues mod 6", witness_ok)

n_pass = sum(1 for _, ok in checks if ok)
print(f"\n{n_pass}/{len(checks)} checks passed")
if n_pass == len(checks):
    print("ALL_CHECKS_PASSED")
else:
    print("SOME_CHECKS_FAILED")

print("\nNOTE: this is the FULL extent of claim (C) computable from the two")
print("allowed files under the descent-congruence reading of 'the condition'.")
print("The family's free-parameter closed form and periods (12, 24) named in")
print("the task prompt are NOT present in w2a/NOTES.md (verified step 1); the")
print("K_g / nu_4 Z4-leg reading of 'the condition' is separately blocked")
print("(same missing ingredient as claims A/B).")
