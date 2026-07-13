"""
the twist suite twin -- T5: the D=5 twisted-mirror threat W u Wbar dies exactly as
registered: by the EQUAL-ODD-CHARGE Z16 obstruction, under both candidate
eta-indicator conventions, on every q-assignment that survives the twisted
chirality predicate.

Structure: W u Wbar = {U, H, Ubar, Hbar}. The twisted predicate forbids a
conjugate pair with q + q' = 0 mod 4, i.e. requires EQUAL q on each pair
(q in {1,3}). Then each pair contributes +-2*dim to nu: (U,Ubar) -> +-6,
(H,Hbar) -> +-4, and nu in {+-2, +-10} -- never 0 mod 16. With the anchor
pinned to the canonical orbit the value is +-10 exactly.
"""
import sys
from itertools import product
from lib_anomaly_twist_twin import (W_LABS, UBAR_LAB, HBAR_LAB, member_dim, f_z16,
                          weak_chirality_ok, leg_vector)

PASS, FAIL = 0, 0
def check(name, cond):
    global PASS, FAIL
    tag = "[PASS]" if cond else "[FAIL]"
    print(f"{tag} {name}")
    if cond: PASS += 1
    else: FAIL += 1

MIRROR = W_LABS + [UBAR_LAB, HBAR_LAB]
check("W u Wbar passes ALL five integer layers (fully vector-like)",
      leg_vector(MIRROR) == (0, 0, 0, 0, 0))

for conv in (+1, -1):
    chiral_ok, z16_vals, killed = 0, set(), True
    for qs in product((1, 3), repeat=4):
        mem = list(zip(MIRROR, qs))
        if not weak_chirality_ok(mem):
            continue          # chirality already kills this assignment
        chiral_ok += 1
        nu = sum(f_z16(m, q, conv) for m, q in mem)
        z16_vals.add(nu)
        if nu % 16 == 0:
            killed = False
    check("conv %+d: chirality-surviving assignments are exactly the 4 equal-q-"
          "per-pair ones" % conv, chiral_ok == 4)
    print("   conv %+d: Z16 values on the survivors: %s" % (conv, sorted(z16_vals)))
    check("conv %+d: EQUAL-ODD-CHARGE Z16 OBSTRUCTION: nu in {+-2, +-10}, never 0"
          % conv, killed and z16_vals == {-10, -2, 2, 10})

# with the canonical anchor orbit (q_U = q_H = anchor), the surviving values:
for anchor in ((1, 1), (3, 3)):
    vals = set()
    for qU_, qH_ in product((1, 3), repeat=2):
        mem = list(zip(W_LABS, anchor)) + [(UBAR_LAB, qU_), (HBAR_LAB, qH_)]
        if weak_chirality_ok(mem):
            vals.add(sum(f_z16(m, q, +1) for m, q in mem))
    check("anchor %s: unique chirality-surviving assignment, nu = +-10 exactly"
          % (anchor,), vals in ({10}, {-10}, {10, -10}) and all(v % 16 for v in vals))

print()
print("T5 RESULT: %d passed, %d failed" % (PASS, FAIL))
if FAIL:
    sys.exit(1)
print("T5_ALL_PASSED")
