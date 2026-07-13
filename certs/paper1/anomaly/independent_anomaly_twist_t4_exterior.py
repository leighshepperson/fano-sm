"""
the twist suite twin -- T4: the exterior identity in RESTORED-SLOT form:
    W u X = Lambda^odd W   (NO det-W subtraction),
X = {(3bar,2)_1, (3,1)_-4, (1,1)_6, (1,1)_0}.

Independent route (different from the generation suite-style Lambda^a U (x) Lambda^b H
bookkeeping): work at the level of exact torus weights. W = U + H has 5
weight vectors under the maximal torus T = T_SU3 x T_SU2 x U(1)_y. Compute
the full weight multiset of Lambda^k W as k-subsets of the 5 weights, then
decompose Lambda^odd = Lambda^1 + Lambda^3 + Lambda^5 into G-irreps by exact
highest-weight peeling with Weyl-character weight multisets.
"""
import sys
from itertools import combinations
from collections import Counter
from lib_anomaly_twist_twin import W_LABS, X_W2A, dim3

PASS, FAIL = 0, 0
def check(name, cond):
    global PASS, FAIL
    tag = "[PASS]" if cond else "[FAIL]"
    print(f"{tag} {name}")
    if cond: PASS += 1
    else: FAIL += 1

# SU(3) weights of (a,b) as (m1, m2) in the (fund-weight) basis; we only need
# small irreps -- generate weight multisets by brute Weyl-orbit peeling.
def su3_weights(a, b):
    """exact weight multiset of the SU(3) irrep with Dynkin labels (a,b),
    via Freudenthal-free recursive construction: build from tensor powers is
    overkill; use the standard Gelfand-Tsetlin count through partitions."""
    # realize (a,b) as the semistandard tableaux of shape (a+b, b, 0) with
    # entries in {1,2,3}; weight = counts (n1, n2, n3) -> (n1-n2, n2-n3).
    lam = (a + b, b, 0)
    out = Counter()
    # enumerate SSYT of shape lam with entries 1..3 by row fillings
    rows1 = lam[0]; rows2 = lam[1]
    # row 1: weakly increasing entries 1..3: multiset counts (x1, x2, x3)
    for x1 in range(rows1 + 1):
        for x2 in range(rows1 - x1 + 1):
            x3 = rows1 - x1 - x2
            # row 2: entries 2..3 (strict increase down columns), weakly incr.
            for y2 in range(rows2 + 1):
                y3 = rows2 - y2
                # column strictness: row2 entry at column c > row1 entry at c.
                # row1: x1 ones then x2 twos then x3 threes; row2: y2 twos then y3 threes
                # need: for c < y2: row1[c] < 2 -> c < x1  => y2 <= x1
                # for y2 <= c < rows2: row1[c] < 3 -> c < x1 + x2 => rows2 <= x1 + x2
                if y2 <= x1 and rows2 <= x1 + x2:
                    n1, n2, n3 = x1, x2 + y2, x3 + y3
                    out[(n1 - n2, n2 - n3)] += 1
    assert sum(out.values()) == dim3(a, b), (a, b, out)
    return out

def su2_weights(d):
    return Counter({d - 1 - 2 * k: 1 for k in range(d)})

def irrep_weights(a, b, d2, y):
    out = Counter()
    for w3, m3 in su3_weights(a, b).items():
        for w2, m2 in su2_weights(d2).items():
            out[(w3[0], w3[1], w2, y)] += m3 * m2
    return out

def decompose(weights):
    """exact highest-weight peeling into G-irreps (a,b,d2,y)."""
    wts = Counter(weights)
    found = []
    guard = 0
    while +wts:
        guard += 1
        assert guard < 1000
        # pick the weight maximal in (su3 height, su2, y): dominant hw of some irrep
        # order: maximize (m1+m2, m1, w2) -- standard dominance-compatible choice
        cand = max(+wts, key=lambda w: (w[0] + w[1], w[0], w[2]))
        m1, m2, w2, y = cand
        assert m1 >= 0 and m2 >= 0 and w2 >= 0, ("non-dominant peel", cand, wts)
        rep = (m1, m2, w2 + 1, y)
        found.append(rep)
        rw = irrep_weights(*rep)
        for k, v in rw.items():
            wts[k] -= v
            assert wts[k] >= 0, ("negative multiplicity", k, rep)
        wts = +wts
    return sorted(found)

# --- W's five weights
Wwts = Counter()
for lab in W_LABS:
    Wwts += irrep_weights(*lab)
check("W has exactly 5 weight vectors", sum(Wwts.values()) == 5)
wlist = list(Wwts.elements())

def lam_k(k):
    out = Counter()
    for sub in combinations(range(5), k):
        s = [0, 0, 0, 0]
        for i in sub:
            for j in range(4):
                s[j] += wlist[i][j]
        out[tuple(s)] += 1
    return out

lam_odd = lam_k(1) + lam_k(3) + lam_k(5)
check("dim Lambda^odd W = 5 + 10 + 1 = 16", sum(lam_odd.values()) == 16)
reps = decompose(lam_odd)
print("   Lambda^odd W decomposes as:", reps)
target = sorted(W_LABS + X_W2A)
check("EXTERIOR IDENTITY (restored slot): Lambda^odd W == W u X as G-multisets, "
      "det W = (1,1)_0 INCLUDED, no subtraction", reps == target)
lam5 = decompose(lam_k(5))
check("the restored slot is literally det W: Lambda^5 W = {(1,1)_0}",
      lam5 == [(0, 0, 1, 0)])
lam3 = decompose(lam_k(3))
check("Lambda^3 W = P1's X = {(3bar,2)_1, (3,1)_-4, (1,1)_6}",
      lam3 == sorted([(0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 1, 6)]))
lam1 = decompose(lam_k(1))
check("Lambda^1 W = W", lam1 == sorted(W_LABS))
# cross-check: the generation suite form == restored form minus the det slot
check("P1 exterior identity is the restored identity with the (1,1)_0 slot removed",
      sorted(W_LABS + [(0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 1, 6)]) ==
      [r for r in reps if r != (0, 0, 1, 0)])

print()
print("T4 RESULT: %d passed, %d failed" % (PASS, FAIL))
if FAIL:
    sys.exit(1)
print("T4_ALL_PASSED")
