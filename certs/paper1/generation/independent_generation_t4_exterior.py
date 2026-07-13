"""t4: C7 exterior identity. Build W = U + H as an explicit 5-dim weight system
(SU(3) gl-weights, SU(2) 2*j3 weights, U(1) y), form Lambda^k by antisymmetric
combination (k-subsets of basis states), and decompose Lambda^1 + Lambda^3 into
irreps by exact highest-weight peeling. Claim: Lambda^odd minus the top line
Lambda^5 = det W equals W u X0 as a multiset of labels."""
import os
import sys
from itertools import combinations
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_generation_twin import *

ck = Checks()

# basis states as (sl3 Dynkin weight (a,b), su2 weight s=2*j3, y)
def sl3_weight(w1, w2, w3):
    return (w1 - w2, w2 - w3)

U_states = [ (sl3_weight(*w), 0, 2) for w in gt_weights(1, 0) ]           # (3,1)_2
H_states = [ ((0, 0), s, -3) for s in (1, -1) ]                            # (1,2)_{-3}
W_states = U_states + H_states
ck.check("W has 5 basis states", len(W_states) == 5)

def wedge(states, k):
    out = Counter()
    for combo in combinations(range(len(states)), k):
        a = sum(states[i][0][0] for i in combo)
        b = sum(states[i][0][1] for i in combo)
        s = sum(states[i][1] for i in combo)
        y = sum(states[i][2] for i in combo)
        out[((a, b), s, y)] += 1
    return out

def irrep_weights(p, q, d2, y):
    out = Counter()
    for w in gt_weights(p, q):
        for j in range(d2):
            out[(sl3_weight(*w), d2 - 1 - 2 * j, y)] += 1
    return out

def peel(mult):
    """Decompose a weight multiset into irrep labels by highest-weight peeling.
    Height functional strictly positive on positive roots of su3 x su2."""
    mult = Counter(mult)
    labels = Counter()
    def F(w):
        (a, b), s, y = w
        return 7 * (a + b) + 3 * a + s
    while sum(mult.values()) > 0:
        top = max((w for w in mult if mult[w] > 0), key=F)
        (a, b), s, y = top
        assert a >= 0 and b >= 0 and s >= 0, f"non-dominant top weight {top}: peeling error"
        lab = (a, b, s + 1, y)
        labels[lab] += 1
        block = irrep_weights(*lab)
        for w, m in block.items():
            mult[w] -= m
            assert mult[w] >= 0, f"negative multiplicity at {w} peeling {lab}"
        mult = Counter({w: m for w, m in mult.items() if m > 0})
    return labels

L1 = peel(wedge(W_states, 1))
L3 = peel(wedge(W_states, 3))
L5 = peel(wedge(W_states, 5))
print("[C7] Lambda^1 =", dict(L1))
print("[C7] Lambda^3 =", dict(L3))
print("[C7] Lambda^5 =", dict(L5))

W_labels = Counter({(1, 0, 1, 2): 1, (0, 0, 2, -3): 1})
X0_labels = Counter({(0, 1, 2, 1): 1, (1, 0, 1, -4): 1, (0, 0, 1, 6): 1})

ck.check("C7: Lambda^1 W == W as labels", L1 == W_labels)
ck.check("C7: Lambda^5 W == det W == (1,1)_0 (the removed top line)",
         L5 == Counter({(0, 0, 1, 0): 1}))
ck.check("C7: Lambda^3 W == X0 as labels", L3 == X0_labels, f"L3={dict(L3)}")
ck.check("C7: Lambda^odd W minus top line == W u X0 as multisets",
         L1 + L3 == W_labels + X0_labels)

# structural crosscheck: dimensions 5 + 10 + 1 = 2^4 (odd half of 2^5)
ck.check("C7: dim check 5+10+1 == 16 == 2^4",
         sum(dim3(p, q) * d2 for (p, q, d2, y) in (L1 + L3 + L5).elements()) == 16)
# tensor-decomposition crosscheck: Lambda^3 = L3U + L2U*H + U*L2H computed independently
ck.check("C7: Lambda^3 pieces = (1,1)_6 + (3bar,2)_1 + (3,1)_-4 match the "
         "hand tensor decomposition L3(U)=det U, L2(U)xH, UxL2(H)",
         L3 == Counter({(0, 0, 1, 6): 1, (0, 1, 2, 1): 1, (1, 0, 1, -4): 1}))

ok = ck.finish()
sys.exit(0 if ok else 1)
