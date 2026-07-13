"""the generation suite Step 0 — anchoring + dictionary tie-in (registered).

Recompute all charge functionals from classical closed forms with named
integer-divisibility asserts; independent cross-check of A3 by explicit
weight-system cube sums (Gelfand-Tsetlin patterns); THREE-ROUTE mod-3
agreement on every colour irrep with dim <= 12; verify W's printed vector
(1, 2, -3, -30, 0, 1) and its residue class (1 mod 3, 1 mod 2).
Any mismatch => abort (R6 program-level alarm).
Exact integer arithmetic only.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_generation import (dim3, A3, twoT3, twoT2, wittenbit, residue, anomaly_vector,
                    W_ANCHOR, W_VECTOR, colour_irreps, check, finish)

# ------------------------------------------------ divisibility asserts (range)
ok = True
for a in range(0, 31):
    for b in range(0, 31):
        try:
            n2 = (a + 1) * (b + 1) * (a + b + 2)
            assert n2 % 2 == 0
            d = n2 // 2
            n60 = d * (a - b) * (a + 2 * b + 3) * (2 * a + b + 3)
            assert n60 % 60 == 0
            n12 = d * (a * a + b * b + a * b + 3 * a + 3 * b)
            assert n12 % 12 == 0
        except AssertionError:
            ok = False
check("div-asserts /2 /60 /12 on dim3, A3, twoT3 for all a,b <= 30", ok)
ok = all((dd * (dd * dd - 1)) % 6 == 0 for dd in range(1, 101))
check("div-assert /6 on twoT2 for d2 <= 100", ok)

# ------------------------------------------------ classical normalisations
check("dim3(1,0)=3, dim3(0,1)=3, dim3(1,1)=8, dim3(3,0)=10",
      (dim3(1, 0), dim3(0, 1), dim3(1, 1), dim3(3, 0)) == (3, 3, 8, 10))
check("A3(1,0)=+1 (fund), A3(0,1)=-1, A3(2,0)=7, A3(3,0)=27, A3(1,1)=0",
      (A3(1, 0), A3(0, 1), A3(2, 0), A3(3, 0), A3(1, 1)) == (1, -1, 7, 27, 0))
check("twoT3(1,0)=1, twoT3(1,1)=6 (adjoint 2T=2N=6)",
      (twoT3(1, 0), twoT3(1, 1)) == (1, 6))
check("twoT2(2)=1, twoT2(3)=4",
      (twoT2(2), twoT2(3)) == (1, 4))
check("witten bit [d2=2 mod 4]: d2=2 ->1, 4->0, 6->1, 3->0",
      (wittenbit(2), wittenbit(4), wittenbit(6), wittenbit(3)) == (1, 0, 1, 0))

# ------------------------------------------------ GT weight systems for SU(3)
def gt_weights(a, b):
    """Weights (as GL(3) triples) of SU(3) irrep (a,b), lam=(a+b, b, 0)."""
    l1, l2, l3 = a + b, b, 0
    wts = []
    for m1 in range(l2, l1 + 1):
        for m2 in range(l3, l2 + 1):
            for k in range(m2, m1 + 1):
                wts.append((k, m1 + m2 - k, l1 + l2 + l3 - m1 - m2))
    return wts

def A3_weightsum(a, b):
    """Independent A3 via cube sum over the weight system with the traceless
    generator T = diag(1,1,-2): A3 = Tr_R T^3 / Tr_fund T^3, Tr_fund = -6."""
    tot = 0
    for (w1, w2, w3) in gt_weights(a, b):
        tot += (w1 + w2 - 2 * w3) ** 3
    assert tot % (-6) == 0 or tot == 0
    return tot // (-6) if tot != 0 else 0

ok = True
detail = []
for (a, b) in colour_irreps(15):
    if len(gt_weights(a, b)) != dim3(a, b):
        ok = False
        detail.append("dimcount(%d,%d)" % (a, b))
    if A3_weightsum(a, b) != A3(a, b):
        ok = False
        detail.append("A3(%d,%d)" % (a, b))
check("A3 closed form == GT weight-system cube sum, all colour irreps dim<=15",
      ok, ";".join(detail))
check("GT pattern count == dim3 on the same range (independent dim check)",
      all(len(gt_weights(a, b)) == dim3(a, b) for (a, b) in colour_irreps(15)))

# ------------------------------------------------ three-route mod-3 agreement
def comb(n, k):
    from math import comb as c
    return c(n, k)

ok = True
rows = []
for (a, b) in colour_irreps(12):
    d = dim3(a, b)
    r1 = A3(a, b) % 3                          # closed product formula
    r2 = (comb(d, 3) * (a - b)) % 3            # the dictionary unit dictionary
    routes = [r1, r2]
    r3 = None
    if d % 3 == 0:                             # constant-charge-union (Lucas)
        m = d // 3
        assert comb(3 * m, 3) % 3 == m % 3     # Lucas instance
        r3 = (m * (a - b)) % 3
        routes.append(r3)
    agree = len(set(routes)) == 1
    if not agree:
        ok = False
    rows.append(((a, b), d, r1, r2, r3, agree))
for row in rows:
    print("   three-route (a,b)=%s dim=%d: r1=%d r2=%d r3=%s -> %s" %
          (row[0], row[1], row[2], row[3], row[4],
           "agree" if row[5] else "MISMATCH"))
check("THREE-ROUTE mod-3 agreement on every colour irrep with dim <= 12", ok)

# triality-nonzero irreps have dim divisible by 3 (route-3 applicability)
check("3 | dim3 whenever triality != 0 (dim<=12 range)",
      all(dim3(a, b) % 3 == 0 for (a, b) in colour_irreps(12)
          if (a - b) % 3 != 0))

# ------------------------------------------------ W's printed anchor vector
vec = anomaly_vector(W_ANCHOR)
print("   W = (3,1)_2 + (1,2)_-3 ; charge vector = %s" % (vec,))
check("W's printed vector equals (1, 2, -3, -30, 0, 1)", vec == W_VECTOR)

# residue class of W: (su3cube mod 3, witten mod 2) = (1,1) != (0,0):
res_class = (vec[0] % 3, vec[5] % 2)
check("anchor fact: W's residue class (1 mod 3, 1 mod 2) is nonzero -> "
      "the frame's own matter is anomaly-inconsistent and demands completion",
      res_class == (1, 1))
check("grav(W) = 0 (Thm 5.2 det-line triviality re-expressed; identity, "
      "not numerology)", vec[4] == 0)

# congruence residues of the defining multiplets (Lem 5.3 printed congruence)
check("printed congruence on defining multiplets: (y,t,p)=(2,1,0) and "
      "(-3,0,1)", residue(1, 0, 1) == 2 % 6 and residue(0, 0, 2) == (-3) % 6)

finish()
