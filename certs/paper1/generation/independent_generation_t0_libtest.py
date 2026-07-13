"""t0: library self-tests -- closed forms vs independent GT-weight-system route,
plus direct verification that the claimed winner is at least admissible."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_generation_twin import *

ck = Checks()

reps = [(p, q) for p in range(0, 5) for q in range(0, 5) if (p, q) != (0, 0) or True]
ok_dim = all(dim3(p, q) == dim3_gt(p, q) for (p, q) in reps)
ok_T = all(T3(p, q) == T3_gt(p, q) for (p, q) in reps)
ok_A = all(A3(p, q) == A3_gt(p, q) for (p, q) in reps)
ck.check("dim3 closed == GT count (p,q<5)", ok_dim)
ck.check("T3 closed == GT weight sum (p,q<5)", ok_T)
ck.check("A3 closed == GT cubic trace (p,q<5)", ok_A)
ck.check("known values", (A3(1,0), A3(0,1), A3(2,0), A3(1,1), A3(3,0)) == (1,-1,7,0,27)
         and T3(1,0) == Fraction(1,2) and T3(1,1) == 3 and dim3(1,1) == 8)
ck.check("T2 closed == weight route d<=13", all(T2(d) == T2_gt(d) for d in range(1, 14)))
ck.check("witten charged iff d=2 mod 4 (d<=20)",
         all(witten_charged(d) == (d % 4 == 2) for d in range(1, 21)))

# anchor + claimed winner
W = list(W_ANCHOR)
X0 = [(0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 1, 6)]
full = W + X0
rep = anomaly_report(full)
print("anomaly_report(W u X0):", rep)
ck.check("W members satisfy mu6", all(mu6_ok(*m) for m in W))
ck.check("X0 members satisfy mu6", all(mu6_ok(*m) for m in X0))
ck.check("W u X0 all six layers vanish", all_anomalies_vanish(full))
ck.check("W u X0 totally chiral", totally_chiral(full))
ck.check("D(X0) == 10", D_measure(X0) == 10)
ck.check("D(W u X0) == 15 Weyl states", D_measure(full) == 15)
ck.check("6Y multiset == SM generation {2,-3,1,-4,6}",
         sorted(m[3] for m in full) == sorted([2, -3, 1, -4, 6]))

# W alone is NOT anomaly free (X must be nonempty)
rW = anomaly_report(W)
ck.check("W alone fails (su3^2-u1 = 1, su2^2-u1 = -3/2, u1^3 = -30, witten odd)",
         rW["su3^2-u1"] == 1 and rW["su2^2-u1"] == Fraction(-3, 2)
         and rW["u1^3"] == -30 and rW["witten_mod2"] == 1 and rW["grav^2-u1"] == 0
         and rW["su3^3"] == 1)

ok = ck.finish()
sys.exit(0 if ok else 1)
