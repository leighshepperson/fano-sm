#!/usr/bin/env python
"""the dictionary unit step 1 — E1(a) COMPUTED tier of the degree-6 cubic anomaly dictionary.

For ALL SU(3) irreps R = (p,q) with 1 <= p+q <= 20 (230 irreps):
  * exact Gelfand-Tsetlin weight multiset (GL(3) patterns for
    lambda = (p+q, q, 0));
  * A(R) = (1/6) sum_{weights} lambda(H)^3, H = diag(2,-1,-1),
    calibrated A(fund) = 1  [route 1, the p_3 route; mod-18 bookkeeping];
  * Whitney route: e_3 of the ACTUAL centre-charge multiset
    (charge of a weight (w1,w2,w3) under z = zeta_3*I is (w1+w2+w3) mod 3)
    [route 2 — no Newton shortcut, breaks the circularity];
  * verify per irrep:  A(R) == C(dim R, 3)*(p-q)  (mod 3)   [route 1]
                       e_3(charges) == C(dim R,3)*(p-q) (mod 3) [route 2]
                       e_3(charges) == A(R) (mod 3)  [routes agree]
  * integrality of A, tracelessness (e_1 of integer H-values = 0),
    charge constancy, triality lemma t != 0 => 3 | dim.

Exact integer arithmetic throughout (fractions only as exactness guard).
Refute clause (binding): ANY single irrep failing the dictionary kills D1.
"""
from fractions import Fraction
from math import comb

checks = []
def check(name, ok, detail=""):
    checks.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" — {detail}" if detail else ""))

def gt_weights(p, q):
    """Weight multiset of SU(3) irrep (p,q) via GL(3) GT patterns,
    lambda = (p+q, q, 0). Yields GL(3) weights (w1,w2,w3)."""
    l1, l2, l3 = p + q, q, 0
    tot = l1 + l2 + l3
    for a in range(l2, l1 + 1):
        for b in range(l3, l2 + 1):
            for c in range(b, a + 1):
                yield (c, a + b - c, tot - a - b)

def e3_from_counts(n0, n1, n2):
    """e_3 of the multiset with n0 zeros, n1 ones, n2 twos (exact integer)."""
    return (comb(n1, 3) + 2 * comb(n1, 2) * n2
            + 4 * n1 * comb(n2, 2) + 8 * comb(n2, 3))

irreps = [(p, q) for s in range(1, 21) for p in range(s + 1) for q in [s - p]]
check("E1A_COUNT_230", len(irreps) == 230, f"{len(irreps)} irreps with 1<=p+q<=20")

all_dim_ok = True
all_calib = True          # A(fund) = 1 (checked separately below too)
all_e1_zero = True
all_integral = True
all_mod18 = True
all_charge_const = True
all_triality_dim = True
all_dict_r1 = True
all_dict_r2 = True
all_routes_agree = True
all_closed_formula = True  # unregistered sanity cross-check, marked as such
fails = []

for (p, q) in irreps:
    dim_formula = (p + 1) * (q + 1) * (p + q + 2) // 2
    ws = list(gt_weights(p, q))
    n = len(ws)
    if n != dim_formula:
        all_dim_ok = False
        fails.append(((p, q), "dim"))
        continue
    hvals = [3 * w[0] - (w[0] + w[1] + w[2]) for w in ws]  # lambda(H), H=diag(2,-1,-1)
    e1 = sum(hvals)
    if e1 != 0:
        all_e1_zero = False
        fails.append(((p, q), "e1"))
    S3 = sum(h ** 3 for h in hvals)
    A = Fraction(S3, 6)
    if A.denominator != 1:
        all_integral = False
        fails.append(((p, q), "A not integer"))
        continue
    A = int(A)
    # mod-18 bookkeeping: S3 mod 18 in {0,6,12} and determines A mod 3
    r18 = S3 % 18
    if r18 % 6 != 0 or (r18 // 6) % 3 != A % 3:
        all_mod18 = False
        fails.append(((p, q), "mod18"))
    # actual centre-charge multiset under z = zeta_3*I: (w1+w2+w3) mod 3
    charges = [sum(w) % 3 for w in ws]
    t = (p - q) % 3
    if any(c != (p + 2 * q) % 3 for c in charges) or charges[0] != t:
        # (p+2q) mod 3 == (p-q) mod 3
        all_charge_const = False
        fails.append(((p, q), "charge non-constant"))
    if t != 0 and dim_formula % 3 != 0:
        all_triality_dim = False
        fails.append(((p, q), "triality-dim"))
    n0 = charges.count(0); n1 = charges.count(1); n2 = charges.count(2)
    e3 = e3_from_counts(n0, n1, n2)
    target = (comb(dim_formula, 3) * (p - q)) % 3
    if A % 3 != target:
        all_dict_r1 = False
        fails.append(((p, q), f"route1 A={A} target={target}"))
    if e3 % 3 != target:
        all_dict_r2 = False
        fails.append(((p, q), f"route2 e3={e3 % 3} target={target}"))
    if e3 % 3 != A % 3:
        all_routes_agree = False
        fails.append(((p, q), "routes disagree"))
    # sanity (unregistered): closed anomaly formula
    Ac = Fraction((p - q) * (p + 2 * q + 3) * (2 * p + q + 3)
                  * (p + 1) * (q + 1) * (p + q + 2), 120)
    if Ac != A:
        all_closed_formula = False
        fails.append(((p, q), "closed formula"))

# calibration check on the fundamental explicitly
ws_f = list(gt_weights(1, 0))
hf = [3 * w[0] - sum(w) for w in ws_f]
check("E1A_CALIBRATION_FUND", sorted(hf) == [-1, -1, 2] and sum(h**3 for h in hf) == 6,
      f"fund H-values {sorted(hf)}, A(fund) = {sum(h**3 for h in hf)//6}")

check("E1A_DIM_FORMULA_ALL", all_dim_ok, "GT pattern count = (p+1)(q+1)(p+q+2)/2, all 230")
check("E1A_TRACELESS_ALL", all_e1_zero, "e_1(H-values) = 0, all 230")
check("E1A_INTEGRALITY_ALL", all_integral, "A(R) in Z, all 230")
check("E1A_MOD18", all_mod18, "S3 mod 18 in {0,6,12} and determines A mod 3, all 230")
check("E1A_CHARGES_CONSTANT_ALL", all_charge_const,
      "actual centre-charge multiset constant = (p-q) mod 3, all 230")
check("E1A_TRIALITY_DIM_ALL", all_triality_dim, "t != 0 => 3 | dim, all 230")
check("E1A_DICT_ROUTE1_ALL", all_dict_r1,
      "A(R) == C(dim,3)(p-q) mod 3 via p_3 route, all 230")
check("E1A_DICT_ROUTE2_ALL", all_dict_r2,
      "e_3(actual charges) == C(dim,3)(p-q) mod 3 via Whitney route, all 230")
check("E1A_ROUTES_AGREE_ALL", all_routes_agree, "e_3(charges) == A mod 3, all 230")
check("E1A_CLOSED_FORMULA_SANITY", all_closed_formula,
      "(unregistered sanity) Freudenthal/GT A equals closed product formula, all 230")

if fails:
    print("FAILING IRREPS:", fails[:20])

# small display table for NOTES
print("\nSample rows (p,q | dim | A | A mod 3 | e3 mod 3 | C(dim,3)(p-q) mod 3):")
for (p, q) in [(1,0),(0,1),(1,1),(2,0),(3,0),(2,1),(4,2),(10,10),(20,0),(9,3)]:
    ws = list(gt_weights(p, q)); d = len(ws)
    S3 = sum((3*w[0]-sum(w))**3 for w in ws); A = S3//6
    ch = [sum(w)%3 for w in ws]
    e3 = e3_from_counts(ch.count(0), ch.count(1), ch.count(2))
    print(f"  ({p:2d},{q:2d}) | {d:4d} | {A:8d} | {A%3} | {e3%3} | {(comb(d,3)*(p-q))%3}")

print("\nALL_CHECKS_PASSED" if all(checks) else "\nSOME_CHECKS_FAILED")
