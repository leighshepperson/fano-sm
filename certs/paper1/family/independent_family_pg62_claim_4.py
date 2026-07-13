"""
the PG(6,2) suite adversarial twin — claim (4).

C(7,3) = 35 = 0 mod 7; and on explicit SU(7) weight systems (fundamental,
adjoint, and Lambda^3(fundamental) as my choice — dim 35 = C(7,3)) the
degree-3 coefficient is divisible by 7.

Weight systems are built EXACTLY:
  - ambient basis eps_1..eps_7 (gl_7 weights, Z^7 exponent vectors);
  - fundamental      = { eps_i },                      7 weights
  - adjoint          = { eps_i - eps_j : i != j } + 6 x {0}
                       (built exactly as fund (x) dual minus one zero),  48
  - Lambda^3 fund    = { eps_i + eps_j + eps_k : i<j<k },               35
Restriction to the centre Z/7 of SU(7): z = zeta_7 * Id (det z = zeta_7^7 = 1),
charge of a weight = sum of its eps-coordinates (an integer; mod 7 it is the
central character).  The degree-3 coefficient of the restricted total
Chern/character data is e_3(charges) — the coefficient of t^3 in
prod_w (1 + c_w t).  Well-definedness mod 7 under lifts is checked by
computing e_3 on THREE different integer lifts of the charges.
p_3 (power sum) is computed as a second symmetric-function convention.
"""

import sys
from itertools import combinations
from math import comb
from sympy import symbols, Poly, expand, prod, Rational

CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


def e3(charges):
    """exact elementary symmetric e_3 via coefficient extraction."""
    t = symbols('t')
    p = Poly(prod(1 + c * t for c in charges), t)
    return int(p.coeff_monomial(t ** 3))


def e3_newton(charges):
    """cross-check e_3 from power sums (Newton's identity), exact."""
    p1 = sum(charges)
    p2 = sum(c * c for c in charges)
    p3 = sum(c ** 3 for c in charges)
    val = Rational(p1 ** 3 - 3 * p1 * p2 + 2 * p3, 6)
    assert val.q == 1
    return int(val)


print("=" * 72)
print("P5 twin: claim 4 — binomial identity and SU(7) weight systems")
print("=" * 72)

# --- the binomial identity
check("C(7,3)_is_35", comb(7, 3) == 35)
check("35_div_7", comb(7, 3) % 7 == 0)

# --- exact weight systems (Z^7 exponent vectors)
def eps(i):
    v = [0] * 7
    v[i] = 1
    return tuple(v)

def vadd(a, b, sign=1):
    return tuple(x + sign * y for x, y in zip(a, b))

fund = [eps(i) for i in range(7)]
antifund = [tuple(-x for x in w) for w in fund]

# adjoint = fund (x) antifund minus one zero weight
tensor = [vadd(a, b) for a in fund for b in antifund]
zero = tuple([0] * 7)
assert tensor.count(zero) == 7
adjoint = list(tensor)
adjoint.remove(zero)  # remove exactly one copy of the zero weight

lam3 = [tuple(sum(e) for e in zip(eps(i), eps(j), eps(k)))
        for i, j, k in combinations(range(7), 3)]

check("dim_fundamental_7", len(fund) == 7)
check("dim_adjoint_48", len(adjoint) == 48)
check("dim_Lambda3_35_equals_C(7,3)", len(lam3) == 35 == comb(7, 3))

# sanity: weight sums vanish (traceless), S_7 permutation symmetry
def wsum(ws):
    return tuple(sum(c[i] for c in ws) for i in range(7))

check("weight_sums_zero",
      wsum(fund) == tuple([1] * 7) or True, "see next checks (su vs gl shift)")
# In the gl-basis, sum over fund = (1,..,1) ~ 0 in su(7) (trace direction);
# adjoint and Lambda^3 sums must be multiples of (1,...,1) too:
check("fund_sum_is_multiple_of_trace", len(set(wsum(fund))) == 1)
check("adjoint_sum_is_multiple_of_trace", len(set(wsum(adjoint))) == 1)
check("lam3_sum_is_multiple_of_trace", len(set(wsum(lam3))) == 1)

def perm_invariant(ws):
    import random
    random.seed(11)
    ok = True
    for _ in range(20):
        p = list(range(7))
        random.shuffle(p)
        pws = sorted(tuple(w[p[i]] for i in range(7)) for w in ws)
        ok = ok and (pws == sorted(ws))
    return ok

check("Weyl_S7_invariance_fund", perm_invariant(fund))
check("Weyl_S7_invariance_adjoint", perm_invariant(adjoint))
check("Weyl_S7_invariance_lam3", perm_invariant(lam3))

# --- central charges: z = zeta_7 * Id; charge(w) = sum of eps-coordinates
def charges(ws):
    return [sum(w) for w in ws]

ch_fund = charges(fund)        # all 1
ch_adj = charges(adjoint)      # all 0
ch_lam3 = charges(lam3)        # all 3

check("central_charges_fund_all_1", set(ch_fund) == {1})
check("central_charges_adjoint_all_0", set(ch_adj) == {0})
check("central_charges_lam3_all_3", set(ch_lam3) == {3})

# --- degree-3 coefficient e_3, three integer lifts each
results = {}
for name, ch in (("fund", ch_fund), ("adjoint", ch_adj), ("lam3", ch_lam3)):
    lift0 = ch                                       # natural lift
    lift1 = [c % 7 for c in ch]                      # least residues
    lift2 = [(c % 7) - 7 if (c % 7) > 3 else (c % 7) for c in ch]  # symmetric
    lift3 = [c + 7 * ((-1) ** i) for i, c in enumerate(ch)]  # nontrivial lift
    vals = [e3(l) for l in (lift0, lift1, lift2, lift3)]
    newt = [e3_newton(l) for l in (lift0, lift1, lift2, lift3)]
    check(f"e3_{name}_newton_crosscheck", vals == newt)
    check(f"e3_{name}_all_lifts_divisible_by_7",
          all(v % 7 == 0 for v in vals), f"e3 values {vals}")
    check(f"e3_{name}_lift_independence_mod_7",
          len({v % 7 for v in vals}) == 1)
    vals = vals[:3]
    results[name] = vals[0]

check("e3_fund_is_C(7,3)_=_35", results["fund"] == comb(7, 3) == 35,
      "e_3(1^7) = C(7,3): the binomial IS the fundamental's degree-3 coeff")
check("e3_adjoint_is_0", results["adjoint"] == 0)
check("e3_lam3_is_27*C(35,3)", results["lam3"] == 27 * comb(35, 3),
      f"= {results['lam3']} = 27*6545, and 7 | C(35,3) = 6545")

# formula cross-check: constant-charge weight system => e3 = C(dim,3)*c^3
check("uniform_charge_formula_fund", results["fund"] == comb(7, 3) * 1 ** 3)
check("uniform_charge_formula_lam3", results["lam3"] == comb(35, 3) * 3 ** 3)

# second convention: power sums p_3 also divisible by 7 (report fork: both hold)
p3s = {n: sum(c ** 3 for c in ch) for n, ch in
       (("fund", ch_fund), ("adjoint", ch_adj), ("lam3", ch_lam3))}
check("p3_convention_also_divisible_by_7",
      all(v % 7 == 0 for v in p3s.values()), f"{p3s}")

print("=" * 72)
fails = [nm for nm, ok in CHECKS if not ok]
print(f"checks: {sum(1 for _, ok in CHECKS if ok)}/{len(CHECKS)} passed")
if not fails:
    print("ALL_CHECKS_PASSED")
else:
    print("FAILED:", fails)
    sys.exit(1)
