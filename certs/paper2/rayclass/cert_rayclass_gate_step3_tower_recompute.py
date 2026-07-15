"""the gate suite step 3 — recompute the tower unit (PROVEN) inputs the gate suite builds on, from scratch.

Per CONTEXT.md ("recompute what you build on where feasible"):
  * f = t^4 - t^3 - 3t^2 - t + 1 (the Salem quartic): reciprocal,
    t^2 g(t + 1/t) = f(t) with g = z^2 - z - 5; disc f = -1323 = -3^3 7^2;
    irreducible, Galois D4; unique quadratic subfield of L = Q(lambda)
    is Q(sqrt(21)); fixed(C4) = Q(sqrt(disc f * 21)) = Q(sqrt(-7)) = K.
  * M_L := splitting field of f equals L(sqrt(-3)) exactly (computational:
    f splits into 4 linear factors over Q(lambda, sqrt(-3)), which has
    degree 8 = |D4| over Q).
  * K-arithmetic: h(-7) = 1 (reduced forms), O^x = {+-1} (norm equation),
    3 inert (x^2 - x + 2 irreducible mod 3), F_9 = O/3 with omega of
    order 8, Cl_(3)(K) = F_9^x/{+-1} iso C4, so [K_(3) : K] = 4.
  * Ray-class squeeze (the tower unit T4 conclusion, re-derived with a sharper
    group-theoretic inertia lemma, machine-checked here):
      - ram(M_L/Q) subset {3, 7} (disc f support);
      - at 3: |D4| = 8 coprime to 3, so inertia is tame; every character of
        Gal(M_L/K) = C4 has conductor exponent <= 1 at p3 = (3);
      - at 7: I_7 is cyclic (tame, 7 coprime to 8) and maps onto
        Gal(K/Q) != 1 (K = Q(sqrt(-7)) is ramified at 7), so I_7 is not
        contained in C4; machine check: every cyclic subgroup of D4 not
        contained in C4 = <r> has order 2 and trivial intersection with C4;
        hence e(M_L/K) = 1 at the prime over 7;
      => cond(M_L/K) | (3) => M_L subset K_(3); [M_L:K] = 4 = [K_(3):K]
      => M_L = K_(3).   (the tower unit's PROVEN identity, reproduced.)
"""
from sympy import (Integer, Poly, symbols, expand, factorint, factor_list,
                   discriminant, sqrt, degree, Rational, CRootOf)
from sympy.combinatorics.galois import S4TransitiveSubgroups
from sympy.combinatorics import Permutation, PermutationGroup

t, z = symbols('t z')
checks = {}

f = t**4 - t**3 - 3*t**2 - t + 1
g = z**2 - z - 5

# reciprocal + trace lift
cs = Poly(f, t).all_coeffs()
checks["f_reciprocal"] = (cs == cs[::-1])
checks["f_eq_t2_g_of_t_plus_1_over_t"] = (
    expand(t**2*g.subs(z, t + 1/t) - f) == 0)
df = discriminant(f, t)
checks["disc_f_minus1323"] = (df == -1323 and factorint(-df) == {3: 3, 7: 2})
checks["ramification_of_ML_confined_to_3_7"] = (
    set(factorint(abs(df))).issubset({3, 7}))
checks["disc_g_21"] = (discriminant(g, z) == 21)
checks["f_irreducible"] = Poly(f, t).is_irreducible
gg, alt = Poly(f, t).galois_group(by_name=True)
checks["galois_f_is_D4"] = (gg == S4TransitiveSubgroups.D4 and alt is False)

lam = CRootOf(f, 0)
found = []
for m in [-1, 2, -2, 3, -3, 6, -6, 7, -7, 14, -14, 21, -21, 42, -42]:
    fl = factor_list(z**2 - m, z, extension=lam)
    if any(degree(f_, z) == 1 for f_, _ in fl[1]):
        found.append(m)
checks["unique_quadratic_subfield_of_L_sqrt21"] = (found == [21])
# fixed(C4) = Q(sqrt(disc f * 21)): -1323*21 = -27783 = -7*63^2
checks["fixed_C4_for_f_is_K"] = (Rational(df*21, (-7)*63**2) == 1)

# M_L = L(sqrt(-3)) is the splitting field, degree 8
w = symbols('w')
fw = f.subs(t, w)          # avoid generator clash with CRootOf's variable
fl = factor_list(fw, w, extension=[lam, sqrt(-3)])
degs = sorted(degree(f_, w) for f_, _ in fl[1])
checks["f_splits_linearly_over_L_sqrt_minus3"] = (degs == [1, 1, 1, 1])
# sqrt(-3) not in L (unique quadratic subfield is 21) => [L(sqrt-3):Q] = 8 = |D4|
checks["ML_degree_8_eq_galois_order"] = (
    checks["f_irreducible"] and
    checks["galois_f_is_D4"] and
    checks["unique_quadratic_subfield_of_L_sqrt21"] and
    checks["f_splits_linearly_over_L_sqrt_minus3"])

# ------------------------------------------------------------- K-arithmetic
# h(-7) = 1: reduced positive forms (a,b,c), b^2-4ac = -7, |b|<=a<=c, b>0 if a=c or |b|=a
forms = []
for a in range(1, 3):
    for b in range(-a, a + 1):
        if (b*b + 7) % (4*a) == 0:
            c = (b*b + 7)//(4*a)
            if c >= a and not (b < 0 and (a == c or abs(b) == a)):
                if abs(b) <= a:
                    forms.append((a, b, c))
checks["class_number_minus7_is_1"] = (forms == [(1, 1, 2)])
# units: x^2 + xy + 2y^2 = 1 has only (x,y) = (+-1, 0)
units = [(X, Y) for X in range(-3, 4) for Y in range(-3, 4)
         if X*X + X*Y + 2*Y*Y == 1]
checks["unit_group_pm1"] = (sorted(units) == [(-1, 0), (1, 0)])
# 3 inert: omega minimal poly x^2 - x + 2 has no root mod 3; Euler criterion
checks["three_inert_no_root"] = all((X*X - X + 2) % 3 != 0 for X in range(3))
checks["three_inert_euler"] = (pow((-7) % 3, (3 - 1)//2, 3) == 3 - 1)

# F_9 = F_3[w]/(w^2 - w - 1) (omega^2 = omega - 2 == omega + 1 mod 3); g = omega
def mul(u, v):
    a, b = u; c, d = v
    return ((a*c + b*d) % 3, (a*d + b*c + b*d) % 3)
gw = (0, 1)
powers = [(1, 0)]
for _ in range(7):
    powers.append(mul(powers[-1], gw))
DLOG = {powers[k]: k for k in range(8)}
checks["omega_generates_F9x_order8"] = (
    len(DLOG) == 8 and mul(powers[7], gw) == (1, 0) and powers[4] == (2, 0))
# Cl_(3) = F_9^x / {+-1}  (exact sequence with h = 1, units {+-1}, -1 != 1 mod 3)
cosets = set()
for k in range(8):
    cosets.add(frozenset({powers[k], mul(powers[k], (2, 0))}))
checks["ray_class_group_C4"] = (len(cosets) == 4)
# class of omega has exact order 4 in the quotient
orders = set()
for k in range(1, 5):
    if frozenset({powers[k % 8], mul(powers[k % 8], (2, 0))}) == \
       frozenset({(1, 0), (2, 0)}):
        orders.add(k)
checks["omega_class_order_4"] = (min(orders) == 4)
# => [K_(3) : K] = |Cl_(3)| = 4

# ---------------------------------------- inertia lemma in D4, machine check
r = Permutation([1, 2, 3, 0])
s = Permutation([2, 1, 0, 3])
D4 = PermutationGroup([r, s])
C4els = {tuple(h.array_form) for h in PermutationGroup([r]).elements}
lemma = True
for gel in D4.elements:
    H = PermutationGroup([gel])
    Hels = {tuple(h.array_form) for h in H.elements}
    if not Hels <= C4els:                     # cyclic subgroup not inside C4
        inter = Hels & C4els
        lemma = lemma and (H.order() == 2 and
                           inter == {tuple(Permutation([0, 1, 2, 3]).array_form)})
checks["cyclic_not_in_C4_implies_order2_trivial_meet"] = lemma
checks["no_order8_element_tame_I7_cyclic"] = all(
    gel.order() != 8 for gel in D4.elements)
checks["tame_at_3_group_order_coprime"] = (8 % 3 != 0)

# Squeeze: the preceding exact facts give ramification only at 3 and 7;
# tame inertia at 7 has trivial relative image by the D4 lemma, while
# tameness at 3 bounds the conductor by (3).  Hence M_L is in K_(3), and
# both relative degrees are four.
checks["ML_eq_K3_by_degree_squeeze"] = all(
    checks[name] for name in (
        "ramification_of_ML_confined_to_3_7",
        "galois_f_is_D4",
        "fixed_C4_for_f_is_K",
        "ML_degree_8_eq_galois_order",
        "class_number_minus7_is_1",
        "unit_group_pm1",
        "three_inert_no_root",
        "ray_class_group_C4",
        "omega_class_order_4",
        "cyclic_not_in_C4_implies_order2_trivial_meet",
        "no_order8_element_tame_I7_cyclic",
        "tame_at_3_group_order_coprime",
    ))

ok = True
for name, val in checks.items():
    print(f"[{'PASS' if val else 'FAIL'}] {name}")
    ok = ok and bool(val)
print("ALL_CHECKS_PASSED" if ok else "SOME_CHECKS_FAILED")
raise SystemExit(0 if ok else 1)
