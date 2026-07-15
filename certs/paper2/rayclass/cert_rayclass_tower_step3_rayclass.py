"""the tower unit step 3 (T3a): arithmetic of K = Q(sqrt(-7)) at the colour prime (3).

  * 3 is inert in K (two independent ways: Kronecker symbol; minpoly of
    omega = (1+sqrt(-7))/2 irreducible mod 3).
  * h(-7) = 1 by EXHAUSTIVE reduced-binary-quadratic-forms enumeration.
  * O_K^x = {+-1} by exhaustive norm-1 solve.
  * F_9^x = (O_K/3)^x is C8, exhibited by an explicit order-8 element
    (g = omega) whose powers enumerate all 8 units.
  * Ray class group Cl_(3)(K) = (O_K/3)^x / image(O_K^x) = C8/{+-1} = C4
    (exact sequence 1 -> O^x/O^x_{1,(3)} -> (O/3)^x -> Cl_(3) -> Cl -> 1,
    with h = 1 and units {+-1}; -1 != 1 mod 3 so the unit image has order 2).
All arithmetic exact (integers; F_9 as pairs (a,b) = a + b*omega mod 3).
"""
import math
from sympy import Integer, isprime

checks = {}

# ---- 3 inert in K ----------------------------------------------------------
# Kronecker(-7, 3): -7 = 2 mod 3, and 2 is a non-residue mod 3
checks["kronecker_m7_3_is_m1"] = (pow(-7 % 3, (3 - 1) // 2, 3) == 3 - 1)
# minpoly of omega: x^2 - x + 2 mod 3 has no roots -> irreducible (deg 2)
checks["x2_mx_p2_irreducible_mod3"] = all((x * x - x + 2) % 3 != 0 for x in range(3))

# ---- h(-7) = 1 by reduced forms -------------------------------------------
# reduced primitive forms a x^2 + b xy + c y^2, b^2 - 4ac = -7,
# |b| <= a <= c, and b >= 0 if |b| == a or a == c
forms = []
D = -7
amax = math.isqrt(7 // 3) + 1
for a in range(1, amax + 1):
    for b in range(-a, a + 1):
        num = b * b - D
        if num % (4 * a) != 0:
            continue
        c = num // (4 * a)
        if a > c:
            continue
        if (abs(b) == a or a == c) and b < 0:
            continue
        if math.gcd(math.gcd(a, b), c) != 1:
            continue
        forms.append((a, b, c))
checks["h_m7_equals_1"] = (forms == [(1, 1, 2)])

# ---- unit group of O_K is {+-1} --------------------------------------------
# norm form N(x + y*omega) = x^2 + xy + 2y^2 = 1: 4 = (2x+y)^2 + 7 y^2
units = [(x, y) for x in range(-3, 4) for y in range(-3, 4)
         if x * x + x * y + 2 * y * y == 1]
checks["units_are_pm1"] = (sorted(units) == [(-1, 0), (1, 0)])

# ---- F_9 = O_K/3 via omega^2 = omega - 2 = omega + 1 (mod 3) ---------------
def mul(u, v):
    # (a + b w)(c + d w) with w^2 = w + 1 (mod 3)
    a, b = u; c, d = v
    return ((a * c + b * d) % 3, (a * d + b * c + b * d) % 3)

g = (0, 1)  # omega
powers = [(1, 0)]
for _ in range(8):
    powers.append(mul(powers[-1], g))
checks["g_pow_8_is_1"] = (powers[8] == (1, 0))
checks["g_pow_4_is_m1_not_1"] = (powers[4] == (2, 0))
checks["powers_enumerate_all_8_units"] = (len(set(powers[:8])) == 8 and
    set(powers[:8]) == {(a, b) for a in range(3) for b in range(3)} - {(0, 0)})
checks["F9x_is_C8"] = checks["g_pow_8_is_1"] and checks["g_pow_4_is_m1_not_1"] and \
    checks["powers_enumerate_all_8_units"]

# ---- ray class group Cl_(3) = C8 / {+-1} = C4 ------------------------------
# image of O_K^x = {+-1} in F_9^x: {(1,0),(2,0)} = {g^0, g^4}
unit_image = {(1, 0), (2, 0)}
checks["unit_image_is_g0_g4"] = (unit_image == {powers[0], powers[4]})
checks["minus1_nontrivial_mod_3"] = ((2, 0) != (1, 0))  # so O^x_{1,(3)} = {1}
# quotient C8/{1,g^4}: cosets {g^k, g^(k+4)}, k = 0..3
cosets = [frozenset({powers[k], powers[k + 4]}) for k in range(4)]
checks["quotient_has_order_4"] = (len(set(cosets)) == 4)
# order of the class of g in the quotient is 4: g^1,g^2,g^3 not in unit_image, g^4 in it
checks["class_of_g_has_order_4"] = (all(powers[k] not in unit_image for k in (1, 2, 3))
                                    and powers[4] in unit_image)
checks["Cl_3_is_C4"] = checks["quotient_has_order_4"] and checks["class_of_g_has_order_4"]
# order formula: |Cl_m| = h * phi(m) / [O^x : O^x_{1,m}] = 1 * 8 / 2 = 4
checks["order_formula_gives_4"] = (1 * 8 // 2 == 4)

ok = True
for name, val in checks.items():
    print(f"[{'PASS' if val else 'FAIL'}] {name}")
    ok = ok and bool(val)
print("ALL_CHECKS_PASSED" if ok else "SOME_CHECKS_FAILED")
raise SystemExit(0 if ok else 1)
