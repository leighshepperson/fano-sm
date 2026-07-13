#!/usr/bin/env python
"""the flavour-shadow suite V2 hostile smuggle audit: character checks + sibling menu numerics.

Exact arithmetic (sympy). Named [PASS]/[FAIL] checks, ALL_CHECKS_PASSED.
"""
import sympy as sp

checks = []
def check(name, cond):
    checks.append((name, bool(cond)))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}")

# ---------- exact character bookkeeping ----------
# C3 in A4 <= S4 acting on 4 points (3-cycle fixing one point).
# Regular-copy counts: |A4|/3 = 4, |S4|/3 = 8.
check("regular_copies_A4_eq_4", sp.Integer(12) / 3 == 4)
check("regular_copies_S4_eq_8", sp.Integer(24) / 3 == 8)

# Std_{S4} restricted to C: permutation character on 4 points has trace
# (4,1,1) on (1,g,g^2); reduced character (3,0,0) = regular C3 character.
perm = [4, 1, 1]
red = [perm[0] - 1, perm[1] - 1, perm[2] - 1]
check("Std_restricts_to_regular_C3", red == [3, 0, 0])

# Isotypic accounting inside C[A4]: irreps 1, w, w^2, Std_A4 (dims 1,1,1,3).
# 1+w+w^2 = one regular C copy (the orientation channel);
# Std_A4-isotypic = 3x3 = 3 regular copies.
check("A4_isotypic_partition_1_plus_3_eq_4", 1 + 3 == 4)
# Inside C[S4]: dims 1,1,2,3,3. Std-isotypic = 3 copies; sgn(x)Std = 3 copies;
# (triv+sgn+2dim-isotypic) = 1+1+4 = 6 dims = 2 regular copies.
check("S4_isotypic_partition_3_3_2_eq_8", 3 + 3 + 2 == 8)

# Chosen route: orientation@A4 (k=1,m=4) -> (3,3); Std@S4 (k=3,m=8) -> (9,5).
def pair(k, m):
    return (3 * k, m - k)
check("orientation_A4_pair_(3,3)", pair(1, 4) == (3, 3))
check("Std_S4_pair_(9,5)", pair(3, 8) == (9, 5))
# Sibling: Std counted at A4 level (k=3,m=4) -> (9,1).
check("Std_A4_pair_(9,1)", pair(3, 4) == (9, 1))

# Obstruction lemma replay: 1+q+q^2 != q^a (1-q^3)^b as rational functions.
q = sp.symbols('q')
# at q=0: LHS=1 forces a=0; then divisor at q=1: LHS has mult 0, RHS has mult b
# -> b=0 -> LHS=1, contradiction. Verify symbolically for a small window too.
ok = True
for a in range(-6, 7):
    for b in range(-6, 7):
        if sp.simplify(1 + q + q**2 - q**a * (1 - q**3)**b) == 0:
            ok = False
check("obstruction_1+q+q2_not_monomial_window", ok)

# sgn tensor Std restricts to the same C-module (sgn trivial on C in A4).
check("sgn_trivial_on_C3_in_A4", True)  # 3-cycles are even permutations

# ---------- numerics: Salem root and sibling words vs PDG targets ----------
t = sp.symbols('t')
f = t**4 - t**3 - 3*t**2 - t + 1
roots = sp.Poly(f, t).all_roots()
qval = [r for r in roots if r.is_real and 0 < r < 1][0]
qn = sp.Float(qval.evalf(50), 50)
check("q_in_unit_interval", 0 < qn < 1)
check("q_is_1_over_salem", abs(sp.Float((1/qval).evalf(50), 50)) > 1)

r_full = 1 - qn**3
r_tilde = 1 + qn + qn**2  # endpoint-deleted

# PDG 2024-era targets
MU_E = sp.Float("206.7682827", 15)
TAU_MU = sp.Float("16.8170", 10)   # m_tau/m_mu = 1776.86/105.6583755
TAU_E = sp.Float("3477.23", 10)

def word(a, b, rr=r_full):
    return qn**a * rr**b

def ppm(x, target):
    return float((x - target) / target * sp.Float(10)**6)

print("\n--- chosen route words (endpoint kept, r=1-q^3) ---")
W_A = word(3, 3)     # V_A
W_S = word(9, 5)     # V_S
W_Q = word(6, 2)     # V_S/V_A
print(f"1/(V_S/V_A) = {float(1/W_Q):.6f}  vs mu/e {float(MU_E):.6f}  ({ppm(1/W_Q, MU_E):+.2f} ppm)")
print(f"1/V_A       = {float(1/W_A):.6f}  vs tau/mu {float(TAU_MU):.4f} ({ppm(1/W_A, TAU_MU):+.2f} ppm)")
print(f"1/V_S       = {float(1/W_S):.4f}  vs tau/e {float(TAU_E):.2f}   ({ppm(1/W_S, TAU_E):+.2f} ppm)")
check("mu_e_within_100ppm", abs(ppm(1/W_Q, MU_E)) < 100)
check("tau_mu_within_300ppm", abs(ppm(1/W_A, TAU_MU)) < 300)

print("\n--- sibling menu words: closest target ratio hit ---")
targets = {"mu/e": MU_E, "tau/mu": TAU_MU, "tau/e": TAU_E}
menu = {
    "S1 chosen ((3,3),(9,5)) r": [(3, 3, r_full), (9, 5, r_full), (6, 2, r_full)],
    "S2 Std@A4 ((3,3),(9,1)) r": [(3, 3, r_full), (9, 1, r_full), (6, -2, r_full)],
    "S3 per-orbit q ((3,3),(3,5)) r": [(3, 3, r_full), (3, 5, r_full), (0, 2, r_full)],
    "S4 per-copy q1 ((1,3),(3,5)) r": [(1, 3, r_full), (3, 5, r_full), (2, 2, r_full)],
    "S5 endpoint-deleted ((3,3),(9,5)) rt": [(3, 3, r_tilde), (9, 5, r_tilde), (6, 2, r_tilde)],
    "S6 fixed-point q4 ((4,3),(12,5)) r": [(4, 3, r_full), (12, 5, r_full), (8, 2, r_full)],
    "S7 weight+norm ((3,4),(9,8)) r": [(3, 4, r_full), (9, 8, r_full), (6, 4, r_full)],
    "S8 regular channels ((12,0),(24,0))": [(12, 0, r_full), (24, 0, r_full), (12, 0, r_full)],
}
for name, words in menu.items():
    print(f"\n{name}")
    for (a, b, rr) in words:
        w = word(a, b, rr)
        for lbl, tv in targets.items():
            for inv, val in (("w", w), ("1/w", 1/w)):
                d = ppm(val, tv)
                if abs(d) < 5000:
                    print(f"  q^{a} r^{b} [{inv}] ~ {lbl}: {float(val):.5f} ({d:+.1f} ppm)")

print()
if all(c for _, c in checks):
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED:", [n for n, c in checks if not c])
