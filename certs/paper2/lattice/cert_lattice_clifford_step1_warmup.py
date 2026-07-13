#!/usr/bin/env python3
"""the Clifford unit STEP 1 — the 16-dim Clifford Z-order by normal-ordering multiplication,
with the registered rank-2 warmup C0(A2) = Z[zeta_3].

Checks:
  * warmup: Cl(A2) has dim 4; omega = e0 e1 satisfies omega^2 + omega + 1 = 0;
    C0(A2) = Z<1, omega> is closed under multiplication and commutative,
    i.e. C0(A2) = Z[zeta_3] (as a ring, isomorphism type);
  * rank 4 (STEP-0 Gram): dim 16; defining relations e_i e_j + e_j e_i = C_ij
    and x^2 = q(x).1 for seeded pseudorandom lattice vectors; associativity
    on seeded triples of random elements; the Z-span of the 16 normal-ordered
    monomials is closed under multiplication (a Z-order); reversal is an
    anti-automorphism fixing vectors; grade involution multiplicative.
"""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F

from lib_lattice_clifford import CliffordOrder, toeplitz_gram

checks = {}
SEED = 20260711
rng = random.Random(SEED)
print(f"  [info] seed = {SEED}")

# --------------------------- warmup: A2 -------------------------------------
A2 = [[2, -1], [-1, 2]]
cl2 = CliffordOrder(A2)
checks["warmup_dim_4"] = cl2.dim == 4
om = cl2.mul(cl2.vector([1, 0]), cl2.vector([0, 1]))          # e0 e1
val = cl2.add(cl2.add(cl2.mul(om, om), om), cl2.one())
checks["warmup_omega2_plus_omega_plus_1_zero"] = not val
# C0(A2) = Z<1, omega>: closure and commutativity
prods_ok = True
for a in (cl2.one(), om):
    for b in (cl2.one(), om):
        p = cl2.mul(a, b)
        # express in {1, omega}: p - c0*1 - c1*omega = 0 with integer c
        c1 = p.get((0, 1), F(0))
        c0 = p.get((), F(0))
        rem = cl2.sub(p, cl2.add(cl2.scal(c0), cl2.smul(c1, om)))
        if rem or c0.denominator != 1 or c1.denominator != 1:
            prods_ok = False
checks["warmup_C0_closed_integral"] = prods_ok
checks["warmup_C0_commutative"] = cl2.mul(om, cl2.one()) == cl2.mul(cl2.one(), om)
checks["warmup_C0_is_Zzeta3"] = prods_ok and (not val)

# --------------------------- rank 4 -----------------------------------------
K, C = toeplitz_gram()
cl = CliffordOrder(C)
checks["dim_16"] = cl.dim == 16

# defining relations on generators
rel_ok = True
for i in range(4):
    for j in range(4):
        ei = cl.vector([1 if k == i else 0 for k in range(4)])
        ej = cl.vector([1 if k == j else 0 for k in range(4)])
        anti = cl.add(cl.mul(ei, ej), cl.mul(ej, ei))
        if anti != cl.scal(C[i][j]) and not (C[i][j] == 0 and not anti):
            rel_ok = False
checks["defining_relations_eiej_plus_ejei_eq_Cij"] = rel_ok

# x^2 = q(x) for random lattice vectors
sq_ok = True
for _ in range(25):
    v = [rng.randint(-6, 6) for _ in range(4)]
    x = cl.vector(v)
    xx = cl.mul(x, x)
    if xx != cl.scal(cl.q(v)) and not (cl.q(v) == 0 and not xx):
        sq_ok = False
checks["x_squared_equals_q"] = sq_ok

def rand_elt():
    out = {}
    for m in cl.monos:
        if rng.random() < 0.4:
            c = rng.randint(-3, 3)
            if c != 0:
                out[m] = F(c)
    return out

# associativity on seeded random triples
ass_ok = True
for _ in range(15):
    a, b, c = rand_elt(), rand_elt(), rand_elt()
    if cl.mul(cl.mul(a, b), c) != cl.mul(a, cl.mul(b, c)):
        ass_ok = False
checks["associativity_random_triples"] = ass_ok

# Z-order closure: monomial products have integer coefficients
closure_ok = True
for S in cl.monos:
    for T in cl.monos:
        for m, cc in cl.mono_mul(S, T).items():
            if cc.denominator != 1:
                closure_ok = False
checks["monomial_span_is_Z_order"] = closure_ok

# reversal: anti-automorphism, identity on vectors, involutive
rev_ok = True
for _ in range(10):
    a, b = rand_elt(), rand_elt()
    if cl.rev(cl.mul(a, b)) != cl.mul(cl.rev(b), cl.rev(a)):
        rev_ok = False
    if cl.rev(cl.rev(a)) != a:
        rev_ok = False
v = cl.vector([1, -2, 3, 1])
checks["reversal_antiautomorphism_involutive"] = rev_ok
checks["reversal_fixes_vectors"] = cl.rev(v) == v

# grade involution multiplicative
gi_ok = True
for _ in range(10):
    a, b = rand_elt(), rand_elt()
    if cl.grade_inv(cl.mul(a, b)) != cl.mul(cl.grade_inv(a), cl.grade_inv(b)):
        gi_ok = False
checks["grade_involution_multiplicative"] = gi_ok

# even part: 8 monomials, closed under multiplication
checks["even_part_dim_8"] = len(cl.even_monos) == 8
even_ok = True
for S in cl.even_monos:
    for T in cl.even_monos:
        if any(len(m) % 2 for m in cl.mono_mul(S, T)):
            even_ok = False
checks["even_part_closed"] = even_ok

print("=== cert_lattice_clifford_step1_warmup: STEP 1 ===")
for k, v in checks.items():
    print(f"  [{'PASS' if v else 'FAIL'}] {k}")
ok = all(checks.values())
print(f"ALL_CHECKS_PASSED = {ok}")
raise SystemExit(0 if ok else 1)
