#!/usr/bin/env python3
"""Blue-sky probe, weak side: which canonical Z/2 from F_9/F_3 equals 'our'
weak mu_2 = Z(SL_2(F_3)) = ker(2.A4 -> A4)?

All groups built from scratch as 2x2 matrices over F_3 (basis {1, i} of
F_9 = F_3[i], i^2 = -1).

Facts checked:
  1. mult-by-x matrices m_x embed F_9 into End(F_3^2); det(m_x) = Norm(x);
     F_9^* -> C8 Singer cycle in GL_2(F_3).
  2. Norm-one subgroup T = F_9^(1) = ker(Norm) = C4 = the non-split torus
     of SL_2(F_3); char poly of generator irreducible over F_3.
  3. R' = F_3[T] = {0} u F_9^* image? (span of T) -- check F_3[T] is the full
     field F_9 (9 matrices, closed under + and *).
  4. N_{SL_2(F_3)}(T) has order 8 (= Q8, the Sylow 2 = preimage of V4 < A4);
     conjugation of any w in N \\ T on T is x -> x^{-1} = x^3 = Frobenius(x);
     centralizer C_{SL_2}(T) = T. Hence canonical iso
        nu' : N_{SL_2(F_3)}(T)/T -> Gal(F_9/F_3).
     Same statement in GL_2(F_3) with the full Singer C8.
  5. Z(SL_2(F_3)) = {+-I} = m_{F_3^*} = T ^ Gal  (Galois-fixed points of T)
     = unique order-2 subgroup of T.
  6. Tate cohomology of Gal(F_9/F_3) acting on T:
       norm map  x -> x sigma(x) = x * x^3 = x^4 = 1   (trivial)
       Hhat^0(Gal,T) = T^Gal / Norm(T) = {+-1}  = Z/2
       Hhat^1(Gal,T) = ker(Norm)/(sigma-1)T = T / T^2 = Z/2
     So 'our' mu_2 = Z(SL_2(F_3)) = Hhat^0(Gal(F_9/F_3), F_9^(1)) canonically.
  7. 2.A4 sanity: SL_2(F_3) has order 24, unique involution -I, order profile
     {1:1,2:1,3:8,4:6,6:8}; T = C4 is one of the three C4's of Q8.
"""
from __future__ import annotations
import itertools

P = 3
ID = (1, 0, 0, 1)

def mul(m, n):
    a, b, c, d = m; e, f, g, h = n
    return ((a*e + b*g) % P, (a*f + b*h) % P, (c*e + d*g) % P, (c*f + d*h) % P)

def det(m):
    return (m[0]*m[3] - m[1]*m[2]) % P

def order(m):
    x, n = m, 1
    while x != ID:
        x = mul(x, m); n += 1
    return n

def inv(m):
    o = order(m); x = ID
    for _ in range(o - 1):
        x = mul(x, m)
    return x

GL = [m for m in itertools.product(range(P), repeat=4) if det(m) != 0]
SL = [m for m in GL if det(m) == 1]

checks = {}
checks["GL2F3_order_48"] = len(GL) == 48
checks["SL2F3_order_24"] = len(SL) == 24

# F_9 = F_3[i], elements x = a + b i;  m_x in basis {1, i}: 1 -> a + b i,
# i -> a i + b i^2 = -b + a i   =>  m_x = (a, -b, b, a) as (r1c1,r1c2,r2c1,r2c2)
def mx(a, b):
    return (a % P, (-b) % P, b % P, a % P)

F9 = [(a, b) for a in range(3) for b in range(3)]
F9s = [x for x in F9 if x != (0, 0)]

def f9mul(x, y):
    a, b = x; c, d = y
    return ((a*c - b*d) % P, (a*d + b*c) % P)

def norm(x):  # N(x) = x * x^3 = a^2 + b^2
    a, b = x
    return (a*a + b*b) % P

checks["mult_matrix_multiplicative"] = all(
    mul(mx(*x), mx(*y)) == mx(*f9mul(x, y)) for x in F9 for y in F9)
checks["det_mx_equals_norm"] = all(det(mx(*x)) == norm(x) for x in F9s)

singer = [mx(*x) for x in F9s]
checks["singer_C8"] = sorted({order(m) for m in singer}) and len(set(singer)) == 8 and \
    max(order(m) for m in singer) == 8

T = [mx(*x) for x in F9s if norm(x) == 1]
checks["norm_one_torus_order_4"] = len(T) == 4
checks["T_is_C4"] = sorted(order(m) for m in T) == [1, 2, 4, 4]
gen = [m for m in T if order(m) == 4][0]
# non-split: char poly x^2 - tr x + det = x^2 +1 irreducible over F_3
tr = (gen[0] + gen[3]) % P
checks["T_nonsplit_charpoly_x2_plus_1_irred"] = (tr == 0 and det(gen) == 1 and
    all((x*x + 1) % 3 != 0 for x in range(3)))
checks["T_in_SL"] = all(m in SL for m in T)

# F_3[T] spans all of F_9's image (9 matrices, closed under + and *)
def madd(m, n):
    return tuple((a + b) % P for a, b in zip(m, n))
span = {(0, 0, 0, 0)}
frontier = set(T)
while frontier:
    new = set()
    for x in span | frontier:
        for y in frontier:
            s = madd(x, y)
            if s not in span and s not in frontier:
                new.add(s)
    span |= frontier
    frontier = new
checks["F3_span_of_T_is_full_F9"] = span == {mx(*x) for x in F9}

# normalizers
def conj(g, m):
    return mul(mul(g, m), inv(g))
NSL = [g for g in SL if all(conj(g, m) in T for m in T)]
CSL = [g for g in SL if all(conj(g, m) == m for m in T)]
checks["N_SL_T_order_8"] = len(NSL) == 8
checks["C_SL_T_equals_T"] = set(CSL) == set(T)
checks["N_SL_T_is_Q8"] = sorted(order(g) for g in NSL) == [1, 2, 4, 4, 4, 4, 4, 4]
# conjugation by w outside T acts as Frobenius x -> x^3 (= inversion on T)
outs = [g for g in NSL if g not in T]
frob_on_T = all(conj(w, m) == inv(m) for w in outs for m in T)
checks["Weyl_elt_acts_as_frobenius_on_T"] = frob_on_T
# and x^3 = x^{-1} on norm-one elements:
checks["frobenius_is_inversion_on_norm_one"] = all(
    (lambda x3: mx(*x3) == inv(mx(*x)))(f9mul(f9mul(x, x), x))
    for x in F9s if norm(x) == 1)

# full Singer in GL_2(F_3)
NGL = [g for g in GL if all(conj(g, m) in set(singer) for m in singer)]
CGL = [g for g in GL if all(conj(g, m) == m for m in singer)]
checks["N_GL_singer_order_16"] = len(NGL) == 16
checks["C_GL_singer_equals_F9star"] = set(CGL) == set(singer)
outsGL = [g for g in NGL if g not in set(singer)]
checks["N_GL_mod_singer_is_Gal"] = all(
    (lambda x3: conj(w, mx(*x)) == mx(*x3))(f9mul(f9mul(x, x), x))
    for w in outsGL for x in F9s)

# centre
Z = [g for g in SL if all(mul(g, h) == mul(h, g) for h in SL)]
negI = (2, 0, 0, 2)
checks["centre_SL2F3_pm_I"] = sorted(Z) == sorted([ID, negI])
checks["centre_equals_mx_of_F3star"] = set(Z) == {mx(a, 0) for a in (1, 2)}
# Galois-fixed points of T: x with x^3 = x  <=> x in F_3 => {+-1}
TGal = [m for m in T if inv(m) == m]  # sigma acts as inversion on T
checks["T_Gal_fixed_equals_centre"] = set(TGal) == set(Z)
checks["centre_is_unique_C2_in_T"] = set(TGal) == {m for m in T if order(m) <= 2}

# Tate cohomology of Gal = <sigma>, sigma(x) = x^3 = x^{-1} on T (C4, mult.)
# Norm(x) = x * sigma(x) = 1 for all x in T
checks["norm_map_trivial_on_T"] = all(mul(m, inv(m)) == ID for m in T)
# Hhat^0 = T^Gal / im(Norm) = {+-1}/{1} = Z/2
checks["Hhat0_Gal_T_is_Z2_pm1"] = (set(TGal) == set(Z)) and len(TGal) == 2
# Hhat^1 = ker(Norm) / {sigma(x) x^{-1}} = T / {x^{-2}} = T/T^2 = Z/2
T2 = {mul(m, m) for m in T}
checks["Hhat1_Gal_T_is_Z2"] = len(T) // len(T2) == 2

# 2.A4 sanity
from collections import Counter
prof = dict(Counter(sorted(order(m) for m in SL)))
checks["SL2F3_order_profile_2A4"] = prof == {1: 1, 2: 1, 3: 8, 4: 6, 6: 8}
checks["unique_involution_negI"] = [m for m in SL if m != ID and mul(m, m) == ID] == [negI]
# Q8 = Sylow-2: NSL is a subgroup of order 8 containing all six order-4 elts? (Q8 has 6)
checks["NSL_contains_6_order4"] = sum(1 for g in NSL if order(g) == 4) == 6

ok = True
print("=== independent_weak_galois: mu_2 vs Gal(F_9/F_3) probe ===")
for k, v in checks.items():
    print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = ok and bool(v)
print(f"ALL_CHECKS_PASSED = {ok}")
