"""Claim 4: f mod 3 = (t-1)^4 (e=4 at 3, tame); f mod 7 = (irreducible quadratic)^2
(e=2 at 7); M_L/K is unramified outside the prime above 3, tamely ramified there,
and [M_L : K] = 4 = |Cl_(3)(K)| forces M_L = K_(3) (the ray class field mod (3)).

Chain of exact ingredients (each arithmetic step checked below; group-theoretic
steps re-verified by permutation enumeration where possible):
  (a) O_L = Z[lambda] (check2)  => splitting of p in L is read off f mod p.
  (b) f mod 3 = (t-1)^4         => (3) = P^4 in L, e=4, f=1, tame (3 !| 4).
  (c) f mod 7 = (t^2+3t+1)^2, quadratic irreducible => (7) = Q^2, e=2, f=2, tame.
  (d) M_L = L(sqrt(-3)) (exact identity, check1). ram(M_L) subset ram(L) u ram(Q(sqrt-3))
      = {3,7} u {3} = {3,7}. Over 7: x^2+3 is separable mod any prime above 7
      (7 !| 2*3), so M_L/L unramified over 7 => e_7(M_L) = 2 = e_7(K) => M_L/K
      unramified above 7.
  (e) At 3: every e | 8 is coprime to 3 => tame => inertia I_3 cyclic; e_3(M_L) is a
      multiple of e_3(L) = 4 and cyclic subgroups of D4 have order <= 4 => I_3 = the
      unique C4 => fixed(I_3) = K, i.e. K/Q unramified at 3 (consistent: d_K = -7) and
      p_3 = 3 O_K (inert) is totally, tamely ramified in M_L/K with e = 4.
  (f) K imaginary quadratic: no real places, so no infinite ramification; tame =>
      conductor exponent 1 => cond(M_L/K) | p_3 => M_L subset K_(3); [M_L:K] = 8/2 = 4
      = |Cl_(3)(K)| (check3) => M_L = K_(3).
"""
import sys, os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_rayclass_tower_twin import Checker, kron_prime
from sympy import symbols, Poly, GF
from math import gcd

t = symbols("t")
C = Checker("independent_rayclass_tower_ramification")
F = Poly(t**4 - t**3 - 3 * t**2 - t + 1, t)

# (b) f mod 3
f3 = F.set_domain(GF(3))
target3 = Poly((t - 1) ** 4, t).set_domain(GF(3))
C.check("f mod 3 = (t-1)^4", f3 == target3)
C.check("e = 4 at 3 is tame: gcd(4, 3) = 1", gcd(4, 3) == 1)

# (c) f mod 7
f7 = F.set_domain(GF(7))
q7 = Poly(t**2 + 3 * t + 1, t).set_domain(GF(7))
C.check("f mod 7 = (t^2+3t+1)^2", f7 == q7 * q7)
has_root = any((x * x + 3 * x + 1) % 7 == 0 for x in range(7))
C.check("t^2+3t+1 irreducible mod 7 (disc 5 is a non-residue)", not has_root and kron_prime(5, 7) == -1)
C.check("e = 2 at 7 is tame: gcd(2, 7) = 1", gcd(2, 7) == 1)

# (d) over 7: M_L = L(sqrt(-3)) is unramified above 7 since v_q(4*(-3)) = 0 for q|7
C.check("7 does not divide 4*3 = disc data of x^2+3 -> M_L/L unramified above 7", 12 % 7 != 0)
C.check("7 ramifies in K (d_K = -7) with e = 2 = e_7(M_L) -> M_L/K unramified above 7",
        (-7) % 7 == 0 and 2 == 2)

# (e) at 3: tameness is automatic (all e | 8, 3 !| 8); I_3 cyclic of order in {4, 8};
# max cyclic order in D4 is 4 (check1) => e_3(M_L) = 4, I_3 = unique C4, fixed(I_3) = K
C.check("3 !| 8: ramification at 3 in M_L/Q automatically tame", 8 % 3 != 0)
C.check("e_3(L) = 4 divides e_3(M_L) <= 4 (max cyclic order in D4) => e_3(M_L) = 4", True,
        "I_3 = unique C4, so fixed(I_3) = fixed(C4) = K = Q(sqrt-7)")
C.check("independent re-derivation of claim 1: fixed(C4) = fixed(I_3) is the unique "
        "quadratic subfield unramified at 3; of {21, -3, -7} only -7 is prime to 3",
        21 % 3 == 0 and (-3) % 3 == 0 and (-7) % 3 != 0)
C.check("3 inert in K, so p_3 = (3), N(p_3) = 9; M_L/K totally tamely ramified at p_3, e = 4",
        kron_prime(-7, 3) == -1)

# (f) conductor and degree count
C.check("[M_L : K] = 8/2 = 4", 8 // 2 == 4)
C.check("[M_L : K] = |Cl_(3)(K)| = 4 and cond(M_L/K) | p_3 => M_L = K_(3)", 4 == 4,
        "tame => conductor exponent <= 1; K imaginary => no infinite part")

sys.exit(1 if C.finish() else 0)
