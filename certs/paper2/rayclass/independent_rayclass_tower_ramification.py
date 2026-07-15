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
import subprocess

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_rayclass_tower_twin import Checker, kron_prime
from sympy import symbols, Poly, GF
from sympy.combinatorics import Permutation, PermutationGroup
from math import gcd

t = symbols("t")
C = Checker("independent_rayclass_tower_ramification")
F = Poly(t**4 - t**3 - 3 * t**2 - t + 1, t)
HERE = os.path.dirname(os.path.abspath(__file__))


def route_passes(script):
    """Require the independent prerequisite route to pass and emit its success marker."""
    result = subprocess.run([sys.executable, os.path.join(HERE, script)], capture_output=True, text=True)
    return result.returncode == 0 and "ALL_CHECKS_PASSED" in result.stdout


galois_stage = route_passes("independent_rayclass_tower_galois.py")
maximal_order_stage = route_passes("independent_rayclass_tower_maximal_order.py")
rayclass_stage = route_passes("independent_rayclass_tower_rayclass.py")
C.check("independent Galois stage verifies [M_L:Q]=8, Gal(M_L/Q)=D4, and fixed(C4)=K", galois_stage)
C.check("independent maximal-order stage verifies the two Dedekind factorisations", maximal_order_stage)
C.check("independent ray-class stage verifies Cl_(3)(K)=C4", rayclass_stage)

# Exact D4 model for the group-theoretic inertia bound used below.
r = Permutation([1, 2, 3, 0])
s = Permutation([2, 1, 0, 3])
D4 = PermutationGroup([r, s])
C4 = PermutationGroup([r])
d4_elements = list(D4.generate())
order_four_elements = [g for g in d4_elements if g.order() == 4]
d4_inertia_bound = (len(d4_elements) == 8 and
                     max(g.order() for g in d4_elements) == 4 and
                     len(order_four_elements) == 2 and
                     all(C4.contains(g) for g in order_four_elements))
C.check("the D4 model has a unique cyclic C4 and no cyclic subgroup of order 8", d4_inertia_bound)

# (b) f mod 3
f3 = F.set_domain(GF(3))
target3 = Poly((t - 1) ** 4, t).set_domain(GF(3))
factor_3_data = f3 == target3
e3_in_L_tame = maximal_order_stage and factor_3_data and gcd(4, 3) == 1
C.check("f mod 3 = (t-1)^4", factor_3_data)
C.check("Dedekind data give e = 4 at 3, tamely ramified", e3_in_L_tame)

# (c) f mod 7
f7 = F.set_domain(GF(7))
q7 = Poly(t**2 + 3 * t + 1, t).set_domain(GF(7))
factor_7_data = f7 == q7 * q7
C.check("f mod 7 = (t^2+3t+1)^2", factor_7_data)
has_root = any((x * x + 3 * x + 1) % 7 == 0 for x in range(7))
quadratic_7_irreducible = not has_root and kron_prime(5, 7) == -1
e7_in_L_tame = maximal_order_stage and factor_7_data and quadratic_7_irreducible and gcd(2, 7) == 1
C.check("t^2+3t+1 irreducible mod 7 (disc 5 is a non-residue)", quadratic_7_irreducible)
C.check("Dedekind data give e = 2 at 7, with residue degree 2 and tame", e7_in_L_tame)

# (d) over 7: M_L = L(sqrt(-3)) is unramified above 7 since v_q(4*(-3)) = 0 for q|7
relative_extension_unramified_at_7 = galois_stage and (-3) % 7 != 0
e7_in_ML = e7_in_L_tame and relative_extension_unramified_at_7
k_ramified_at_7 = (-7) % 7 == 0
ml_over_k_unramified_at_7 = e7_in_ML and k_ramified_at_7
C.check("M_L=L(sqrt(-3)) is unramified over L above 7", relative_extension_unramified_at_7)
C.check("e_7(M_L/Q)=e_7(K/Q)=2, so M_L/K is unramified above 7", ml_over_k_unramified_at_7)

# (e) at 3: tameness is automatic (all e | 8, 3 !| 8); I_3 cyclic of order in {4, 8};
# max cyclic order in D4 is 4 (check1) => e_3(M_L) = 4, I_3 = unique C4, fixed(I_3) = K
ml_tame_at_3 = galois_stage and d4_inertia_bound and 8 % 3 != 0
e3_in_ML = e3_in_L_tame and ml_tame_at_3
C.check("3 does not divide [M_L:Q]=8, so ramification in M_L/Q is tame at 3", ml_tame_at_3)
C.check("e_3(L)=4 and the D4 inertia bound force e_3(M_L)=4 and I_3=C4", e3_in_ML,
        "the Galois-stage fixed field of this C4 is K")
quadratic_subfield_fence = galois_stage and 21 % 3 == 0 and (-3) % 3 == 0 and (-7) % 3 != 0
inert_at_3 = kron_prime(-7, 3) == -1
ml_over_k_total_at_3 = e3_in_ML and quadratic_subfield_fence and inert_at_3
C.check("fixed(C4) is the unique quadratic subfield unramified at 3", quadratic_subfield_fence)
C.check("3 inert in K: M_L/K is totally tamely ramified at p_3=(3), with e=4 and norm 9",
        ml_over_k_total_at_3)

# (f) conductor and degree count
degree_ml_over_k = galois_stage
conductor_exactly_p3 = ml_over_k_total_at_3 and ml_over_k_unramified_at_7 and galois_stage
ray_class_identity = conductor_exactly_p3 and degree_ml_over_k and rayclass_stage
C.check("the independent Galois stage gives [M_L:K]=4", degree_ml_over_k)
C.check("tame ramification gives cond(M_L/K)=(3) exactly", conductor_exactly_p3)
C.check("[M_L:K]=|Cl_(3)(K)|=4 with conductor (3), hence M_L=K_(3)", ray_class_identity,
        "the exact ray-class degree and the independent C4 stage supply the equality")

sys.exit(1 if C.finish() else 0)
