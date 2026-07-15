#!/usr/bin/env python3
"""the Clifford unit STEP 4 — sign-stable exact trace identities for the Nrd=1 spin lift.

Registered test:
  * normalise Nrd(gamma) = 1; exact trd(gamma), trd(gamma^2) as elements of
    the centre K = Q(sqrt-3);
  * sign-invariant criteria only:
      - minpoly(trd(gamma)^2) = Phi_3 = u^2 + u + 1
        (hence trd(gamma) in mu_6 minus {+-1}; ambiguity chi/chi-bar only);
      - trd(gamma)^3 = +-1 : the weak-mu_2 convention bit; the map
        +-gamma -> trd(+-gamma)^3 is an isomorphism mu_2 -> mu_2 < mu_6;
      - trd(gamma^2) = trd(gamma)^2 - 2 with N_{K/Q} = 7 (generator of the
        lift-determined principal prime ideal over 7; its zeta_3 coordinate
        is defined up to chi/chi-bar conjugation);
  * deformed-Weyl s_v s_w lift: which of the two primes over 7 it generates
    (recorded; conjugate-prime clause STRUCK: trd(gamma^{-2}) = trd(gamma^2),
    SAME prime -- the CORRECTED, non-blocking record);
  * consistency cert: det_Q(s_v) = det_Q(s_w) = +1 (they are F0-linear
    theta-reflections, NOT Q-reflections; fixed spaces are 2-dim, not 3-dim).

Forbidden as registered identities (not asserted anywhere below):
'trd(gamma) = zeta_6 generator' and 'trd^3 = -1' (lift-dependent).
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F

from lib_lattice_clifford import (CliffordOrder, SalemField, toeplitz_gram,
                            companion_M, spin_lift, centre_of_C0,
                            det, eye, mat_mul, mat_eq, mat_vec, transpose,
                            is_integer_mat, solve_lin, nullspace)

checks = {}

K, C = toeplitz_gram()
M = companion_M()
cl = CliffordOrder(C)

# ---- centre bookkeeping from STEP 2 (recomputed) ----------------------------
cres = centre_of_C0(cl)
assert cres["maximal_Zzeta3"]
E = cl.even_monos
mm, kk, omega = cres["omega_zeta6_witness"]     # omega^2 - omega + 1 = 0
delta = cl.sub(cl.smul(2, omega), cl.one())     # delta = 2 omega - 1
checks["delta_squared_is_minus3"] = cl.mul(delta, delta) == cl.scal(-3)
zeta3 = cl.sub(omega, cl.one())                 # zeta3 = omega - 1, Phi_3(zeta3)=0
val = cl.add(cl.add(cl.mul(zeta3, zeta3), zeta3), cl.one())
checks["zeta3_satisfies_Phi3"] = not val

def in_centre_coords(x):
    """Solve x = a*1 + b*delta; returns (a, b) or None."""
    one_v = cl.coords(cl.one(), E)
    del_v = cl.coords(delta, E)
    A = [[one_v[i], del_v[i]] for i in range(len(E))]
    return solve_lin(A, cl.coords(x, E))

def Knorm(ab):
    a, b = ab
    return a * a + 3 * b * b

def Ktrace(ab):
    return 2 * ab[0]

# ---- Nrd = 1 normalisation ---------------------------------------------------
res = spin_lift(cl, M)
assert res["kernel_dim"] == 1 and res["spinor_class"] == 1
gamma = res["gamma"]
nu = res["N_value"]
# nu is a square of a rational (theta = +1); normalise
import math
num, den = nu.numerator, nu.denominator
sq_num, sq_den = math.isqrt(num), math.isqrt(den)
checks["N_gamma_is_rational_square"] = (sq_num * sq_num == num
                                        and sq_den * sq_den == den)
c = F(sq_num, sq_den)
gamma1 = cl.smul(F(1) / c, gamma)
checks["Nrd_gamma1_equals_1"] = cl.mul(gamma1, cl.rev(gamma1)) == cl.one()
print(f"  [info] N(gamma_primitive) = {nu}; gamma1 = gamma/{c} has Nrd = 1")

# ---- trd(gamma1) -------------------------------------------------------------
t_el = cl.add(gamma1, cl.rev(gamma1))
tc = in_centre_coords(t_el)
checks["trd_gamma_lies_in_centre"] = tc is not None
a, b = tc
print(f"  [info] trd(gamma1) = {a} + ({b}) delta   (delta^2 = -3)")
checks["trd_not_pm1"] = b != 0

# minpoly of trd^2 (as element of K): t2 = (a^2-3b^2) + (2ab) delta
t2 = (a * a - 3 * b * b, 2 * a * b)
checks["trd_sq_not_rational"] = t2[1] != 0
# minpoly u^2 - Tr(t2) u + N(t2) must be Phi_3 = u^2 + u + 1
checks["MINPOLY_trd_sq_IS_PHI3"] = (Ktrace(t2) == -1 and Knorm(t2) == 1)
print(f"  [info] trd^2 = {t2[0]} + ({t2[1]}) delta ; "
      f"minpoly u^2 - ({Ktrace(t2)})u + ({Knorm(t2)})")

# in-algebra consistency: t_el^2 has the same coordinates
t_el_sq = cl.mul(t_el, t_el)
tc2 = in_centre_coords(t_el_sq)
checks["in_algebra_trd_sq_consistent"] = tc2 is not None and tuple(tc2) == t2

# trd in mu_6 \ {+-1}: t^6 = (t^2)^3 = 1 automatic from Phi_3; certify
def Kmul(x, y):
    return (x[0] * y[0] - 3 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])
t6 = Kmul(t2, Kmul(t2, t2))
checks["trd_sixth_power_is_1"] = t6 == (F(1), F(0))
checks["trd_sq_not_1"] = t2 != (F(1), F(0))

# trd^3 = +-1 (the weak-mu_2 bit); the pair {+gamma1, -gamma1} maps onto {+1,-1}
t3 = Kmul((a, b), t2)
checks["trd_cubed_is_pm1"] = t3 in ((F(1), F(0)), (F(-1), F(0)))
t3_minus = Kmul((-a, -b), t2)                 # trd(-gamma1)^3 = -trd^3
checks["mu2_to_mu2_iso"] = {t3, t3_minus} == {(F(1), F(0)), (F(-1), F(0))}
print(f"  [info] trd(gamma1)^3 = {t3[0]} ; trd(-gamma1)^3 = {t3_minus[0]} "
      f"(spin kernel mu_2 -> mu_2 < mu_6, bijective)")

# ---- trd(gamma^2) -------------------------------------------------------------
g2 = cl.mul(gamma1, gamma1)
trd_g2 = cl.add(g2, cl.rev(g2))
tg2 = in_centre_coords(trd_g2)
checks["trd_gamma_sq_in_centre"] = tg2 is not None
tg2 = tuple(tg2)
expect = (t2[0] - 2, t2[1])
checks["TRD_GAMMA_SQ_EQ_TRD_SQ_MINUS_2"] = tg2 == expect
checks["NORM_trd_gamma_sq_IS_7"] = Knorm(tg2) == 7
# zeta_3 - 2 as centre coordinates: zeta3 = (-1 + delta)/2 => (-5/2, 1/2)
z3 = (F(-1, 2), F(1, 2))
z3bar = (F(-1, 2), F(-1, 2))
z3m2 = (z3[0] - 2, z3[1])
z3barm2 = (z3bar[0] - 2, z3bar[1])
checks["trd_gamma_sq_is_zeta3_minus_2_up_to_conj"] = tg2 in (z3m2, z3barm2)
which = "zeta_3 - 2" if tg2 == z3m2 else "zeta_3bar - 2"
print(f"  [info] trd(gamma1^2) = {tg2[0]} + ({tg2[1]}) delta = {which} "
      f"under the convention delta = 2 omega - 1;  N = {Knorm(tg2)} = 7")
checks["7_splits_prime_of_norm_7_is_prime"] = Knorm(tg2) == 7  # norm-7 => prime ideal

# ---- deformed-Weyl s_v s_w and its lift --------------------------------------
# ideal-lattice model: v = 1, w = lambda; theta-reflections:
#   s_v = -Sigma (Sigma = matrix of the Galois involution sigma),
#   s_w(x) = -sigma(x) lambda^2  =>  s_w = -P_{lambda^2} Sigma.
lam = K.lam
Sig = [[None]*4 for _ in range(4)]
basis = [K.one, lam, K.mul(lam, lam), K.mul(K.mul(lam, lam), lam)]
for j, e in enumerate(basis):
    im = K.sigma(e)
    for i in range(4):
        Sig[i][j] = im[i]
s_v = [[-Sig[i][j] for j in range(4)] for i in range(4)]
Plam2 = K.mult_matrix(K.mul(lam, lam))
s_w = mat_mul([[-x for x in row] for row in Plam2], Sig)

for name, s in (("s_v", s_v), ("s_w", s_w)):
    checks[f"{name}_integer"] = is_integer_mat(s)
    checks[f"{name}_involution"] = mat_eq(mat_mul(s, s), eye(4))
    checks[f"{name}_in_O_C"] = mat_eq(mat_mul(transpose(s), mat_mul(C, s)), C)
    checks[f"{name}_det_plus1"] = det(s) == 1
    fix = len(nullspace([[s[i][j] - (1 if i == j else 0) for j in range(4)]
                         for i in range(4)]))
    checks[f"{name}_not_a_Q_reflection_fix_dim_2"] = fix == 2
print("  [info] det_Q(s_v) = det_Q(s_w) = +1 : F0-linear theta-reflections, "
      "not Q-reflections (fixed spaces 2-dim) -- consistency cert")

# s_v s_w = M^{-2}
Minv = [[None]*4 for _ in range(4)]
# M^{-1} = mult by lambda^{-1}
Minv = K.mult_matrix(K.lam_inv)
Minv2 = mat_mul(Minv, Minv)
checks["s_v_s_w_equals_M_minus_2"] = mat_eq(mat_mul(s_v, s_w), Minv2)

# lift of M^{-2}: gamma1^{-2} = rev(gamma1)^2 (Nrd = 1)
ginv = cl.rev(gamma1)
checks["gamma1_inverse_is_rev"] = cl.mul(gamma1, ginv) == cl.one()
ginv2 = cl.mul(ginv, ginv)
trd_w = cl.add(ginv2, cl.rev(ginv2))
tw = tuple(in_centre_coords(trd_w))
checks["weyl_lift_trace_equals_trd_gamma_sq"] = tw == tg2
print(f"  [info] trd(gamma1^-2) = {tw[0]} + ({tw[1]}) delta = trd(gamma1^2): "
      f"the deformed-Weyl lift generates the SAME prime over 7 ({which}); "
      "conjugate-prime clause STRUCK -- CORRECTED record, non-blocking")

# independent cross-check: solve the conjugation equation for M^{-2} directly
res_w = spin_lift(cl, Minv2)
checks["weyl_lift_kernel_dim_1"] = res_w["kernel_dim"] == 1
gw = res_w["gamma"]
# proportional to ginv2?
c1 = cl.coords(ginv2)
c2 = cl.coords(gw)
ratio = None
prop = True
for x, y in zip(c1, c2):
    if x == 0 and y == 0:
        continue
    if x == 0 or y == 0:
        prop = False
        break
    r = y / x
    if ratio is None:
        ratio = r
    elif r != ratio:
        prop = False
        break
checks["weyl_lift_proportional_to_gamma_inv_sq"] = prop and ratio is not None

# N(trd) for the realised f-anchor: N(s) = 1.  This is compatible with both
# forced signs at the symbolic level and does not itself select one.
Nt = Knorm((a, b))
checks["N_trd_equals_1_positive"] = Nt == 1
print(f"  [info] N(trd(gamma1)) = {Nt} for the realised f-anchor (not a sign selector)")

print("=== cert_lattice_clifford_step4_trace_identities: STEP 4 ===")
for k, v in checks.items():
    print(f"  [{'PASS' if v else 'FAIL'}] {k}")
ok = all(checks.values())
print(f"ALL_CHECKS_PASSED = {ok}")
raise SystemExit(0 if ok else 1)
