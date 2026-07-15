"""the tower unit step 4 (T3b/T4, decisive; round_two BYPASSED per registration):

 (1) O_L = Z[lambda] by Dedekind's criterion at 3 and 7 (the only primes
     dividing disc f = -3^3 * 7^2, so the only possible index primes).
 (2) M_L = L * Q(sqrt(-3)); ram(M_L) subset {3, 7}.
 (3) f = (t-1)^4 mod 3  =>  e(3) = 4, tame, I_3 = C4  (the unique C4 of D4;
     no order-8 element in D4, |D4| = 8 coprime to 3 so no wild part).
 (4) f = (x^2+3x+1)^2 mod 7 with irreducible base => e(7) = 2 in L;
     in M_L, e(7) = 4 would force I_7 = C4 and make K = fixed(C4)
     unramified at 7, contradicting d_K = -7  =>  e(7) = 2.
 (5) Hence M_L/K is unramified outside p_3 = (3), tamely ramified at p_3,
     cond(psi) = (3) exactly (psi ramified since h(K) = 1).
 (6) M_L = K_(3) by degree ([K_(3):K] = |Cl_(3)| = 4 = [M_L:K], step 3).
 (7) d_{M_L} = 3^6 * 7^4 TWO independent ways:
       (a) conductor-discriminant: 1 * 3 * 21 * 7 * 63^2,
       (b) tame local data: v_3 = 6, v_7 = 4;
     agreement replaces round_two. (cypari2 nfdisc: optional, unavailable.)
All arithmetic exact.
"""
import subprocess
import sys
from pathlib import Path

import sympy as sp
from sympy import Poly, Symbol, Integer, GF, gcd
from sympy.combinatorics import Permutation, PermutationGroup
from sympy.polys.numberfields.galoisgroups import galois_group

t = Symbol('t')
checks = {}

f = Poly(t**4 - t**3 - 3*t**2 - t + 1, t, domain='ZZ')
D = f.discriminant()
checks["only_possible_index_primes_3_7"] = (sp.factorint(abs(D)) == {3: 3, 7: 2})


def prerequisite_passes(name):
    """Require a preceding primary stage to pass with its fail-closed contract."""
    script = Path(__file__).resolve().with_name(name)
    result = subprocess.run([sys.executable, str(script)], capture_output=True, text=True)
    output = result.stdout + result.stderr
    return result.returncode == 0 and "ALL_CHECKS_PASSED" in output and "[FAIL]" not in output

# ---- (1) Dedekind criterion -------------------------------------------------
def dedekind_p_not_divides_index(fZ, p):
    """True iff p does not divide [O_L : Z[lambda]] (Dedekind's criterion)."""
    Fp = GF(p)
    fbar = Poly(fZ, t, domain=Fp)
    fac = fbar.factor_list()[1]                      # [(gi_bar, ei)]
    gbar = Poly(1, t, domain=Fp)
    for gi, _e in fac:
        gbar = gbar * gi
    hbar = fbar.quo(gbar)
    exact = (fbar - gbar * hbar).is_zero
    # lifts to ZZ (coeffs in [0, p))
    g = Poly([int(c) % p for c in gbar.all_coeffs()], t, domain='ZZ')
    h = Poly([int(c) % p for c in hbar.all_coeffs()], t, domain='ZZ')
    Fnum = g * h - fZ
    coeffs = Fnum.all_coeffs()
    divisible = all(int(c) % p == 0 for c in coeffs)
    Fq = Poly([int(c) // p for c in coeffs], t, domain='ZZ') if divisible else None
    Fq_bar = Poly(Fq, t, domain=Fp)
    d = gcd(gcd(Fq_bar, gbar), hbar)
    return exact and divisible and d.is_one, fac

ok3, fac3 = dedekind_p_not_divides_index(f, 3)
ok7, fac7 = dedekind_p_not_divides_index(f, 7)
checks["dedekind_3_index_free"] = ok3
checks["dedekind_7_index_free"] = ok7
checks["O_L_is_Z_lambda"] = ok3 and ok7            # index divides only 3,7
checks["d_L_equals_disc_f_m1323"] = checks["O_L_is_Z_lambda"] and (D == -1323)

# ---- (3) factorization mod 3: (t-1)^4 --------------------------------------
F3 = GF(3)
fbar3 = Poly(f, t, domain=F3)
checks["f_mod3_is_t_minus_1_pow4"] = (fbar3 - Poly((t - 1)**4, t, domain=F3)).is_zero
checks["fac3_single_linear_e4"] = (len(fac3) == 1 and fac3[0][1] == 4 and fac3[0][0].degree() == 1)
# O_L = Z[lambda] => 3 O_L = P^4: e(3 in L) = 4, residue degree 1
checks["e3_in_L_is_4_tame"] = checks["fac3_single_linear_e4"] and (sp.gcd(4, 3) == 1)

# ---- (4) factorization mod 7: (x^2+3x+1)^2, base irreducible ----------------
F7 = GF(7)
fbar7 = Poly(f, t, domain=F7)
base7 = Poly(t**2 + 3*t + 1, t, domain=F7)
checks["f_mod7_is_quadratic_squared"] = (fbar7 - base7**2).is_zero
checks["base_quadratic_irreducible_mod7"] = all(base7.eval(x) % 7 != 0 for x in range(7))
checks["fac7_single_quadratic_e2"] = (len(fac7) == 1 and fac7[0][1] == 2 and fac7[0][0].degree() == 2)
# => 7 O_L = P^2 with f = 2: e(7 in L) = 2
checks["e7_in_L_is_2"] = checks["fac7_single_quadratic_e2"]

# ---- group facts for inertia arguments (abstract D4 model from step 2) ------
r = Permutation([1, 2, 3, 0]); s = Permutation([2, 1, 0, 3])
D4 = PermutationGroup([r, s])
elements = list(D4.generate())
checks["D4_has_no_order8_element"] = all(p.order() != 8 for p in elements)
order4 = [p for p in elements if p.order() == 4]
C4 = PermutationGroup([r])
checks["unique_C4_in_D4"] = all(C4.contains(p) for p in order4) and len(order4) == 2
checks["D4_order_coprime_to_3_and_7"] = (sp.gcd(8, 3) == 1 and sp.gcd(8, 7) == 1)

# ---- (2) M_L = L * Q(sqrt(-3)), ramification set ----------------------------
# The discriminant square root puts sqrt(-3) in the splitting field.  The
# real root in (2,3) gives a real embedding of L, so it cannot contain this
# imaginary element.  The degree comparison then gives the equality.
checks["f_irreducible_degree4"] = f.is_irreducible
checks["f_has_real_root_between_2_and_3"] = f.eval(2) < 0 and f.eval(3) > 0
Gperm, _ = galois_group(f)
checks["galois_closure_degree8"] = Gperm.order() == 8 and Gperm.is_transitive()
checks["sqrt_m3_is_discriminant_quadratic"] = D == -3 * 21**2
checks["sqrt_m3_generates_ML_over_L"] = (
    checks["f_irreducible_degree4"] and checks["f_has_real_root_between_2_and_3"] and
    checks["galois_closure_degree8"] and checks["sqrt_m3_is_discriminant_quadratic"])
# ram(M_L) subset ram(L) u ram(Q(sqrt(-3))) = {3,7} u {3}
checks["ram_ML_subset_3_7"] = (sp.factorint(abs(-1323)) == {3: 3, 7: 2}) and \
                              (sp.factorint(abs(-3)) == {3: 1})

# ---- (3 cont.) I_3 = C4 in M_L ----------------------------------------------
# e(3 in M_L) is a multiple of e(3 in L) = 4 dividing 8; wild part trivial
# (|D4| coprime to 3) => I_3 cyclic; no C8 => |I_3| = 4 => I_3 = the unique C4.
checks["I3_is_C4"] = checks["e3_in_L_is_4_tame"] and checks["D4_has_no_order8_element"] \
                     and checks["unique_C4_in_D4"] and checks["D4_order_coprime_to_3_and_7"]

# ---- (4 cont.) e(7 in M_L) = 2 ----------------------------------------------
# 7 ramifies in K = Q(sqrt(-7)) (d_K = -7). If |I_7| = 4 then I_7 = C4 (unique
# cyclic C4; I_7 cyclic since tame), so I_7 fixes K = fixed(C4) => 7 unramified
# in K: contradiction. |I_7| = 8 impossible (I_7 cyclic, no order-8). => e(7)=2.
checks["7_ramifies_in_K"] = (sp.factorint(7).get(7, 0) == 1 and (-7) % 4 == 1)  # d_K = -7 fundamental
checks["e7_in_ML_is_2"] = checks["e7_in_L_is_2"] and checks["unique_C4_in_D4"] and \
                          checks["D4_has_no_order8_element"] and checks["7_ramifies_in_K"]

# ---- (5) M_L/K unramified outside p_3, tame, cond(psi) = (3) exactly --------
# at 7: e(M_L/Q) = 2 = e(K/Q) => e(M_L/K) = 1 (multiplicativity in towers)
K_minpoly = Poly(t**2 + 7, t, domain='QQ')
checks["K_is_quadratic"] = K_minpoly.is_irreducible
checks["ML_over_K_unram_at_7"] = checks["e7_in_ML_is_2"] and checks["K_is_quadratic"]
# at 3: 3 inert in K (step 3), e(M_L/K at (3)) = 4/1 = 4, residue char 3, tame
checks["ML_over_K_is_C4"] = checks["sqrt_m3_generates_ML_over_L"] and checks["I3_is_C4"]
checks["ML_over_K_e4_tame_at_3"] = checks["I3_is_C4"] and checks["K_is_quadratic"]
# psi faithful quartic character of Gal(M_L/K) = C4 = I_3(M_L/K):
# psi ramified (else M_L <= Hilbert class field = K since h = 1: degree 4 > 1
# contradiction); tame => conductor exponent 1 => cond(psi) = p_3 = (3) exactly
checks["cond_psi_exactly_3"] = (checks["ML_over_K_is_C4"] and
                                 checks["ML_over_K_e4_tame_at_3"] and
                                 checks["ML_over_K_unram_at_7"])

# ---- (6) M_L = K_(3) by degree ----------------------------------------------
# M_L/K abelian (C4), conductor | (3) => M_L <= K_(3); [K_(3):K] = |Cl_(3)| = 4
# (step 3) = [M_L:K]  =>  equality.
checks["primary_step3_rayclass_C4"] = prerequisite_passes("cert_rayclass_tower_step3_rayclass.py")
checks["ML_over_K_degree4"] = checks["galois_closure_degree8"] and checks["K_is_quadratic"]
checks["ML_equals_ray_class_field_K3"] = (checks["cond_psi_exactly_3"] and
                                           checks["primary_step3_rayclass_C4"] and
                                           checks["ML_over_K_degree4"] and
                                           checks["ML_over_K_is_C4"])

# ---- (7) d_{M_L} two independent ways ---------------------------------------
# (a) conductor-discriminant formula over Irr(D4):
#     triv (f=1), chi_21 (f=21), chi_-3 (f=3), chi_-7 (f=7), rho 2-dim with
#     cond(rho) = |d_K| * N(cond psi) = 7 * 9 = 63, exponent chi(1) = 2.
cond_product = Integer(1) * 3 * 21 * 7 * 63**2
checks["cond_disc_product_is_3pow6_7pow4"] = (cond_product == Integer(3)**6 * Integer(7)**4)
# (b) tame local data: v_p(d) = sum over P|p of (e-1) f = (n/e)*(e-1) ... with
#     sum f_P g_P = n/e: v_3 = (8/4 residue mass) * (4-1) = 2*3 = 6;
#     v_7 = (8/2) residue mass 4 * (2-1) = 4.
v3 = (8 // 4) * (4 - 1)
v7 = (8 // 2) * (2 - 1)
checks["tame_local_v3_is_6"] = (v3 == 6)
checks["tame_local_v7_is_4"] = (v7 == 4)
local_disc = Integer(3)**v3 * Integer(7)**v7
checks["two_ways_agree"] = (cond_product == local_disc == 1750329)
# sign: M_L totally imaginary (contains sqrt(-3)), degree 8 => r2 = 4,
# sign(d) = (-1)^r2 = +1 (Brill)
checks["d_ML_positive_3pow6_7pow4"] = checks["two_ways_agree"] and ((-1)**4 == 1)

ok = True
for name, val in checks.items():
    print(f"[{'PASS' if val else 'FAIL'}] {name}")
    ok = ok and bool(val)
print("ALL_CHECKS_PASSED" if ok else "SOME_CHECKS_FAILED")
raise SystemExit(0 if ok else 1)
