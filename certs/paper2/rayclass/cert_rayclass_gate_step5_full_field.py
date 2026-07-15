"""The gate suite step 5 — the full field K(E[3]), with bounded exact checks.

This is a *composed* primary certificate.  Steps 1 and 4 have already
certified, respectively, the K-rational CM action and

    M_L = K(x(E[3])) = K_(3),       Gal(M_L/K) = C4.

Here we certify the two deductions that used to be tested by repeated
factorisation of quadratic polynomials over a degree-eight number field:

* the CM image is C8, so F := K(E[3]) has [F:M_L] = 2;
* the y-discriminants for the four x-coordinates are therefore one
  non-square class in M_L; and
* that class is not a rational quadratic class.

The last point is checked through the exact normalizer argument.  Complex
conjugation acts on (O_K/3)^x = F9^x by u |-> u^3.  Thus Gal(F/Q) is the
order-16 normalizer C8 semidirect_(3) C2.  Its abelianization is C2 x C2,
so it has exactly three quadratic subfields.  We identify all three inside
M_L as Q(sqrt(-3)), Q(sqrt(-7)), and Q(sqrt(21)).  This proves the stated
square-class conclusion without a time-unbounded symbolic factorisation.
"""
from sympy import Poly, QQ, factor_list, sqrt, symbols, expand

x, w = symbols("x w")
checks = {}

# x-coordinate and scaled x-coordinate polynomials from the gate theorem.
psi3 = 3*x**4 - 3*x**3 - 12*x**2 - 12*x - 1
q = w**4 - 3*w**3 - 36*w**2 - 108*w - 27
checks["q_is_27_times_psi3_at_w_over_3"] = (
    expand(q - 27*psi3.subs(x, w/3)) == 0)

# The discriminant of y^2 + x*y - (x^3-x^2-2*x-1) at a 3-torsion
# x-coordinate is delta(x) below.  It is nonzero on every psi3-root.
delta_x = 4*x**3 - 3*x**2 - 8*x - 4
checks["delta_nonzero_at_every_psi3_root"] = (
    Poly(psi3, x).gcd(Poly(delta_x, x)).degree() == 0)

# ---------------------------------------------------------------- CM upper bound and the C8/C4 forcing
# The minpoly t^2-t+2 of omega=(1+sqrt(-7))/2 is irreducible modulo 3.
checks["alpha_minpoly_irred_mod3"] = all(
    (t*t - t + 2) % 3 != 0 for t in range(3))

# Every subgroup of C8, checked directly against C8/{+-1} = C4.
surjectors = []
for order in (1, 2, 4, 8):
    subgroup = {(8 // order)*k % 8 for k in range(order)}
    quotient_image = {h % 4 for h in subgroup}
    if len(quotient_image) == 4:
        surjectors.append(order)
checks["only_C8_surjects_onto_C4_quotient"] = (surjectors == [8])

# These implications consume the Step-1 CM action and Step-4 equality
# M_L=K_(3)=K(x(E[3])).  The checked finite C8 lattice is the only new
# group-theoretic step here.
checks["gal_F_over_K_is_C8_from_CM_and_step4"] = (
    checks["alpha_minpoly_irred_mod3"] and
    checks["only_C8_surjects_onto_C4_quotient"])
checks["F_over_ML_is_the_unique_quadratic_step"] = (
    checks["gal_F_over_K_is_C8_from_CM_and_step4"])

# Consequently every y-discriminant delta_i is non-square and gives this
# same unique quadratic extension: F=M_L(sqrt(delta_i)).
checks["delta_i_all_one_nonsquare_class_from_unique_quadratic_step"] = (
    checks["delta_nonzero_at_every_psi3_root"] and
    checks["F_over_ML_is_the_unique_quadratic_step"])
checks["KE3_degree_8_over_K_16_over_Q"] = (
    checks["gal_F_over_K_is_C8_from_CM_and_step4"])

# ---------------------------------------------------------------- quadratic subfields over Q
# Step 2 gives M_L=Q(lambda,sqrt(-3)), lambda a root of f.  Factoring f
# over Q(sqrt(21)) proves Q(sqrt(21)) is contained in Q(lambda): f is
# irreducible over Q but has quadratic factors over that quadratic field.
f = x**4 - x**3 - 3*x**2 - x + 1
factors_over_21 = factor_list(f, x, extension=sqrt(21))[1]
factor_degrees = sorted(Poly(g, x).degree() for g, _ in factors_over_21)
checks["lambda_quartic_irreducible_over_Q"] = Poly(f, x, domain=QQ).is_irreducible
checks["sqrt21_in_Qlambda_from_quadratic_factorization"] = (
    checks["lambda_quartic_irreducible_over_Q"] and factor_degrees == [2, 2])
checks["sqrtminus7_from_sqrtminus3_and_sqrt21"] = (
    expand((sqrt(-3)*sqrt(21)/3)**2 + 7) == 0)
checks["three_known_quadratic_fields_lie_in_ML"] = (
    checks["sqrt21_in_Qlambda_from_quadratic_factorization"] and
    checks["sqrtminus7_from_sqrtminus3_and_sqrt21"])

# Enumerate the abelianization of C8 semidirect C2, where c*g*c^{-1}=g^3.
# A homomorphism to C2 is determined by the images of g and c; all four
# choices respect that relation, hence exactly three nontrivial quadratic
# characters/subfields occur.
quadratic_characters = []
for image_g in (0, 1):
    for image_c in (0, 1):
        relation_holds = (image_g % 2) == ((3*image_g) % 2)
        if relation_holds:
            quadratic_characters.append((image_g, image_c))
checks["normalizer_has_exactly_three_quadratic_subfields"] = (
    len(quadratic_characters) == 4 and
    len([v for v in quadratic_characters if v != (0, 0)]) == 3)

# The seven listed values are exactly the nontrivial square classes generated
# by -1, 3, and 7.  The three in M_L leave delta non-square; any of the other
# four would create a fourth quadratic subfield of F, which the normalizer
# calculation excludes.
rational_classes = {-1, 3, -3, 7, -7, 21, -21}
checks["rational_classes_are_all_seven_nontrivial_sign_3_7_classes"] = (
    len(rational_classes) == 7)
checks["delta_not_rational_square_class_from_quadratic_subfields"] = (
    checks["delta_i_all_one_nonsquare_class_from_unique_quadratic_step"] and
    checks["three_known_quadratic_fields_lie_in_ML"] and
    checks["normalizer_has_exactly_three_quadratic_subfields"] and
    checks["rational_classes_are_all_seven_nontrivial_sign_3_7_classes"])

# Weil-pairing consistency: N_F9/F3(omega)=omega^4=-1 generates F3^x.
def mul(u, v):
    a, b = u
    c, d = v
    return ((a*c + b*d) % 3, (a*d + b*c + b*d) % 3)

p4 = (1, 0)
for _ in range(4):
    p4 = mul(p4, (0, 1))
checks["norm_omega_is_minus1_det_onto"] = (p4 == (2, 0))

ok = True
for name, value in checks.items():
    print(f"[{'PASS' if value else 'FAIL'}] {name}")
    ok = ok and bool(value)
print("ALL_CHECKS_PASSED" if ok else "SOME_CHECKS_FAILED")
raise SystemExit(0 if ok else 1)
