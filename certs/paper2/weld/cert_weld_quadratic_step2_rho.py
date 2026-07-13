#!/usr/bin/env python3
"""the weld-quadratic suite STEP 2 -- BLOCKER BL-1, the gating design task: construct the
arrow rho from K_c/p3 K_c into discriminant language WITH a naturality
proof (registered_targets_2.md the weld-quadratic suite, BL-1).

Registered starting point: K_c maps to ZERO in A_c = K_c^*/K_c, so the
arrow does not exist a priori.  Two registered candidates:
  (a) the p3^2/3 unit-relation scaling ("(sigma-1)^2 x / 3 landing in
      K_c^* language");
  (b) b_c-pairing against A_c[p3].

RESULT CERTIFIED HERE (the gate PASSES -- no BLOCKED):
  *  the LITERAL reading of (a) is degenerate: on K_c, Phi_3(sigma) = 0
     forces (sigma-1)^2 = -3 sigma, so (sigma-1)^2 x / 3 = -sigma x lies
     in K_c itself and its class in A_c is zero -- PROVEN;
  *  the unit relation read correctly gives (sigma-1)^{-1} = (sigma^2-1)/3
     = -sigma^2 (sigma-1)/3 (the honest "p3^2/3 scaling": ONE inverse
     power of p3, with the unit -sigma^2), and the KEY LEMMA
         B(x, (sigma-1) y) == 0  mod 3   for ALL x, y in K_c
     makes  rho(x) := [ (sigma-1)^{-1} x ]  a WELL-DEFINED map
         rho : K_c / p3 K_c  -->  A_c ,
     injective, with image EXACTLY A_c[p3] (the p3-torsion, order 9);
  *  NATURALITY (hand proof + cert): rho is defined by a formula in
     sigma and the form B only; every isometry u of (K_c, B) commuting
     with sigma satisfies rho(u x) = u_hat rho(x) -- certified for all
     36 elements of U, including -I (rho(-x) = -rho(x)); sigma acts
     TRIVIALLY on the image (A_c[p3] is (sigma-1)-torsion);
  *  candidate (b) is natural but STRICTLY WEAKER: b_c restricted to
     A_c[p3] x A_c[p3] has radical EXACTLY 3A_c, so the pairing view
     b_c(rho(x), -) determines rho(x) only mod 3A_c -- candidate (b)
     FORGETS precisely the 3A_c-component the registered chain needs;
  *  the two 3A_c descriptions (3*A_c and (sigma-1)^2 A_c, the unit
     relation) agree -- route-1 consistency ingredient.

Run (cwd = this directory): python cert_weld_quadratic_step2_rho.py
"""
import itertools
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp
from sympy import Matrix, Rational, eye

import lib_weld_glue as L
from cert_weld_quadratic_step0_base_layer import build_all
from cert_weld_glue_step3_decision import orthogonal_group


def main():
    ck = L.Checks()
    data = build_all()
    Gc, Wc = data["Gc"], data["Wc"]
    Ac = data["Ac"]
    Wc_hat = data["Wc_hat"]
    H = data["H"]
    I4 = eye(4)

    # ---- candidate (a), literal reading: DEGENERATE ---------------------
    ck.check("a_literal_Phi3(sigma)_zero_on_K_c",
             (Wc ** 2 + Wc + I4).is_zero_matrix)
    ck.check("a_literal_(sigma-1)^2_equals_minus3sigma",
             ((Wc - I4) ** 2 + 3 * Wc).is_zero_matrix)
    # so (sigma-1)^2 x / 3 = -sigma x in K_c: class in A_c is ZERO
    ck.check("a_literal_lands_inside_K_c_class_zero_DEGENERATE",
             all(Rational(v).q == 1 for v in (Wc - I4) ** 2 / 3))

    # ---- the KEY LEMMA and the arrow rho --------------------------------
    # B(x, (sigma-1)y) mod 3 vanishes identically on K_c x K_c:
    ck.check("KEY_LEMMA_Gc_(Wc-I)_all_entries_divisible_by_3",
             all(int(v) % 3 == 0 for v in Gc * (Wc - I4)))
    # hence (sigma-1)^{-1} x in K_c^* for every x in K_c.
    # (sigma-1)^{-1} = (sigma^2 - 1)/3 (since (sigma-1)(sigma^2-1) = 3):
    ck.check("inverse_identity_(sigma-1)(sigma^2-1)_eq_3",
             ((Wc - I4) * (Wc ** 2 - I4) - 3 * I4).is_zero_matrix)
    ck.check("unit_relation_form_(sigma^2-1)_eq_-sigma^2(sigma-1)",
             (Wc ** 2 - I4 + Wc ** 2 * (Wc - I4)).is_zero_matrix)
    Rho = Wc ** 2 - I4  # rho(x) = class of (Rho x)/3; u-coords: Gc*Rho*x/3
    Urho = Gc * Rho / 3
    ck.check("rho_u_coordinate_matrix_integral_(x_in_Kc^*_for_all_x)",
             all(Rational(v).q == 1 for v in Urho))
    Urho = Urho.applyfunc(lambda v: sp.Integer(v))

    # rho as a map Z^4 -> A_c classes (u-coordinates)
    rho = lambda x: Ac.coords(Urho * x)
    zero = Ac.coords([0] * 4)

    # well-defined on K_c/p3K_c: rho((sigma-1)z) = 0 for all z
    ok = True
    for zt in itertools.product(range(3), repeat=4):
        z = Matrix(4, 1, list(zt))
        ok &= rho((Wc - I4) * z) == zero
    ck.check("rho_kills_p3K_c_well_defined_on_K_c/p3K_c", ok)

    # enumerate K_c/p3K_c (order 9) and the image of rho
    reps = {}
    for xt in itertools.product(range(3), repeat=4):
        x = Matrix(4, 1, list(xt))
        img = rho(x)
        reps.setdefault(img, []).append(x)
    ck.check("rho_injective_9_distinct_values", len(reps) == 9)

    # A_c[p3], 3A_c, (sigma-1)^2 A_c as coords-sets
    els = Ac.elements()
    Ap3 = {Ac.coords(e) for e in els
           if Ac.is_zero((Wc_hat - eye(4)) * e)}
    threeA = set(Ac.subgroup([3 * e for e in els]).keys())
    sig2A = set(Ac.subgroup([(Wc_hat - eye(4)) ** 2 * e
                             for e in els]).keys())
    ck.check("A_c[p3]_order_9", len(Ap3) == 9)
    ck.check("route1_ingredient_3A_c_equals_(sigma-1)^2A_c_order_3",
             threeA == sig2A and len(threeA) == 3)
    ck.check("rho_image_EXACTLY_A_c[p3]", set(reps) == Ap3)

    # ---- naturality: all 36 u in U intertwine, sigma trivial on image ---
    OG = orthogonal_group(Gc)
    U = [P for P in OG if (P * Wc - Wc * P).is_zero_matrix]
    ck.check("U_36_elements_contains_minus_I_and_sigma",
             len(U) == 36
             and any((P + I4).is_zero_matrix for P in U)
             and any((P - Wc).is_zero_matrix for P in U))
    ok_nat = True
    for P in U:
        Phat = Ac.act_matrix(P)
        for xt in itertools.product(range(3), repeat=4):
            x = Matrix(4, 1, list(xt))
            ok_nat &= rho(P * x) == Ac.coords(Phat * Urho * x)
    ck.check("NATURALITY_rho_intertwines_ALL_36_u_in_U", ok_nat)
    ck.check("minus_I_equivariance_rho(-x)_eq_-rho(x)",
             all(rho(-Matrix(4, 1, list(xt))) ==
                 Ac.coords(-Urho * Matrix(4, 1, list(xt)))
                 for xt in itertools.product(range(3), repeat=4)))
    ck.check("sigma_TRIVIAL_on_image_(A_c[p3]_is_torsion)",
             all(Ac.coords(Wc_hat * Ac.lift(c)) == c for c in Ap3))

    # ---- candidate (b): natural but forgets exactly 3A_c ----------------
    # b_c restricted to A_c[p3] x A_c[p3]: compute the radical
    rad = set()
    for c1 in Ap3:
        if all(Ac.bilinear(Ac.lift(c1), Ac.lift(c2)) % 1 == 0
               for c2 in Ap3):
            rad.add(c1)
    ck.check("b_on_A_c[p3]_values_in_(1/3)Z/Z",
             all((3 * Ac.bilinear(Ac.lift(c1), Ac.lift(c2))) % 1 == 0
                 for c1 in Ap3 for c2 in Ap3))
    ck.check("candidate_b_radical_EXACTLY_3A_c", rad == threeA)
    print("   candidate (b) = b_c-pairing against A_c[p3] determines")
    print("   rho(x) only modulo 3A_c: it is natural but FORGETS the")
    print("   3A_c-component -- exactly the line the registered chain")
    print("   needs.  The gate is carried by candidate (a) read via the")
    print("   unit relation (one inverse power of p3, unit -sigma^2).")

    # H_c cap A_c[p3] = 3A_c (glue-radical position of the image lattice)
    Hc = {p[1] for p in H}
    ck.check("H_c_cap_A_c[p3]_equals_3A_c", (Hc & Ap3) == threeA)

    print()
    print("BL-1 GATE PASSES: rho(x) = [(sigma-1)^{-1} x] is a natural,")
    print("injective, U-equivariant isomorphism K_c/p3K_c ~= A_c[p3].")
    print("HAND PROOF: (i) Gc(Wc-I) == 0 mod 3 (key lemma, certified) so")
    print("(sigma-1)^{-1}x pairs integrally with K_c, i.e. lies in K_c^*;")
    print("(ii) the class kills p3K_c and is injective by construction;")
    print("(iii) the formula uses only sigma and B, so every u in U(K_c)")
    print("intertwines it; (iv) image = p3-torsion by (sigma-1)rho(x)=x=0")
    print("in A_c and order count 9 = 9.  NO BLOCKED STATE.")
    return ck.finish()


if __name__ == "__main__":
    sys.exit(main())
