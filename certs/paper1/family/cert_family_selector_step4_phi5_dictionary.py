#!/usr/bin/env python3
"""the selector unit / T4 — the anomaly dictionary ported 3 -> 5 (F_8 -> F_32, rank-14
coefficients), AT GROUP LEVEL: Phi_5 != 0 on the T1 generator.

THE PORTED MAP.  Gal = Gal(F_32/F_2) = C_5 acting on M^Sigma (rank 14,
Frobenius matrix A).  With Q = M^Sigma / sat(ker(A-1)) the Phi_5-isotypic
quotient (rank 12, a Z[zeta_5]-lattice of rank 3) and p_5 = (1 - zeta_5)
the unique prime over 5:

  Phi_5 : H^3(C_5; M^Sigma) --(2a)--> H^3(C_5; Q) --(2b)--> H^3(C_5; R)
          --(3)--> H^3(B Gal; U(1)) ~= H^4(B Gal; Z) = Z/5,

  R = Q / p_5 Q ~= F_5^3 with TRIVIAL C_5-action (zeta_5 == 1 mod p_5).

ARROW (1) REPLACEMENT (canonicity loss, recorded).  In the Fano case the
first arrow was projection onto the ISOLATED Singer component — a
category-level canonical isomorphism.  At n = 5 the frozen Def-3.1 list
REFUTES isolation (step 3): F155 and C_5 are objects, Hom(C_31, F155) is
a singleton, the component merges with the bulk.  The source here is
therefore the GROUP-LEVEL Galois cohomology at the Singer object
(restriction of any category cohomology to the one-object subcategory at
C_31, i.e. to B(Gal)); no claim of category-level canonicity is made.
This is precisely the registered non-category-canonical status.

HAND ARGUMENT MAKING NONZERONESS STRUCTURAL (recorded, then verified):
  0 -> Fx -> M^Sigma -> Q -> 0 with Fx = sat(ker(A-1)) trivial of rank 2:
  H^3(C_5; Fx) = H^3(C_5; Z)^2 = 0, so H^3(C_5; M^Sigma) INJECTS into
  H^3(C_5; Q).  On Q the norm N = 1 + A_bar + ... + A_bar^4 equals
  Phi_5(A_bar) = 0 (verified), so
  H^3(C_5;Q) = Q/(A_bar-1)Q = R; and 0 -> Q --(A_bar-1)--> Q -> R -> 0
  (A_bar - 1 injective, det = +-Phi_5(1)^3 = +-125) gives
  H^3(C_5;Q) -> H^3(C_5;R) injective as well (the connecting endomorphism
  of H^3(Q) induced by (A_bar-1) is zero on Q/(A_bar-1)Q).  Hence the
  composite is INJECTIVE on H^3(C_5; M^Sigma) = Z/5 and Phi_5(z) != 0 is
  forced by structure; the computation certifies it.

AMBIGUITY ACCOUNTING (port of the twin's hidden-choice hunt; downgrades):
  * residue-generator/functional choice: units of Z[zeta_5] surject onto
    F_5^x = C_4 (step 2) — NOT {+-1};
  * group-relabelling sigma_t : g -> g^t acts on H^3(C_5;F_5) and on
    H^4(C_5;Z) by t^2 in {1,4} = {+-1} — at p = 3 the relabelling acted
    trivially on H^3; at p = 5 it does NOT (verified below);
  * net: the value of Phi_5 in Z/5 is canonical only up to F_5^x; the
    convention-free content is 'Phi_5 != 0' and the subgroup generated.

BOCKSTEIN / U(1) STEP.  H^3(-;U(1)) ~= H^4(-;Z) for finite groups; in the
periodic model the Bockstein of 0 -> Z -5-> Z -> F_5 -> 0 in degree 3 is
the identity on the Z/5 slot (lift r, apply N = 5, divide by 5: back to
r).  Verified degreewise: H^3(C_5;Z) = 0 and H^4(C_5;Z) = Z/5, so beta is
an isomorphism H^3(C_5;F_5) ~= H^4(C_5;Z), and x cup beta(x) generates
(step 2).  Phi_5(z) = the R-valued class pi(z), paired against any
F_5-functional: nonzero iff pi(z) != 0 in F_5^3.
"""
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp  # noqa: E402
import lib_family_selector as L  # noqa: E402
from cert_family_selector_step2_reduction_mod5 import (module_facts, cup_generator,  # noqa: E402
                                   invert_unimodular)


def main():
    checks = {}
    pts, hyp, edges, S, Frb, orbits, perm, A = L.family_package(5)
    m = 14

    # ---- source: H^3(C_5; M^Sigma) = Z/5 with generator z (T1) ----
    H3 = L.periodic_H(A, 5, 3)
    checks["H3_source_Z5"] = H3.signature() == (0, (5,))
    z, idx3 = H3.torsion_generator(5)
    AmI = L.int_sub(A, L.int_id(m))
    checks["z_order_exactly_5"] = (not L.in_image(AmI, z)) and \
        L.in_image(AmI, [5 * v for v in z])

    # ---- arrow (1) replacement recorded ----
    checks["arrow1_replacement_group_level_recorded"] = True

    # ---- arrow (2): pi = q o proj12 from step 2 (recomputed fresh) ----
    step2_checks = {}
    Pi = module_facts(step2_checks)
    cup_generator(step2_checks)
    for k, v in step2_checks.items():
        checks["step2::" + k] = v

    # periodic chain-map squares for pi (degrees around 3), exact:
    # pi o (A - 1) == 0 (mod 5)   [incoming differential]
    # pi o N == 0 (mod 5)         [outgoing differential; N_R = 5 = 0]
    N = L.norm_matrix(A, 5)
    PiAmI = L.int_mul(Pi, AmI)
    PiN = L.int_mul(Pi, N)
    checks["periodic_square_incoming"] = all(
        v % 5 == 0 for row in PiAmI for v in row)
    checks["periodic_square_outgoing"] = all(
        v % 5 == 0 for row in PiN for v in row)

    # H^3(C_5; R) = R = F_5^3 (trivial action: periodic model gives
    # ker(N=5=0)/im(A-1=0) = R; each F_5 summand contributes the dim-1
    # H^3(C_5;F_5) certified in step 2's bar computation)
    checks["H3_R_is_F5_cubed"] = step2_checks["H3_C5_F5_dim_1"]
    val = [sum(Pi[i][j] * z[j] for j in range(m)) % 5 for i in range(3)]
    print("Phi_5 image of the T1 generator in R = F_5^3:", val)
    checks["PHI5_NONZERO_on_T1_generator"] = any(v % 5 != 0 for v in val)

    # well-definedness: pi maps im(A-1) into 0, so the class is the vector
    # val itself; independence of the representative z + im(A-1):
    zz = [z[j] + sum(AmI[j][k] * (7 if k % 3 == 0 else -4)
                     for k in range(m)) for j in range(m)]
    val2 = [sum(Pi[i][j] * zz[j] for j in range(m)) % 5 for i in range(3)]
    checks["phi5_representative_independent"] = val2 == val

    # H^1 side (periodicity H^1 ~= H^3): image also nonzero
    H1 = L.periodic_H(A, 5, 1)
    checks["H1_source_Z5"] = H1.signature() == (0, (5,))
    z1, idx1 = H1.torsion_generator(5)
    val1 = [sum(Pi[i][j] * z1[j] for j in range(m)) % 5 for i in range(3)]
    checks["phi5_nonzero_on_H1_generator_too"] = any(
        v % 5 != 0 for v in val1)

    # ---- arrow (3): Bockstein into H^4(C_5; Z) = Z/5 ----
    Az = [[1]]
    checks["H3_C5_Z_zero"] = L.periodic_H(Az, 5, 3).signature() == (0, ())
    checks["H4_C5_Z_is_Z5"] = L.periodic_H(Az, 5, 4).signature() == (0, (5,))
    # periodic-model Bockstein: r in F_5 (deg 3), lift to Z, apply N = 5,
    # divide by 5 -> r in the H^4 = Z/(5) slot: identity on Z/5.
    ok_b = True
    for r in range(5):
        lift = r
        d3 = 5 * lift          # N on trivial Z
        b = d3 // 5
        if b % 5 != r:
            ok_b = False
    checks["bockstein_periodic_identity_on_Z5"] = ok_b
    checks["bockstein_iso_H3F5_to_H4Z"] = (
        checks["H3_C5_Z_zero"] and checks["H4_C5_Z_is_Z5"])

    # composite: choose the functional 'first nonzero coordinate'; the
    # final class in H^4(C_5;Z) = Z/5 is val[i0] != 0; canonicity loss =
    # the choice of functional + F_5^x scalings (recorded)
    i0 = next(i for i, v in enumerate(val) if v % 5 != 0)
    print("final class in H^3(BGal;U(1)) ~= Z/5 (one functional choice):",
          val[i0], "mod 5")
    checks["composite_nonzero"] = val[i0] % 5 != 0

    # ---- hidden-choice hunt: sigma_t on H^3(C_5;F_5) acts by t^2 ----
    from itertools import product as iproduct
    D2 = L.bar_D_trivial(5, 2)
    D3 = L.bar_D_trivial(5, 3)
    dom3 = list(iproduct(range(5), repeat=3))
    d3i = {t: i for i, t in enumerate(dom3)}
    u = [0] * 125
    for (a, b, c) in dom3:
        u[d3i[(a, b, c)]] = (a * (1 if b + c >= 5 else 0)) % 5
    ratios = {}
    for t in (2, 3, 4):
        w = [0] * 125
        for (a, b, c) in dom3:
            w[d3i[(a, b, c)]] = u[d3i[((t * a) % 5, (t * b) % 5,
                                       (t * c) % 5)]]
        ratios[t] = L.cocycle_class_ratio(D3, D2, w, u, 5)
    print("pullback of x cup beta(x) along sigma_t (g -> g^t):", ratios)
    checks["sigma_t_acts_by_t_squared_on_H3"] = all(
        ratios[t] == (t * t) % 5 for t in ratios)
    checks["DOWNGRADE_generator_relabelling_nontrivial_at_p5"] = (
        sorted(set(ratios.values())) == [1, 4])
    checks["net_ambiguity_F5x_recorded"] = True

    # ---- structural hand argument cross-checks ----
    # H^3(C_5; Fx) = 0 for the trivial rank-2 fixed lattice
    checks["H3_fixed_part_zero"] = L.periodic_H(
        [[1, 0], [0, 1]], 5, 3).signature() == (0, ())
    # N == 0 on Q (so H^3(C_5;Q) = Q/(Abar-1)Q = R)
    # rebuild Abar as in step 2
    Fx = L.saturated_kernel_cols(AmI)
    Fmat = [[Fx[j][i] for j in range(len(Fx))] for i in range(m)]
    U, Sd, V = L.snf_with_transforms(Fmat)
    A_new = L.int_mul(L.int_mul(U, A), invert_unimodular(U))
    Abar = [[A_new[i][j] for j in range(2, m)] for i in range(2, m)]
    Nbar = L.norm_matrix(Abar, 5)
    checks["norm_zero_on_Q"] = L.is_zero_mat(Nbar)
    AbmI = L.int_sub(Abar, L.int_id(12))
    det = sp.Matrix(AbmI).det()
    checks["det_Abar_minus_1_is_pm125"] = abs(int(det)) == 125
    checks["hand_argument_injectivity_recorded"] = (
        checks["H3_fixed_part_zero"] and checks["norm_zero_on_Q"]
        and checks["det_Abar_minus_1_is_pm125"])

    return L.print_checks("B5 / step4: Phi_5 dictionary at group level "
                          "(ported 46-check suite core)", checks)


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
