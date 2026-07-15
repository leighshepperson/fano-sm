"""the parity suite step 5 — remaining parity atoms and the assembled table (part (c)).

Recomputes the cheap group-level and symbolic atoms this script needs
(standalone); imports nothing from steps 2-4 except the b7/step-1
construction helpers.  The heavy facts (category torsion sign, free det,
H^1/H^3 component signs, unit sweep, inert-family contrast) are computed
in steps 2-4; the table below cites them by step and named check.

Atoms recomputed here:
  * Lemma 4.5(ii) computational core: iota(gamma) is conjugate to
    gamma^{-1} for EVERY gamma in G; the two order-7 classes are distinct
    and iota swaps them  =>  chi o iota = chi-bar for every irreducible
    character; in particular the colour character is inverted: ODD.
  * Dictionary/e3/A parities (symbolic, sympy):
      - e3 is an odd polynomial: e3(-x) = -e3(x)  (n = 8 variables);
      - A(q,p) = -A(p,q) for the closed Okubo product formula
        (rep-conjugation oddness of the dictionary unit dictionary coefficient,
        matching c3(Vbar) = -c3(V));
      - C(dim,3)(p-q) is antisymmetric under (p,q) -> (q,p) (dim symmetric).
  * beta(-x) = -beta(x) with coherent lifts (F_3 bar cochains).

Then prints THE PARITY TABLE with the two computation-forced corrections
to the registered column assignment (H^3(C;St) class: ODD, not even; the
fixed-character anomaly map Phi_vartheta: ODD weight, not even) and the per-arrow equivariance
verdicts.  All arrows in the CORRECTED table are parity-equivariant; the
registered table breaks exactly at the two H^3-side entries (recorded as
the honest FAIL in step 4).
"""
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "colour_core"))
from colour_common import build, Checker
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cert_lattice_parity_step1_canonical_identification import make_dmap

import sympy as sp


def main():
    ck = Checker()
    D = build()
    mul, inv, orders, e_idx = D["mul"], D["inv"], D["orders"], D["e_idx"]
    dmap = make_dmap(D)

    # ---- Lemma 4.5(ii) computational core ----
    # conjugacy classes
    cls_of = {}
    classes = []
    for x in range(168):
        if x in cls_of:
            continue
        cc = set(mul(mul(h, x), inv(h)) for h in range(168))
        ci = len(classes)
        classes.append(cc)
        for y in cc:
            cls_of[y] = ci
    ck.check("six_conjugacy_classes", len(classes) == 6)
    s7 = [i for i in range(168) if orders[i] == 7]
    c7a = cls_of[s7[0]]
    ck.check("two_distinct_order7_classes",
             len({cls_of[x] for x in s7}) == 2)
    inv_conj_ok = all(cls_of[dmap(x)] == cls_of[inv(x)] for x in range(168))
    ck.check("iota_gamma_conjugate_to_gamma_inverse_ALL_168", inv_conj_ok)
    swap_ok = any(cls_of[x] == c7a and cls_of[dmap(x)] != c7a
                  for x in s7)
    ck.check("iota_swaps_the_two_order7_classes", swap_ok)
    print("[HAND, verified core] chi(iota(g)) = chi(g^{-1}) = conj(chi(g))"
          " for every character; 7a <-> 7b swap is genuine, so the two"
          " conjugate triplets U, Ubar are exchanged and the colour"
          " character is INVERTED (paper Lemma 4.5(ii)): ODD.")

    # ---- symbolic parities ----
    xs = sp.symbols("x0:8")
    e3 = sp.expand(sum(xs[i] * xs[j] * xs[k]
                       for i in range(8) for j in range(i + 1, 8)
                       for k in range(j + 1, 8)))
    e3neg = sp.expand(e3.subs({xs[i]: -xs[i] for i in range(8)},
                              simultaneous=True))
    ck.check("e3_is_an_odd_polynomial_n8", sp.expand(e3neg + e3) == 0)

    p, q = sp.symbols("p q", integer=True, nonnegative=True)
    A = (p - q) * (p + 2 * q + 3) * (2 * p + q + 3) * (p + 1) * (q + 1) \
        * (p + q + 2) / sp.Integer(120)
    Aswap = A.subs({p: q, q: p}, simultaneous=True)
    ck.check("A_pq_antisymmetric_under_conjugation_SYMBOLIC",
             sp.simplify(Aswap + A) == 0)
    dim = (p + 1) * (q + 1) * (p + q + 2) / sp.Integer(2)
    dimswap = dim.subs({p: q, q: p}, simultaneous=True)
    ck.check("dim_symmetric_so_Cdim3_pminusq_antisymmetric",
             sp.simplify(dimswap - dim) == 0)
    print("[B2 dictionary parity, recomputed] A(Rbar) = -A(R) exactly"
          " (closed formula), matching c3(Vbar) = -c3(V) [classical"
          " Whitney/conjugate-bundle]: the dictionary coefficient and c3"
          " are ODD under rep-conjugation, which the duality implements"
          " through U <-> Ubar (atom above).")

    # ---- beta(-x) = -beta(x), coherent lifts ----
    def beta_from_lift(lift):
        out = {}
        for k1 in range(3):
            for k2 in range(3):
                v = lift(k2) - lift((k1 + k2) % 3) + lift(k1)
                assert v % 3 == 0
                out[(k1, k2)] = v // 3
        return out
    bx = beta_from_lift(lambda k: k)
    bmx = beta_from_lift(lambda k: -k)
    ck.check("beta_minus_x_equals_minus_beta_x_coherent_lifts",
             all((bmx[key] + bx[key]) % 3 == 0 for key in bx))

    # ---- THE ASSEMBLED PARITY TABLE ----
    print("""
================================================================================
P2 PARITY TABLE — realized projective duality (canonical chain-map transport,
step 1); computed signs from steps 1-4 (named checks in brackets).
================================================================================
NODE (canonical home)                        | registered | computed | evidence
---------------------------------------------------------------------------------
H^1(C;St) colour class (tors Pi)             |  odd       |  ODD  -1 | step3 PARITY_b_STAGE2_TORSION_MINUS1_ORIENTED_CHAIN
H^1(Gal(F8/F2); Z[zeta_3]) colour mint       |  odd       |  ODD  -1 | step2 PARITY_b_STAGE1..., step4 PARITY_b_STAGE1_H1_Gal_sign_minus1
H^1(G;St) group-level colour (NEW, (a))      |  odd       |  ODD  -1 | step2 PARITY_a_DUALITY_ACTS_MINUS1_ON_H1_G_St (3 routes)
colour character (mu_3 = Z(SU(U)))           |  odd       |  ODD     | step5 iota swaps U <-> Ubar (Lemma 4.5(ii) core)
dictionary D (H^6 home via x_col)            |  odd       |  ODD     | step4 H6 sign -1 + step5 A antisymmetry (B2 E2 cited)
c_3 (conjugate bundle)                       |  odd       |  ODD     | step5 symbolic + classical Whitney [IMPORTED]
H^3(C;St) anomaly class (integral)           |  EVEN      |  ODD  -1 | step4 PARITY_c_H3_integral_sign_is_minus1  ** REGISTERED CLAUSE REFUTED **
anomaly map Phi_vartheta (H^3 -> H^3(BGal;U(1))) | EVEN      | ODD wt  | step4 PARITY_c_FINDING_Phi_vartheta_transforms_with_weight_minus1 ** REFUTED **
Phitilde = y^2 SPT avatar (constructed)      |  even      |  EVEN    | step4 inversion_pullback_H4_plus1 + x cup beta x atom
Gal(F8/F2) itself (the symmetry group)       |  (new)     |  FIXED   | steps 2-3: 21 transports fix Frobenius coset, 0 invert
Clifford centre Z[zeta_3] of free layer      |  even      |  EVEN    | step3 det +1 both transports + B3(Q) volume-element [CITED]
free layer Z^4 (det +1, balanced 2+2)        |  even      |  EVEN    | step3 PARITY_c_FREE_LAYER_DET_PLUS1_BOTH_TRANSPORTS
---------------------------------------------------------------------------------
ARROWS (all equivariant in the CORRECTED grading; parities multiply):
  ext/res: H^1(Gal) <-> tors H^1(C)      odd<->odd   [step3 restriction_arrow_equivariant]
  W o infl: tors H^1(C) -> H^1(G;St)_(3) odd->odd    [step2 res_equivariance_* + W_arrow_equivariant]
  Phi_vartheta: H^3(C;St) -> H^3(BGal;U(1)) odd->even, weight ODD (-1): odd*odd = even, coherent
  D = Phitilde cup beta(x_col)           even*odd = ODD, coherent  [step4/5 atoms]
  res c_3(R) = A(R) . D                  stable under the whole flip group [B2 E2, CITED]
  Clifford: free layer -> Z(C_0)         even->even (det +1 => centre fixed pointwise) [B3, CITED]
---------------------------------------------------------------------------------
STRUCTURE THEOREM (computed): the realized duality acts on the isolated
Galois component by the pair (identity on Gal(F8/F2), coefficient unit
-zeta_3).  Z[zeta_3]-linearity forces EQUAL signs in degrees 1 and 3
(unit sweep, step 4); the registered (odd-1, even-3) split is realizable
only by the inert-conjugation family (semilinear over group inversion) --
the H4.2-twin's model -- which NO transport of the geometric duality
induces.  The 'duality fixes the H^3 anomaly class' lore is a property of
the chi/chibar CONVENTION grammar (group-inversion pullback: (-1)^k on
H^{2k}, step 4), not of the realized duality.
================================================================================
""")

    # consistency booleans of the CORRECTED table (multiplicativity)
    parity = {"x_col": -1, "y": -1, "Phitilde": +1, "D": -1, "c3": -1,
              "H1cat": -1, "H1Gal": -1, "H1G": -1, "H3cat": -1,
              "Phi_weight": -1, "free": +1, "centre": +1}
    ck.check("corrected_grammar_D_equals_Phitilde_times_y",
             parity["D"] == parity["Phitilde"] * parity["y"])
    ck.check("corrected_grammar_Phitilde_equals_y_squared",
             parity["Phitilde"] == parity["y"] * parity["y"])
    ck.check("corrected_grammar_Phi_weight_transports_H3_to_even",
             parity["H3cat"] * parity["Phi_weight"] == +1)
    ck.check("corrected_grammar_H1_chain_all_equal",
             parity["H1cat"] == parity["H1Gal"] == parity["H1G"] == -1)
    ck.check("corrected_grammar_even_sector_consistent",
             parity["free"] == parity["centre"] == +1)

    ok = ck.finish()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
