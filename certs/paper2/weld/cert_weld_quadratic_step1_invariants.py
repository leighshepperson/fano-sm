#!/usr/bin/env python3
"""the weld-quadratic suite STEP 1 -- QUADRATIC LAYER clause (i): WELL-DEFINEDNESS of the
degeneracy-proof core (registered_targets_2.md the weld-quadratic suite, quadratic layer (i)).

Registered objects, all computed EXACTLY here:
  - generator square  s = v (x) v  of (St^Sigma/p3 St^Sigma)^{(x)2}:
    independent of the generator v (c^2 = 1 in F_3);
  - generator square  t = ((w-1)gamma)^{(x)2}  of (Gamma^w)^{(x)2}:
    independent of gamma outside Gamma^w and of gamma -> c*gamma;
  - self-linking invariants (the registered canonical NUMBERS)
        beta_c = b_c( proj_c((w-1)gamma), proj_c(gamma) )
        beta_f = b_f( proj_f((w-1)gamma), proj_f(gamma) )
    in (1/3)Z/Z: gamma-shift invariance via the p3-length bounds
    (b(p3^2 A, p3^2 A) = 0 certified), scaling invariance (c^2 = 1),
    -I invariance ((+1)^2), w-shift invariance -- certified by CONSTANCY
    over all six gamma in Gamma \\ Gamma^w plus the named lemmas;
  - q_f, q_c values on proj(Gamma^w) (q_c = 0 on the fixed line is
    KNOWN AND SPENT, re-verified, never claim currency).

Run (cwd = this directory): python cert_weld_quadratic_step1_invariants.py
"""
import itertools
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp
from sympy import Matrix, Rational, eye

import lib_weld_glue as L
from cert_weld_quadratic_step0_base_layer import build_all


def main():
    ck = L.Checks()
    data = build_all()
    T, w = data["T"], data["w"]
    Bf, Bc = data["Bf"], data["Bc"]
    Af, Ac = data["Af"], data["Ac"]
    Wf_hat, Wc_hat = data["Wf_hat"], data["Wc_hat"]
    H = data["H"]

    # Gamma ~= H (the glue suite, re-certified in step 0): work in H directly,
    # discriminant language only -- no SNF coordinates anywhere.
    add = lambda p, r: (Af.coords(Af.lift(p[0]) + Af.lift(r[0])),
                        Ac.coords(Ac.lift(p[1]) + Ac.lift(r[1])))
    what = lambda p: (Af.coords(Wf_hat * Af.lift(p[0])),
                      Ac.coords(Wc_hat * Ac.lift(p[1])))
    neg = lambda p: (Af.coords(-Af.lift(p[0])), Ac.coords(-Ac.lift(p[1])))
    zero = (Af.coords([0] * 4), Ac.coords([0] * 4))
    Hlist = list(H)
    fixH = [p for p in Hlist if what(p) == p]
    ck.check("Gamma^w_order_3_inside_H", len(fixH) == 3)
    nonfix = [p for p in Hlist if p not in fixH]
    ck.check("six_gamma_outside_Gamma^w", len(nonfix) == 6)

    def wm1(p):
        q = what(p)
        return (Af.coords(Af.lift(q[0]) - Af.lift(p[0])),
                Ac.coords(Ac.lift(q[1]) - Ac.lift(p[1])))

    # ---- source square s ------------------------------------------------
    # St/p3 = F_3; v (x) v = v^2 * (1 (x) 1): same for v = 1, 2.
    ck.check("s_source_square_generator_independent",
             {(v * v) % 3 for v in (1, 2)} == {1})

    # ---- target square t ------------------------------------------------
    # (w-1)gamma in Gamma^w for every gamma; nonzero for gamma outside;
    # the square ((w-1)gamma)^{(x)2} = a^2 * (g0 (x) g0) with a in {1,2}.
    g0 = next(p for p in fixH if p != zero)
    coeff_in_fix = {}
    for p in fixH:
        for a in range(3):
            q = zero
            for _ in range(a):
                q = add(q, g0)
            if q == p:
                coeff_in_fix[p] = a
    sq_vals = set()
    ok_in_fix = True
    for p in nonfix:
        d = wm1(p)
        ok_in_fix &= d in fixH and d != zero
        sq_vals.add((coeff_in_fix[d] ** 2) % 3)
    ck.check("(w-1)gamma_lands_in_Gamma^w_nonzero_for_all_6_gamma",
             ok_in_fix)
    ck.check("t_target_square_generator_independent_(all_squares_+1)",
             sq_vals == {1})

    # ---- p3-length bound lemmas (gamma-shift killers) -------------------
    # b_f and b_c vanish identically on p3^2A x p3^2A (the fixed-line
    # projections), so shifting gamma by Gamma^w cannot move beta.
    imf2 = {p[0] for p in fixH}
    imc2 = {p[1] for p in fixH}
    ck.check("LEMMA_b_f_zero_on_p3sqA_f_x_p3sqA_f",
             all(Af.bilinear(Af.lift(a), Af.lift(b)) % 1 == 0
                 for a in imf2 for b in imf2))
    ck.check("LEMMA_b_c_zero_on_p3sqA_c_x_p3sqA_c",
             all(Ac.bilinear(Ac.lift(a), Ac.lift(b)) % 1 == 0
                 for a in imc2 for b in imc2))

    # ---- the registered numbers: beta_f, beta_c -------------------------
    betas_f, betas_c = set(), set()
    for p in nonfix:
        d = wm1(p)
        bf = Af.bilinear(Af.lift(d[0]), Af.lift(p[0])) % 1
        bc = Ac.bilinear(Ac.lift(d[1]), Ac.lift(p[1])) % 1
        betas_f.add(bf)
        betas_c.add(bc)
    ck.check("beta_f_CONSTANT_over_all_6_gamma", len(betas_f) == 1)
    ck.check("beta_c_CONSTANT_over_all_6_gamma", len(betas_c) == 1)
    beta_f, beta_c = betas_f.pop(), betas_c.pop()
    ck.check("beta_values_in_(1/3)Z/Z",
             (3 * beta_f) % 1 == 0 and (3 * beta_c) % 1 == 0)
    print(f"   REGISTERED NUMBERS: beta_f = {beta_f} mod 1, "
          f"beta_c = {beta_c} mod 1")
    # explicit invariance re-checks (redundant with constancy; named
    # because the registration names them):
    p0 = nonfix[0]
    d0 = wm1(p0)
    # gamma -> gamma + delta, delta in Gamma^w
    ok_shift = True
    for q in fixH:
        p1 = add(p0, q)
        d1 = wm1(p1)
        ok_shift &= d1 == d0
        ok_shift &= (Ac.bilinear(Ac.lift(d1[1]), Ac.lift(p1[1])) % 1
                     == beta_c)
        ok_shift &= (Af.bilinear(Af.lift(d1[0]), Af.lift(p1[0])) % 1
                     == beta_f)
    ck.check("beta_gamma_shift_invariant_(certified_via_length_lemma)",
             ok_shift)
    # gamma -> 2*gamma  (c^2 = 1)
    p2 = add(p0, p0)
    ck.check("beta_scaling_invariant_c^2_eq_1",
             (Ac.bilinear(Ac.lift(wm1(p2)[1]), Ac.lift(p2[1])) % 1
              == beta_c)
             and (Af.bilinear(Af.lift(wm1(p2)[0]), Af.lift(p2[0])) % 1
                  == beta_f))
    # gamma -> -gamma  (-I acts by (+1)^2 on beta)
    pn = neg(p0)
    ck.check("beta_minus_I_invariant",
             (Ac.bilinear(Ac.lift(wm1(pn)[1]), Ac.lift(pn[1])) % 1
              == beta_c)
             and (Af.bilinear(Af.lift(wm1(pn)[0]), Af.lift(pn[0])) % 1
                  == beta_f))
    # gamma -> w gamma
    pw = what(p0)
    ck.check("beta_w_shift_invariant",
             (Ac.bilinear(Ac.lift(wm1(pw)[1]), Ac.lift(pw[1])) % 1
              == beta_c)
             and (Af.bilinear(Af.lift(wm1(pw)[0]), Af.lift(pw[0])) % 1
                  == beta_f))
    # anti-isometry consistency: beta_f + beta_c = 0 mod 1 (the glue is
    # the graph of an ANTI-isometry for b as well)
    ck.check("beta_f_plus_beta_c_zero_(anti_isometry_echo)",
             (beta_f + beta_c) % 1 == 0)

    # ---- q values on proj(Gamma^w) --------------------------------------
    qf_vals = sorted(Af.quad(Af.lift(p[0])) for p in fixH)
    qc_vals = sorted(Ac.quad(Ac.lift(p[1])) for p in fixH)
    print(f"   q_f on proj_f(Gamma^w) = {qf_vals} (in Q/2Z)")
    print(f"   q_c on proj_c(Gamma^w) = {qc_vals} (in Q/2Z)")
    ck.check("q_c_ZERO_on_fixed_line_(KNOWN_AND_SPENT_no_currency)",
             qc_vals == [0, 0, 0])
    ck.check("q_f_ZERO_on_fixed_line_(forced_by_isotropy)",
             qf_vals == [0, 0, 0])

    print()
    print("CLAUSE (i) WELL-DEFINEDNESS: ALL registered invariants are")
    print("choice-free and computed exactly:")
    print(f"  s, t canonical squares (generator-independent);")
    print(f"  beta_f = {beta_f}, beta_c = {beta_c}  in (1/3)Z/Z,")
    print("  invariant under gamma-shift, scaling, -I, w; constant over")
    print("  all six admissible gamma; beta_f + beta_c = 0 (anti-isometry");
    print("  echo); q_f = q_c = 0 on the fixed line (q_c = 0 was already")
    print("  known/spent; q_f = 0 is forced by isotropy + q_c = 0).")
    return ck.finish()


if __name__ == "__main__":
    sys.exit(main())
