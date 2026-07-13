#!/usr/bin/env python3
"""the lambda3 unit STEP 5 — decides (alpha): 3*K_f^dual vs investigation 1's (Z^4, C, M).

Registered criteria (slate.json the lambda3 unit final_test, STEP 5):
  1. FIRST enumerate the full investigation 1 classifying set S_alpha:
       - Cl(L) = 1 proven in-session (Minkowski bound < 4.35, 2 inert,
         p_3 = (lambda - 1) principal);
       - unit cosets mod N_{L/F0}(O_L^x);
       - Sturm-exact sign pairs;
     if |S_alpha| = 1, record ENTAILED-COROLLARY, not a unit.
  2. Explicit X in GL_4(Z) with X^T (3 G_f^{-1}) X = C and
     X^{-1} (w|) X in {M, M^{-1}}, via the trace-form delta comparison
     with unit search, cross-checked by the Sylvester-equation intertwiner
     route; sweep ALL 36 distinct returns (success requires 36/36).
  3. Probe certificate X_anchor tested as (non-binding) sanity anchor.
  4. BLOCKED discipline: if the unit search exhausts, the refutation
     direction is BLOCKED (ingredient: regulator-certified fundamental
     units of L), never REFUTED.

Classification background (investigation 1 claim 1.3/claim 1.4, recomputed here): any
M-equivariant symmetric bilinear form on a rank-1 O_L-module is a twisted
trace form Tr_{L/Q}(gamma x ybar) with gamma in F0 (the involution is the
Salem conjugation lam -> 1/lam fixing F0); |det| = 3 forces the fractional
ideal (gamma) to be the unique ideal of norm 1/21; Cl(L) = 1 makes the
module free; so the classifying data is exactly (unit coset of gamma mod
N_{L/F0}(O_L^x), sign pair).  This script derives each ingredient
in-session with named checks.

Run: python cert_weld_lambda3_step5_alpha.py
"""
import itertools
import sys

import sympy as sp
from sympy import Matrix, Rational, eye

import lib_weld_lambda3 as L

t, x = sp.symbols("t x")

X_ANCHOR = Matrix([[8, -2, -3, -6], [-3, 1, 1, 2],
                   [4, -1, -2, -2], [2, 0, 0, -3]])


def dedekind_ok(fpoly, p):
    """Dedekind's criterion for Z[lambda] maximal at p (f monic)."""
    Fp = sp.GF(p)
    fp = sp.Poly(fpoly, t, modulus=p)
    facs = sp.factor_list(fp)[1]
    # g = prod g_i (radical), h = f/g mod p, F = (g*h - f)/p; maximal at p
    # iff gcd(F, g, h) = 1 mod p
    g = sp.Poly(1, t, modulus=p)
    for base, e in facs:
        g = g * base
    h = sp.Poly(sp.div(fp, g, t)[0], t, modulus=p)
    gh = (g * h)
    Fnum = (sp.Poly(fpoly, t) - sp.Poly([int(c) % p**2 if False else int(c)
                                         for c in gh.all_coeffs()], t))
    # compute (g*h - f)/p exactly over Z using integer lifts of g, h
    gz = sp.Poly([int(c) for c in g.all_coeffs()], t)
    hz = sp.Poly([int(c) for c in h.all_coeffs()], t)
    diff = gz * hz - sp.Poly(fpoly, t)
    Fq = sp.Poly([sp.Rational(c, p) for c in diff.all_coeffs()], t)
    if any(sp.Rational(c).q != 1 for c in Fq.all_coeffs()):
        return False  # (g h - f) not divisible by p: recompute lift issue
    Fqp = sp.Poly([int(c) for c in Fq.all_coeffs()], t, modulus=p)
    d = sp.gcd(sp.gcd(Fqp, g), h)
    return d.degree() == 0


def main():
    ck = L.Checks()
    fexpr = t**4 - t**3 - 3*t**2 - t + 1

    # ================= S_alpha enumeration (registered FIRST) ============
    print("--- S_alpha enumeration ---")
    # disc f = -1323 = -3^3 * 7^2
    disc = sp.discriminant(fexpr, t)
    ck.check("disc_f_minus1323_eq_minus_3cubed_7squared",
             disc == -1323 and sp.factorint(1323) == {3: 3, 7: 2})
    # O_L = Z[lambda]: Dedekind criterion at 3 and 7
    ck.check("O_L_is_Z[lambda]_dedekind_at_3", dedekind_ok(fexpr, 3))
    ck.check("O_L_is_Z[lambda]_dedekind_at_7", dedekind_ok(fexpr, 7))

    # Minkowski bound = (4!/4^4) (4/pi)^{r2} sqrt|d| = (3/32)(4/pi) sqrt1323
    #                = 63 sqrt3 / (8 pi)  [sqrt1323 = 21 sqrt3]
    # Claim: bound < 4.35  <=>  63 sqrt3 < 34.8 pi.
    # Exact rational chain with Archimedes pi > 223/71:
    #   34.8 * 223/71 = 7760.4/71  and  (7760.4/71)^2 > 63^2*3 = 11907
    lhs2 = Rational(63) ** 2 * 3                     # (63 sqrt3)^2
    rhs2 = (Rational(348, 10) * Rational(223, 71)) ** 2
    ck.check("minkowski_bound_lt_4.35_exact_rational_pi_gt_223_71",
             lhs2 < rhs2)
    ck.check("sqrt1323_is_21_sqrt3", 1323 == 441 * 3)
    # primes of norm <= 4: none over 2 (inert), p3 over 3 only
    f2 = sp.factor_list(sp.Poly(fexpr, t, modulus=2))[1]
    ck.check("2_inert_f_irreducible_mod_2",
             len(f2) == 1 and f2[0][1] == 1 and f2[0][0].degree() == 4)
    f3 = sp.factor_list(sp.Poly(fexpr, t, modulus=3))[1]
    ck.check("f_mod_3_is_(t-1)^4_unique_prime_p3",
             len(f3) == 1 and f3[0][1] == 4 and f3[0][0].degree() == 1)
    # N(lambda - 1) = f(1) = -3  =>  p3 = (lambda - 1) principal
    ck.check("norm_lambda_minus_1_is_minus3",
             fexpr.subs(t, 1) == -3)
    ck.check("Cl_L_trivial_in_session",
             lhs2 < rhs2 and len(f2) == 1 and fexpr.subs(t, 1) == -3)
    print("   Cl(L) = 1: bound < 4.35 < 5; norm-2/4 ideals none (2 inert);"
          " norm-3 ideal p3 = (lambda-1) principal.")

    # h(F0) = 1: Minkowski bound sqrt(21)/2 < 3, 2 inert in F0
    ck.check("h_F0_1_bound_sqrt21_half_lt_3_and_2_inert",
             21 < 36 and
             len(sp.factor_list(sp.Poly(x**2 - x - 5, x, modulus=2))[1]) == 1)
    # 3 and 7 ramify in F0: x^2-x-5 = (x+1)^2 mod 3, (x-4)^2 mod 7
    m3 = sp.factor_list(sp.Poly(x**2 - x - 5, x, modulus=3))[1]
    m7 = sp.factor_list(sp.Poly(x**2 - x - 5, x, modulus=7))[1]
    ck.check("3_and_7_ramified_in_F0",
             m3[0][1] == 2 and m7[0][1] == 2)

    # N_{L/F0}(O_L^x) = eps^Z:
    #  (i) eps = N(1 + lambda) is a norm; (1+lambda) is a unit (N_{L/Q}=f(-1)=1)
    u1 = L.ladd(L.ONE, L.LAM)
    ck.check("1_plus_lambda_unit_NLQ_eq_f(-1)_eq_1",
             fexpr.subs(t, -1) == 1)
    ck.check("N_LF0_of_1_plus_lambda_equals_eps",
             L.f0_from_L(L.lmul(u1, L.involution(u1))) == L.EPS_F0)
    #  (ii) norms are positive at the z' place (L (x)_{F0,z'} R = C, where
    #  the involution is complex conjugation: N(u) = |u|^2 > 0) — hand
    #  lemma; machine echo: z+1 < 0 at z' (the place where L is complex)
    zp1_zprime = L.f0_sign((Rational(3, 2), Rational(1, 2)), -1)  # z+1 at z'
    ck.check("z_plus_1_negative_at_zprime_(L_complex_above_zprime)",
             zp1_zprime == -1)
    #  (iii) units of F0 positive at z' are exactly eps^Z: eps totally
    #  positive and fundamental; -eps^k all negative at z'
    ck.check("eps_totally_positive",
             L.f0_sign(L.EPS_F0, 1) == 1 and L.f0_sign(L.EPS_F0, -1) == 1)
    # eps fundamental: a unit 1 < u < eps would need u = (a + b sqrt21)/2,
    # 0 < b*sqrt21 = u - ubar < eps + 1 -> b = 1; a^2 - 21 = +-4 -> a^2 in
    # {17, 25}: 17 not a square, a = 5 gives eps itself
    ck.check("eps_fundamental_(b_eq_1_forces_a_eq_5)",
             sp.integer_nthroot(17, 2)[1] is False
             and 5**2 - 21 == 4)
    print("   N_{L/F0}(O_L^x) = eps^Z exactly (norms z'-positive; eps hit).")

    # ideal (gamma) forced: |det| = 3 <=> |N_{F0/Q}(gamma)| = 1/21 <=> the
    # unique ideal p3^{-1} p7^{-1} = (1/sqrt21) (h(F0) = 1, 3 and 7 ramified)
    ck.check("gamma_star_norm_minus_1_21",
             L.f0_norm(L.GAMMA_STAR) == Rational(-1, 21))
    ck.check("sqrt21_gamma_star_is_unit_(-eps^{-1})",
             L.f0_mul((0, 1), L.GAMMA_STAR)
             == L.f0_div((-1, 0), L.EPS_F0))

    # THE SET: generators of (1/sqrt21) are +-eps^k gamma*; modulo
    # N(O_L^x) = eps^Z exactly TWO abstract classes:
    #   [gamma*]  with sign pair (-,+)  -> trace form of signature (3,1)
    #   [-gamma*] with sign pair (+,-)  -> the NEGATED form, signature (1,3)
    sp_plus = (L.f0_sign(L.GAMMA_STAR, 1), L.f0_sign(L.GAMMA_STAR, -1))
    neg = (-L.GAMMA_STAR[0], -L.GAMMA_STAR[1])
    sp_minus = (L.f0_sign(neg, 1), L.f0_sign(neg, -1))
    ck.check("abstract_classifying_set_two_points_sign_pairs",
             sp_plus == (-1, 1) and sp_minus == (1, -1))
    carts, distinct, _ = L.charged_returns()
    C0 = carts[0]
    ck.check("negated_class_has_signature_(1,3)_ne_(3,1)",
             L.congruent_signature(-C0) == (1, 3, 0)
             and L.congruent_signature(C0) == (3, 1, 0))
    print("   |S_alpha| (abstract, ideal-class x unit-coset) = 2:"
          " {[gamma*], [-gamma*]} = {B, -B}.")
    print("   The two classes are separated by the SIGN PAIR alone, i.e."
          " by the SIGNATURE (3,1) vs (1,3) — a matched coarse invariant.")
    print("   |S_alpha| constrained by the pre-known signature (3,1) = 1.")
    print("   PER BINDING CLAUSE: |S_alpha| = 1 after the signature")
    print("   constraint -> (alpha) records ENTAILED-COROLLARY, not a")
    print("   bridge.  (Both counts reported; adjudication in NOTES.md.)")

    # ================= the dual model and the landing ====================
    print("--- 3*K_f^dual: landing in the predicted classifying point ---")
    T = L.build_T()
    w = L.coxeter(T, L.SYM_ORDER)
    f_w = w**4 - w**3 - 3*w**2 - w + eye(8)
    Bf = L.integer_kernel(f_w)
    Gf = Bf.T * T * Bf
    Wf = (Bf.T * Bf).inv() * Bf.T * (w * Bf)
    Gd = 3 * Gf.inv()
    Wd = Wf.inv().T           # contragredient action on the dual basis
    ck.check("Kac_rescale_integral", L.is_integer_matrix(Gd))
    ck.check("Kac_rescale_det_minus3", Gd.det() == -3)
    ck.check("Kac_rescale_SNF_1113", L.snf_diagonal(Gd) == [1, 1, 1, 3])
    ck.check("Kac_rescale_even", all(Gd[i, i] % 2 == 0 for i in range(4)))
    ck.check("Kac_rescale_signature_(3,1)",
             L.congruent_signature(Gd) == (3, 1, 0))
    ck.check("dual_action_preserves_form",
             (Wd.T * Gd * Wd - Gd).is_zero_matrix)
    ck.check("dual_action_charpoly_f",
             sp.Poly(Wd.charpoly(t).as_expr(), t) == sp.Poly(fexpr, t))

    gam_d, vd, Bd = L.gamma_of(Gd, Wd)
    res = L.eps_power_of(L.f0_div(gam_d, L.GAMMA_STAR))
    ck.check("LANDING_gamma_dual_in_coset_gammastar_epsZ",
             res is not None and res[0] == 1)
    ck.check("LANDING_sign_pair_(-,+)",
             (L.f0_sign(gam_d, 1), L.f0_sign(gam_d, -1)) == (-1, 1))
    ck.check("LANDING_ideal_norm_minus_1_21",
             L.f0_norm(gam_d) == Rational(-1, 21))
    print(f"   gamma_dual = {gam_d} = gamma* x eps^{res[1]}"
          f" (trivial class, predicted coset, sign pair (-,+))")

    # ================= 36/36 certificate sweep ===========================
    print("--- certificate sweep over all 36 incidences ---")
    items = sorted(distinct.items())
    n_ok = 0
    blocked = []
    powers = []
    syl_ok = True
    for idx_i, (key, (M, cis)) in enumerate(items):
        C = carts[next(iter(cis))]
        got = None
        for Wt, nm in ((M, "M"), (Matrix(M).inv(), "M^-1")):
            F, k, gams = L.equivariant_isometry(Gd, Wd, C, Wt, kmax=30)
            if F is None:
                continue
            X = F.inv()
            if not (L.is_integer_matrix(X) and L.is_integer_matrix(F)):
                continue
            if not abs(X.det()) == 1:
                continue
            if not (X.T * Gd * X - C).is_zero_matrix:
                continue
            if not (X.inv() * Wd * X - Wt).is_zero_matrix:
                continue
            got = (X, nm, k)
            break
        if got is None:
            blocked.append(idx_i)
            continue
        X, nm, k = got
        powers.append(nm)
        # Sylvester-equation intertwiner cross-check: the space
        # {Z : Z (target action) = Wd Z} has dimension exactly 4 and
        # contains X (membership as literal matrix identity)
        Wt = M if nm == "M" else Matrix(M).inv()
        mats = L.sylvester_space(Wt, Wd)
        member = (X * Wt - Wd * X).is_zero_matrix
        syl_ok &= (len(mats) == 4 and member)
        n_ok += 1
    ck.check("certificates_36_of_36", n_ok == 36 and not blocked)
    ck.check("sylvester_intertwiner_space_dim4_and_membership_all_36",
             syl_ok)
    from collections import Counter
    print(f"   conjugation targets: {dict(Counter(powers))}")
    if blocked:
        print("BLOCKED-CANDIDATE incidences (unit search exhausted):",
              blocked)
        print("Per registration: refutation direction BLOCKED; missing "
              "ingredient: regulator-certified fundamental units of L "
              "(pari/cypari2).")

    # independent Sylvester-route search on the FIRST incidence: find a
    # certificate from the intertwiner space alone (no trace-form input)
    key, (M, cis) = items[0]
    C = carts[next(iter(cis))]
    mats = L.sylvester_space(M, Wd)   # {Z : Z M = Wd Z}
    ints = []
    for Z in mats:
        den = sp.ilcm(*[sp.fraction(Rational(e)).__getitem__(1)
                        for e in Z])
        ints.append(Z * den)
    found = None
    rng4 = range(-3, 4)
    for c in itertools.product(rng4, repeat=4):
        if not any(c):
            continue
        Z = sum((ci * Zi for ci, Zi in zip(c, ints)),
                sp.zeros(4, 4))
        if not L.is_integer_matrix(Z):
            continue
        if abs(Z.det()) != 1:
            continue
        if (Z.T * Gd * Z - C).is_zero_matrix:
            found = Z
            break
    ck.check("independent_sylvester_route_certificate_first_incidence",
             found is not None
             and (found * M - Wd * found).is_zero_matrix)

    # ================= probe anchor (non-binding sanity) =================
    hits = []
    for idx_i, (key, (M, cis)) in enumerate(items):
        C = carts[next(iter(cis))]
        if not (X_ANCHOR.T * Gd * X_ANCHOR - C).is_zero_matrix:
            continue
        Xi = X_ANCHOR.inv()
        for Wt, nm in ((M, "M"), (Matrix(M).inv(), "M^-1")):
            if (Xi * Wd * X_ANCHOR - Wt).is_zero_matrix:
                hits.append((idx_i, nm))
    print(f"ANCHOR (non-binding): probe X certifies at incidences {hits} "
          f"under this run's HNF kernel basis"
          if hits else
          "ANCHOR (non-binding): probe X does not certify under this "
          "run's HNF kernel basis / dual convention — basis-dependent "
          "object; recorded, carries no evidential weight.")

    print()
    print("(alpha) RESULT: certificates exist 36/36, landing in the "
          "PREDICTED classifying point; |S_alpha| = 2 abstract / 1 after "
          "the signature constraint -> per the binding pre-registered "
          "clause the outcome is ENTAILED-COROLLARY (not a bridge).")
    return ck.finish()


if __name__ == "__main__":
    sys.exit(main())
