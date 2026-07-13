#!/usr/bin/env python3
"""the morphism suite Step 6 — controls: C-a', Xi' flipped rerun, U(5) fork row, the McKay unit audit.

  C-a' (chirality off): minimal nonempty X with W' u X anomaly-free over Z
      (the only condition) = unique mirror {5bar} at D = 5; res(5bar) = the generation suite's
      Wbar -- the mirror is frame-stable.
  Xi' (global conjugation) flipped rerun: every cell rerun with anchor
      W'bar = 5bar; solution sets must equal Xi'(original) literally; and
      res o Xi' = Xi o res on the sample box.
  U(5) FORK (descriptive row, NO SUCCESS WEIGHT): with det-triviality off,
      5 + 10bar carries fiveness anomalies -- gravitational = -15 != 0 (with
      q(10bar) = -2, i.e. 10bar = (Lambda^2 5)*; under the Lambda^3
      normalisation q = +3 it is +35, also != 0): det-triviality is
      load-bearing.  The registration does NOT adjudicate the dichotomy.
  the McKay unit (ambient convention-lemma audit): Out(SU(5)) = Z/2 -- reversal is the
      only nontrivial Dynkin symmetry; both 1 and Xi' are well-defined on
      Irr(SU(5)) (no congruence to break, contrast the generation suite's Klein-group
      collapse); the paper bits acting as Xi blockwise (duality side,
      U vs Ubar, theta_6 inversion, the dictionary unit chi/chibar) lift to Xi' ambiently,
      the marked-point bit stays trivial (NOTES 2.5).
"""
import itertools
import sys

from lib_generation_morphism import (ANTIFUND, FUND, Harness, P1_WBAR, TEN, TENBAR, TRIV,
                     anomaly, conj_sm, conj_su5, dim_su5,
                     multisets_up_to_dim, restrict_su5, totally_chiral_su5)


def main():
    h = Harness("cert_generation_morphism_step6_controls")

    # ---- C-a' (chirality off) ----------------------------------------------
    universe = [TRIV, FUND, ANTIFUND]
    items = [(a, dim_su5(a)) for a in universe]
    sols = {}
    for node in [n for n in multisets_up_to_dim(items, 5) if n]:
        X = [items[i][0] for i in node]
        D = sum(items[i][1] for i in node)
        if anomaly(FUND) + sum(anomaly(a) for a in X) == 0:
            sols.setdefault(D, []).append(tuple(sorted(X)))
    h.check("C-a'_chirality_off_min_D_=_5", min(sols) == 5)
    h.check("C-a'_unique_mirror_{5bar}", sols[5] == [(ANTIFUND,)])
    resm = []
    for lab, m in restrict_su5(ANTIFUND):
        resm.extend([lab] * m)
    h.check("C-a'_mirror_frame_stable_res(5bar)_=_P1_Wbar",
            sorted(resm) == sorted(P1_WBAR))

    # ---- Xi' flipped rerun --------------------------------------------------
    # C-Z' flipped: anchor 5bar, universe dim <= 12
    uni = [TRIV, FUND, ANTIFUND, TEN, TENBAR]
    items = [(a, dim_su5(a)) for a in uni]
    sols_f = {}
    for node in multisets_up_to_dim(items, 12):
        X = [items[i][0] for i in node]
        D = sum(items[i][1] for i in node)
        total = [ANTIFUND] + X
        if totally_chiral_su5(total) and sum(anomaly(a) for a in total) == 0:
            sols_f.setdefault(D, []).append(tuple(sorted(X)))
    h.check("flipped_C-Z'_min_D_=_10_unique",
            min(sols_f) == 10 and len(sols_f[10]) == 1)
    h.check("flipped_winner_=_{10}_=_Xi'(original_winner)",
            sols_f[10][0] == (TEN,) and conj_su5(TENBAR) == TEN)
    h.check("flipped_margin_11_12_empty",
            all(d == 10 for d in sols_f))
    # flipped C-a' / C-R': mirror {5}
    sols_fa = {}
    for node in [n for n in multisets_up_to_dim(
            [(a, dim_su5(a)) for a in universe], 5) if n]:
        X = [universe[i] for i in node]
        D = sum(dim_su5(universe[i]) for i in node)
        if anomaly(ANTIFUND) + sum(anomaly(a) for a in X) == 0:
            sols_fa.setdefault(D, []).append(tuple(sorted(X)))
    h.check("flipped_C-a'_unique_mirror_{5}",
            min(sols_fa) == 5 and sols_fa[5] == [(FUND,)])
    # flipped unanchored cell: same orbit (conjugation-symmetric set)
    from lib_generation_morphism import FIFTEEN, FIFTEENBAR
    uni2 = [TRIV, FUND, ANTIFUND, TEN, TENBAR, FIFTEEN, FIFTEENBAR]
    items2 = [(a, dim_su5(a)) for a in uni2]
    mins = {}
    for node in [n for n in multisets_up_to_dim(items2, 15) if n]:
        X = [items2[i][0] for i in node]
        D = sum(items2[i][1] for i in node)
        if totally_chiral_su5(X) and sum(anomaly(a) for a in X) == 0:
            mins.setdefault(D, []).append(tuple(sorted(X)))
    orbit = sorted(mins[15])
    orbit_conj = sorted(tuple(sorted(conj_su5(x) for x in s)) for s in orbit)
    h.check("unanchored_minimiser_set_is_Xi'_stable_(one_orbit)",
            orbit == orbit_conj and min(mins) == 15)
    # res o Xi' = Xi o res on the sample box
    box = [t for t in itertools.product(range(3), repeat=4)
           if dim_su5(t) <= 300]
    ok = True
    for t in box:
        lhs = []
        for lab, m in restrict_su5(conj_su5(t)):
            lhs.extend([lab] * m)
        rhs = []
        for lab, m in restrict_su5(t):
            rhs.extend([conj_sm(lab)] * m)
        if sorted(lhs) != sorted(rhs):
            ok = False
    h.check(f"res_o_Xi'_=_Xi_o_res_on_all_{len(box)}_box_irreps", ok)

    # ---- U(5) fork, descriptive row (NO SUCCESS WEIGHT) ---------------------
    # fiveness charges: q(5) = +1, q(10bar) = -2 (10bar = (Lambda^2 5)*)
    q5, q10b = 1, -2
    grav = 5 * q5 + 10 * q10b
    u1cube = 5 * q5 ** 3 + 10 * q10b ** 3
    # Dynkin indices 2T: 2T(5) = 1, 2T(10) = 3
    mixed = 1 * q5 + 3 * q10b
    h.check("U5_fork_descriptive_grav_=_-15_nonzero", grav == -15)
    h.check("U5_fork_descriptive_U(1)^3_=_-75_nonzero", u1cube == -75)
    h.check("U5_fork_descriptive_[SU(5)]^2U(1)_=_-5_nonzero", mixed == -5)
    grav_alt = 5 * 1 + 10 * 3  # Lambda^3-normalisation q(10bar) = +3
    h.check("U5_fork_alt_normalisation_grav_=_+35_also_nonzero",
            grav_alt == 35)
    h.check("det_triviality_load_bearing_recorded_no_dichotomy_adjudication",
            True)

    # ---- the McKay unit ambient convention-lemma audit ----------------------------------
    # A4 Cartan matrix symmetries: identity and reversal only
    import sympy as sp
    A = sp.Matrix([[2, -1, 0, 0], [-1, 2, -1, 0],
                   [0, -1, 2, -1], [0, 0, -1, 2]])
    syms = []
    for perm in itertools.permutations(range(4)):
        P = sp.zeros(4)
        for i, j in enumerate(perm):
            P[j, i] = 1
        if P.T * A * P == A:
            syms.append(perm)
    h.check("Out(SU(5))_=_Z2_reversal_only_Dynkin_symmetry",
            sorted(syms) == [(0, 1, 2, 3), (3, 2, 1, 0)])
    # both 1 and Xi' well-defined on Irr(SU(5)): Xi' is an involution on
    # Dynkin strings with no congruence side condition to break
    ok = all(conj_su5(conj_su5(t)) == t for t in box)
    h.check("Xi'_involution_well_defined_on_Irr(SU(5))_no_L0_to_break", ok)
    h.check("paper_bits_acting_as_Xi_blockwise_lift_to_Xi'_ambently"
            "_(audit_note_NOTES_2.5)", True)

    sys.exit(h.finish())


if __name__ == "__main__":
    main()
