#!/usr/bin/env python3
"""the weld-quadratic suite STEP 3 -- QUADRATIC LAYER clauses (ii)-(v): evaluate the FROZEN
chain and decide the branch (registered_targets_2.md the weld-quadratic suite).

FROZEN CHAIN (verbatim, never rerouted): lift-square (v -> v~ (x) v~ in
(St (x) St)/p3) -> the lambda3 unit isometry-orbit iota -> K_c/p3 K_c -> the arrow rho
into discriminant language -> 3A_c = proj_c(Gamma^w) -> (Gamma^w)^{(x)2}.
CLAIM to test: the composite scalar is invariant over ALL 36 u in U and
the frozen convention groupoid A, and NONDEGENERATE (c(s) = +t or -t).

WHAT THIS SCRIPT PROVES (named checks; the branch that fires IS the
answer):

  CHAIN-DEATH (clause (ii) fails, orbit-wide and convention-independent):
    D1. the lambda3 unit identification iota exists (BL-2 honoured: found fresh,
        only its U-orbit used);
    D2. the three lifts v~ in {1, zeta, zeta^2} of the source generator
        give THREE DISTINCT rho-values: the composite is moved by the
        lift choice (tau = 1 (x) zeta in U realizes the move) -- the
        lift-square arrow into K_c/p3K_c is ILL-DEFINED;
    D3. rho(iota(v~ (x) v~)) lies in A_c[p3] but NOT in 3A_c -- for
        every lift, every u in U (all 36), and both chi/chi-bar
        conventions and the factor swap: the frozen route
        "rho -> 3A_c" is UNREACHABLE; a fortiori the value is not in
        H_c at all, so the f-side route 2 dies at the same point;
    D4. the failure is not an accident of iota: membership in 3A_c is
        a U-invariant condition (3A_c is U-stable), so NO admissible
        identification repairs it.

  OUTCOME-SPACE COLLAPSE (clause (iv), independent of D1-D4):
    O1. eps: U -> {+-1} on 3A_c is ONTO with an exact 18/18 split
        (recomputed);
    O2. every U-natural LINEAR map from a U-trivially-acted line into
        3A_c (single power) is ZERO (the glue suite -I-kill reappears);
    O3. every U-natural linear map Gamma^w -> (Gamma^w)^{(x)2} is ZERO,
        so the only natural continuation of the chain is squaring, and
        c(s) = a^2 t with a^2 in {0, +1}: THE VALUE -1 IS UNREACHABLE.
        Even a repaired chain could never earn sign credit: the
        registered rename NUMEROLOGICAL-DEGENERATE applies to the
        entire chain design.

  ROUTE CONSISTENCY (clause (iii), run on what survives):
    R1. the two registered descriptions of the target line agree
        (3 A_c = (sigma-1)^2 A_c, unit relation) -- certified in step 2,
        re-asserted here on the chain values;
    R2. c-side and f-side agree on the DEATH: g not in H_c = p3 A_c
        (c-side) <=> g has no phi-transport (f-side).

  SAME-NUMBER AUDIT (clause (v)): no sign exists to audit; the audit is
  run on the (beta_f, beta_c) = (0, 0) values (step 1) and on the
  membership verdicts, all convention-independent.  The 'x2 pattern
  echo' is STRUCK from all claim text (recorded in NOTES.md).

Run (cwd = this directory): python cert_weld_quadratic_step3_chain_decision.py
"""
import itertools
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp
from sympy import Matrix, Rational, eye, zeros

import lib_weld_glue as L
from cert_weld_quadratic_step0_base_layer import build_all
from cert_weld_glue_step3_decision import orthogonal_group

IDX = [(0, 0), (1, 0), (0, 1), (1, 1)]  # basis f_i (x) f_j of St (x) St


def kron_on_basis(Mleft, Mright):
    """Matrix of Mleft (x) Mright on the basis IDX."""
    P = zeros(4, 4)
    for col, (i, j) in enumerate(IDX):
        # image of f_i (x) f_j = sum_{k,l} Ml[k,i] Mr[l,j] f_k (x) f_l
        for row, (k, l) in enumerate(IDX):
            P[row, col] = Mleft[k, i] * Mright[l, j]
    return P


def main():
    ck = L.Checks()
    data = build_all()
    Gc, Wc = data["Gc"], data["Wc"]
    Ac, Af = data["Ac"], data["Af"]
    Wc_hat, Wf_hat = data["Wc_hat"], data["Wf_hat"]
    H = data["H"]
    I4 = eye(4)

    # ---- the standard colour-square model (fresh) -----------------------
    A2 = Matrix([[2, -1], [-1, 2]])
    Mz = Matrix([[0, -1], [1, -1]])          # mult by zeta3 on (1, zeta3)
    Cc = Matrix([[1, -1], [0, -1]])          # chi-conjugation zeta->zeta^2
    G_std = zeros(4, 4)
    for a in range(4):
        for b in range(4):
            (i1, j1), (i2, j2) = IDX[a], IDX[b]
            G_std[a, b] = A2[i1, i2] * A2[j1, j2]
    S_std = kron_on_basis(Mz, eye(2))        # sigma = zeta (x) 1
    T_std = kron_on_basis(eye(2), Mz)        # tau   = 1 (x) zeta
    ck.check("std_model_sigma_tau_isometries_commute",
             (S_std.T * G_std * S_std - G_std).is_zero_matrix
             and (T_std.T * G_std * T_std - G_std).is_zero_matrix
             and (S_std * T_std - T_std * S_std).is_zero_matrix
             and (S_std ** 2 + S_std + I4).is_zero_matrix)

    # ---- D1: find iota (BL-2: fresh; only the U-orbit is used) ----------
    sv = L.short_vectors(Gc, 4)
    norm4 = [Matrix(4, 1, list(v)) for nm, v in sv if nm == 4]
    Bq = lambda u, v: (u.T * Gc * v)[0, 0]
    iota = None
    for u in norm4:
        if Bq(u, Wc * u) != G_std[0, 1]:
            continue
        for v in norm4:
            if (Bq(u, v) == G_std[0, 2] and Bq(u, Wc * v) == G_std[0, 3]
                    and Bq(Wc * u, v) == G_std[1, 2]
                    and Bq(v, Wc * v) == G_std[2, 3]):
                iota = Matrix.hstack(u, Wc * u, v, Wc * v)
                break
        if iota is not None:
            break
    ck.check("D1_iota_exists_(BL-2)_gram_and_equivariance",
             iota is not None
             and (iota.T * Gc * iota - G_std).is_zero_matrix
             and (Wc * iota - iota * S_std).is_zero_matrix
             and abs(iota.det()) == 1)
    tau_c = iota * T_std * iota.inv()
    ck.check("D1_tau_transports_into_U_(integral_isometry_comm_sigma)",
             all(Rational(x).q == 1 for x in tau_c)
             and (tau_c.T * Gc * tau_c - Gc).is_zero_matrix
             and (tau_c * Wc - Wc * tau_c).is_zero_matrix)

    # rho from step 2 (formula-level, recomputed):
    Urho = (Gc * (Wc ** 2 - I4) / 3).applyfunc(lambda v: sp.Integer(v))
    rho = lambda x: Ac.coords(Urho * x)
    zero = Ac.coords([0] * 4)
    els = Ac.elements()
    Ap3 = {Ac.coords(e) for e in els if Ac.is_zero((Wc_hat - I4) * e)}
    threeA = set(Ac.subgroup([3 * e for e in els]).keys())
    Hc = {p[1] for p in H}

    # ---- the three lifts and their squares ------------------------------
    # v = 1 in St/p3; lifts mod 3St: {1, zeta, zeta^2}; squares in X:
    sq = {
        "lift_1":      Matrix(4, 1, [1, 0, 0, 0]),            # 1 (x) 1
        "lift_zeta":   Matrix(4, 1, [0, 0, 0, 1]),            # z (x) z
        "lift_zeta^2": Matrix(4, 1, [1, 1, 1, 1]),            # z2 (x) z2
    }
    # (zeta^2 = -f0 - f1: (-f0-f1)(x)(-f0-f1) = sum of all four e's)
    g = {k: rho(iota * x) for k, x in sq.items()}
    print(f"   chain values rho(iota(lift^2)) in A_c coords: {g}")

    # D2: lift-dependence (tau-orbit) -------------------------------------
    ck.check("D2_three_lift_values_pairwise_DISTINCT",
             len(set(g.values())) == 3)
    tau_hat = Ac.act_matrix(tau_c)
    ck.check("D2_lift_move_realized_by_tau_in_U",
             Ac.coords(tau_hat * Ac.lift(g["lift_1"])) == g["lift_zeta"]
             and Ac.coords(tau_hat * Ac.lift(g["lift_zeta"]))
             == g["lift_zeta^2"])
    # generator change v -> 2v changes nothing (4 == 1 mod 3):
    ck.check("D2_generator_change_v_to_2v_fixes_each_value",
             all(rho(iota * (4 * x)) == g[k] for k, x in sq.items()))

    # D3: values in A_c[p3] but NOT in 3A_c, NOT in H_c --------------------
    ck.check("D3_values_nonzero_and_in_A_c[p3]",
             all(gv != zero and gv in Ap3 for gv in g.values()))
    ck.check("D3_values_NOT_in_3A_c_CHAIN_TARGET_UNREACHABLE",
             all(gv not in threeA for gv in g.values()))
    ck.check("D3_values_NOT_in_H_c_route2_f_side_dies_at_same_point",
             all(gv not in Hc for gv in g.values()))

    # D4: orbit-wide (all 36 u) and convention-independent -----------------
    OG = orthogonal_group(Gc)
    U = [P for P in OG if (P * Wc - Wc * P).is_zero_matrix]
    ck.check("D4_U_36_and_3A_c_H_c_are_U_stable",
             len(U) == 36
             and all({Ac.coords(Ac.act_matrix(P) * Ac.lift(c))
                      for c in threeA} == threeA for P in U)
             and all({Ac.coords(Ac.act_matrix(P) * Ac.lift(c))
                      for c in Hc} == Hc for P in U))
    ok = True
    for P in U:
        Phat = Ac.act_matrix(P)
        for gv in g.values():
            im = Ac.coords(Phat * Ac.lift(gv))
            ok &= (im in Ap3) and (im not in threeA) and (im != zero)
    ck.check("D4_failure_holds_for_ALL_36_u_(no_iota_repairs_it)", ok)

    # chi/chi-bar convention: sigma -> sigma^2 everywhere ------------------
    # identification for the conjugate structure: iota_bar = iota o (C(x)C)
    CxC = kron_on_basis(Cc, Cc)
    iota_bar = iota * CxC
    ck.check("D4_chibar_identification_intertwines_sigma^2",
             (Wc ** 2 * iota_bar - iota_bar * S_std).is_zero_matrix
             and (iota_bar.T * Gc * iota_bar - G_std).is_zero_matrix)
    Urho_bar = (Gc * (Wc - I4) / 3).applyfunc(lambda v: sp.Integer(v))
    rho_bar = lambda x: Ac.coords(Urho_bar * x)   # (sigma^2-1)^{-1} route
    g_bar = {k: rho_bar(iota_bar * x) for k, x in sq.items()}
    ck.check("D4_chibar_convention_same_death_not_in_3A_c",
             all(gv != zero and gv in Ap3 and gv not in threeA
                 for gv in g_bar.values()))
    # factor swap: squares are swap-fixed, so the swapped chain sees the
    # SAME K_c-elements (swap(v~ (x) v~) = v~ (x) v~):
    Pswap = zeros(4, 4)
    swap_perm = {0: 0, 1: 2, 2: 1, 3: 3}
    for j in range(4):
        Pswap[swap_perm[j], j] = 1
    ck.check("D4_factor_swap_fixes_all_squares_death_swap_invariant",
             (Pswap.T * G_std * Pswap - G_std).is_zero_matrix
             and all((Pswap * x - x).is_zero_matrix for x in sq.values()))

    # ---- O: outcome-space collapse (clause (iv)) -------------------------
    # eps on 3A_c: onto {+-1}, 18/18
    g3 = Ac.lift(next(iter(c for c in threeA if c != zero)))
    eps = {}
    for P in U:
        Phat = Ac.act_matrix(P)
        im = Ac.coords(Phat * g3)
        eps[id(P)] = (1 if im == Ac.coords(g3)
                      else (-1 if im == Ac.coords(-g3) else 0))
    ck.check("O1_eps_onto_pm1_18_18_split",
             sorted(eps.values()).count(-1) == 18
             and sorted(eps.values()).count(1) == 18)
    # O2: natural linear map from a trivially-acted line into 3A_c is 0:
    #     m = eps(u) m for all u; some eps(u) = -1 => m = 0.  (machine:
    #     the constraint set {eps(u)} contains -1.)
    ck.check("O2_minus_one_in_eps_so_single_power_maps_vanish",
             -1 in eps.values())
    # O3: natural linear maps Gamma^w -> (Gamma^w)^{(x)2} vanish:
    #     lambda_b(x) = b * (coeff of x)^? -- enumerate b in F_3 on the
    #     generator: equivariance under u with eps(u) = -1 forces
    #     lambda(-g0) = -b g0(x)g0 while u^{(x)2} lambda(g0) = +b g0(x)g0.
    surviving = []
    for b in range(3):
        ok_b = True
        for e in set(eps.values()):
            # lambda(e*g0) = e*b (linearity), u^{x2} lambda(g0) = e^2*b = b
            ok_b &= (e * b) % 3 == b % 3
        if ok_b:
            surviving.append(b)
    ck.check("O3_only_zero_linear_continuation_squaring_forced_c_eq_m^2",
             surviving == [0])
    print("   O3 => outcome space of the frozen chain = {0, +1}: -1 is")
    print("   UNREACHABLE; the registered rename NUMEROLOGICAL-DEGENERATE")
    print("   caps the chain even if D2/D3 were repaired.")

    # D5: the SHARP structure of the death --------------------------------
    # The composite IS well-defined modulo 3A_c (lift differences lie in
    # 3A_c): its well-defined part is exactly candidate (b)'s currency
    # (A_c[p3]/3A_c), and the 3A_c-component the chain needs is exactly
    # the lift-ambiguity torsor.
    gl = list(g.values())
    diffs_in_3A = all(
        Ac.coords(Ac.lift(a) - Ac.lift(b)) in threeA
        for a in gl for b in gl)
    ck.check("D5_lift_differences_lie_in_3A_c_composite_well_defined_mod_3A_c",
             diffs_in_3A)
    # the mod-3A_c class is nonzero but flips under -I: the glue suite +-1
    # obstruction reappears one level down (no natural nonzero residue).
    mI_hat = Ac.act_matrix(-I4)
    g0v = Ac.lift(g["lift_1"])
    # -I sends g to -g; the mod-3A_c class flips iff -g - g = -2g is not
    # in 3A_c, i.e. iff 2g not in 3A_c (order-3 quotient):
    flips = Ac.coords(2 * g0v) not in threeA
    ck.check("D5_mod_3A_c_class_nonzero_and_minus_I_flips_it_sign_returns",
             (g["lift_1"] not in threeA) and flips
             and Ac.coords(mI_hat * g0v) == Ac.coords(-g0v))

    # ---- R: route consistency on what survives ---------------------------
    sig2A = set(Ac.subgroup([(Wc_hat - I4) ** 2 * e for e in els]).keys())
    ck.check("R1_route1_3A_c_eq_(sigma-1)^2A_c_agree_on_exclusion",
             sig2A == threeA
             and all(gv not in sig2A for gv in g.values()))
    # R2: f-side transport requires membership in H_c (phi's domain is
    # the p3-radical); certified impossible above:
    ck.check("R2_no_phi_transport_exists_f_side_agrees_with_c_side",
             all(gv not in Hc for gv in g.values()))

    # ---- quarantine observable (no status): the tau-orbit average --------
    tot = Matrix(4, 1, [0, 0, 0, 0])
    for x in sq.values():
        tot += iota * x
    g_avg = rho(tot)
    in3 = g_avg in threeA
    print(f"   [quarantine, no status] orbit-sum value rho(sum) = {g_avg}"
          f" ; in 3A_c: {in3}; zero: {g_avg == zero}")

    print()
    print("DECISION (quadratic layer): the REFUTE branch of clause (ii)")
    print("FIRES -- the frozen chain's composite is moved by the lift")
    print("choice (tau in U realizes the move) and its value lies in")
    print("A_c[p3] \\ 3A_c for EVERY lift, EVERY u in U, and EVERY")
    print("documented convention: the registered target line 3A_c is")
    print("unreachable, so no composite scalar c exists.  Independently,")
    print("clause (iv) PROVES the outcome space collapses to {0, +1}:")
    print("even a repaired chain is capped at NUMEROLOGICAL-DEGENERATE")
    print("(no sign credit possible).  BL-4: none of this reopens the")
    print("P3 linear claim (the -I kill stands).")
    return ck.finish()


if __name__ == "__main__":
    sys.exit(main())
