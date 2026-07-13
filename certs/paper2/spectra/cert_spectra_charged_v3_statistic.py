#!/usr/bin/env python
"""
the flavour-shadow suite V3 -- THE STATISTIC, mechanical.

Registration: certs/lib/data/registered_targets_3.md section the flavour-shadow suite clause (V3).
Inputs (pinned):
  - Derived pair (target-blind derivation, V1-verified): exponent pairs
    (3,3) and (9,5) in D_(a,b) = q^a r^b, q = 1/lambda, r = 1 - q^3,
    lambda = Salem root of f = t^4 - t^3 - 3t^2 - t + 1 in (2,3).
    Observed words: pair quotient D_(3,3)/D_(9,5) = q^-6 r^-2 vs mu/e,
    and (3,3)-word inverse q^-3 r^-3 vs tau/mu.
  - Registered targets (binding): T1 = mu/e = 206.76828299,
    T2 = tau/mu = 16.81769184. Windows (two-sided, log-relative):
    +-7.484e-5 and +-2.488e-4 (the observed misses; recomputed exactly).
  - Null yardstick: frozen the flavour-shadow suite local word-density (bar custodian:
    investigations/the flavour-shadow suite/NOTES.md + spectra_shadow_t3_results.json). For a PRE-SPECIFIED
    word of the derived two-letter family {q^a u3^b} the per-word window
    probability is p_i = 2*delta_i * rho_i where rho_i is the family's
    local word density near ln T_i -- the frozen run's own M_D density
    block (rho(h=0.1) = 15 per unit log at both targets), reproduced here
    by fresh exact enumeration. (The full-grammar densities 22250/25850
    are the density of the 8-letter E(6,3) menu, i.e. a TRIALS-count
    object -- V3 is instructed to charge trials via the audited menu N
    instead; using them as a per-word law would double-charge. Recorded
    as an alternate reading in the sensitivity block.)
  - Trials: V2 audited sibling menu size N_menu = 12; assignment
    permutations x2 (which channel -> which lepton level); inverse
    conventions x2 (word vs inverse against the target); N = 12*2*2 = 48.
Output: joint probability, N, final expected count, mechanical grade by
the frozen thresholds (SHADOW-RECORDED < 0.01 <= GRAY-ZONE < 0.1 <=
NUMEROLOGICAL), plus the registered sensitivity rows N*10 and N/10.
Exact arithmetic (sympy 1.14); floats only for display.
"""

import os
import json
import sys
from sympy import (Poly, Symbol, Rational, nsimplify, log, exp, Abs,
                   floor, sqrt, im, re)
import sympy as sp

DPS = 60
t = Symbol('t')
f = Poly(t**4 - t**3 - 3*t**2 - t + 1, t)

checks = []
def check(name, ok, detail=""):
    checks.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""))

# ---------------------------------------------------------------- lambda
roots = sp.real_roots(f.as_expr())
lam_candidates = [r for r in roots if r.evalf(30) > 2 and r.evalf(30) < 3]
check("lambda_unique_root_in_(2,3)", len(lam_candidates) == 1,
      f"{len(lam_candidates)} real roots in (2,3)")
lam = lam_candidates[0]                    # exact CRootOf
lam_f = sp.Float(lam.evalf(DPS), DPS)
FROZEN_LAMBDA = "2.36920540709246654628"   # the flavour-shadow suite T1 (typo-corrected) anchor
check("lambda_matches_frozen_20d", str(lam_f)[:22] == FROZEN_LAMBDA[:22],
      f"lambda = {str(lam_f)[:24]}...")
check("lambda_satisfies_f_exactly", sp.simplify(f.as_expr().subs(t, lam)) == 0
      or abs(f.as_expr().subs(t, lam_f)) < sp.Float(10, DPS)**(-(DPS-10)),
      "f(lambda) = 0 (exact CRootOf; 60-dps residual check)")

# q, r, words -- evaluate at high precision from the exact root
q = 1/lam_f
r = 1 - q**3
R1 = q**-6 * r**-2          # pair quotient D33/D95 = q^{3-9} r^{3-5}
R2 = q**-3 * r**-3          # inverse of the (3,3) word

# exact closed forms (frozen T1): R1 = lam^12/(lam^3-1)^2, R2 = lam^12/(lam^3-1)^3
R1_alt = lam_f**12 / (lam_f**3 - 1)**2
R2_alt = lam_f**12 / (lam_f**3 - 1)**3
check("R1_closed_form_agree_50d", abs(R1 - R1_alt) < sp.Float(10, DPS)**(-45),
      "q^-6(1-q^3)^-2 == lam^12/(lam^3-1)^2")
check("R2_closed_form_agree_50d", abs(R2 - R2_alt) < sp.Float(10, DPS)**(-45),
      "q^-3(1-q^3)^-3 == lam^12/(lam^3-1)^3")

FROZEN_R1 = "206.78375749795852905545749835456"
FROZEN_R2 = "16.813508324126821587322515332622"
check("R1_matches_frozen_digits", str(R1)[:31] == FROZEN_R1[:31], str(R1)[:33])
check("R2_matches_frozen_digits", str(R2)[:30] == FROZEN_R2[:30], str(R2)[:32])

# ------------------------------------------------- targets and windows (a)
T1 = sp.Float("206.76828299", DPS)   # registered mu/e   (binding)
T2 = sp.Float("16.81769184", DPS)    # registered tau/mu (binding)

delta1 = abs(sp.log(R1 / T1))        # exact observed log-miss = window half-width
delta2 = abs(sp.log(R2 / T2))
# registered ppm values are LINEAR-relative misses (R/T - 1); windows are log
miss1_ppm = float((R1 / T1 - 1) * 10**6)
miss2_ppm = float((R2 / T2 - 1) * 10**6)

check("miss1_registered_+74.84ppm", abs(miss1_ppm - 74.839853) < 5e-4,
      f"{miss1_ppm:+.6f} ppm (relative)")
check("miss2_registered_-248.76ppm", abs(miss2_ppm + 248.75684) < 5e-3,
      f"{miss2_ppm:+.5f} ppm (relative)")
check("window1_taskvalue_7.484e-5", abs(float(delta1) - 7.484e-5) < 5e-9,
      f"delta1 = {float(delta1):.6e}")
check("window2_taskvalue_2.488e-4", abs(float(delta2) - 2.488e-4) < 5e-8,
      f"delta2 = {float(delta2):.6e}")
# the pre-specified words sit ON their closed windows by construction
check("words_inside_closed_windows",
      abs(sp.log(R1/T1)) <= delta1 and abs(sp.log(R2/T2)) <= delta2,
      "closed windows contain the words (boundary by construction)")

# frozen-run cross-pin of the half-widths
FROZEN_D1, FROZEN_D2 = 7.483705290145617e-05, 0.0002487877848153138
check("delta_match_frozen_custodian",
      abs(float(delta1) - FROZEN_D1) < 1e-12 and abs(float(delta2) - FROZEN_D2) < 1e-12,
      f"{float(delta1):.9e} / {float(delta2):.9e} vs spectra_shadow_t3_results.json")

# ------------------------------------- family density (frozen yardstick) (b)
# Derived family M_D = {q^a u3^b : |a|<=9, |b|<=5} -- the frozen custodian's
# own density block for the two-letter family (the flavour-shadow suite NOTES 'DESCRIPTIVE ONLY'
# + MD_descriptive in spectra_shadow_t3_results.json, rho(h=0.1) = 15 at both targets).
lnq = sp.log(q)          # < 0
lnr = sp.log(r)          # < 0
lnT1, lnT2 = sp.log(T1), sp.log(T2)

# distinctness of family words: v_P3(q^a u3^b) = 3b pins b; lambda unit,
# lambda != root of unity pins a  =>  all (a,b) distinct. Numeric confirm:
vals = {}
for a in range(-9, 10):
    for b in range(-5, 6):
        vals[(a, b)] = a * lnq + b * lnr
flat = sorted(float(v) for v in vals.values())
mindiff = min(y - x for x, y in zip(flat, flat[1:]))
check("family_209_words_distinct", len(vals) == 209 and mindiff > 1e-9,
      f"209 exponent tuples, min log-gap {mindiff:.3e}")

def counts_near(lnT, hs):
    return {h: sum(1 for v in vals.values() if abs(float(v - lnT)) <= h) for h in hs}

hs = [sp.Rational(1, 20), sp.Rational(1, 10), sp.Rational(1, 5)]  # 0.05/0.1/0.2
c1 = counts_near(lnT1, [float(h) for h in hs])
c2 = counts_near(lnT2, [float(h) for h in hs])
check("md_counts_mue_match_frozen", (c1[0.05], c1[0.1], c1[0.2]) == (1, 3, 5),
      f"counts h=0.05/0.1/0.2: {c1[0.05]}/{c1[0.1]}/{c1[0.2]} (frozen: 1/3/5)")
check("md_counts_taumu_match_frozen", (c2[0.05], c2[0.1], c2[0.2]) == (1, 3, 5),
      f"counts h=0.05/0.1/0.2: {c2[0.05]}/{c2[0.1]}/{c2[0.2]} (frozen: 1/3/5)")

H = 0.1                                   # frozen custodian's scale for M_D
rho1 = c1[H] / (2 * H)                    # per unit log
rho2 = c2[H] / (2 * H)
check("rho_h0.1_equals_frozen_15", rho1 == 15.0 and rho2 == 15.0,
      f"rho1 = {rho1}, rho2 = {rho2} per unit log (frozen MD: 15/15)")

# per-word window probabilities and the joint  (local-Poisson yardstick,
# per PRE-SPECIFIED word: position uniform modulo the family's local spacing)
p1 = 2 * float(delta1) * rho1
p2 = 2 * float(delta2) * rho2
check("per_word_probs_valid", 0 < p1 < 1 and 0 < p2 < 1,
      f"p1 = {p1:.6e}, p2 = {p2:.6e}")
p_joint = p1 * p2
check("joint_probability_value", abs(p_joint - 1.6757e-5) < 2e-9,
      f"p_joint = {p_joint:.6e}")

# --------------------------------------------------- trials from V2 menu (b)
N_MENU = 12          # V2 audited sibling menu size (binding input)
PERM = 2             # assignment permutations: channel-pair -> (e,mu) order
INV = 2              # inverse conventions: word vs word^-1 against target
N = N_MENU * PERM * INV
check("N_trials_explicit", N == 48, f"N = {N_MENU} x {PERM} x {INV} = {N}")

final_expected = p_joint * N

def grade_of(E):
    if E < 0.01: return "SHADOW-RECORDED"
    if E >= 0.1: return "NUMEROLOGICAL"
    return "GRAY-ZONE"

grade = grade_of(final_expected)
check("final_expected_value", abs(final_expected - 8.043e-4) < 2e-6,
      f"E = {final_expected:.6e}")
check("grade_mechanical", grade == "SHADOW-RECORDED",
      f"{grade} (thresholds: <0.01 SHADOW; >=0.1 NUMEROLOGICAL)")

# ------------------------------------------------------- sensitivity rows (c)
sens = {
    "Nx10":  {"N": N * 10, "E": p_joint * N * 10, "grade": grade_of(p_joint * N * 10)},
    "N/10":  {"N": N / 10, "E": p_joint * N / 10, "grade": grade_of(p_joint * N / 10)},
}
check("sensitivity_Nx10", sens["Nx10"]["grade"] == "SHADOW-RECORDED",
      f"N=480 -> E = {sens['Nx10']['E']:.4e} -> {sens['Nx10']['grade']}")
check("sensitivity_Ndiv10", sens["N/10"]["grade"] == "SHADOW-RECORDED",
      f"N=4.8 -> E = {sens['N/10']['E']:.4e} -> {sens['N/10']['grade']}")

# threshold flip points in N (informational)
N_gray = 0.01 / p_joint
N_num = 0.1 / p_joint
print(f"[info] grade flips: GRAY-ZONE at N >= {N_gray:.1f}; NUMEROLOGICAL at N >= {N_num:.1f}")

# density-scale robustness of the primary reading (h = 0.05 / 0.1 / 0.2)
rob = {}
for h in [0.05, 0.1, 0.2]:
    r1h, r2h = c1[h] / (2*h), c2[h] / (2*h)
    pj = (2*float(delta1)*r1h) * (2*float(delta2)*r2h)
    rob[h] = {"rho": [r1h, r2h], "p_joint": pj, "E_at_N48": pj * N,
              "grade": grade_of(pj * N)}
check("h_scale_robust_all_SHADOW",
      all(v["grade"] == "SHADOW-RECORDED" for v in rob.values()),
      "; ".join(f"h={h}: E={v['E_at_N48']:.3e}" for h, v in rob.items()))

# ALTERNATE READING (recorded, non-primary): per-word law 'uniform in the
# E(6,3) h*-neighbourhood', p_i = delta_i/h* with h* = 0.01 (the frozen
# PRIMARY-menu density scale). This treats the full 8-letter grammar
# neighbourhood as the per-word prior; kept as a robustness row only.
alt_p = (float(delta1) / 0.01) * (float(delta2) / 0.01)
alt = {"p_joint": alt_p,
       "E_at_N48": alt_p * N, "grade_N48": grade_of(alt_p * N),
       "E_at_Nx10": alt_p * N * 10, "grade_Nx10": grade_of(alt_p * N * 10),
       "E_at_Ndiv10": alt_p * N / 10, "grade_Ndiv10": grade_of(alt_p * N / 10)}
check("alt_reading_recorded", alt["grade_N48"] == "SHADOW-RECORDED",
      f"alt p = {alt_p:.4e}, E(N=48) = {alt['E_at_N48']:.4e} -> {alt['grade_N48']}; "
      f"Nx10 -> {alt['grade_Nx10']}")

# ----------------------------------------------------------------- results
results = {
    "registration": "W3-c-R clause (V3), frozen W3-c grades",
    "words": {"mue": "q^-6 (1-q^3)^-2  [pair quotient D(3,3)/D(9,5)]",
              "taumu": "q^-3 (1-q^3)^-3  [(3,3) word inverse]",
              "R1": str(R1)[:40], "R2": str(R2)[:40]},
    "targets": {"mue": "206.76828299", "taumu": "16.81769184"},
    "misses_ppm_log": {"mue": miss1_ppm, "taumu": miss2_ppm},
    "window_halfwidths_log": {"mue": float(delta1), "taumu": float(delta2)},
    "null_yardstick": {
        "family": "M_D = {q^a u3^b}, |a|<=9,|b|<=5 (frozen custodian MD block)",
        "rho_per_unit_log_h0.1": {"mue": rho1, "taumu": rho2},
        "per_word_prob": {"mue": p1, "taumu": p2}},
    "joint_probability": p_joint,
    "N_trials": {"menu": N_MENU, "assignment_permutations": PERM,
                 "inverse_conventions": INV, "N": N},
    "final_expected": final_expected,
    "grade": grade,
    "sensitivity": sens,
    "grade_flip_points": {"GRAY-ZONE_at_N": N_gray, "NUMEROLOGICAL_at_N": N_num},
    "h_scale_robustness": {str(k): v for k, v in rob.items()},
    "alternate_reading_E63_hstar_uniform": alt,
    "caveats": [
        "windows keyed to REGISTERED targets (binding); V2 side note: with "
        "PDG-2024 m_tau/m_mu = 16.8170 the (3,3) miss is ~ -207.6 ppm, not "
        "-248.76 -- input pinned to the registration per W3-c T1 forensics",
        "mu/e word remains a 3.4e3 sigma_exp NEAR-MISS; no identity claim",
        "independence of the two windows assumed under the null (words share "
        "q; standard for the frozen yardstick)",
        "HARD CAP unchanged: no outcome is a flavour map; F2 bar unmet"],
}
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "spectra_charged_v3_results.json")
with open(out, "w") as fh:
    json.dump(results, fh, indent=1)
print(f"[info] results written to {out}")

n_pass = sum(1 for _, ok, _ in checks if ok)
n_fail = len(checks) - n_pass
print(f"\nchecks: {n_pass} passed, {n_fail} failed")
if n_fail == 0:
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED")
    sys.exit(1)
