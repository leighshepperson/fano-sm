#!/usr/bin/env python
# the flavour-shadow suite-N V3 — THE STATISTIC (mechanical) + structural-prediction record.
# Frozen thresholds (the flavour-shadow suite): SHADOW-RECORDED if expected count < 0.01;
# NUMEROLOGICAL (terminal) if >= 0.1; GRAY-ZONE otherwise (exact number, no adjective).
#
# OBSERVED TARGET SOURCE (quoted, vintage):
#   NuFIT 6.0 (September 2024), Esteban et al., JHEP 12 (2024) 216, arXiv:2410.05380,
#   variant IC24 "with SK atmospheric data" (primary: most data, latest table row).
#     NO: dm2_21 = 7.49 +-0.19 e-5 eV^2 ; dm2_31 = +2.513 +0.021/-0.019 e-3 eV^2
#     IO: dm2_21 = 7.49 +-0.19 e-5 eV^2 ; dm2_32 = -2.484 +-0.020 e-3 eV^2
#   Robustness variant IC19 (without SK-atm): NO dm2_31 = +2.534 +0.025/-0.023 e-3.
#   Errors symmetrized to the larger side where asymmetric (conservative).
#
# MENU: the honest sibling menu N=13 from the V2 hostile audit (verbatim values).
import os
import json, math
import sympy as sp

CHECKS = []
def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}  {detail}")

R2 = sp.sqrt(2)
u  = 1 + R2

# ---------------------------------------------------------------- target word
t_exact = 17 + 12*R2
check("T1_word_is_u4", sp.simplify(u**4 - t_exact) == 0, "(1+sqrt2)^4 == 17+12sqrt2")
check("T2_word_is_pell_unit_sq", sp.simplify((3+2*R2)**2 - t_exact) == 0, "(3+2sqrt2)^2 == 17+12sqrt2")
check("T3_gap_ratio_identity", sp.simplify((12+8*R2)/(12-8*R2) - t_exact) == 0,
      "(12+8sqrt2)/(12-8sqrt2) == 17+12sqrt2 (thm:neutral eigenvalues of (C^2-I)^2)")
t = float(sp.N(t_exact, 30))
check("T4_decimal", abs(t - 33.9705627484771406) < 1e-12, f"t = {sp.N(t_exact, 20)}")

# ---------------------------------------------------------------- observed ratios
# central values and 1-sigma (symmetrized-conservative) errors, units eV^2
dm21, s21   = 7.49e-5, 0.19e-5
dm31_NO, s31_NO = 2.513e-3, 0.021e-3          # larger side of +0.021/-0.019
dm32_IO, s32_IO = 2.484e-3, 0.020e-3          # |dm2_32| in IO
dm31_IC19, s31_IC19 = 2.534e-3, 0.025e-3      # robustness variant (no SK-atm)

def ratio(num, snum, den, sden, corr_lin=False):
    R = num/den
    rq = math.sqrt((snum/num)**2 + (sden/den)**2)   # quadrature relative error
    rl = snum/num + sden/den                        # linear (conservative) relative
    return R, R*rq, R*rl, rq, rl

R_NO,  sq_NO,  sl_NO,  rq_NO,  rl_NO  = ratio(dm31_NO, s31_NO, dm21, s21)
dm32_NO = dm31_NO - dm21                            # NO: dm2_32 = dm2_31 - dm2_21
s32_NO  = math.sqrt(s31_NO**2 + s21**2)
R32NO, sq32NO, sl32NO, _, _ = ratio(dm32_NO, s32_NO, dm21, s21)
dm31_IO = dm32_IO - dm21                            # |dm2_31| in IO = |dm2_32| - dm2_21
s31_IO  = math.sqrt(s32_IO**2 + s21**2)
R_IO,  sq_IO,  sl_IO,  _, _ = ratio(dm31_IO, s31_IO, dm21, s21)
R32IO, sq32IO, sl32IO, _, _ = ratio(dm32_IO, s32_IO, dm21, s21)
R_IC19, sq_IC19, _, _, _    = ratio(dm31_IC19, s31_IC19, dm21, s21)

z_NO   = (t - R_NO)/sq_NO
z_IO   = (t - R_IO)/sq_IO
z_IC19 = (t - R_IC19)/sq_IC19
print(f"  NO : R31/R21 = {R_NO:.4f} +- {sq_NO:.4f} (quad) / +- {sl_NO:.4f} (linear-cons); z(target) = {z_NO:+.3f} sigma")
print(f"  NO : R32/R21 = {R32NO:.4f} +- {sq32NO:.4f}")
print(f"  IO : |R31|/R21 = {R_IO:.4f} +- {sq_IO:.4f}; z(target) = {z_IO:+.3f} sigma  (sign: ratio is NEGATIVE in IO)")
print(f"  IO : |R32|/R21 = {R32IO:.4f} +- {sq32IO:.4f}")
print(f"  IC19 robustness: NO R31/R21 = {R_IC19:.4f} +- {sq_IC19:.4f}; z = {z_IC19:+.3f} sigma")

check("O1_NO_target_inside_1sigma", abs(z_NO) < 1.0, f"z = {z_NO:+.3f} sigma (word inside the NO band)")
check("O2_IO_target_outside_1sigma", abs(z_IO) > 1.0, f"z = {z_IO:+.3f} sigma (word ~2 sigma above the naive |R31| IO reading)")
check("O3_IC19_robust", abs(z_IC19) < 1.0, f"z = {z_IC19:+.3f} sigma (variant-independent consistency)")

# Structural IO reading (m3 ~ 0): the theorem's ratio is (larger/smaller nonzero
# eigenvalue) = m2^2/m1^2 = |dm32|/(|dm32|-dm21) — observationally ~1.03, vs 33.97.
R_IO_struct = dm32_IO/(dm32_IO - dm21)
check("O4_IO_structural_reading_refuted", abs(R_IO_struct - t) > 30,
      f"IO m3~0 gives nonzero-pair ratio {R_IO_struct:.4f} vs 33.97 -> claim shape only exists in NO")

# NO consistency companion: with m1=0 exactly, dm2_32/dm2_21 = t-1 (not a free trial)
z32 = ((t-1) - R32NO)/sq32NO
check("O5_NO_companion_t_minus_1", abs(z32) < 1.0, f"t-1 = {t-1:.4f} vs R32/R21 = {R32NO:.4f}: z = {z32:+.3f} (same event as O1)")

# ---------------------------------------------------------------- the V2 menu (N=13)
menu = {
    "u^1": float(sp.N(u,      25)), "u^2": float(sp.N(u**2, 25)),
    "u^3": float(sp.N(u**3,   25)), "u^4": t,
    "u^5": float(sp.N(u**5,   25)), "u^6": float(sp.N(u**6, 25)),
    "u^8": float(sp.N(u**8,   25)),
    "9/2": 4.5, "81/4": 20.25, "9": 9.0, "2": 2.0, "6": 6.0, "576": 576.0,
}
check("M1_menu_size", len(menu) == 13, "N = 13 (verbatim from V2)")

def band(center, half):  # multiplicative band
    return (center - half, center + half)

bands_1s_cons = {                       # conservative = linear error propagation, 1 sigma
    "NO_R31": band(R_NO,  sl_NO),
    "NO_R32": band(R32NO, sl32NO),
    "IO_R31": band(R_IO,  sl_IO),
    "IO_R32": band(R32IO, sl32IO),
}
b_pin_cons = bands_1s_cons["NO_R31"]
b_pin_quad = band(R_NO, sq_NO)
b_pin_2s   = band(R_NO, 2*sl_NO)
print(f"  pinned NO band (1s conservative): [{b_pin_cons[0]:.3f}, {b_pin_cons[1]:.3f}]")

def inband(b):  return [k for k, v in menu.items() if b[0] <= v <= b[1]]
def inband_inv(b):  # inverse-convention trial: 1/word in band  <=>  word in 1/band
    return [k for k, v in menu.items() if b[0] <= 1.0/v <= b[1]]

hits_pin  = inband(b_pin_cons)
hits_2s   = inband(b_pin_2s)
hits_inv  = inband_inv(b_pin_cons)
check("M2_direct_count_pinned_band", hits_pin == ["u^4"], f"in-band words (1s cons): {hits_pin} -> count 1 of 13")
check("M3_direct_count_2sigma", hits_2s == ["u^4"], f"in-band words (2s cons): {hits_2s} (still only the claimed word)")
check("M4_inverse_convention_empty", hits_inv == [], "no menu word's inverse lands near 34; "
      "the reciprocal pair u^-4 <-> u^4 is the SAME event (Pell units come in reciprocal pairs), adds 0 trials")
hits_all = sorted({k for b in bands_1s_cons.values() for k in inband(b)})
check("M5_no_other_word_any_band", hits_all == ["u^4"], f"union over all 4 ordering/assignment bands: {hits_all}")

# ---------------------------------------------------------------- local density near 34
lt = math.log(t)
d_pell   = 1.0/math.log(float(sp.N(u, 25)))                      # Pell-ladder log spacing (the menu's local structure)
d_win10  = sum(1 for v in menu.values() if abs(math.log(v)-lt) <= 1.0)/2.0   # +-1 ln-unit window (catches u^3, 81/4, u^4, u^5)
d_win05  = sum(1 for v in menu.values() if abs(math.log(v)-lt) <= 0.5)/1.0   # +-0.5 ln-unit window
below = max(v for v in menu.values() if v < t); above = min(v for v in menu.values() if v > t)
d_nn = 2.0/(math.log(above) - math.log(below))                   # nearest-neighbour-gap estimate
DENS = {"pell": d_pell, "win_1.0": d_win10, "win_0.5": d_win05, "nn": d_nn}
print(f"  density (words per ln-unit near 34): pell {d_pell:.3f}, +-1-ln {d_win10:.3f}, +-0.5-ln {d_win05:.3f}, NN-gap {d_nn:.3f}")
check("D1_density_range_recorded", 0.5 < min(DENS.values()) and max(DENS.values()) <= 2.0,
      f"honest estimator range [{min(DENS.values()):.3f}, {max(DENS.values()):.3f}] — a factor-2 ambiguity, recorded")

def lnw(b): return math.log(b[1]) - math.log(b[0])

# EXPECTED COUNT, registered formula: band ln-width x local menu density,
# summed over inverse/assignment conventions.
#  - inverse conventions: +0 (M4: correlated reciprocal event, no independent trial)
#  - assignment conventions: the claim (one null direction => m1~0, NO; ordered
#    eigenpair -> (dm21, dm31)) PINS the assignment; alternative assignments are
#    falsification channels (O4), not extra success channels.  Pinned count:
E_pin = {f"cons_1s x d_{k}": lnw(b_pin_cons)*d for k, d in DENS.items()}
E_pin["quad_1s x d_pell"] = lnw(b_pin_quad)*d_pell
E_pin["cons_2s x d_pell"] = lnw(b_pin_2s)*d_pell
E_pin_min, E_pin_max = min(E_pin[k] for k in E_pin if "2s" not in k), max(E_pin[k] for k in E_pin if "2s" not in k)
#  - LOOSE variant (recorded for honesty): treat ordering AND 31-vs-32 assignment
#    as free look-elsewhere conventions -> union of the 4 bands (union, not sum:
#    overlapping bands must not double-count a hit).
lo = min(b[0] for b in bands_1s_cons.values()); hi = max(b[1] for b in bands_1s_cons.values())
gaps_ok = all(a[1] >= b[0] for a, b in zip(sorted(bands_1s_cons.values()), sorted(bands_1s_cons.values())[1:]))
E_loose = (math.log(hi) - math.log(lo))*d_pell if gaps_ok else None
E_loose_max = (math.log(hi) - math.log(lo))*max(DENS.values())
for k, v in E_pin.items(): print(f"  E[pinned, {k}] = {v:.4f}")
print(f"  E[loose union of 4 ordering/assignment bands] = {E_loose:.4f} (pell) .. {E_loose_max:.4f} (max density)")

E_primary = lnw(b_pin_cons)*d_pell          # REGISTERED primary: conservative 1s band,
                                            # claim-pinned single trial, Pell-ladder density
check("E1_primary_grayzone", 0.01 <= E_primary < 0.1,
      f"E_primary = {E_primary:.4f} in [0.01, 0.1) — GRAY-ZONE by the frozen thresholds")
check("E2_threshold_inside_estimator_range", E_pin_max >= 0.1,
      f"pinned 1s range [{E_pin_min:.4f}, {E_pin_max:.4f}] STRADDLES the 0.1 NUMEROLOGICAL line "
      f"(high-density estimator crosses it) — grade NOT robust to estimator choice, recorded")
check("E3_loose_crosses_threshold", E_loose is not None and E_loose >= 0.1,
      f"convention-counted union {E_loose:.4f}..{E_loose_max:.4f} >= 0.1 — loose reading grades NUMEROLOGICAL")
check("E4_not_shadow_under_any_reading", E_pin_min >= 0.01,
      f"even the tightest reading {E_pin_min:.4f} >> 0.01 — SHADOW-RECORDED unreachable with a ~2.7% band")

if   E_primary < 0.01: grade = "SHADOW-RECORDED"
elif E_primary >= 0.1: grade = "NUMEROLOGICAL"
else:                  grade = "GRAY-ZONE"
check("G1_grade_thresholds", grade == "GRAY-ZONE", f"E = {E_primary:.4f} -> {grade} (exact number, no adjective)")

# ---------------------------------------------------------------- structural prediction
m2 = math.sqrt(dm21); m3 = math.sqrt(dm31_NO)
sig_sum = math.sqrt((s21/(2*m2))**2 + (s31_NO/(2*m3))**2)
sum_NO = m2 + m3
m1_IO = math.sqrt(dm31_IO); m2_IO = math.sqrt(dm32_IO)
sum_IO = m1_IO + m2_IO
DESI_DR2 = 0.064   # eV, 95% CL, DESI DR2 BAO + CMB, LCDM (arXiv:2503.14738)
print(f"  minimal-NO sum (m1=0): {sum_NO:.4f} +- {sig_sum:.4f} eV ; minimal-IO sum: {sum_IO:.4f} eV ; DESI DR2 bound 0.064 eV")
check("P1_minimal_NO_below_bound", sum_NO < DESI_DR2, f"0.0588 < 0.064 — prediction ALIVE, headroom ~0.005 eV")
check("P2_minimal_IO_above_bound", sum_IO > DESI_DR2, f"{sum_IO:.4f} > 0.064 — IO already disfavoured by cosmology, "
      "same direction as the prediction")

# ---------------------------------------------------------------- verdict + artifact
n_pass = sum(1 for _, ok, _ in CHECKS if ok); n_fail = len(CHECKS) - n_pass
result = {
    "target": "17+12sqrt2 = 33.970562748477141",
    "source": "NuFIT 6.0 (Sep 2024), JHEP 12 (2024) 216 / arXiv:2410.05380, IC24 with SK-atm; IC19 robustness variant",
    "observed": {
        "NO_R31_over_R21": [R_NO, sq_NO, sl_NO], "NO_z_sigma": z_NO,
        "IO_R31_over_R21_abs": [R_IO, sq_IO], "IO_z_sigma": z_IO, "IC19_z_sigma": z_IC19,
        "band_1s_conservative_NO": list(b_pin_cons),
    },
    "menu_N": 13, "direct_inband_count": 1, "inband_words": hits_pin,
    "density_per_ln": DENS,
    "expected_count": {"pinned": E_pin, "pinned_range_1s": [E_pin_min, E_pin_max],
                       "loose_union_4bands": [E_loose, E_loose_max], "primary": E_primary},
    "grade": grade,
    "structural_prediction": {
        "statement": "one null direction <(1,1,1)> => m1 ~ 0, normal ordering",
        "minimal_NO_sum_eV": [sum_NO, sig_sum], "minimal_IO_sum_eV": sum_IO,
        "cosmology_bound_eV": {"DESI_DR2_BAO+CMB_LCDM_95CL": 0.064, "ref": "arXiv:2503.14738 (Mar 2025)"},
        "falsifiers": [
            "mass ordering measured INVERTED (JUNO/DUNE/HyperK)",
            "robust cosmological detection Sigma m_nu significantly above ~0.07 eV (m1 not ~0; m1>10 meV => Sigma>0.069 eV)",
            "direct/0vbb measurement m_lightest > ~10 meV",
            "a robust 95% bound below 0.059 eV would contradict minimal NO itself (prediction dies with it)",
        ],
    },
    "checks_passed": n_pass, "checks_failed": n_fail,
}
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "spectra_neutral_v3_result.json"), "w") as f:
    json.dump(result, f, indent=2)
print(f"\n{n_pass} passed, {n_fail} failed")
if n_fail == 0: print("ALL_CHECKS_PASSED")
else:           print("CHECKS_FAILED"); raise SystemExit(1)
