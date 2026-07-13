# W3-c-N V3 — THE STATISTIC (mechanical) + structural-prediction record

Script: `statistic_w3cn_v3.py` (22 named checks, ALL_CHECKS_PASSED, exact sympy for the word identities).
Machine-readable result: `result_v3.json`. Inputs: V2 audit (menu N = 13) at `../v2/`; registration W3-c-N.

## (a) Observed target

Source (quoted, vintage): **NuFIT 6.0, September 2024** — Esteban et al., *NuFit-6.0: updated global
analysis of three-flavor neutrino oscillations*, JHEP 12 (2024) 216, arXiv:2410.05380. Primary variant
IC24 "with SK atmospheric data" (most data); IC19 variant used as robustness. Chosen because it is the
most recent full three-flavour global fit with published parameter tables; asymmetric errors
symmetrized to the larger side (conservative).

- NO: Δm²₂₁ = 7.49 ± 0.19 ×10⁻⁵ eV², Δm²₃₁ = +2.513 +0.021/−0.019 ×10⁻³ eV²
  → **R = Δm²₃₁/Δm²₂₁ = 33.551 ± 0.896** (quadrature) / ± 1.132 (linear-conservative).
- IO: Δm²₃₂ = −2.484 ± 0.020 ×10⁻³ eV² → Δm²₃₁ = −2.409e-3 → **R = −32.16**, |R| = 32.164 ± 0.859.
- Target 17+12√2 = 33.970562748477…: **inside the NO 1σ band at z = +0.47σ** (IC19 variant: +0.15σ);
  vs the naive IO |R₃₁| reading: +2.10σ. Under the claim's own structure (m₃ ≈ 0 in IO the nonzero-pair
  eigenratio would be m₂²/m₁² ≈ 1.03), the IO reading is not a match channel at all — it is a
  falsification channel (check O4). Companion consistency: with m₁ = 0 exactly, Δm²₃₂/Δm²₂₁ = t−1 =
  32.97 vs observed 32.55 ± 0.87 (z = +0.48, same event as the primary, not an extra trial).

Conservative relative band (registered): linear error propagation, ±3.37% → NO band [32.42, 34.68].

## (b) The null and the grade

Menu: V2's honest sibling menu, N = 13. Direct count: **exactly 1 of 13 words in the observed band**
(the claimed word u⁴; still the only one at 2σ, and the only one in the union of all four
ordering/assignment bands). Inverse conventions add zero independent trials (Pell units come in
reciprocal pairs: 1/u⁴ in the inverse band is the SAME event; no other word's inverse lands near 34).
Assignment conventions are pinned by the claim itself (one null direction ⇒ m₁ ≈ 0 ⇒ NO, ordered
eigenpair ⇒ (Δm²₂₁, Δm²₃₁)); the alternatives are falsification channels, enumerated and empty.

Local menu density near 34 (words per ln-unit): Pell-ladder 1.135; ±0.5-ln window 1.0; NN-gap 1.43;
±1-ln window 2.0 — an honest factor-2 estimator ambiguity, recorded.

Expected count = band ln-width × local density:
- **Primary (registered): conservative 1σ band × Pell density = 0.0766 → GRAY-ZONE** (0.01 ≤ E < 0.1).
- Pinned-trial estimator range: **0.061 – 0.135** — the 0.1 NUMEROLOGICAL line lies INSIDE the range.
- Loose reading (orderings + 31/32 assignment counted as free conventions, union of 4 bands):
  0.124 – 0.219 → would grade NUMEROLOGICAL.
- SHADOW-RECORDED (< 0.01) is unreachable under every reading: even the tightest (quadrature band,
  Pell density) gives 0.061.

**GRADE: GRAY-ZONE, E = 0.0766** (frozen rule: exact number, no adjective). Honesty clauses, binding
on any downstream wording: (i) the grade is driven almost entirely by the ~3% experimental band width —
a single percent-level consistency window against a sparse 13-word menu is a MUCH weaker test than the
charged-sector ppm case, roughly a 1-in-8 to 1-in-13 coincidence at best; (ii) the grade is not robust:
defensible estimator/convention choices move E across the 0.1 line (0.061–0.219), so GRAY-ZONE vs
NUMEROLOGICAL is a reading choice here, while GRAY-ZONE vs SHADOW-RECORDED is not.

## (c) THE STRUCTURAL PREDICTION (recorded, no statistic)

Claim content: one null direction ⟨(1,1,1)⟩ ⇒ **m₁ ≈ 0, normal ordering**.

- Minimal-mass NO sum implied: Σm_ν = √Δm²₂₁ + √Δm²₃₁ = **0.0588 ± 0.0002 eV** (NuFIT 6.0 inputs).
- Current cosmology: **DESI DR2 BAO + CMB, ΛCDM: Σm_ν < 0.064 eV (95% CL)** — DESI Collaboration,
  arXiv:2503.14738 (March 2025). Prediction ALIVE with ~0.005 eV headroom; minimal-IO sum 0.099 eV is
  already above the bound, i.e. cosmology currently points the same way as the prediction (recent
  literature, e.g. arXiv:2606.18987, June 2026, claims decisive cosmological evidence for NO).
- Pressure note: some DR2 data combinations quote 95% limits at or below the 0.059 eV oscillation
  floor; the prediction sits exactly at the edge cosmology is now probing — a live test either way.

FALSIFIED BY: (1) mass ordering measured INVERTED (JUNO / DUNE / Hyper-K, this decade); (2) a robust
cosmological detection of Σm_ν significantly above ~0.07 eV (m₁ > 10 meV ⇒ Σ > 0.069 eV); (3) any
direct/0νββ determination of m_lightest ≳ 10 meV; (4) a robust bound below 0.059 eV kills minimal NO
itself and the prediction with it. CONFIRMED (as a shadow, never as a map) by a cosmological detection
AT the minimal-NO value ≈ 0.059 eV.

## Standing caps (verbatim carriage)

Maximum wording: "neutral-sector squared-gap shadow — derived word, single target, consistency-level
precision". HARD CAP unchanged: no mass map; the F2 bar (choice-free functors before targets) is unmet.
The fence theorem (F1) killed 17+12√2 as a CHARGED-tower word and STANDS; this route mints it from the
incidence form, outside the fence's scope — the two coexist. V2's route caveats (transverse-norm-2 →
ℤ[√2] unforced; null direction embedding-chosen; THEOREMS.md keeps the readout GATED) are inherited,
not re-litigated here.
