# W3-c-N V2 — HOSTILE SMUGGLE AUDIT (neutral Pell readout)

Registration: prize/registrations_wave3.md § W3-c-N (V2 clause).
Source: `Fano Heawood/submission_bundle 2/fano_heawood_finite_shape_theorem.tex`
thm:neutral (lines 2062–2160).
Script: `audit_w3cn_v2.py` — 31 named checks, ALL_CHECKS_PASSED, exact sympy.

## 1. Canonicity of each ingredient (converged program = THEOREMS.md + parent audits)

| Ingredient | Verdict | Evidence |
| --- | --- | --- |
| NN^T = 2I+J, transverse eigenvalue 2 | **BEDROCK** | Verified exactly (checks 1–3). Pure incidence combinatorics. |
| TRANSVERSE restriction (drop the all-ones 9) | **Defensible choice, not forced** | The full form offers three readouts: 2 (transverse), 9 (all-ones), 9/2 (ratio). The 6-dim eigenspace is the J-radical complement, so restriction is natural — but it is a selection among siblings, made silently. |
| Norm 2 → ℤ[√2] | **THE LOAD-BEARING UNFORCED STEP** | The tex asserts "The corresponding quadratic order is ℤ[√2]" with zero derivation. Nothing derives a *real* quadratic order from a form eigenvalue (why not ℤ[√−2]? why not the prime 2? why an order at all?). ℤ[√2]/Pell appear NOWHERE in THEOREMS.md except the GATED §8. The parent's own dependency audit (row 46): "Its use as the neutral return is a route choice unless derived from a global action." |
| Fundamental unit 1+√2; totally positive primitive (1+√2)² | **Forced GIVEN ℤ[√2] + positivity** | Verified: norm(1+√2) = −1, conjugate negative, so total positivity forces the square. But "totally positive" is a physics-flavoured requirement (positive spectra), not a property of the finite object. |
| Half-transfer C = [[√2,1],[1,√2]] | **Non-canonical coinage; also REDUNDANT** | "Preserving the transverse norm puts the diagonal entries equal to √2" is an unexplained typing rule; "half-transfer" occurs at line 2106 and nowhere else in the paper or THEOREMS.md. Given diag √2, det-1 → b = ±1 IS forced (verified) and the chamber sign is a genuine no-op (verified: same eigenvalues). But C adds nothing: the integral companion B — which IS canonical given the unit — already has eigenvalue ratio 17+12√2 (check B_eigenratio_already_17_12sqrt2). |
| C²−I shift + squaring | **PROVEN NO-OP** | Shift lemma (verified symbolically): for any det-1 return with reciprocal eigenvalues λ, 1/λ, the squared-gap ratio of (A−I)² equals λ² = the plain eigenvalue ratio of A. The elaborate Y_N = W(C²−I), Y*Y construction is presentational dressing of "square of the chosen unit". |
| Chamber sign | Genuine no-op (verified). |
| Rank-two plane + S3 radical stabilizer + null (1,1,1) | **ROUTE-STATUS BY THE PARENT'S OWN LEMMA** | The quotient line P¹(F₃) and S₄/A₄ tower ARE converged (THEOREMS.md Thm 7.1: "dim W/C_cond = 2 = the quotient line"; ledger row 54: written proof + certificate). BUT dependency-audit row 41: "the abstract quotient line alone cannot choose this radical point: all four points are conjugate under PGL₂(F₃)" — I re-verified transitivity and |stab| = 6 ≅ S₃. The radical (hence the S₃, hence ⟨(1,1,1)⟩) is part of the charged Coxeter ROUTE. Moreover W: ℂ²→ℂ³ is "an isometric embedding" chosen by fiat; identifying its complement with ⟨(1,1,1)⟩ requires choosing the Std₂ plane. The m₁ ≈ 0 prediction is a choice of embedding dressed as a consequence. |
| THEOREMS.md status | The neutral shadow is **Section 8 — GATED**: "Candidate statement, NOT yet frozen", included only if a from-scratch canonical re-derivation gate passes. The converged program itself does NOT treat this route as canonical. |

## 2. Is k = 4 genuinely pinned?

**Within the route, YES — and this is the honest concession.** The readout of any
det-1 return is automatically (unit)² (shift lemma), so:
positivity → even power of 1+√2 (k = 2); reciprocal-pair ratio → doubling
(k = 4); primitivity → excludes k = 8, 12, …. The −I shift, the extra squaring,
the chamber sign, and the b-sign are all proven no-ops — the route has far fewer
knobs than its presentation suggests. The soft joints are UPSTREAM
(norm 2 → ℤ[√2]; totally-positive + ratio-of-Δm² reading) and DOWNSTREAM
(radical point / embedding W / null direction), not the power k.

## 3. THE SIBLING MENU (equally-canonical variants; distinct numeric readouts)

| Value | Word | Provenance |
| ---: | --- | --- |
| 2.414 | (1+√2)¹ | fundamental unit kept (norm −1 convention); unsquared C−I gap |
| 5.828 | (1+√2)² = 3+2√2 | totally positive unit; C eigenratio; (C−I)² gap ratio; UNSQUARED gap ratio of C²−I |
| 14.071 | (1+√2)³ | odd-power/norm−1 convention |
| **33.971** | **(1+√2)⁴ = 17+12√2 = (3+2√2)²** | **CLAIMED: (C²−I)² gap ratio = C² eigenratio = B eigenratio** |
| 82.012 | (1+√2)⁵ | odd-power convention |
| 197.995 | (1+√2)⁶ = (3+2√2)³ | C³ half-transfer; non-primitive cube |
| 1153.999 | (1+√2)⁸ = (17+12√2)² | masses = eigenvalues of C² directly → Δm² ratio doubles again |
| 4.5 | 9/2 | full-form eigenvalue ratio of NN^T (no transverse restriction) |
| 20.25 | 81/4 | squared full-form ratio (same squaring convention) |
| 9 | 9 | all-ones eigenvalue alone |
| 2 | 2 | transverse eigenvalue alone |
| 6 | tr B = tr C² | trace readout of the return |
| 576 | (det N)² | determinant readout of incidence |

**N = 13** distinct numeric readouts. Density near 34: the menu is SPARSE there —
only (1+√2)⁴ lands within ±5% of 33.97, and only it lands in a generous
±4% observational band [32.4, 35.3] (checked). Within the frozen route
(ℤ[√2] + totally-positive-primitive + ratio readout) the menu collapses to
N = 1. The 13-word menu is the honest look-elsewhere set for V3; the deeper
non-quantifiable freedom is the ℤ[√2] adoption itself, which no menu counts.

## 4. Parent program's own grading (Q3)

- `mathematical_dependency_audit.md` row 46: neutral Pell = "**Readout route**
  with exact arithmetic … a **route choice** unless derived from a global action."
- Load-bearing-arrow table row 90, named failure mode: "**Treating the neutrino
  comparison as part of the proof.**"
- `proof_certificate_ledger.md` line 196: "CKM/PMNS/charged-lepton/**neutrino**
  comparisons | **Physical-shadow diagnostics**" — yes, the neutral/neutrino
  comparison IS explicitly among the physical-shadow comparisons the parent
  flagged; it must not be cited as Paper II proof (line 207).
- Ledger row 58 grades only the ARITHMETIC (incidence Gram + Pell transfer) as
  "written proof plus exact certificate" — the arithmetic is sound (V1-style
  checks all pass here too); the physics reading is diagnostics.
- THEOREMS.md §8: GATED, candidate, not frozen.

## 5. Verdict feed for V3

Route grade: **mostly-canonical-with-noted-choices**. Noted choices:
(i) norm 2 → ℤ[√2] (route choice, parent-graded, unquantifiable);
(ii) transverse restriction (siblings 9, 9/2);
(iii) totally-positive + squared-ratio reading (physics-flavoured, then pins k = 4);
(iv) radical point / embedding → null direction (route by the parent's own
obstruction lemma; the m₁ ≈ 0 prediction inherits THIS weakness, not the ratio).
Look-elsewhere N = 13 for the V3 statistic; local density near 34 ≈ 1 word per
[u², u⁶] decade-and-a-half (log-spacing of even unit powers ≈ factor 5.83).
