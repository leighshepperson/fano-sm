# W3-c-R V2 — HOSTILE SMUGGLE AUDIT (adjudication stage)

Date: 2026-07-12. Auditor: V2 (adversarial). Sources read fresh:
- Registration: `prize/registrations_wave3.md` §W3-c-R (binding).
- Derivation: `~/Documents/Fano Heawood/submission_bundle 2/fano_heawood_finite_shape_theorem.tex`
  lines 1758–2003 (lem:determinant-character-normal-form,
  lem:residual-determinant-obstruction, cor:charged-readouts,
  cor:determinant-v-polynomials) + surrounding tower/deck sections (640–760,
  1735–1756).
- Parent program honesty flags: `mathematical_dependency_audit.md`,
  `proof_certificate_ledger.md` (same bundle).
- Converged program spine: the converged-paper THEOREMS.md (pre-vendoring, outside this repo).
- Script: `sibling_menu.py` (this dir) — 14 named checks, ALL_CHECKS_PASSED,
  exact sympy arithmetic.

## Q1 — Canonicality of each ingredient in the CONVERGED program

### 1a. The tower "S4 = point stabilizer" with quotient line P^1(F_3)

**Registration phrasing is WRONG as stated; the underlying objects are
half-canonical.** THEOREMS.md Prop 4.1 gives G_p ≅ S4 as the POINT
STABILIZER in PSL(2,7) — a subgroup of G. The derivation's tower is
Aut(P^1(F_3)) = PGL_2(F_3) ≅ S4 — the automorphism group of the conductor
QUOTIENT LINE, a different instantiation of the abstract group S4.
THEOREMS.md never identifies the two and never mentions PGL_2(F_3), the
automorphism tower, determinant channels, Std, or V_A/V_S at all (grep:
zero hits). What IS canonical in the converged spine:

- The quotient line exists: Thm 7.1 "conductor pullback = ⟨2c15*+c17*,
  2c12*+c13*⟩ ⊕ ⟨τ⟩, dim W/C_cond = 2 = the quotient line."
- GIVEN the line, Aut(P^1(F_3)) ≅ S4 ⊃ PSL_2(F_3) ≅ A4 is classical
  mathematics — forced, no choice.

But the conductor plane C_cond feeding the line is itself graded by the
parent's dependency audit as "Readout route ... not forced by rational
boundary cohomology alone" (now backed by a support-minimality lemma, so
semi-canonical). And the decision to READ OUT the tower's representation
theory as the charged determinant layer appears nowhere in THEOREMS.md —
it is old-draft Paper II material only.

**Verdict: quotient line canonical (Thm 7.1); tower automatic given the
line; "tower = point stabilizer" NOT a converged-program identification;
tower-as-determinant-readout is a route, per the parent's own ledger
("Route theorem plus obstruction").**

### 1b. The charged deck subgroup C ≅ C3

**Under-defined in the derivation document itself.** The phrase "charged
deck subgroup" first appears at tex line 1760 ("Let C ≅ C_3 be the charged
deck subgroup") with NO prior construction; earlier occurrences (644, 704)
are only "charged deck route/layer". The plausible intended reading: the
Coxeter return is regular unipotent mod 3 (THEOREMS.md Thm 7.1); its image
on the 2-dimensional quotient line is an order-3 unipotent of PGL_2(F_3),
i.e. a 3-cycle on the four points — an A4-element. Mitigation: all four
C3's of A4 are conjugate (in A4 and in S4), and determinant-channel data is
conjugation-invariant, so WHICH C3 is immaterial. But the derivation never
proves the return actually maps onto such a C3, and THEOREMS.md contains
no C3-on-the-quotient-line statement. The prime 3 itself is well motivated
(the charged/colour sector is 3-primary throughout the converged program).

**Verdict: canonical up to conjugacy IF the return-image reading is
supplied; that reading is missing from both the derivation document and
the converged spine. One of several conjugate copies — harmless; the
missing construction — a real gap, not a smuggle.**

### 1c. The typed lattice Z e_q ⊕ Z e_r

Pure bookkeeping used only to state the obstruction lemma ("monomial in q
and r"). Not in THEOREMS.md. Innocuous as a definition, but note: it
PRESUPPOSES the two types, i.e. it encodes the typing rule rather than
justifying it.

### 1d. "Scale-free regular C3-fibre determinant norm"

The one genuinely solid notion: r = det(1−qg) over a regular C3-fibre
= (1−q)(1−qω)(1−qω²) = 1−q³ is literally the determinant — no convention,
no scale. "Scale-free" = no continuous normalisation enters. Canonical
given C3 and q. (q itself is the converged program's Salem root, Thm 7.1 /
Prop 7.2 — canonical.)

### 1e. THE TYPING RULE (the crux)

Rule as used: in channel Λ of group G ∈ {A4, S4}, decompose C[G] into
|G|/3 regular C-copies; the k copies lying in the Λ-isotypic part
("accounted") contribute q³ EACH; the remaining m−k contribute r each;
output q^{3k} r^{m−k}.

- orientation channel @ A4: k=1, m=4 → (3,3);
- Std @ S4: k=3, m=8 → (9,5). (Verified exactly; script checks.)

**Is it forced? NO — by the parent program's own written admission.**
Three independent honesty flags:

1. `mathematical_dependency_audit.md`, Paper II table: "Determinant modules
   and V_A,V_S polynomials | **Readout route** with exact character
   calculation plus residual obstruction."
2. Same file, "Remaining repair priorities" #2: derive a canonical finite
   principle for "... **determinant-channel typing** ..." — i.e. the
   authors list the typing rule among route data with NO canonical
   principle.
3. `proof_certificate_ledger.md`: "Determinant channels give V_A ... V_S
   ... | **Route theorem** plus obstruction."

Two specific unforced choices inside the rule:

(i) **Mixed-level accounting.** Orientation multiplicity is counted in
C[A4] (m=4) but Std multiplicity in C[S4] (m=8). Defensible reading: each
channel at its natural home — the orientation character CANNOT live at S4
(S4 has no ω-characters; at S4 level the orientation content becomes the
2-dim rep, which the obstruction lemma excludes), while the four-point
permutation channel belongs to the FULL automorphism group S4. But the
equally-available reading "all C-relevant accounting happens in A4, since
C ⊂ A4 and Std|_{A4} is still irreducible with the same restriction to C"
gives k=3, m=4 → **(9,1)**, not (9,5). Nothing in the converged program
adjudicates between these.

(ii) **Accounted copy ↦ q³.** Why does an accounted regular copy
contribute the monomial q³ (glossed "the three quotient-line q-weights in
a regular C-orbit") instead of its own determinant norm r? No derivation
is given; it is a type assignment. Variants: q per copy (q¹), per-orbit
counting (the line has exactly ONE regular C-orbit, so Std would give q³
total, not q⁹), endpoint-inclusive weight (q⁴), weight-and-norm (q³r).
Each changes the pair.

**What survives hostile attack:** the residual-obstruction lemma is a
genuine theorem (1+q+q² is provably not q^a(1−q³)^b — replayed exactly in
`sibling_menu.py`), sgn⊗Std genuinely duplicates Std on C, and V4/sign
channels genuinely carry no charged content. So "exactly two channels
UNDER THE STATED RULE" is correct and target-blind. What is NOT forced is
the stated rule itself.

## Q2 — THE HONEST SIBLING MENU

Skeleton held fixed (line + tower + C3 + r-alphabet), varying only choices
graded no-less-canonical than the chosen ones. Channel-pair menu (each item
= the ((a,b),(a',b')) pair an equally-canonical variant outputs):

| # | Variant | Pair | Provenance (one line) |
|---|---------|------|------------------------|
| S1 | CHOSEN: orientation@A4 + Std@S4, q³/copy, endpoint kept | ((3,3),(9,5)) | the derivation's route |
| S2 | Std counted at A4 level (C ⊂ A4; Std_A4 = Std|_{A4} irreducible, same restriction to C; k=3, m=4) | ((3,3),(9,1)) | strongest sibling; nothing in THEOREMS.md picks S4-level |
| S3 | q-weights per regular LINE-ORBIT (the line has one) instead of per isotypic copy | ((3,3),(3,5)) | the "per orbit vs per copy" axis named in the registration |
| S4 | q per accounted copy without the 3-orbit gloss | ((1,3),(3,5)) | copy-counting reading of the same sentence |
| S5 | endpoint (1−q) DELETED from the norm: r̃ = 1+q+q² | ((3,3),(9,5)) in (q,r̃) — same exponents, numerically different words | the "(1−q)-endpoint treatment" axis named in the registration |
| S6 | pair drawn from the route's own 3-term hierarchy {V_A, V_S, V_S/V_A}: (V_A, quotient) | ((3,3),(6,2)) | cor:determinant-v-polynomials outputs THREE words |
| S7 | ditto: (V_S, quotient) | ((9,5),(6,2)) | same |

Equally-canonical core: **N_core = 7**.

Outer ring (strained but recordable — a maximally hostile counter includes
them):

| # | Variant | Pair | Why strained |
|---|---------|------|--------------|
| S8 | endpoint-inclusive q-weight (all 4 points) | ((4,3),(12,5)) | contradicts the "regular orbit" gloss (fixed point isn't in the orbit) |
| S9 | accounted copies contribute weight AND norm | ((3,4),(9,8)) | double-counting; no reading |
| S10 | whole regular modules as channels | ((12,0),(24,0)) | not irreducible/character channels; degenerate pure-q |
| S11 | typing swap (accounted ↦ r, remaining ↦ q³) | ((9,1),(15,3)) | inverts the stated gloss |
| S12 | 2-primary deck (V4-type charged subgroup) | — no (q, 1−q³) pair | different alphabet; blocked by the converged program's 3-primary charged sector |

**Full hostile menu N = 12** (7 core + 5 strained). NOT menu items:
sgn⊗Std (proved duplicate), the S3-residual channel (proved non-monomial —
the obstruction lemma is real content), trivial/sgn channels (no charged
content). These exclusions are the route's genuine, target-blind theorems.

**Numerical side-fact (feeds V3):** at q = 1/λ (exact, 50 digits), of all
menu variants only S1 hits both observed windows; S2/S3 retain only the
(3,3)↔τ/μ hit; no other variant lands within 5000 ppm of any of μ/e, τ/μ,
τ/e (script output). Look-elsewhere over the menu therefore multiplies the
V3 joint probability by ≈ N = 12 (plus the registration's separate
permutation/inverse factors).

Note for V3: with PDG m_τ/m_μ = 1776.86/105.6583755 = 16.8170 this audit
reproduces +74.84 ppm on μ/e but −207.6 ppm (not −248.76) on τ/μ; the
registration's ±249 ppm window still contains it. V3 should pin the PDG
inputs and resolve the discrepancy (likely a different m_τ central value).

## Q3 — Target consultation in the DERIVATION document

Independently grep-verified (case-insensitive) over the full 4782-line tex:
ZERO occurrences of lepton, muon, electron, PDG, CODATA, neutrino, quark,
yukawa, flavour/flavor, mass, 206., 3477, 16.8. All "tau" hits are the
Singer torsion row τ. The document states (lines ~161–165): "Physical-shadow
comparisons, endpoint logarithmic normalisations, and residual mixing
selectors are not inputs to this paper and are not used as evidence for
any route." **CONFIRMED: the document is target-clean.**

**Hostile caveat (cannot be grepped away):** the same bundle's Paper III
ran charged-lepton physical-shadow comparisons
(`audit_lepton_ckm_forcing_spine.json`, physical-shadow diagnostics), and
the dependency audit names the exact failure mode: "Using later
charged-lepton comparisons as evidence for the route." Whether the typing
rule's two free choices (S4-level Std; accounted ↦ q³) were fixed BEFORE
or AFTER anyone saw that ((3,3),(9,5)) matches cannot be established from
the bundle — there is no freeze timestamp for the route conventions. The
correct treatment is the registration's own: assume the worst and charge
the full menu N to the statistic.

## The strongest smuggle case and its disposition

**Attack:** the pair (9,5) is reached from the a-priori-at-least-as-natural
(9,1) precisely by the two unforced typing choices (count Std in C[S4] not
C[A4]; accounted copy ↦ q³ not r), the parent program itself lists
"determinant-channel typing" as lacking any canonical principle, and lepton
comparisons existed in the same program — so the route could have been
selected from the sibling menu because it matched.

**Disposition:** partially rebutted, remainder conceded to the statistic.
Rebuttal: (a) the mixed-level reading has independent internal coherence —
the orientation character provably cannot live at S4 level, so "each
channel at its natural home" is a coherent principle, not an ad-hoc patch;
(b) the route's exclusions (residual obstruction, sgn-twist duplication)
are genuine theorems proved with no reference to targets; (c) the
derivation document itself is verifiably target-clean. Concession: none of
(a)-(c) pins the typing rule; contamination of the SELECTION cannot be
excluded, so V3 must multiply by the honest menu (N = 12, core 7) plus its
own permutation/inverse look-elsewhere. If the joint statistic survives
×12, the observation stands as a derived-but-route-conditional shadow; the
registration's SHADOW-RECORDED wording cap ("derived exponents, unforced
level-assignment") is exactly right and MUST retain "unforced".

## Structured verdicts

- Route canonical? **mostly-canonical-with-noted-choices** — objects
  (line, tower-given-line, C3 up to conjugacy, r = det, q = Salem)
  canonical; the typing rule and the Std level-assignment are unforced
  route conventions by the parent program's own audit; C_cond
  semi-canonical (support-minimality lemma, still a named route).
- Sibling menu: N = 12 (equally-canonical core 7), list above.
- Derivation document target-clean: CONFIRMED (independent grep);
  route-SELECTION blindness: NOT ESTABLISHABLE — charged to N.
- Script: `sibling_menu.py`, 14 named checks, ALL_CHECKS_PASSED.
