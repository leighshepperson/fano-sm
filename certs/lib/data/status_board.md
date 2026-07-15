# PRIZE LEDGER — wave 1

Binding rules: see CONTEXT.md (identical discipline to ../synthesis). No
computation before registration. All artifacts under
prize/investigations/<id>/ (primaries), prize/twins/<id>/ (blind twins),
prize/certs/ (PROVEN certs), prize/waves/ (wave reports).

## Wave-1 registrations

### P1 — generation-shape forcing — REGISTERED (adjudicated)

The adversarial design round (3 designers → smuggle-auditor + tractability
skeptic each → adjudicator) returned REGISTRABLE. The **binding registration
text, verbatim, is [`registrations_P1.md`](registrations_P1.md)** (entered
before any P1 computation; commit-pinned paper spine 8fd2042). Headline
claims: **C-Z** — among finite multisets X over Irr(S(U(3)×U(2))) with
W ∪ X totally chiral and satisfying the descent congruence + the complete
integer anomaly layer, min D(X) = 10 with exactly one solution in the fixed
anchor, and W ∪ X = one SM generation (15 left Weyl states, no ν_R —
definitional cap recorded); **C-R** (branch-independent control) — the
program's internally proven mod-3/mod-2 arithmetic ALONE forces only the
mirror W̄ (D = 5): the honest cap made quantitative; **controls C-a/C-b/C-c**
— chirality necessity, anchor disclosure (the unanchored minimum is a D=11
colour-blind exotic, NOT a generation — anchoring at W is load-bearing and
is the frame's own demand), and the congruence-load-bearing test on the
simply-connected form. Exterior identity Λ^odd W ⊖ det W as independent
cross-check target. Convention group Ξ = {1, global conjugation}; single
χ/χ̄ bit.

### P2 — the duality-grammar theorem — REGISTERED

**Statement.** Duality parity is a consistent ℤ/2-grading across the
program. Odd: the H¹(𝒞;St) colour class; the colour character; the
dictionary D; c₃. Even: the H³(𝒞;St) anomaly class; the anomaly map Φ; the
Clifford centre ℤ[ζ₃] of the free layer; the free layer (det +1). All
canonical arrows between these objects are parity-equivariant. NEW
computations required: (a) the outer duality automorphism of G = GL(3,2)
(inverse-transpose composed with the canonical module identification
St∘ᵈ ≅ St) acts as −1 on H¹(G;St) = ℤ/3 — if the identification carries a
sign/scalar ambiguity affecting the H¹ action, that is a finding, record
it exactly; (b) the full composite H¹(Gal(𝔽₈/𝔽₂);ℤ[ζ₃]) → H¹(𝒞;St) →
H¹(G;St) is duality-odd at every stage; (c) the assembled parity table with
every verified arrow checked for equivariance.
**Success.** (a) = −1 canonically (or the ambiguity precisely characterized
and quotiented), (b) all-odd, (c) table complete and consistent → theorem
statement + cert.
**Refute.** (a) = +1, or any arrow parity-breaking: the grammar fails AT
THAT ARROW — record which (informative negative; partial tables allowed
with the break documented).

### P3 — the order-3 glue action — REGISTERED

**Statement.** Determine the canonical module structure of the II/IV weld
glue Γ = T/(K_f ⊕ K_c) ≅ (ℤ/3)² under ⟨w, S₃⟩ together with the linking
data inherited from the discriminant forms, and decide whether a CANONICAL
(basis-free, natural) w-equivariant isomorphism exists from a
colour-derived 𝔽₃-module — St^Σ/p₃St^Σ with its Frobenius action, or the
H¹ torsion residue — onto a canonical subquotient of Γ (e.g. the w-fixed
line, or the image of the (ζ₃−1)-torsion of A_{K_c} in Γ).
**Success.** An explicit natural map with a naturality argument (all
choices quotiented by documented convention orbits), twin-checkable.
**Refute / NUMEROLOGICAL.** Every candidate map requires an undocumented
basis choice; only cardinalities match. (Descriptive layer — the full
⟨w,S₃⟩-module and linking-form data of Γ — is deliverable regardless.)
BLOCKED allowed with ingredient named.

### P4 — the flavour gate: K₍₃₎ inside the 3-division field of the X(7) CM curve — REGISTERED

**Statement.** Let E be the conductor-49 elliptic curve with CM by the
maximal order of K = ℚ(√−7) (j = −3375; Jac X(7) ~ E³; K(E[3]) is
isogeny-class-invariant here since the isogenies have degree 7, coprime
to 3). Claim: K(E[3]) contains the ray class field K₍₃₎ = M_L (B8, PROVEN)
canonically, with ψ realized as an explicit character of Gal(K(E[3])/K)
via the CM action — i.e. the free layer's arithmetic lives inside the
3-torsion of the Klein-quartic Jacobian. This is B8's named follow-up and
the gate to any honest flavour claim.
**Test.** Build E exactly (verify conductor 49 and CM by disc −7); compute
the 3-division polynomial and the field K(E[3]) exactly (abelian over K by
CM); decide containment of M_L (the D₄ closure of the Salem quartic —
defining polynomials, discriminants, subfield lattice, exact isomorphism
tests); identify the character by Frobenius comparison at split primes
p < 10³ (Deuring: a_p(E) = φ(𝔭) + φ̄(𝔭)) against the B8 ψ tables
(../synthesis/bridges/b8/ap_table.json is allowed input).
**Success.** K₍₃₎ ⊆ K(E[3]) with an exact character identity, all choices
in documented convention orbits. **Gate opens**: flavour registrations
become admissible in later waves.
**Refute.** K(E[3]) ∩ M_L = K(√−3) only (the trivially-shared cyclotomic
part), or the character identity fails at any split prime.
**BLOCKED** if the field arithmetic genuinely exceeds sympy (name
pari/cypari2 with the precise computation needed).

### P5 — PG(6,2) forward predictions — REGISTERED

**Statement** (all predictions fixed now, before computation, from the
PROVEN family machinery). For PG(6,2) (G = GL(7,2), Singer C₁₂₇, Frobenius
C₇): (i) the Singer-sector module M^Σ has H¹(C₇; M^Σ) ≅ ℤ/7 (single copy,
SNF collapse) — the mint is ℤ/7; (ii) rank M^{N(Σ)} equals the B5-lemma
value (#Frobenius orbits on nontrivial classes − norm correction),
computed independently both ways, and is NONZERO (the Singer normaliser IS
a fixed sector: 2⁶−1 = 63 > 7, so the anomaly-carrier isolation FAILS —
Fano stays unique); (iii) 4d-invisibility: C(7,3) = 35 ≡ 0 mod 7 and the
centre-detection degree is 2·7 = 14 ≠ 6 (instance checks on explicit
weight systems); (iv) the B6 iff extends: 2⁷:GL(7,2) perfect and
M(L₇(2)) = 1 (citation-grade row as in B6), so no partner at n = 7.
**Success.** All four as predicted (out-of-sample validation of the family
machinery). **Refute.** Any prediction fails — program-level alarm on the
PROVEN family results; escalate, do not paper over.

## Wave-2 registrations — REGISTERED (adjudicated; verbatim text in [`registrations_wave2.md`](registrations_wave2.md), binding)

- **F1 — flavour-side infrastructure.** VERDICT DECLARED AT REGISTRATION: no
  honest forced flavour map exists yet; F1 is that refusal made precise —
  three-pronged no-map theorem ((i) E³ has no canonical factor choice, killing generation-labelled
  observables; (ii) NEW Lemma D0: End_{PSL(2,7)}(H⁰(X(7),Ω¹))⊗ℚ = K acting
  by scalars — closes the sorted-spectrum/Koide loophole; (iii) discreteness
  kills continuous parameters), plus five deliverables: D1 the choice-free
  dictionary of gate-minted currency (corrected tower; unit groups,
  regulators, class data of L, M_L, K(E[3])), the Stark ledger (a NEW forced
  arrow — the program's first canonical continuous-number generator), the
  {3,7} fence, the frozen bar any future F2 flavour claim must clear (both
  missing functors exhibited choice-free BEFORE targets), and the explicit
  17+12√2 exclusion.
- **W2-a — twisted-structure completion (ν_R clause; prize-relevant).**
  Gate satisfied (P1 CONFIRMED). Pre-lemma L-T1: no internal weld realizes
  the twist (Spin-ℤ̃₆-internal reading terminally vacuous — 4 ∤ 6, recorded
  as a same-number trap); the twist is an honest IMPORT; then the mod-16
  question posed correctly.
- **W2-b — ambient-frame completion / frame-relativity (SU(5)).**
  Zero-prediction-credit disclosure up front (5̄⊕10 is classical folklore,
  verified at triage); success weight rests on the frame-relativity clauses,
  two hand lemmas (incl. the global lift lemma G′ = SU(5) exactly), the open
  cell, and the blind twin.
- **W2-c — weld quadratic naturality (sacrificial slot, low priority).**
  P3's recorded L1 REJECTED as unfalsifiable (𝔽₃-line tensor squares are
  canonically trivial); replaced by the −I-immune two-layer registration
  (anti-isometry naturality at the p₃-radical level).

### Wave-2 round-1 adjudication (iteration 4, 2026-07-11)

- **F1 COMPUTED-SUPPORTED 273/273 (twin pending).** The no-map theorem is
  precise (noncanonical-choice pin; NEW Lemma D0 hand+cert — commutant = K by scalars,
  Koide loophole closed; discreteness). **The Stark ledger landed:
  L′(0,ψ) = log λ EXACTLY — the Salem number is an L-function derivative.**
  Stark unit ε_S constructed (minpoly x⁸+36x⁶+270x⁴+4131x²+729, generates
  K₍₃₎, (ε_S) = P₃³), decided float-free: ε_S ∉ Salem-orbit group (parity
  proof), ε_S² inside, index exactly 2, λ primitive. Dictionary certified
  (bnfcertify: h(L) = h(M_L) = 1; O_L^× = ⟨−1,λ,1+λ⟩ index 1; regulators to
  50+ digits; Chowla–Selberg α = 1 EXACT). **17+12√2 killed BY THEOREM**:
  the tower's quadratic-subfield census is exactly {−3,−7,21}; ℚ(√2)
  (ramified only at 2) is excluded, and 17+12√2 = (1+√2)⁴ is a Pell-unit
  power — D5 quarantine adjudication terminal NUMEROLOGICAL. Frozen bar
  (D4) enumerations committed with exact constants; nearest word to any
  target at chance level. Instrument note: cypari2 pre-authorized, Zimmert
  bound NOT load-bearing (rule honoured by not using it).
- **W2-a MIXED 80/80 (honest single-ingredient block).** Pre-lemmas L-T1
  (no internal weld realizes the twist; Spin-ℤ̃₆-internal terminally
  vacuous; canonical anchor X = 5(B−L)−4Y) and L-T2 (the P1 winner fails
  every Spin-ℤ₄-type twist) at hand+cert grade. Headline: **min D = 11
  exact and full-list-valid; the canonical certified minimizer is P1's
  generation PLUS the restored singlet slot** — W∪X = Λ^odd W
  subtraction-free, det W slot restored, i.e. exactly the ν_R-shaped
  completion. BLOCKED (named, decisive): the per-irrep reduction of the ℤ₄
  leg c₁(U(3))²η′ of TP₅ on the /ℤ6 global form (group/generator published
  — Wan–Wang 1910.14668 §3.4; the per-irrep functional is not). That single
  ingredient decides uniqueness at D = 11 and whether "an odd-twist
  G-singlet is FORCED" — recorded T4-pending, never sold as forcing;
  discriminating test instances recorded in NOTES.md.
- **W2-b COMPUTED-SUPPORTED 86/86 (twin pending).** min D = 10 unique
  X′ = Λ³W′ = 10̄; **restriction is a morphism of forcing problems**
  (res(5) = W, res(10̄) = X label by label; min-10-twice is an identity via
  res∘Λ³ = Λ³∘res); unanchored ambient minimum D = 15 = exactly the
  generation Ξ′-orbit; the P1 exotic is UNREACHABLE from the ambient
  (5-line span lemma) — "menu not count" now two-sided and quantitative;
  mod-5 shadow does not factor through anomalies (no program alarm). Lead
  quarantined: sharp boundary of the res-morphism domain at D = 25.
- **W2-c primary errored** (output-size API failure, no verdict, no on-disk
  work) — rerun launched with a compact-verdict instruction.

### Wave-2 round-2 adjudication (iteration 5, 2026-07-11)

- **F1 → CONFIRMED** (twin 167/167 blind: independent Hecke-character
  L-computation with rigorous tails + pari lfun cross-check to 3.5e-91;
  Stark relation at all four characters, residuals ≤ 4.5e-131; **the exact
  chain for L′(0,ψ) = log λ closed** — Kronecker height-gap pins ε_S up to
  torsion; exactness conditional ONLY on Stark's proven imaginary-quadratic
  theorem + Dirichlet CNF; precision correction recorded: "e = 6" in the
  Stark formula is |μ(M_L)|, the ramification index is 4).
- **W2-a → CONFIRMED-core / BLOCKED (named) on the forcing sentence**
  (twin 69/69: L-T1/L-T2 exact; census 45,754 matches under the
  instance-labelled reading — definitional note, multiset quotient 9,884;
  min D = 11 independent engine, zero UNDECIDED, both anchor-orbit points
  and both η conventions; Pell certificate rederived; subtraction-free
  exterior identity confirmed). The ν_R-forcing question remains T4-pending
  on the one named unpublished bordism functional.
- **W2-b → CONFIRMED** (twin 48/48, deliberately different methods:
  symbolic anomaly ratios, certified Weyl band bound, certified span lemma;
  convention finding: res(5) = W literally with 6Y = diag(2,2,2,−3,−3),
  global conjugation the only genuine fork).
- **W2-c (rerun) → MIXED, quadratic layer terminal.** Base layer L2
  UPGRADED to theorem-with-hand-proof (157/157): the glue is the graph of a
  w-equivariant anti-isometry between the p₃-radicals, A_f ≅ O_L/p₃³,
  A_c ≅ ℤ[ζ₃]/p₃ ⊕ ℤ[ζ₃]/p₃³, positions via (w−1)T* ⊆ T + surjectivity +
  order count — mandatory blind twin launched. Quadratic chain: the
  registered REFUTE branch fires orbit-wide (lift ambiguity moves the
  composite; target 3A_c unreachable; the composite is well-defined exactly
  MODULO 3A_c — the target line IS the lift-ambiguity torsor and the
  residue is −I-flipped: the P3 obstruction conserved one level down);
  clause-(iv) collapse PROVEN (outcome space {0,+1}), capping any repair at
  NUMEROLOGICAL-DEGENERATE. All invariants (β_f, β_c, q_f, q_c) = 0,
  recorded honestly as consistency data with base rates.

### Wave-2 CLOSED (iteration 6, 2026-07-11)

- **W2-c base layer → CONFIRMED/PROVEN-track** (twin 216/216 blind, fresh
  rebuild incl. A'Campo cross-check: all six claims; the ANTI orientation
  decisively confirmed — the isometry fork provably fails, q_f multiset
  {0³,(2/3)⁶} vs q_c {0³,(4/3)⁶}).
- All four wave-2 registrations terminal. Wave twin totals: 500/500 blind
  checks, zero contradictions. Consolidated cert: certs/cert_wave2.py
  (running at close; grades in its docstring — Lemma D0, fence, L-T1/L-T2,
  global lift + morphism, base-layer anti-isometry at PROVEN; Stark
  identity PROVEN-conditional on Stark's proven imaginary-quadratic
  theorem). Report: waves/wave2_report.md.
- F1's frozen-bar block (D4: enumeration constants, criterion B(i)-(vii),
  re-entry clauses) is incorporated into this ledger BY REFERENCE from
  investigations/f1/NOTES.md §LEDGER-ready — binding for any future F2.

Rejected at wave-2 adjudication (recorded): any direct numerical flavour
claim including 17+12√2 (no forced map — three-pronged argument); all three
F1 designs in unrepaired form (one leaned on a nonexistent script, one had a
broken cert route with a built-in false alarm, one a provably false tower
chain — all caught by the audits); L-nuR as originally worded (trebly
ill-posed); the unauditable coincidence-count calibration.

## Wave-3 registrations — REGISTERED (adjudicated; verbatim in [`registrations_wave3.md`](registrations_wave3.md), binding)

- **W3-a — the per-irrep ℤ₄ η-functional on the /ℤ6 form** (prize-decisive:
  adjudicates the ν_R sentences S-i/S-ii/S-iii). Propositional statement;
  frozen decision set D* (family-level closed forms mandatory); splitting-
  robustness pre-lemma gate; Route 0 literature audit with pre-declared
  downgrade; Route A-even (product generators) + A-odd (lens-space crux,
  BL-1/BL-2 gates); Route B cross-check only with frozen disagreement
  protocol; freeze-then-evaluate (any post-evaluation convention change
  VOIDS the run); coincidence calibration before derivation; the on-disk
  candidate registered as HYPOTHESIS H-T4 whose truth the derivation
  decides; both directions of S-ii are success; fallback ladder to
  BLOCKED-expert-consult with a frozen problem statement.
- **W3-b — the Stark 2-layer and regulator ledger** (secondary, zero prize
  credit disclosed; must not displace W3-a resources). AMPUTATION CLAUSE:
  the "weak sector = Stark index 2" bridge is rejected AT REGISTRATION as a
  same-number trap (shared cardinality only; the program is a 2-minefield);
  survives only as quarantine text with a functor-shaped re-entry bar.

- **W3-c — charged-lepton determinant-word bar adjudication** (registered
  2026-07-12; author-proposed observation: masses ∝ (D₍₉,₅₎, D₍₃,₃₎, 1)
  with D₍a,b₎ = q^a(1−q³)^b, q = 1/λ, matching PDG ratios at +75/−249/−174
  ppm — verified in-session). Adjudicated against the F1-D4 null model
  FROZEN BEFORE the proposal. Verdict grades pre-registered
  (SHADOW-RECORDED / GRAY-ZONE / NUMEROLOGICAL); exactness already refuted
  by measurement precision; HARD CAP: no outcome upgrades to a flavour map.
  **ADJUDICATED (iteration 9): NUMEROLOGICAL, terminal, mechanical** —
  63/63 checks. T1: ppm reproduced to 8 s.f.; μ/e at 3.4×10³ σ_exp
  (exactness refuted), τ rows at 3.4–4.9 σ_exp. T2: the words are OUTSIDE
  the frozen grammar at ideal level (theorem: frozen words have even
  v_P₃; R1 needs (−6,0), R2 has v_P₃ = −9). T3 decisive: under the minimal
  documented extension, the joint expected count of word-pairs at the
  observed precisions is **E = 272.7** (enumeration finds 276 actual
  pairs; nearest menu words get 10–475× closer than the proposal's
  misses); even the unextended bar gives 2.83 — vs the 0.1 NUMEROLOGICAL
  threshold. Margin 2700×: no twin needed, no recount can cross it. The
  author's own 2-letter sub-grammar would give 1.0e-4 — RECORDED and
  INADMISSIBLE (post-hoc bar redesign). RE-ENTRY CONDITION on the record:
  a registered derivation forcing the (3,3)/(9,5) determinant shape from
  the program BEFORE consulting targets (i.e., meeting the F2 bar) would
  reopen the question with the sub-grammar statistic legitimately in play.
  **RE-ENTRY EXECUTED (W3-c-R, 2026-07-12): verdict upgraded to
  SHADOW-RECORDED.** The author located the old-draft derivation
  (fano_heawood_finite_shape_theorem.tex, target-blind document, 2026-07-08):
  the quotient-line tower's two scale-free regular C₃-determinant channels
  give exactly (3,3) and (9,5) with an exhaustiveness obstruction lemma.
  V1 SOUND 46/46 (fresh code; every character-theoretic step exact; the
  typing rule flagged as convention). V2 smuggle audit:
  mostly-canonical-with-noted-choices — the typing rule is NOT forced
  ((9,1) an equally natural sibling), selection contamination unfalsifiable
  from the bundle, so the FULL sibling menu N = 12 was charged (×4
  permutation/inverse conventions = 48 trials). V3 mechanical statistic
  26/26: joint probability 1.676e-5 × 48 = **E = 8.04e-4 < 0.01 →
  SHADOW-RECORDED** (robust: stays SHADOW under N×10; flips to GRAY only at
  N ≥ 597). Ledger wording (maximum permitted): "dimensionless
  charged-sector mass-ratio shadow — derived exponents, convention-graded
  typing rule, unforced level-assignment." Caveats attached verbatim: μ/e
  remains a 3.4×10³σ near-miss (no identity claim); no radiative-correction
  story; HARD CAP unchanged — no flavour map, the F2 functor bar is NOT met
  by this route (dimensionless words, not a mass functor).
  **NEUTRAL RE-ENTRY (W3-c-N, 2026-07-12): GRAY-ZONE, E = 0.0766 — exact
  number recorded, no adjective.** V1 SOUND 32/32 (thm:neutral exact:
  incidence NN^T = 2I+J → transverse norm 2 → Pell unit → 17+12√2 =
  (1+√2)⁴). V2 audit (31/31): the half-transfer machinery is a PROVEN
  NO-OP — the theorem reduces to "the square of the totally positive Pell
  unit of ℤ[√2]"; the load-bearing unforced step is norm-2 → ℤ[√2]; k = 4
  IS pinned within the route; menu N = 13, only the claimed word in-band;
  the S₃/null-direction identification is EMBEDDING-CHOSEN (all four
  ℙ¹(𝔽₃) points conjugate — parent's own obstruction lemma). V3 (22/22):
  target at +0.47σ inside the NuFIT 6.0 NO band; E = 0.0766 → GRAY-ZONE,
  **honesty clause verbatim: the grade is driven by the ~3% band width
  (a consistency test, not a ppm test; best case a ~1-in-13 coincidence),
  is NOT robust (defensible estimators span 0.061–0.22, straddling the 0.1
  line), and SHADOW-RECORDED is unreachable under every reading.**
  FENCE-SCOPE CLARIFICATION: the F1 fence killed 17+12√2 as a
  CHARGED-tower word and STANDS; the neutral route mints it from the
  incidence form, outside the fence's scope.
  **STRUCTURAL PREDICTION (recorded regardless of grade — the falsifiable
  content):** one null direction ⇒ m₁ ≈ 0, normal ordering ⇒ Σm_ν =
  0.0588 ± 0.0002 eV, vs DESI DR2 Σm_ν < 0.064 eV (95% CL) — **ALIVE with
  ~0.005 eV headroom; minimal-IO (0.099 eV) already cosmologically
  excluded.** Falsified by: an IO determination (JUNO/DUNE/HK); a robust
  Σm_ν detection ≳ 0.07 eV; m_lightest ≳ 10 meV; or a bound < 0.059 eV.
  Caveat: the null-direction identification is embedding-chosen (V2), so
  the prediction is route-level, not theorem-level.

### Wave-3 CLOSED — FINAL STATES (iteration 13, 2026-07-12)

- **W3-a — COMPUTED-SUPPORTED (final; one grade below CONFIRMED, honestly).**
  Primary 61/61: the per-irrep ℤ₄ η-functional DERIVED (odd generator
  constructed in-session; two routes agreeing exactly; freeze-then-evaluate
  honoured; both prior candidates REFUTED — the derivation contradicted its
  own on-disk hypothesis, strong evidence against confirmation bias).
  Payoff sentences at CONDITIONAL grade, capped wording verbatim: S-i
  min-D = 11 uniqueness; S-ii **the odd-twist G-singlet is FORCED across
  all minimizers UNDER THE IMPORTED twisted structure** (never "the frame
  forces ν_R"); S-iii unique surviving twist orbit = the SO(10)-spinor
  decoration (1,1,1,1). MANDATORY BLIND TWIN: five attempts failed on
  systematic infrastructure grounds (output-token overflow with zero disk
  work ×4; the final scoped attempt returned honest BLOCKED — the
  firewall-allowed files genuinely do not pin the six-generator menu, which
  is novel unpublished data living in the primary's frozen block; its
  candidate-reading note AGREES with the primary's refutation of the
  candidate). Verification path: the frozen S0 expert-consult statement
  (investigations/w3a/S0_expert_consult.md) — a bordism specialist can
  check the generator construction and closed form directly. cert_wave3.py
  re-executes the full primary suite clean.
- **W3-b — CONFIRMED** (twin 99/99; regulator ledger exact; c = 2 =
  f(P₃|3) proven independent of the S-unit index).
- **W3-c — NUMEROLOGICAL, terminal** (E = 272.7; re-entry = the F2 bar).

Wave totals: primaries 254 checks; twins 99 + 36 (scoped partial); zero
contradictions where verification ran. Lab-wide across three waves:
~1,510 primary checks, ~977 twin checks, ZERO twin contradictions.

Rejected at wave-3 triage (recorded): **L-d25** — computed-before-
registration (the floor 25, the failing Ξ′-orbit, and the Sym²-vs-Λ²
mechanism are already on disk in w2b/NOTES.md §5; ledger rule 1 bars
registering known outcomes as tests; recorded as a documentation note,
not a wave slot); **L-l3** — fatally flawed, the −I obstruction in a third
disguise, PROVABLY (two-branch no-go recorded; the corridor is closed).

## Quarantine (standing)

- 17+12√2 neutral-gap flavour target — GATED behind P4 twin confirmation;
  P4 primary PASSED (gate provisionally open), so a flavour registration is
  admissible in wave 2 ONLY IF twin-P4 reproduces, and then only under the
  strictest same-number discipline.
- P1 rejected universes (design-round adjudication record): windowed
  tensor-power universe (window depth reverse-engineered); shape-quotient
  arena as primary (well-order-dependent); unanchored integer arena as
  primary (provably NOT generation-shaped — D=11 colour-blind exotic wins);
  ambient-U(W)/SU(5) universe (Definition F frozen; named follow-up);
  branch-(i) two-object universe as primary (no hypercharge — covered at
  residue level by C-R); any curated/dimension-capped/SM-adjacent menu
  (anti-smuggling rule).
- Named follow-ups from P1 conditioning stack: SU(5)-ambient completion
  question; twisted Spin-ℤ̃₆/mod-16 reading (would alter the ν_R clause).
- (P3 lead) tensor-square lead recorded in investigations/p3/NOTES.md.
- (P2 lead) structure theorem: duality fixes Gal(𝔽₈/𝔽₂) pointwise and acts
  on St^Σ ℤ[ζ₃]-linearly by −ζ₃ — twin-checkable, promotes with twin-P2.

## Wave-1 round-1 adjudication (iteration 1, 2026-07-11)

- **P4 SUPPORTED 109/109 — THE FLAVOUR GATE OPENS (pending twin).** The
  splitting field of the 3-division polynomial of the conductor-49 CM curve
  EQUALS M_L = K₍₃₎ (two independent routes); the Salem generator is
  literally a 3-torsion coordinate: λ = (4+12x₀+6x₀²−3x₀³)/7; K(E[3])
  abelian over K with Galois (O/3)ˣ ≅ C₈; character identity exact at all
  81 split p < 10³.
- **P2 MIXED 160/161 — sign discovery.** (a),(b) succeed: outer duality =
  −1 on H¹(G;St) (three routes; chain-level lift unique); composite odd at
  every stage. Registered even-column REFUTED at two entries: the
  coefficient-level H³(𝒞;St) class is duality-ODD (equal sign to colour;
  all six ℤ[ζ₃]-linear transports), and Φ carries odd weight — the composed
  SPT class in H³(BGal;U(1)) is fixed only because the two −1s CANCEL.
  Consistent with H4.2 (whose invariance statement lives at the composed
  level); the corrected grading: everything category-coefficient-side is
  odd, the even sector is {free layer, Clifford centre, composed SPT
  class}. Twin pending on the corrected grading.
- **P3 NUMEROLOGICAL — decided by PROOF, terminal.** −I is an automorphism
  of the entire weld datum fixing the colour object and acting as −1 on
  every canonical 1-dim subquotient of Γ, so any natural map satisfies
  m = −m = 0 in 𝔽₃. Sharp descriptive layer delivered: Γ ≅ ℤ[ζ₃]/(3) with
  w = ζ₃; the glue is the graph of a w-equivariant anti-isometry between
  the p₃-radicals of the two discriminant forms.
- **P5 SUPPORTED 169/169 (pending twin).** All four out-of-sample
  predictions hold: single ℤ/7 mint; rank M^{N(Σ)} = 8 ≠ 0 both ways (Fano
  stays the unique isolated carrier; control row 0/2/2/6 reproduced);
  4d-invisibility; perfect + M(L₇(2)) = 1 ⇒ no partner at n = 7.

## Status board

| id | state |
|---|---|
| P1 | **CONFIRMED** (primary 119/119 + blind twin REPRODUCED 61/61 from a claims-only spec: independent SNF-lattice enumeration + second banded brute-force path; census 346/832 exact match; BONUS margin: nothing at D = 11, 12 either; all controls and convention forks reproduced; structural finding: every sub-10 shape dies because the linear layers pin the lone 3̄ to the anchor's vector-like partner — CHIRALITY, not the cubic, is the operative exclusion). **PROVEN** (certs/cert_p1_generation.py passed: hand-proof material + full primary and twin suites re-executed clean). **The minimal totally chiral anomaly-consistent completion of the Fano multiplet is exactly one Standard-Model generation.** |
| P2 | **CONFIRMED** (twin 80/80 blind, fresh constructions: Δ rank-1 pinned, −1 on H¹(G;St) for all 168 realizations; 21/0 Frobenius-fixing transports; realized units = the minus coset {−1,−ζ,−ζ²} — precision note: plus units would give +1 but are unrealizable, as is −Δ; SPT class fixed via explicit (−1)·(−1) cancellation) |
| P3 | **NUMEROLOGICAL (terminal, proof-decided)** — descriptive layer delivered |
| P4 | **CONFIRMED — THE FLAVOUR GATE IS OPEN** (twin 77/77 blind: Vélu-quotient CM certification; split(ψ₃) = M_L by resultant root-bijection + NEW inverse identity x₀ = (−λ³+3λ²+3λ−2)/3; C₈ pinned both bounds; Deuring at all 167 good p < 10³; congruence a_p^θ ≡ a_p(E)²+p mod 3 at 81/81 split; all 8 unit classes covered) |
| P5 | **CONFIRMED** (twin 124/124 blind, own primitive polynomials 157/253: M^Σ rank 62 = ℤ[C₇]⁸ ⊕ ℤ[ζ₇]; ℤ/7 single; rank 8 both ways; control row 0/2/2/6; perfectness constructive) |
