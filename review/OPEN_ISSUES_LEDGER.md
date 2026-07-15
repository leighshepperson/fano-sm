# Open review ledger — Papers I and II

**Purpose.** This is the author-facing, recursive publication-review queue
for Papers I and II and their shared certificates.  It records open
mathematical, evidential, and editorial issues; it is not itself a claim of
correctness.

## Status and recursive closure rules

- **OPEN** — a specific concern requiring review.
- **ACTIVE** — the issue selected for the current pass.
- **BLOCKED** — a necessary source or author decision is unavailable.
- **CLOSED** — the stated repair, focused check, and adjacent re-read are
  all recorded below.  Closed entries remain for provenance.

At the start of every paper-affecting pass, select an OPEN or ACTIVE entry.
Trace each mathematical assertion back through its hand proof, imported
results, conventions, and finite certificates.  Record a new issue before
making a repair.  A closure requires a focused rerunnable check and a
re-read of the theorem that consumes the repaired statement.  If that
adjacent re-read exposes another defect, record it as a linked issue before
closing the parent.  Reopen an entry whenever one of its stated inputs
changes.

## Current queue

### MATH-001 — Paper I cyclotomic rigidity proof compresses the decisive case split

- **Status:** CLOSED (2026-07-15).
- **Scope:** `papers/paper1/sections/sec3.tex`, Theorem
  `thm:colour-prime-rigidity` and its use in the Galois colour class.
- **Finding:** The proof obtains
  `n = product_{d|n,d>1} Phi_d(1)` and then says that induction “pins every
  factor.”  The conclusion is correct, but this does not display the
  argument distinguishing prime powers from integers with at least two
  prime factors.  That dichotomy is the theorem's central mathematical
  assertion and should be derived explicitly.
- **Required repair:** Give a direct cyclotomic-polynomial calculation of
  `Phi_n(1)`, including the prime-power formula and the mixed-prime case;
  retain the ideal-factorisation argument for the ramification statement.
- **Closure rule:** Verify the associated finite family certificate, reread
  the immediately following Galois-colour-class deduction, build and render
  the affected Paper I page, and record whether that reread opens a linked
  issue.
- **Resolution evidence:** The proof now derives the two cases using the
  prime-power cyclotomic polynomial and the quotient formula for
  `n=p^k m` with `m>1`; it also displays the unit factors that yield the
  ramification identity.  The focused family certificate passed 24/24.
  The Galois-colour-class deduction was reread on rendered pages 12--13 of
  a successful Paper I build and introduced no linked issue.

### WORD-001 — Paper I colour section uses informal production metaphors

- **Status:** CLOSED (2026-07-15).
- **Scope:** `papers/paper1/sections/sec3.tex`, opening paragraphs and
  Theorem `thm:colour-prime-rigidity`.
- **Finding:** Phrases such as “the entire geometric input,” “hands the
  Galois group,” and “minting mechanism” are more conversational than a
  submission-ready mathematical exposition.  They also overemphasise a
  single lemma without improving the stated logical dependency.
- **Required repair:** Replace them with precise descriptions of what the
  lemma supplies and what the cyclotomic construction proves, without
  changing the theorem's scope.
- **Closure rule:** Reread the edited introduction, the theorem, and the
  Galois-colour-class transition in the rendered Paper I page; confirm that
  the new wording preserves the declared-versus-proved distinction.
- **Resolution evidence:** The informal production metaphors have been
  replaced with descriptions of the geometric input and the cyclotomic
  construction.  The rendered theorem and its immediate consequence were
  reread on pages 12--13; the wording now preserves the same mathematical
  scope without rhetorical overstatement.

### MATH-002 — Paper II regulator proof leaves the conjugate quartic L-factor equality implicit

- **Status:** CLOSED (2026-07-15).
- **Scope:** `papers/paper2/sections/sec_stark.tex`, proof of Theorem
  `thm:regulator-ledger`, read with the ray-class character relation
  `psi o sigma = psi^3`.
- **Finding:** The proof writes
  `L'(0,psi)=L'(0,psi^3)=log(lambda)` and attributes equality of the two
  L-functions to “reindexing the ideal sum,” but it does not state the
  character relation or the norm-preserving conjugation bijection that
  justifies the reindexing.  The equality is a load-bearing factor in the
  leading-term calculation and should be explicit in the hand proof.
- **Required repair:** State the nontrivial automorphism of `K`, the
  relation between `psi` and `psi^3`, the bijection on ideals coprime to
  `(3)`, and the analytic-continuation step from the defining half-plane to
  the derivative at zero.
- **Closure rule:** Run the focused primary character and regulator routes,
  read the independent L-value route, then build and render the repaired
  Paper II page with its leading-term multiplication.  Record any linked
  issue from that adjacent read.
- **Resolution evidence:** The proof now names the nontrivial automorphism
  of `K`, the relation `psi o sigma = psi^3`, and the norm-preserving
  conjugation bijection on ideals coprime to `(3)`.  It derives the equality
  for `Re(s)>1` and invokes analytic continuation before differentiating at
  zero.  The primary character route passed 27/27, the regulator character
  route passed 26/26, and the independent L-value route passed 18/18.  Paper
  II built successfully; rendered page 39 was reread with the leading-term
  multiplication and yielded no linked mathematical issue.

### WORD-002 — Paper II Stark section uses promotional and transactional metaphors

- **Status:** CLOSED (2026-07-15).
- **Scope:** `papers/paper2/sections/sec_stark.tex`, especially the opening,
  the dictionary transition and definition, and the regulator-ledger lead.
- **Finding:** Terms such as “headline,” “Nothing conjectural enters,”
  “minted dictionary,” “currency,” and “denominated” are not appropriate
  for a publication-ready arithmetic paper.  They blur the distinction
  between theorem statements, the status of analytic inputs, and the role of
  the later no-map result.
- **Required repair:** Replace the metaphors with precise scope language:
  state the imported analytic hypotheses, describe the fixed inventory as a
  dictionary of quantities, and state its later use without commercial or
  promotional rhetoric.
- **Closure rule:** Reread the revised opening, definition, and regulator
  transition in the rendered Paper II pages; verify that all references and
  the exact/imported distinction remain unchanged.
- **Resolution evidence:** The opening now states the analytic inputs
  directly; the inventory is a dictionary of canonically specified
  quantities, and the regulator conclusion states its two logarithms
  without promotional language.  Pages 33, 36, and 39 were rendered and
  reread after a successful Paper II build.  References, convention-orbit
  qualifications, and the distinction between exact work and imported
  analytic results are unchanged.

### WORD-003 — Paper II gate scope remark uses workshop-style phrasing

- **Status:** CLOSED (2026-07-15).
- **Scope:** `papers/paper2/sections/sec_gate.tex`, Remark `rem:gate-scope`
  immediately before the Stark section.
- **Finding:** The sentence assigning later assessment to “the business of
  Section 8 and Appendix A” reads as internal workshop language.  The same
  scope limitation can be stated directly: the present theorem establishes
  arithmetic structure and makes no statement about flavour.
- **Required repair:** Replace the phrase with neutral publication prose,
  preserving the explicit non-derivability limitation and the references to
  the later assessment material.
- **Closure rule:** Build and render the gate-to-Stark transition; reread the
  revised scope remark and the first Stark paragraph to ensure that no
  flavour claim is strengthened.
- **Resolution evidence:** The scope remark now states that the theorem
  supplies no map to flavour observables and that later numerical
  comparisons are not used in the result.  Paper II built successfully; the
  rendered gate-to-Stark transition on page 33 was reread and preserves the
  arithmetic statement, its limitations, and the subsequent Stark setup.

### MATH-003 — Paper II V4 splitting family is not a conjugation torsor

- **Status:** CLOSED (2026-07-15).
- **Scope:** `papers/paper2/sections/sec_nomap.tex`, Proposition
  `prop:nomap-torsor` and its consequences; the live E3-splitting certificate
  and all Paper II occurrences of the term “torsor” for this family.
- **Finding:** The proposition calls the V4-defined splitting family a
  torsor under conjugation.  Its stated census has fourteen Klein
  four-subgroups in two `G`-orbits of seven, each with stabiliser
  `N_G(V4) isomorphic to S4`.  Conjugation is therefore neither free nor
  transitive, so “torsor” is false.  The needed conclusion is instead that
  the splittings form a noncanonical `G`-set with no `G`-fixed member; the
  outer Galois action exchanges its two orbits.
- **Required repair:** Replace the torsor assertion and all dependent scope
  language with the exact two-orbit/stabiliser statement, retaining the
  no-canonical-choice conclusion.  Update any live certificate narrative
  that states the contradicted torsor description.
- **Closure rule:** Run the primary E3-splitting route and its adjacent
  ray-class check; reread the no-map theorem that consumes the proposition;
  build and render the revised Paper II pages.  The linked Hurwitz issue
  below must be resolved before this item can close.
- **Resolution evidence:** The proposition, its consuming introduction and
  no-map theorem, and the dependent spectra certificate now say exactly that
  the V4-defined splittings form a noncanonical two-orbit `G`-set with no
  `G`-fixed member.  The live E3 certificate adds and passes the direct
  two-orbit/non-free action check; its full route passed 50/50 checks, the
  independent adjacent `PSL(2,7)` route passed 23/23, and the dependent
  scope route passed 8/8.  The repaired pages 47--48 and 51, plus the claim
  index row on page 63, were rendered and reread.  No dependent live text
  retains the false assertion; remaining uses of “torsor” either name the
  refuted preregistration or concern the unrelated lift ambiguity.

### MATH-004 — Paper II no-choice proof cites only the upper half of the Hurwitz argument

- **Status:** CLOSED (2026-07-15), resolved with MATH-003.
- **Scope:** `papers/paper2/sections/sec_nomap.tex`, proof of Proposition
  `prop:nomap-torsor`(iii), read with Definition `def:klein-data`(a).
- **Finding:** The proof says that `Aut(X(7))=G` “is Hurwitz's bound.”
  Hurwitz supplies only `|Aut(X(7))| <= 84(3-1)=168`; equality also requires
  the established order-168 Klein action `G <= Aut(X(7))`.  The conclusion is
  correct but the displayed proof omits this lower-bound inclusion.
- **Required repair:** State the order-168 inclusion supplied by the Klein
  data, apply Hurwitz's genus-three upper bound, and deduce equality from the
  common order.
- **Closure rule:** Verify the primary Klein-quartic data and an independent
  group-order route, then reread Proposition `prop:nomap-torsor` and the
  consuming no-map theorem after the MATH-003 repair.
- **Resolution evidence:** The proof now supplies both inequalities: the
  standard Klein action gives `G <= Aut(X(7))` with order 168, and Hurwitz
  gives the genus-three upper bound 168.  The primary E3 route confirms the
  order-168 action and passed 50/50 checks; the independent group-order and
  triplet route passed 23/23.  The proof and the consuming theorem were
  reread in rendered pages 47--48 and 51 after a clean Paper II build.

### CERT-001 — Paper II claim-index metadata cannot presently be regenerated

- **Status:** OPEN (2026-07-15).
- **Scope:** `certs/registry.py`, its declared root-level `SPINE.md`, and
  `papers/paper2/claim_index.tex`.
- **Finding:** The registry declares the root-level `SPINE.md` to be the
  single source of truth, but that file is absent from the working tree, so
  the registry fails before it can regenerate the claim index.  The corrected
  II-RAYCLASS-6 grade must therefore be patched in the current generated
  index, but the metadata source must be located or restored before this
  change can be considered reproducible.
- **Required repair:** Recover the tracked source of the registry metadata
  (or replace the registry contract with a tracked, documented source),
  regenerate both claim indexes, and confirm the emitted II-RAYCLASS-6 grade.
- **Closure rule:** Run the registry from a clean checkout and verify that
  its output is unchanged after a second run.
- **Investigation note (2026-07-15):** Complete local copies exist at
  sibling-workspace paths `../fano-papers/SPINE.md` and
  `../fano-papers copy/SPINE.md`, but they are frozen 334 KB metadata files
  whose `LAB-2.3` entry and index row still say `CLOSED: TORSOR`.  They are
  evidence for recovery, not a safe drop-in repair: the restored source must
  first incorporate the corrected two-orbit `G`-set verdict and the revised
  no-map scope before it can become fano-sm's tracked generator input.

### WORD-004 — Paper II no-map opening retains internal-program rhetoric

- **Status:** CLOSED (2026-07-15).
- **Scope:** `papers/paper2/sections/sec_nomap.tex`, especially the opening
  of Section 8 and the transition into the no-map theorem.
- **Finding:** Phrases such as “what the tower does not mint,”
  “physics-facing words,” “frozen admissibility bar,” and “the theorem
  consumes” sound like internal workshop language.  They obscure the exact
  mathematical claim: specified choice-free, target-independent routes to
  flavour observables are ruled out, not the subject matter itself.
- **Required repair:** Replace the project metaphors with direct, neutral
  mathematical prose, preserving the stated scope limits and all theorem
  dependencies.
- **Closure rule:** Reread the rewritten opening with Proposition 8.1 and the
  no-map theorem, build and render their transition, and record any further
  wording or scope issue found there.
- **Resolution evidence:** The opening now states the mathematical scope
  directly: three specified routes do not yield a map, and the terms for
  physical targets introduce no physical assumptions.  The later no-map and
  discreteness material likewise replaces “minted currency,” “spent,” and
  workshop-style project language with statements about fixed data,
  regulator outputs, recorded coincidences, and stated criteria.  A focused
  source scan found none of the identified metaphors.  Paper II built
  successfully; rendered pages 47, 50, and 51 were reread and are clean.

### MATH-005 — Paper II no-map theorem overstates its discreteness premise

- **Status:** CLOSED (2026-07-15).
- **Scope:** `papers/paper2/sections/sec_nomap.tex`, Proposition
  `prop:nomap-discrete` and item (iii) of Theorem `thm:nomap`.
- **Finding:** The proposition explicitly retains a continuous stratum,
  expressed through the fixed logarithms `log lambda` and `log epsilon`, but
  the consuming theorem says that “every minted quantity is discrete Galois
  data.”  That sentence is too strong and does not state the result actually
  proved.  The relevant conclusion is absence of a *tunable* continuous
  parameter: algebraic data are discrete, while the continuous outputs are
  fixed by the two regulator logarithms.
- **Required repair:** State this two-part conclusion in the proposition,
  theorem, and adjacent scope paragraph without weakening the no-parameter
  conclusion.
- **Closure rule:** Reread the proposition, its proof, and the consuming
  theorem; run the Stark regulator checks that establish the two-logarithm
  statement; build and render the repaired pages.
- **Resolution evidence:** Proposition 8.11 and Theorem 8.12 now distinguish
  discrete algebraic Galois data from continuous outputs fixed by
  `log lambda` and `log epsilon`; their conclusion is precisely that no
  tunable continuous parameter is supplied.  The primary regulator character
  route passed 26/26, and the independent regulator-lattice route passed all
  27 checks.  The proposition, proof, and consuming theorem were reread in
  rendered pages 50--51 after a successful Paper II build.

### WORD-005 — Paper I residue-layer definition repeats the mod-2 clause

- **Status:** CLOSED — false alarm (2026-07-15).
- **Scope:** `papers/paper1/sections/sec7.tex`, Definition
  `def:gen-layers`.
- **Finding:** The sentence introducing the Witten condition says “together
  with the mod-2 condition of Theorem ... , together with the mod-2
  condition,” immediately before the displayed formula.  The repetition is
  syntactically broken and obscures that this is the one explicitly stated
  Witten condition.
- **Required repair:** State the mod-3 dictionary condition once, then state
  the displayed mod-2 Witten condition once with its imported provenance.
- **Closure rule:** Reread Definition `def:gen-layers`, the shadow lemma, and
  the generation theorem; run the generation anomaly certificate and render
  the affected Paper I page.
- **Resolution evidence:** A line-numbered reread of the source shows one
  mod-3 sentence followed by one displayed mod-2 Witten condition; no
  manuscript duplication exists.  The apparent repetition came from an
  overlapped terminal transcript during the broad audit.  No source change
  was made for this item; the definition remains queued for the substantive
  anomaly-layer review.

### WORD-006 — Paper I generation section presents the anchor as if derived

- **Status:** CLOSED (2026-07-15).
- **Scope:** `papers/paper1/sections/sec7.tex`, the Section 7 opening and
  Proposition `prop:gen-anchor` with its later use in
  `prop:gen-exotic`.
- **Finding:** The section says that the “frame itself demands completion”
  after observing that `W` is anomalous.  Later, however, the paper correctly
  declares the anchor at `W` and minimality to be hypotheses.  The former
  phrase makes a modelling decision sound like a mathematical consequence.
- **Required repair:** Say that `W` motivates the anchored completion
  problem, while retaining the explicit statement that the anchor and
  minimisation are stipulated assumptions.
- **Closure rule:** Reread the completion definition, anomaly proposition,
  generation theorem, and anchor-removal control; render the affected Paper I
  pages and confirm that no assertion of derived physical necessity remains.
- **Resolution evidence:** The Section 7 opening now makes the completion
  conditional on the stated anchor and minimality hypotheses.  Definition 7.2,
  Proposition 7.7, Theorem 7.8, and the anchor-removal control were reread;
  each identifies the anchor as an imposed hypothesis rather than a derived
  consequence.  The focused generation route passed 18/18 checks.  A
  successful 70-page Paper I build was rendered and reread on pages 34 and 36;
  the direct Section 6 bridge conflict was recorded as WORD-007 before this
  item closed.

### WORD-007 — Paper I bridge into the generation section contradicts the anchor scope

- **Status:** CLOSED (2026-07-15), linked to WORD-006.
- **Scope:** `papers/paper1/sections/sec6.tex`, final paragraph before
  Section 7, read with the anchored-completion hypotheses in
  `papers/paper1/sections/sec7.tex`.
- **Finding:** The bridge says that the frame's “own consistency demand ---
  not any further choice --- poses the completion problem.”  This contradicts
  the Section 7 statement that anchoring at `W` and minimisation are declared
  hypotheses, and it makes the modelling choice appear derived.
- **Required repair:** State that the anomaly of the specified multiplet
  motivates the Section 7 problem, and identify the anchor and minimality as
  its explicit hypotheses.
- **Closure rule:** Reread the Section 6--7 transition together with the
  completion definition and generation theorem; rerun the focused generation
  check and render the transition page after the repair.
- **Resolution evidence:** The bridge now says that the anomaly of the
  specified multiplet motivates the next section and that anchoring at `W`
  and minimality are explicit hypotheses.  The focused generation route
  passed 18/18 checks.  The repaired Section 6--7 transition, Definition 7.2,
  and Theorem 7.8 were reread in the source and on rendered pages 32, 34, and
  36 of a successful 70-page Paper I build; no further derived-necessity
  wording was found in this dependency chain.
