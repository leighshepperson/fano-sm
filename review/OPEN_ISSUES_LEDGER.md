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
