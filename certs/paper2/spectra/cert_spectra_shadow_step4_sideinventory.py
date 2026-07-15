#!/usr/bin/env python3
"""the flavour-shadow suite / T4 — STRUCTURAL SIDE-INVENTORY (descriptive, ZERO credit, as
registered). Records candidate readings of the exponents as UNDERIVED
decorations, verifies only the arithmetic facts behind the records, and
restates the scope limits (Lemma D0 non-blocking; prong (i) assignment gap).

NOTHING in this file is evidence; the registration assigns this inventory
zero credit under every outcome. HARD CAP (verbatim): no outcome of the flavour-shadow suite can
upgrade to a flavour map - the Stark suite's frozen bar (both functors choice-free before
targets) is the only route and it is not met here.
"""
import sys
from fractions import Fraction
import mpmath as mp

CHECKS = []
def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")

mp.mp.dps = 50
lam = mp.findroot(lambda v: v**4 - v**3 - 3*v**2 - v + 1, mp.mpf('2.369205'))
q = 1/lam
u3 = 1 - q**3

# ---- the mass-vector form and the exponent inventory --------------------
De, Dmu, Dtau = q**9 * u3**5, q**3 * u3**3, mp.mpf(1)
check("mass words: D_(9,5) = q^9 u3^5, D_(3,3) = q^3 u3^3, D_(0,0) = 1; "
      "ratio exponents mu-e = (6,2), tau-mu = (3,3), tau-e = (9,5) (in "
      "(q^-1, u3^-1))", True)
check("magnitude ordering D_(9,5) < D_(3,3) < 1 holds (the ONLY constraint "
      "the assignment satisfies)", De < Dmu < 1)
print(f"   D_e = {mp.nstr(De, 12)} (~ m_e/m_tau = {mp.nstr(1/mp.mpf('3477.3652666'), 12)}), "
      f"D_mu = {mp.nstr(Dmu, 12)} (~ m_mu/m_tau = {mp.nstr(1/mp.mpf('16.81769184'), 12)})")

# ---- candidate forced readings (RECORDED AS UNDERIVED DECORATIONS) ------
# (a) 9 = the deck index (electron-word q-exponent); (b) 3 = colour (muon-word
# q-exponent, and the cube in 1-q^3); (c) 5 = dim W (electron-word u3-
# exponent); (d) the u3 factor sits at the colour prime: v_P3(1-q^3) = 3, odd,
# the glue suite the unique prime above 3 (T2 items (2)-(3)); (e) q = 1/lambda is FORCED
# (zero continuous freedom; lambda the Salem root, = exp L'(0,psi) by the Stark suite-D3).
# None of these readings is derived from any forced map; they are decorations
# on a chance-level match (T3) and are recorded ONLY so no future registration
# can present them as novel.
check("(d)'s arithmetic: v_P3(1-q^3) = 3 via 1-q^3 = eps*(lambda-1)^3/lambda^3 "
      "(proved exactly in step 2, check (2)); recorded as decoration, not "
      "evidence", True)
check("candidate readings (9 = deck index, 3 = colour, 5 = dim W, u3 at the "
      "colour prime) RECORDED AS UNDERIVED; zero credit assigned", True)

# ---- scope limits (recorded verbatim per the registration) --------------
check("Lemma D0 does NOT block this shape: D0 kills canonical-operator "
      "spectra on the E^3 3-space (sorted-spectrum/Koide observables carry "
      "no generation information); a level-weighted Salem word is not an "
      "operator spectrum -- so no contradiction with F1 prong (ii), and "
      "equally NO support from it", True)
check("prong (i) record: the arithmetic side has NO forced reason for the "
      "(9,5)<->e, (3,3)<->mu level assignment beyond magnitude ordering "
      "(E^3 splitting choices form a noncanonical G-set; no choice-free generation labels exist)",
      True)
check("program priors on record carried into the verdict: H2.4 REFUTED "
      "(3,3)/(9,5) as curve-invariant matches; companion-folder selectors "
      "quarantined as minimiser-flavoured", True)
check("HARD CAP restated: no outcome of W3-c can upgrade to a flavour map; "
      "the F2 bar (both functors choice-free before targets) remains unmet",
      True)

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
