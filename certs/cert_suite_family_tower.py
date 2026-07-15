#!/usr/bin/env python
"""cert_suite_family_tower.py — consolidated PROVEN-track certificate for cross-corpus
units the dictionary unit, the selector unit, the Schur unit, the tower unit (round 1).

PROVEN standard (status board rule 2): hand proof + re-runnable cert with named
checks, independently twin-confirmed. This cert re-executes BOTH the primary
suite and the blind adversarial twin suite for each PROVEN unit and
requires every script to print its ALL_CHECKS_PASSED line. The hand proofs
are recorded below and, in full, in the per-unit NOTES.md files.

HAND PROOFS (summaries; full versions in units/<id>/NOTES.md):

[the dictionary unit degree-6 dictionary]  For an SU(3) irrep R=(p,q) with H = diag(2,-1,-1)
charge multiset {c_i}: tracelessness gives e1 = 0, Newton's identity
p3 = e1^3 - 3 e1 e2 + 3 e3 then yields p3 = 3 e3, so A(R) = p3/6 = e3/2 and
e3 = 2 A(R) exactly over Z. Mod 3, e3 of the multiset equals the coefficient
extracted from prod(1 + c_i x); combined with the lemma "triality(R) != 0 =>
3 | dim R" and Fermat linearity a^3 == a (mod 3), this closes
A(R) == C(dim R, 3)(p - q) (mod 3) for ALL (p,q). Family theorem: for prime
p > 3, 6*C(p,3) = p(p-1)(p-2) with 6 | (p-1)(p-2), so C(p,3) == 0 (mod p);
C(3,3) = 1 is the unique exception — centre-detection lands in the 4d
anomaly degree 6 iff p = 3.

[the selector unit uniqueness selector]  For PG(n-1,2): rank M^{N(Sigma)} counts Galois
(Frobenius C_n) orbits on the nontrivial Singer eigenspace classes minus the
norm correction; the Frobenius acts transitively on the 2^{n-1}-1 relevant
classes iff 2^{n-1}-1 <= n iff n = 3. Hence the Fano plane is the UNIQUE
family member whose Singer normaliser has zero fixed part (is not a fixed
sector), i.e. the unique member where the isolated B(Gal) domain of the
anomaly functor exists. Perfectness companion: for n >= 3, GL(n,2) is
simple non-abelian and the natural module 2^n is irreducible nontrivial, so
[G,G] covers GL(n,2) and [GL(n,2), 2^n] = 2^n; the affine group 2^n:GL(n,2)
is perfect.

[the Schur unit partner-exclusion / iff]  UCT: for perfect G (H_1 = 0) with M(G) =
H_2(G;Z) = 1, H^2(G;A) = Hom(H_2,A) + Ext(H_1,A) = 0 for every abelian A,
so every central extension splits and the ambient-restriction partner class
is trivial. With M(L_n(2)) != 1 iff n in {3,4} (Schur 1911; Steinberg;
ATLAS) and the verified colour column (n=3: Z/3, n=4: 0, n=5: Z/5), the two
properties — nonzero Singer mint AND coprime ambient-restriction partner —
hold simultaneously exactly at n = 3.

[the tower unit ray class field]  disc f = -3^3·7^2; Gal(f) = D4 with quadratic
subfields {Q(sqrt 21), Q(sqrt -3), Q(sqrt -7)} and fixed(C4) = K =
Q(sqrt -7). O_L = Z[lambda] (Dedekind at 3, 7). In K: 3 is inert, h(K) = 1,
Cl_(3)(K) = F_9^x/{+-1} = C4. f == (t-1)^4 (mod 3) gives e = 4 tame at 3;
f == (t^2+3t+1)^2 (mod 7) gives e = 2 at 7, so M_L/K is unramified outside
the prime above 3 and tamely ramified there with conductor exactly (3);
[M_L:K] = 4 = |Cl_(3)(K)| forces M_L = K_(3), the ray class field. The
conductor-discriminant formula (cond rho = 63 for the induced 2-dim) and
tame local data independently give d_{M_L} = 3^6·7^4, and Artin formalism
proves #roots(f mod p) = 1 + (21/p) + a_p(theta_psi) for all p coprime
to 21 — certified numerically at all 1227 primes p < 10^4.
"""
import subprocess, sys, time
from pathlib import Path

# Vendored layout (fano-papers/certs/): this script sits at the top
# of the vendored corpus; units/ and twins/ are its direct children. Each
# suite script runs with cwd = its own directory, under the same interpreter
# that runs this wrapper (repo-relative; no absolute paths).
SYN = Path(__file__).resolve().parent
PY = sys.executable

SUITES = {
    "dictionary-primary": [SYN / "paper1/family" / s for s in (
        "cert_family_dictionary_step1_su3_E1a.py", "cert_family_dictionary_step2_newton_proof_E1b.py",
        "cert_family_dictionary_step3_bar_cochain_T1.py", "cert_family_dictionary_step4_sign_table_E2.py",
        "cert_family_dictionary_step5_family_theorem_E3.py", "cert_family_dictionary_step6_parity_ladder_T5.py")],
    "dictionary-twin": [SYN / "paper1/family" / s for s in (
        "independent_family_dictionary_su3_degree6.py", "independent_family_dictionary_prime_pattern.py",
        "independent_family_dictionary_z3_cohomology.py", "independent_family_dictionary_sl27_stable.py")],
    "selector-primary": [SYN / "paper1/family" / s for s in (
        "cert_family_selector_step0_frozen_objects.py", "cert_family_selector_step1_les_snf.py",
        "cert_family_selector_step2_reduction_mod5.py", "cert_family_selector_step3_category_homs.py",
        "cert_family_selector_step4_phi5_dictionary.py", "cert_family_selector_step5_visibility.py",
        "cert_family_selector_step6_negative_controls.py", "cert_family_selector_step7_perfectness.py")],
    "selector-twin": [SYN / "paper1/family" / "independent_family_selector_run_all.py"],
    "schur-primary": [SYN / "paper1/family" / s for s in (
        "cert_family_schur_step1_sl27_binary_octahedral.py", "cert_family_schur_step2_h2s4_cocycle.py",
        "cert_family_schur_step3_multiplier_column.py", "cert_family_schur_step4_colour_column.py",
        "cert_family_schur_step5_perfectness.py", "cert_family_schur_step6_table_iff.py")],
    "schur-twin": [SYN / "paper1/family" / s for s in (
        "independent_family_schur_sl27_s4_preimages.py", "independent_family_schur_h2_s4_cocycles.py", "independent_family_schur_stem_L32.py",
        "independent_family_schur_2A8_spin.py", "independent_family_schur_gl42_a8_iso.py", "independent_family_schur_singer_mints.py",
        "independent_family_schur_L52_perfect.py")],
    "tower-primary": [SYN / "paper2/rayclass" / s for s in (
        "cert_rayclass_tower_step1_subfields_disc.py", "cert_rayclass_tower_step2_galois_d4_fixedC4.py",
        "cert_rayclass_tower_step3_rayclass.py", "cert_rayclass_tower_step4_conductor_disc.py",
        "cert_rayclass_tower_step5_frobenius_hecke.py", "cert_rayclass_tower_step6_theta_newform.py")],
    "tower-twin": [SYN / "paper2/rayclass" / "independent_rayclass_tower_run_all.py"],
}

failures = []
for suite, scripts in SUITES.items():
    for script in scripts:
        t0 = time.time()
        proc = subprocess.run([PY, script.name], cwd=script.parent,
                              capture_output=True, text=True, timeout=3600)
        out = proc.stdout + proc.stderr
        # Failure = nonzero exit, missing ALL_CHECKS_PASSED banner, an
        # explicit bracketed [FAIL] check marker, or a False banner.
        # (Plain-word matches like "FAILS" appear in legitimate PASS lines,
        # e.g. negative-control descriptions — do not match those.)
        ok = proc.returncode == 0 and "ALL_CHECKS_PASSED" in out \
            and "[FAIL]" not in out \
            and "ALL_CHECKS_PASSED = False" not in out \
            and "ALL_CHECKS_PASSED=False" not in out
        tag = "PASS" if ok else "FAIL"
        print(f"  [{tag}] {suite}: {script.name} ({time.time()-t0:.0f}s)")
        if not ok:
            failures.append(f"{suite}/{script.name}")
            print(out[-2000:])

print()
if failures:
    print("FAILED:", failures)
    print("ALL_CHECKS_PASSED = False")
    sys.exit(1)
print(f"cert_suite_family_tower: all {sum(len(v) for v in SUITES.values())} "
      "suite scripts passed (primary + blind twin, B2/B5/B6/B8)")
print("ALL_CHECKS_PASSED = True")
