#!/usr/bin/env python
"""cert_suite_eta_regulator_shadow.py — consolidated certificate for program round 3
(the eta suite, the regulator suite, the flavour-shadow suite), re-executing the primary suites and available twin
suites.

GRADES (status board states; hand proofs in the per-item NOTES.md):

[the eta suite — COMPUTED-SUPPORTED; twin state recorded in status board]
The per-irrep Z4 eta-functional on the /Z6 global form was DERIVED
(61/61): Route 0 confirmed nothing published per-irrep; the odd generator
was constructed in-session (RP5-type quotient S5/<(iI4,u)>, w2 = a^2, six
flat G-bundles, closed form A(R,q;g) = eps(q)chi_R(g)/16, linking-form
oddness); Routes A-even and A-odd agree exactly on the frozen decision
set; Route B shows zero leakage; benchmarks all pass; freeze-then-evaluate
honoured; both prior candidate functionals REFUTED (the true discriminator
is odd, outside the recorded 2-vs-0 menu). Payoff sentences (capped
wording verbatim): S-i min-D = 11 uniqueness; S-ii the odd-twist G-singlet
is FORCED across all minimizers UNDER THE IMPORTED twisted structure
(never "the frame forces nu_R"); S-iii unique surviving twist orbit =
the SO(10)-spinor decoration (1,1,1,1). adversarial twin verification was
attempted repeatedly; infrastructure outcomes are recorded in the status board
and PROGRESS — the grade line in the status board is authoritative.

[the regulator suite — CONFIRMED, PROVEN-track]
The Stark regulator status board, exact (130/130 primary + 99/99 adversarial twin,
bnfcertify unconditional): descent identity eps_S = sqrt(-3)(lambda-1)/
lambda^2 (one root of f; sign orbit absorbed by mu_6); Reg(L) =
log(lambda)log(eps); Reg(M_L) = (log lambda)^2 log(eps); Reg_S(M_L) =
2 log3 (log lambda)^2 log(eps) with the constant 2 = f(P_3|3) pinned as
local Galois data and proven independent of the S-unit index (the
amputated same-number unit stays dead on independent grounds); the global
Brauer factorization follows from the ray-class identity and Artin
formalism, with concrete Euler factors exact at all p < 200; bonus exact identity
N_{M_L/F}(eps_S)^2 = 27 eps.

[the flavour-shadow suite — NUMEROLOGICAL, terminal]
The author-proposed charged-lepton determinant words (masses proportional
to (D_{(9,5)}, D_{(3,3)}, 1), D_{(a,b)} = q^a(1-q^3)^b, q = 1/lambda) at
+75/-249/-174 ppm: joint expected count under the Stark suite-D4 null model frozen
BEFORE the proposal is E = 272.7 (276 actual pairs enumerated; threshold
0.1; margin 2700x). Exactness independently refuted by measurement
precision (mu/e at 3.4e3 sigma_exp). Re-entry condition on the record:
meet the frozen F2 bar (derive the determinant shape before targets).
"""
import subprocess, sys, time
from pathlib import Path

PRIZE = Path(__file__).resolve().parent
PY = sys.executable

def suite(dirname, names):
    return [PRIZE / dirname / n for n in names]

SUITES = {
    "eta-primary": suite("paper1/anomaly", (
        "cert_anomaly_eta_step0_route0_audit.py", "cert_anomaly_eta_step1_prelemma_freeze.py",
        "cert_anomaly_eta_step2_calibration.py", "cert_anomaly_eta_step3_routeA_even.py",
        "cert_anomaly_eta_step4_routeA_odd.py", "cert_anomaly_eta_step5_dstar_band.py")),
    "regulator-primary": suite("paper2/stark", ()),  # filled below
    "regulator-twin": suite("paper2/stark", ("independent_stark_regulator_run_all.py",)),
    "shadow-primary": suite("paper2/spectra", ()),  # filled below
}
# discover the regulator suite/the flavour-shadow suite primary scripts dynamically (stable naming)
SUITES["regulator-primary"] = sorted((PRIZE / "paper2/stark").glob("cert_stark_regulator_step*.py"))
SUITES["shadow-primary"] = sorted((PRIZE / "paper2/spectra").glob("cert_spectra_shadow_step*.py"))

failures = []
for name, scripts in SUITES.items():
    for script in scripts:
        t0 = time.time()
        proc = subprocess.run([PY, script.name], cwd=script.parent,
                              capture_output=True, text=True, timeout=5400)
        out = proc.stdout + proc.stderr
        ok = proc.returncode == 0 and "ALL_CHECKS_PASSED" in out \
            and "[FAIL]" not in out \
            and "ALL_CHECKS_PASSED = False" not in out \
            and "ALL_CHECKS_PASSED=False" not in out
        tag = "PASS" if ok else "FAIL"
        print(f"  [{tag}] {name}: {script.name} ({time.time()-t0:.0f}s)", flush=True)
        if not ok:
            failures.append(f"{name}/{script.name}")
            print(out[-1500:])

print()
if failures:
    print("FAILED:", failures)
    print("ALL_CHECKS_PASSED = False")
    sys.exit(1)
print("cert_suite_eta_regulator_shadow: all consolidated suites passed")
print("ALL_CHECKS_PASSED = True")
