#!/usr/bin/env python
"""cert_suite_stark_twist_weld.py — consolidated certificate for program round 2
(the Stark suite, the twist suite, the morphism suite, the weld-quadratic suite), re-executing every primary and adversarial twin suite.

THEOREM-GRADE CONTENT CERTIFIED HERE (hand proofs in the per-item NOTES.md;
grades stated honestly):

[the Stark suite / Lemma D0 — PROVEN] End_{Q[PSL(2,7)]}(H^1(X(7),Q)) =
K = Q(sqrt(-7)); the commutant of the K-rational triplet in M_3(K) is K.Id.
After selecting the holomorphic triplet, complex Schur gives
End_{C[PSL(2,7)]}(H^0(X(7),Omega^1)) = C.Id.  Thus every complex-linear
canonical operator on the family 3-space has fully degenerate spectrum —
the sorted-spectrum/Koide loophole is closed by theorem.

[the Stark suite / ramification fence — PROVEN] The quadratic subfields occurring
anywhere in the tower Q < Q(sqrt21) < L < M_L = K_(3) < K(E[3]) are exactly
{Q(sqrt21), Q(sqrt-3), Q(sqrt-7)}. Corollary: Q(sqrt2) never occurs, so
17+12sqrt2 = (1+sqrt2)^4 (a Pell-unit power ramified only at 2) is
unreachable from the program's arithmetic BY THEOREM — the quarantined
flavour target is terminally NUMEROLOGICAL.

[the Stark suite / Stark identity — PROVEN conditional on Stark's theorem for imaginary
quadratic base (proven) + Dirichlet class number formula]
L'(0,psi) = log(lambda): the derivative at s = 0 of the L-function of the
conductor-(3) quartic ray class character of K = Q(sqrt(-7)) equals the
logarithm of the Salem number lambda. Stark unit eps_S constructed exactly
(minpoly x^8+36x^6+270x^4+4131x^2+729, (eps_S) = P_3^3, generates K_(3));
verified numerically to >= 40 digits with the exact algebraic chain closed
(N_{M/K}(eps) = -27; Kronecker height-gap pins eps_S up to torsion);
float-free group structure: eps_S is not in the Salem-orbit group, eps_S^2
is, index exactly 2, lambda primitive.

[the twist suite / pre-lemmas — PROVEN] L-T1: no order-2 central element of
S(U(3)xU(2)) or its covering data acts as -1 on all of W; c^3 acts as +1 on
ALL of Irr(G) (descent congruence gives y = ptilde mod 2); mu_6 has no Z_4
subgroup, so the "Spin-Z~6-internal" twist reading is terminally vacuous —
any twist is an import. L-T2: the generation suite winner fails every Spin-Z4-type twist.
Headline (CONFIRMED, partial-list-capped as registered): under the pinned
condition list, min D = 11 with canonical minimizer = the generation suite generation
PLUS the restored singlet slot (W u X = Lambda^odd W, subtraction-free);
uniqueness/forcing remain BLOCKED on the named unpublished per-irrep Z4
functional.

[the morphism suite / global lift + morphism — PROVEN] In ambient u(5) the stabiliser of
the det-W line alone is su(5); W faithful gives G' = SU(5) exactly. The
restriction functor is a MORPHISM OF FORCING PROBLEMS: res(5) = W,
res(10bar) = the generation suite's X label by label, and res o Lambda^3 = Lambda^3 o res
makes the two min-D = 10 theorems one identity. Unanchored ambient minimum
D = 15 = exactly the generation orbit; the generation suite exotic is unreachable from
the ambient (span lemma) — the frame-relativity of the MENU is two-sided
and quantitative.

[the weld-quadratic suite / base layer — PROVEN] The weld glue Gamma is the graph of a
w-equivariant ANTI-isometry between the p3-radicals of the discriminant
forms: A_f = O_L/p3^3, A_c = Z[zeta3]/p3 + Z[zeta3]/p3^3, H_f = p3 A_f,
H_c = p3 A_c (positions via (w-1)T* <= T + surjectivity + order count);
twin confirmed the ANTI orientation decisively (isometry fork fails).
Quadratic layer: REFUTED per its own registered clauses (lift ambiguity =
target torsor; -I flips the residue; outcome-space collapse {0,+1}) —
repairs capped NUMEROLOGICAL-DEGENERATE.
"""
import subprocess, sys, time
from pathlib import Path

PRIZE = Path(__file__).resolve().parent
PY = sys.executable

def suite(dirname, names):
    return [PRIZE / dirname / n for n in names]

SUITES = {
    "stark-primary": suite("paper2/stark", (
        "cert_stark_step1_tower_torsion.py", "cert_stark_step2_characters_theta.py",
        "cert_stark_step3_units_classnumbers.py", "cert_stark_step4_fence.py",
        "cert_stark_step5_bar_enum1.py", "cert_stark_step6_lemma_d0.py",
        "cert_stark_step7_spectral.py", "cert_stark_step8_quarantine_d5.py",
        "cert_stark_step9_cs_period.py", "cert_stark_step10_stark_lside.py",
        "cert_stark_step11_stark_unit.py", "cert_stark_step12_stark_decision.py",
        "cert_stark_step13_bar_enum2.py")),
    "stark-twin": suite("paper2/stark", (
        "independent_stark_t1_setup.py", "independent_stark_t2_lvalue.py", "independent_stark_t3_stark_unit.py",
        "independent_stark_t4_group_structure.py", "independent_stark_t5_lemma_d0.py", "independent_stark_t6_fence.py",
        "independent_stark_t7_dictionary.py")),
    "twist-primary": suite("paper1/anomaly", ("cert_anomaly_twist_run_all.py",)),
    "twist-twin": suite("paper1/anomaly", ("independent_anomaly_twist_run_all.py",)),
    "morphism-primary": suite("paper1/generation", ("cert_generation_morphism_run_all.py",)),
    "morphism-twin": suite("paper1/generation", ("independent_generation_morphism_checks.py",)),
    "weld-primary": suite("paper2/weld", (
        "cert_weld_quadratic_step0_base_layer.py", "cert_weld_quadratic_step1_invariants.py",
        "cert_weld_quadratic_step2_rho.py", "cert_weld_quadratic_step3_chain_decision.py")),
    "weld-twin": suite("paper2/weld", ("independent_weld_quadratic_verify.py",)),
}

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
print("cert_suite_stark_twist_weld: all consolidated primary and twin suites passed")
print("ALL_CHECKS_PASSED = True")
