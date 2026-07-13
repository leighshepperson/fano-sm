"""the twist suite primary — run all steps in registered order with hard-abort gates:
benchmarks (step 4) and C-T0 (step 5) must pass before the band run
(step 6), per the registration's hard-abort clauses."""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable

STEPS = ["cert_anomaly_twist_step1_gate_universe.py", "cert_anomaly_twist_step2_lt1.py",
         "cert_anomaly_twist_step3_lt2.py", "cert_anomaly_twist_step4_conditions.py", "cert_anomaly_twist_step5_ct0.py",
         "cert_anomaly_twist_step6_headline.py", "cert_anomaly_twist_step7_cells.py"]

total_pass = total_fail = 0
for s in STEPS:
    print("=" * 72)
    print("== %s" % s)
    print("=" * 72)
    r = subprocess.run([PY, os.path.join(HERE, s)], capture_output=True,
                       text=True)
    print(r.stdout)
    if r.stderr:
        print(r.stderr)
    ok = "ALL_CHECKS_PASSED" in r.stdout
    for ln in r.stdout.splitlines():
        if ln.startswith("checks:"):
            p, f = ln.split()[1], ln.split()[3]
            total_pass += int(p)
            total_fail += int(f)
    if not ok:
        print("HARD ABORT: %s failed — refusing to continue" % s)
        sys.exit(1)

print("=" * 72)
print("W2-a primary total: %d passed, %d failed" % (total_pass, total_fail))
print("ALL_STEPS_PASSED" if total_fail == 0 else "STEPS_FAILED")
