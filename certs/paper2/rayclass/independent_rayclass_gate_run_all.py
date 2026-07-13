#!/usr/bin/env python
"""the gate suite twin: run all checks; print ALL_CHECKS_PASSED iff every script passes."""
import subprocess, sys, os

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable
SCRIPTS = [
    "independent_rayclass_gate_curve_cm.py",
    "independent_rayclass_gate_psi3_ML.py",
    "independent_rayclass_gate_torsion_C8.py",
    "independent_rayclass_gate_deuring.py",
    "independent_rayclass_gate_theta_mod3_coverage.py",
]
ok = True
for s in SCRIPTS:
    r = subprocess.run([PY, os.path.join(HERE, s)], capture_output=True, text=True)
    print(r.stdout, end="")
    if r.stderr.strip():
        print(r.stderr, end="", file=sys.stderr)
    if r.returncode != 0:
        ok = False
        print(f"[FAIL] script {s} exited {r.returncode}")
print("ALL_CHECKS_PASSED" if ok else "SOME_CHECKS_FAILED")
sys.exit(0 if ok else 1)
