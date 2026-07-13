"""Run all the tower unit adversarial-twin checks and aggregate."""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable

SCRIPTS = [
    "independent_rayclass_tower_galois.py",
    "independent_rayclass_tower_maximal_order.py",
    "independent_rayclass_tower_rayclass.py",
    "independent_rayclass_tower_ramification.py",
    "independent_rayclass_tower_discriminant.py",
    "independent_rayclass_tower_pointcount.py",
    "independent_rayclass_tower_theta.py",
]

total_pass = total_fail = 0
all_ok = True
for s in SCRIPTS:
    print(f"\n===== {s} =====")
    r = subprocess.run([PY, os.path.join(HERE, s)], capture_output=True, text=True)
    print(r.stdout, end="")
    if r.stderr:
        print(r.stderr, end="", file=sys.stderr)
    for line in r.stdout.splitlines():
        if line.startswith("[PASS]"):
            total_pass += 1
        elif line.startswith("[FAIL]"):
            total_fail += 1
    if r.returncode != 0 or "ALL_CHECKS_PASSED" not in r.stdout:
        all_ok = False

print(f"\n===== TOTAL: {total_pass} passed, {total_fail} failed =====")
if all_ok and total_fail == 0:
    print("ALL_CHECKS_PASSED")
    sys.exit(0)
sys.exit(1)
