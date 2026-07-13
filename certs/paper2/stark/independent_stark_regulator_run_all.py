#!/usr/bin/env python
"""the regulator suite adversarial twin — master runner. Executes the five check scripts in fresh
subprocesses and reports the combined tally."""
import subprocess, sys, re, os

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable
SCRIPTS = [
    "independent_stark_regulator_check1_field.py",
    "independent_stark_regulator_check2_kummer.py",
    "independent_stark_regulator_check3_regulators.py",
    "independent_stark_regulator_check4_brauer.py",
    "independent_stark_regulator_check5_galois.py",
]

tot_pass = tot_fail = 0
all_ok = True
for s in SCRIPTS:
    r = subprocess.run([PY, os.path.join(HERE, s)], capture_output=True, text=True)
    np = len(re.findall(r"^\[PASS\]", r.stdout, re.M))
    nf = len(re.findall(r"^\[FAIL\]", r.stdout, re.M))
    ok = ("ALL_CHECKS_PASSED" in r.stdout) and r.returncode == 0 and nf == 0
    tot_pass += np; tot_fail += nf
    all_ok &= ok
    print(f"{'OK ' if ok else 'BAD'} {s}: {np} pass, {nf} fail")
    if not ok:
        print(r.stdout[-2000:]); print(r.stderr[-2000:])

print(f"\nTOTAL: {tot_pass} pass, {tot_fail} fail")
print("ALL_CHECKS_PASSED" if all_ok else "SUITE_FAILED")
sys.exit(0 if all_ok else 1)
