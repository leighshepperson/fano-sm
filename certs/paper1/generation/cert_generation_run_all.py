"""the generation suite primary — run all step scripts in registered order and aggregate.

Prints per-script status and a global ALL_CHECKS_PASSED iff every script's
own named checks pass.  (The blind adversarial twin, Step 8, runs in a
SEPARATE session per investigation protocol and is NOT invoked here.)
"""
import subprocess, sys, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable

SCRIPTS = [
    "cert_generation_step0_dictionary.py",
    "cert_generation_step1_lemmas.py",
    "cert_generation_step2_cr.py",
    "cert_generation_step3_cz.py",
    "cert_generation_step4_band11_12.py",
    "cert_generation_step5_controls.py",
    "cert_generation_step6_convention_audit.py",
    "cert_generation_step7_measure.py",
]

total_pass = total_fail = 0
all_ok = True
for s in SCRIPTS:
    out = subprocess.run([PY, os.path.join(HERE, s)],
                         capture_output=True, text=True)
    txt = out.stdout + out.stderr
    ok = ("ALL_CHECKS_PASSED" in txt) and (out.returncode == 0)
    m = re.search(r"checks: (\d+) passed, (\d+) failed", txt)
    np_, nf = (int(m.group(1)), int(m.group(2))) if m else (0, -1)
    total_pass += np_
    total_fail += max(nf, 0)
    all_ok = all_ok and ok and nf == 0
    print("[%s] %-32s %d passed, %d failed"
          % ("PASS" if ok else "FAIL", s, np_, nf))

print("TOTAL: %d passed, %d failed" % (total_pass, total_fail))
print("ALL_CHECKS_PASSED" if all_ok else "CHECKS_FAILED")
