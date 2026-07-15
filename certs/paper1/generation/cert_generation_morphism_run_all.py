#!/usr/bin/env python3
"""the morphism suite primary — run the full suite and report totals."""
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = [
    "cert_generation_morphism_step1_bands_anomalies.py",
    "cert_generation_morphism_step2_lift_czprime.py",
    "cert_generation_morphism_step3_correspondence.py",
    "cert_generation_morphism_step4_anchorflip.py",
    "cert_generation_morphism_step5_residue.py",
    "cert_generation_morphism_step6_controls.py",
]


def main():
    total_p = total_f = 0
    all_ok = True
    for s in SCRIPTS:
        r = subprocess.run([sys.executable, str(HERE / s)], cwd=HERE,
                           capture_output=True, text=True)
        out = r.stdout + r.stderr
        m = re.search(r"checks: (\d+) passed, (\d+) failed", out)
        p, f = (int(m.group(1)), int(m.group(2))) if m else (0, 1)
        ok = "ALL_CHECKS_PASSED = True" in out and r.returncode == 0
        all_ok &= ok
        total_p += p
        total_f += f
        print(f"  [{'PASS' if ok else 'FAIL'}] {s}: {p}/{p + f}")
    print(f"TOTAL: {total_p} passed, {total_f} failed")
    print(f"ALL_CHECKS_PASSED = {all_ok and total_f == 0}")
    return 0 if (all_ok and total_f == 0) else 1


if __name__ == "__main__":
    raise SystemExit(main())
