#!/usr/bin/env python3
"""the selector unit twin -- run the whole adversarial suite and aggregate."""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = [
    "independent_family_selector_fixed_sectors.py",
    "independent_family_selector_cohomology.py",
    "independent_family_selector_conjugator.py",
    "independent_family_selector_family_scan.py",
    "independent_family_selector_perfect.py",
]


def main():
    total_pass = total_fail = 0
    all_ok = True
    for s in SCRIPTS:
        print("=" * 72)
        print("== %s" % s)
        print("=" * 72)
        r = subprocess.run([sys.executable, os.path.join(HERE, s)],
                           capture_output=True, text=True)
        print(r.stdout)
        if r.stderr:
            print(r.stderr, file=sys.stderr)
        ok = r.returncode == 0 and "ALL_CHECKS_PASSED" in r.stdout
        all_ok &= ok
        for line in r.stdout.splitlines():
            if line.startswith("[PASS]"):
                total_pass += 1
            elif line.startswith("[FAIL]"):
                total_fail += 1
    print("=" * 72)
    print("SUITE TOTALS: %d passed, %d failed" % (total_pass, total_fail))
    if all_ok and total_fail == 0:
        print("ALL_CHECKS_PASSED")
        sys.exit(0)
    print("SUITE_FAILED")
    sys.exit(1)


if __name__ == "__main__":
    main()
