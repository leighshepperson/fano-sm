# independent_weld_mckay_run_all.py -- run both check scripts, aggregate, print ALL_CHECKS_PASSED
import re
import subprocess
import sys
import os

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable

total_pass, total_fail = 0, 0
for script in ("independent_weld_mckay_checks_A.py", "independent_weld_mckay_checks_B.py"):
    out = subprocess.run([PY, os.path.join(HERE, script)],
                         capture_output=True, text=True, cwd=HERE)
    sys.stdout.write(out.stdout)
    if out.returncode != 0:
        sys.stdout.write(out.stderr)
        print(f"[FAIL] {script} exited with code {out.returncode}")
        total_fail += 1
        continue
    m = re.search(r"SUMMARY pass=(\d+) fail=(\d+)", out.stdout)
    if not m:
        print(f"[FAIL] {script}: no summary line")
        total_fail += 1
        continue
    total_pass += int(m.group(1))
    total_fail += int(m.group(2))

print(f"TOTAL pass={total_pass} fail={total_fail}")
if total_fail == 0 and total_pass > 0:
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED")
