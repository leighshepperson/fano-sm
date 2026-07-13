"""the twist suite adversarial twin -- run the full fresh verification suite."""
import subprocess, sys, os

PY = sys.executable
HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = ["independent_anomaly_twist_t1_prelemmas.py", "independent_anomaly_twist_t2_census.py", "independent_anomaly_twist_t3_engine.py",
           "independent_anomaly_twist_t3b_d11_close.py", "independent_anomaly_twist_t4_exterior.py", "independent_anomaly_twist_t5_mirror.py"]

total_pass, total_fail = 0, 0
for s in SCRIPTS:
    r = subprocess.run([PY, os.path.join(HERE, s)], capture_output=True, text=True)
    out = r.stdout + r.stderr
    p = out.count("[PASS]")
    f = out.count("[FAIL]")
    total_pass += p
    total_fail += f
    status = "OK" if r.returncode == 0 else "FAILED"
    print("%-22s %-6s  %3d passed, %d failed" % (s, status, p, f))
    if r.returncode != 0:
        print(out[-3000:])

print()
print("TOTAL: %d passed, %d failed" % (total_pass, total_fail))
if total_fail == 0 and total_pass > 0:
    print("ALL_CHECKS_PASSED")
else:
    print("SUITE_FAILED")
    sys.exit(1)
