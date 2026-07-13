"""the parity suite twin -- run all five verification scripts and aggregate."""
import subprocess, sys, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = [
    "independent_lattice_parity_part1_steinberg_duality.py",
    "independent_lattice_parity_part2_galois.py",
    "independent_lattice_parity_part3_unit.py",
    "independent_lattice_parity_part4_c3_cohomology.py",
    "independent_lattice_parity_part5_spt.py",
]

total_pass = total_fail = 0
all_ok = True
for s in SCRIPTS:
    print(f"===== {s} =====")
    r = subprocess.run([sys.executable, os.path.join(HERE, s)],
                       capture_output=True, text=True, cwd=HERE)
    print(r.stdout, end="")
    if r.stderr:
        print(r.stderr, end="", file=sys.stderr)
    np = len(re.findall(r"^\[PASS\]", r.stdout, re.M))
    nf = len(re.findall(r"^\[FAIL\]", r.stdout, re.M))
    total_pass += np
    total_fail += nf
    ok = (r.returncode == 0) and ("ALL_CHECKS_PASSED" in r.stdout) and nf == 0
    all_ok = all_ok and ok
    print()

print(f"TOTAL: {total_pass} passed, {total_fail} failed")
if all_ok:
    print("ALL_CHECKS_PASSED")
else:
    print("SOME_CHECKS_FAILED")
    sys.exit(1)
