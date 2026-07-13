#!/usr/bin/env python3
"""Run every published certificate script (suite runner, topical layout).

Inventory comes from certs/migration_map.json (build metadata): every
entry with disposition "published" whose path ends in .py.  Each file is
classified as RUNNABLE (top-level executable code or an
``if __name__ == "__main__"`` block) or LIBRARY (defs/assigns only —
imported by other scripts, nothing to execute), and every runnable
script is executed with:

    * interpreter: .venv/bin/python (repo-local) (override: --python)
    * cwd = the script's own directory (suite convention)
    * timeout 5400 s per script

FAILURE DETECTION for ordinary certificates (exactly these):
    * nonzero exit status (incl. timeout),
    * bracketed ``[FAIL]`` anywhere in stdout/stderr,
    * the script's source mentions ``ALL_CHECKS_PASSED`` but its output
      does not contain it (missing banner),
    * output contains ``ALL_CHECKS_PASSED`` immediately followed by a
      falsy verdict (``= False`` / ``: False`` / ``False``).

REFUTATION RECORDS (entries flagged "expected": "refutation" in the
migration map): six scripts test claims that were registered in advance
and honestly REFUTED; their recorded negative verdict IS the finding.
Each such script must reproduce its recorded signature exactly — the
required exit status AND every recorded refutation marker line — and is
then reported as PASS(refutation-record).  Any deviation from the
recorded signature is a suite FAILURE.  One record
(cert_lattice_clifford_step6_duality_det.py) exits 0 by design: its own
checks pass and the registered branch bit is reported separately as a
bracketed [FAIL] line, exactly as recorded.

EXCLUDED (flagged "excluded" in the migration map): archived exploratory
probes; not pass/fail suite members.  One of them
(cert_anomaly_twist_probe4_nowitness.py) imports a function that was
removed from the final headline script before registration close; it
fails with the identical ImportError in the source corpus, so this is
corpus history, not vendoring damage.

Scheduling: one serial worker per topic directory (no two scripts of the
same directory ever run concurrently — they may share data files); the
consolidated suite wrappers at certs/ top level re-execute whole topical
suites, so they run strictly AFTER all topic workers, serially.

Summary table: certs/run_all_report.txt.  Exit 0 iff the suite is green
(every ordinary script passes and every refutation record reproduces its
recorded signature).
"""

from __future__ import annotations

import ast
import json
import os
import re
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))          # certs/
ROOT = os.path.dirname(HERE)                                # repo root
TIMEOUT = 5400
REPORT = os.path.join(HERE, "run_all_report.txt")
DEFAULT_PY = os.path.normpath(os.path.join(ROOT, ".venv", "bin", "python"))
MIGRATION_MAP = os.path.join(HERE, "migration_map.json")

# recorded signatures of the six honest refutation records
# (verified 2026-07-12 against the pre-restructure corpora; the marker
# strings below are the scripts' own recorded output lines)
REFUTATION_EXPECT = {
    "certs/paper1/gauge/cert_gauge_colour_step2_c3_cohomology.py": {
        "exit": "nonzero",
        "markers": ["[FAIL] PREREGISTERED_t_eq_minus1_on_H1",
                    "[FAIL] degree1_t_invariants_ZERO",
                    "[FAIL] degree3_t_action_is_plus1",
                    "[FAIL] degree3_t_invariants_exactly_Z3",
                    "CHECKS_FAILED"],
        "note": "registered original-hypothesis checks fail; mirror confirmed",
    },
    "certs/paper1/gauge/cert_gauge_colour_step3_composite.py": {
        "exit": "nonzero",
        "markers": ["[FAIL] REGISTERED_composite_image_in_minus1_eigenspace_deg1",
                    "[FAIL] REGISTERED_deg3_composite_generates_H3_G_3part",
                    "CHECKS_FAILED"],
        "note": "registered original-hypothesis checks fail; mirror confirmed",
    },
    "certs/paper1/gauge/cert_gauge_colour_step4_fox_c1.py": {
        "exit": "nonzero",
        "markers": ["[FAIL] PREREGISTERED_H1_G_St_3part_ZERO(fusion_kills_colour)",
                    "CHECKS_FAILED"],
        "note": "registered original-hypothesis check fails; mirror confirmed",
    },
    "certs/paper2/lattice/cert_lattice_clifford_step6_duality_det.py": {
        "exit": "zero",
        "markers": ["[FAIL] Q_BRANCH_det_minus1",
                    "ALL_CHECKS_PASSED = True"],
        "note": "module's own checks pass; the registered branch bit is "
                "reported separately and was refuted (det = -1)",
    },
    "certs/paper2/weld/cert_weld_mckay_step3_correspondence.py": {
        "exit": "nonzero",
        "markers": ["[FAIL] A_a3_REGISTERED_identical_for_all_three_faithful_V2",
                    "[FAIL] B_a3_REGISTERED_identical_for_all_three_faithful_V2",
                    "ALL_CHECKS_PASSED = False"],
        "note": "core confirmed; the registered a3 derivation is blocked, "
                "recorded honestly by the script",
    },
    "certs/paper2/lattice/cert_lattice_parity_step4_component_h1_h3.py": {
        "exit": "nonzero",
        "markers": ["[FAIL] PARITY_c_REGISTERED_EXPECTATION_H3_anomaly_class_duality_EVEN",
                    "CHECKS_FAILED"],
        "note": "the registered 'duality-even' wording is refuted for the "
                "realized duality; the corrected parity table is the finding",
    },
}


def inventory() -> tuple[list[str], list[str], set[str]]:
    """(published .py paths, excluded probes, refutation paths) from the map."""
    with open(MIGRATION_MAP, encoding="utf-8") as fh:
        mm = json.load(fh)["files"]
    pub, excluded = [], []
    for ent in mm.values():
        p = ent["new"]
        if ent.get("disposition") != "published" or not p.endswith(".py"):
            continue
        if ent.get("excluded"):
            excluded.append(p)
        else:
            pub.append(p)
    missing = [p for p in pub + excluded
               if not os.path.isfile(os.path.join(ROOT, p))]
    if missing:
        sys.exit(f"run_all: migration map lists missing files: {sorted(missing)}")
    refuted = {ent["new"] for ent in mm.values()
               if ent.get("expected") == "refutation"}
    unknown = refuted - set(REFUTATION_EXPECT)
    if unknown:
        sys.exit(f"run_all: refutation records without recorded signature: "
                 f"{sorted(unknown)}")
    return sorted(set(pub)), sorted(set(excluded)), refuted


_PASSIVE = (ast.Import, ast.ImportFrom, ast.FunctionDef, ast.AsyncFunctionDef,
            ast.ClassDef, ast.Assign, ast.AnnAssign, ast.AugAssign)


def is_runnable(path: str) -> bool:
    src = open(os.path.join(ROOT, path), encoding="utf-8").read()
    try:
        tree = ast.parse(src)
    except SyntaxError:
        return True          # let execution report it loudly
    for node in tree.body:
        if isinstance(node, _PASSIVE):
            continue
        if (isinstance(node, ast.Expr)
                and isinstance(node.value, ast.Constant)
                and isinstance(node.value.value, str)):
            continue         # docstring
        return True          # __main__ guard, top-level calls, asserts, ...
    return False


def expects_banner(path: str) -> bool:
    return "ALL_CHECKS_PASSED" in open(os.path.join(ROOT, path),
                                       encoding="utf-8").read()


FALSY_BANNER = re.compile(r"ALL_CHECKS_PASSED\s*[:=]?\s*False")


def run_one(path: str, python: str, env: dict) -> tuple[str, float, str]:
    """(status, seconds, detail); status: PASS / PASS(refutation-record) /
    FAIL / TIMEOUT."""
    full = os.path.join(ROOT, path)
    t0 = time.time()
    try:
        proc = subprocess.run(
            [python, os.path.basename(full)],
            cwd=os.path.dirname(full), env=env,
            capture_output=True, text=True, timeout=TIMEOUT)
    except subprocess.TimeoutExpired:
        return "TIMEOUT", time.time() - t0, f"exceeded {TIMEOUT}s"
    dt = time.time() - t0
    out = proc.stdout + "\n" + proc.stderr

    exp = REFUTATION_EXPECT.get(path)
    if exp is not None:
        ok_exit = (proc.returncode != 0) if exp["exit"] == "nonzero" \
            else (proc.returncode == 0)
        missing = [m for m in exp["markers"] if m not in out]
        if ok_exit and not missing:
            return "PASS(refutation-record)", dt, exp["note"]
        detail = []
        if not ok_exit:
            detail.append(f"exit {proc.returncode} (expected {exp['exit']})")
        if missing:
            detail.append(f"missing recorded markers: {missing}")
        return "FAIL", dt, "refutation signature not reproduced: " + "; ".join(detail)

    if proc.returncode != 0:
        tail = "\\n".join(out.strip().splitlines()[-4:])
        return "FAIL", dt, f"exit {proc.returncode}: {tail[:300]}"
    if "[FAIL]" in out:
        line = next(l for l in out.splitlines() if "[FAIL]" in l)
        return "FAIL", dt, f"[FAIL] in output: {line.strip()[:200]}"
    if FALSY_BANNER.search(out):
        return "FAIL", dt, "ALL_CHECKS_PASSED reported False"
    if expects_banner(path) and "ALL_CHECKS_PASSED" not in out:
        return "FAIL", dt, "ALL_CHECKS_PASSED banner missing from output"
    return "PASS", dt, ""


def run_suite(python: str = DEFAULT_PY, env: dict | None = None,
              report_path: str = REPORT, only: str | None = None):
    """Run everything; returns (results, n_fail)."""
    if env is None:
        env = dict(os.environ)
    if not os.path.exists(python):
        sys.exit(f"run_all: interpreter not found: {python} "
                 f"(create it: python3 -m venv .venv && "
                 f".venv/bin/pip install -r requirements.txt)")

    # Forbid the parallel workers from writing byte-compiled .pyc files. On a
    # fresh environment, concurrent first-imports otherwise race on writing a
    # dependency's .pyc (one worker reading a half-written file raises a
    # spurious ModuleNotFoundError -- e.g. deep inside sympy.polys). With this
    # set, the only writer is the single-threaded compileall pass below, so a
    # truncated .pyc can never exist; workers read the complete cache (or, if a
    # file is missing, the source) but never write. This removes the race
    # entirely, including for certificates that spawn their own subprocesses.
    env = dict(env)
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    # Pre-compile every installed package single-threaded (compileall writes
    # explicitly, so it is unaffected by the flag above) and import the heavy
    # extensions once, so the parallel run has a warm, complete cache.
    subprocess.run(
        [python, "-c",
         "import compileall, sysconfig; "
         "[compileall.compile_dir(sysconfig.get_paths()[k], quiet=1) "
         "for k in ('purelib', 'platlib')]; "
         "import sympy, sympy.polys, numpy, mpmath, cypari2"],
        env=env, capture_output=True)

    pub, excluded, _refuted = inventory()
    libs, runnable = [], []
    for p in pub:
        (runnable if is_runnable(p) else libs).append(p)
    if only:
        runnable = [p for p in runnable if re.search(only, p)]

    top_level = sorted(p for p in runnable if os.path.dirname(p) == "certs")
    by_bucket: dict[str, list[str]] = {}
    for p in runnable:
        if p in top_level:
            continue
        by_bucket.setdefault(os.path.dirname(p), []).append(p)

    results: list[dict] = []
    lock = threading.Lock()

    def run_list(paths: list[str]):
        for p in sorted(paths):
            status, dt, detail = run_one(p, python, env)
            with lock:
                results.append(dict(script=p, status=status,
                                    seconds=round(dt, 1), detail=detail))
                print(f"  {status:24s} {dt:8.1f}s  {p}"
                      + (f"  -- {detail}" if detail else ""), flush=True)

    threads = [threading.Thread(target=run_list, args=(paths,))
               for paths in by_bucket.values()]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    # consolidated wrappers re-run whole topical suites: strictly after,
    # serially, so no directory sees two concurrent executions
    run_list(top_level)

    results.sort(key=lambda r: r["script"])
    n_fail = sum(not r["status"].startswith("PASS") for r in results)
    n_ref = sum(r["status"] == "PASS(refutation-record)" for r in results)
    n_pass = len(results) - n_fail - n_ref

    with open(report_path, "w", encoding="utf-8") as fh:
        fh.write("certs/run_all.py summary "
                 f"({time.strftime('%Y-%m-%d %H:%M:%S')})\n")
        fh.write(f"interpreter: {python}\n")
        fh.write(f"published .py files: {len(pub) + len(excluded)}; runnable: "
                 f"{len(runnable)}; libraries (import-only, skipped): "
                 f"{len(libs)}; excluded exploratory probes: {len(excluded)}\n")
        fh.write(f"result: {len(results) - n_fail}/{len(results)} green "
                 f"({n_pass} passed, {n_ref} refutation-records verified, "
                 f"{n_fail} failed)\n\n")
        fh.write(f"{'STATUS':24s} {'SECONDS':>8s}  SCRIPT\n")
        for r in results:
            fh.write(f"{r['status']:24s} {r['seconds']:8.1f}  {r['script']}"
                     + (f"  -- {r['detail']}" if r["detail"] else "") + "\n")
        if libs:
            fh.write("\nlibraries (no top-level code; imported by the "
                     "scripts above):\n")
            for p in libs:
                fh.write(f"  {p}\n")
        if excluded:
            fh.write("\nexcluded exploratory probes (not pass/fail suite "
                     "members):\n")
            for p in excluded:
                fh.write(f"  {p}\n")
    return results, n_fail


def main(argv: list[str]) -> int:
    python = DEFAULT_PY
    only = None
    args = list(argv)
    while args:
        a = args.pop(0)
        if a == "--python":
            python = args.pop(0)
        elif a == "--only":
            only = args.pop(0)
        else:
            sys.exit(f"run_all: unknown arg {a!r}")
    results, n_fail = run_suite(python=python, only=only)
    n_ref = sum(r["status"] == "PASS(refutation-record)" for r in results)
    print(f"\nrun_all: {len(results) - n_fail}/{len(results)} green "
          f"({n_ref} refutation-records verified, {n_fail} failed); "
          f"report: {os.path.relpath(REPORT, ROOT)}")
    return 1 if n_fail else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
