#!/usr/bin/env python3
"""Run the certificate suite, print a summary, and (on full runs) regenerate
the paper's claim-index table.

Vendored copy (fano-papers/certs/converged/): all outputs stay inside this
directory — paper/generated/claim_index.tex and data/verify_results*.json are
written under certs/converged/.

Usage (from the repo root or from certs/converged/):
  python certs/cert_suite_foundations.py  # full suite; writes
                                        #   certs/converged/paper/generated/claim_index.tex
                                        #   certs/converged/data/verify_results.json
  python certs/cert_suite_foundations.py --fast
                                        # push-CI subset (sub-10 s modules);
                                        #   does NOT rewrite claim_index.tex
  python certs/cert_suite_foundations.py --with-adversarial
                                        # full suite + the adversarial twins
"""
from __future__ import annotations

import importlib
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "lib", "foundations_out")  # generated outputs
for _d in ("lib", "lib/core", "paper1/gauge", "paper1/weak",
           "paper1/dichotomy", "paper2/lattice"):
    sys.path.insert(0, os.path.join(HERE, *_d.split("/")))

import foundations_registry as registry  # noqa: E402

ADVERSARIAL = ["independent_lattice_deck_fresh", "independent_gauge_galois_fresh",
               "independent_gauge_klein_fresh", "independent_gauge_galois_colour",
               "independent_weak_galois"]
ADV_DIRS = {"independent_lattice_deck_fresh": "paper2/lattice",
            "independent_gauge_galois_fresh": "paper1/gauge",
            "independent_gauge_klein_fresh": "paper1/gauge",
            "independent_gauge_galois_colour": "paper1/gauge",
            "independent_weak_galois": "paper1/weak"}


def tex_escape(s):
    return s.replace("\\", r"\textbackslash{}").replace("_", r"\_") \
            .replace("&", r"\&").replace("%", r"\%").replace("#", r"\#") \
            .replace("^", r"\^{}")


def run_module(name):
    mod = importlib.import_module(name)
    t0 = time.time()
    checks = mod.run()
    dt = time.time() - t0
    ok = all(checks.values())
    failed = [k for k, v in checks.items() if not v]
    return ok, len(checks), failed, dt


def run_adversarial(name):
    """Adversarial twins are standalone scripts; run them as subprocesses so
    they stay import-isolated from the primary cert modules."""
    path = os.path.join(HERE, *ADV_DIRS[name].split("/"), name + ".py")
    t0 = time.time()
    proc = subprocess.run([sys.executable, path], capture_output=True,
                          text=True, cwd=os.path.dirname(path))
    dt = time.time() - t0
    return proc.returncode == 0, dt, proc.stdout[-2000:] + proc.stderr[-2000:]


def write_claim_index(results):
    """Emit paper/generated/claim_index.tex from the registry + results."""
    out = os.path.join(ROOT, "paper", "generated", "claim_index.tex")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    lines = [
        "% GENERATED FILE -- do not edit.",
        "% Written by certs/cert_suite_foundations.py from certs/foundations_registry.py.",
        "% Requires \\usepackage{longtable} in the preamble.",
        "\\begingroup\\footnotesize",
        "\\begin{longtable}{@{}lL{100pt}L{134pt}L{72pt}r@{}}",
        "\\caption{Claim index: frozen statements, proof status, and"
        " certificate modules.}\\label{tab:claim-index}\\\\",
        "\\toprule",
        "Statement & Proof status & Certificate module & Twins & Checks\\\\",
        "\\midrule",
        "\\endfirsthead",
        "\\toprule",
        "Statement & Proof status & Certificate module & Twins & Checks\\\\",
        "\\midrule",
        "\\endhead",
        "\\bottomrule",
        "\\endfoot",
    ]
    for c in registry.CLAIMS:
        claim = tex_escape(c["claim"])
        status = tex_escape(c["status"])
        if c["module"] is None:
            modcell = "---"
            checkcell = "---"
        else:
            r = results.get(c["module"])
            modcell = "\\texttt{%s}" % tex_escape(c["module"])
            if c.get("lemma"):
                modcell += " (= %s)" % tex_escape(c["lemma"])
            if r is None:
                checkcell = "not run"
            else:
                verdict = "pass" if r["ok"] else "\\textbf{FAIL}"
                checkcell = f"{r['n_checks']} ({verdict})"
        twins = ", ".join("\\texttt{%s}" % tex_escape(a)
                          for a in c["adversarial"]) or "---"
        lines.append(f"{claim} & {status} & {modcell} & {twins} & {checkcell}\\\\")
    lines.append("\\end{longtable}")
    lines.append("\\endgroup")
    with open(out, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return out


def main(argv):
    fast = "--fast" in argv
    with_adv = "--with-adversarial" in argv
    modules = registry.FAST_MODULES if fast else registry.ALL_MODULES

    print("=" * 72)
    print(f"CERTIFICATE SUITE ({'fast subset' if fast else 'full'})")
    print("=" * 72)

    results = {}
    total_checks = 0
    allok = True
    for name in modules:
        ok, n, failed, dt = run_module(name)
        results[name] = {"ok": ok, "n_checks": n, "failed": failed,
                         "seconds": round(dt, 2)}
        total_checks += n
        allok = allok and ok
        print(f"  [{'PASS' if ok else 'FAIL'}] {name:36s} "
              f"{n:3d} checks ({dt:6.1f}s)")
        for f in failed:
            print(f"         FAILED CHECK: {f}")

    adv_results = {}
    if with_adv:
        print("-" * 72)
        print("ADVERSARIAL TWINS (independent implementations)")
        for name in ADVERSARIAL:
            ok, dt, tail = run_adversarial(name)
            adv_results[name] = {"ok": ok, "seconds": round(dt, 2)}
            allok = allok and ok
            print(f"  [{'PASS' if ok else 'FAIL'}] adversarial/{name:28s} "
                  f"({dt:6.1f}s)")
            if not ok:
                print(tail)

    print("=" * 72)
    print(f"modules: {len(modules)}   checks: {total_checks}   "
          f"ALL PASSED = {allok}")
    print("=" * 72)

    payload = {"fast": fast, "modules": results, "adversarial": adv_results,
               "total_checks": total_checks, "all_passed": allok,
               "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S")}
    os.makedirs(os.path.join(ROOT, "data"), exist_ok=True)
    jpath = os.path.join(ROOT, "data",
                         "verify_results_fast.json" if fast
                         else "verify_results.json")
    with open(jpath, "w") as fh:
        json.dump(payload, fh, indent=2)
    print(f"results JSON: {jpath}")

    if not fast:
        tex = write_claim_index(results)
        print(f"claim index : {tex}")
    else:
        print("claim_index.tex not rewritten (fast subset run)")

    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
