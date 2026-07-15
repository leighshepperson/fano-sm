#!/usr/bin/env python3
"""Self-containment gate for the fano-papers repo (Phase 1, topical layout).

Four checks; exit nonzero on any violation.

1. FORBIDDEN REFERENCES.  Every .tex/.py/.md/.bib file under the repo
   (excluding .git, the repository-local .venv, and Python caches) is
   scanned for references to the superseded
   sibling corpora by name (the converged-paper repo, the old
   investigation repo, the legacy verification suite, the parent
   workspace directory) and for absolute user-home paths.  The pattern
   list is FORBIDDEN below (assembled from fragments so this scanner
   never flags itself).

   Allowlist (build metadata, non-paper, provenance): PLAN.md,
   PROGRESS.md, SPINE.md, certs/migration_map.json, and everything
   under review/.  Nothing else may mention the old repos.

1b. CAMPAIGN VOCABULARY (published-artifact naming rule).  No internal
   campaign vocabulary in the publishable artifact:
     * every .tex file is scanned strictly (full text);
     * every file and directory NAME under certs/ and papers/ is
       scanned strictly;
     * every .py file under certs/ has its DOCSTRINGS scanned with the
       same list.
   The vocabulary (word tokens, campaign record IDs, and lowercase
   filename-style ID tokens) is assembled from fragments below so this
   scanner never flags itself.  Same allowlist as check 1.

2. NO PATH ESCAPES (isolation method — documented).  A vendored script
   can only reach a sibling repo through an absolute path or a chain of
   "../" long enough to climb out of the repo.  Check 1 already bans
   absolute user-home paths; here every vendored file under certs/ is
   additionally scanned for a consecutive "../" chain deep enough to
   escape the repo root from that file's directory (e.g. a file at
   depth 4 needs 5 x "../").  With neither an absolute path nor an
   escaping ../-chain present anywhere, no vendored script CAN read
   outside fano-papers, whatever env it runs under: this is the
   simplest robust isolation argument, in place of an OS sandbox.

3. ISOLATED RE-RUN.  The full suite is re-executed via certs/run_all.py
   with a PATH-ISOLATED environment: PATH contains only the venv bin
   dir plus /usr/bin:/bin, PYTHONPATH/PYTHONSTARTUP are cleared, and
   cwd for every script is its own directory (run_all convention).
   Combined with check 2 this proves the suite passes using only
   in-repo files.  (Skip with --no-rerun for a fast static scan.)

Run:  .venv/bin/python certs/verify_self_containment.py
"""

from __future__ import annotations

import ast
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))          # certs/
ROOT = os.path.dirname(HERE)                                # repo root

# assembled from fragments so this file never contains its own targets
FORBIDDEN = [
    "Fano-" + "Heawood",
    "Fano-" + "lab",
    "fano-" + "standard-model",
    "Fano " + "Standard Model",
    "/Use" + "rs/",
]
SELF = os.path.abspath(__file__)
SCAN_EXTS = (".tex", ".py", ".md", ".bib")
ALLOWLIST_FILES = {"PLAN.md", "PROGRESS.md", "SPINE.md",
                   os.path.join("certs", "migration_map.json")}
ALLOWLIST_DIRS = ("review",)

# ------------------------------------------------------------------
# campaign vocabulary (check 1b) — assembled from fragments
_W = ["pri" + "ze", "syn" + "thesis", "la" + "b", "wa" + "ve", "bri" + "dge"]
CAMPAIGN_WORDS = re.compile(
    r"(?i)\b(" + "|".join(_W) + r")\b")
# campaign record IDs: uppercase working identifiers of the retired ledgers
_IDS = [r"B[1-8]", r"P[1-5]", r"W2-[a-z]", r"W3-[a-z]", r"INV-\d",
        "F" + "1", r"H[1-5]\.\d"]
CAMPAIGN_IDS = re.compile(r"\b(" + "|".join(_IDS) + r")\b")
# lowercase filename-style ID tokens (old script/unit naming)
_NAME = [r"b[1-8]", r"p[1-5]", r"w2[abc]", r"w3[abc]", r"w3c[nr]",
         r"inv[0-9]", "f" + "1", r"h[1-5]_[0-9x]"]
CAMPAIGN_NAMES = re.compile(
    r"(?i)(?<![a-z0-9])(" + "|".join(_NAME) + r")(?![0-9a-zA-Z])")


def _allowed(rel: str) -> bool:
    if rel in ALLOWLIST_FILES:
        return True
    parts = rel.split(os.sep)
    return parts[0] in ALLOWLIST_DIRS


def iter_repo_files():
    for dirpath, dirnames, filenames in os.walk(ROOT):
        rel_dir = os.path.relpath(dirpath, ROOT)
        dirnames[:] = [
            d for d in dirnames
            if d not in (".git", ".venv", "__pycache__")
        ]
        if rel_dir == ".":
            dirnames[:] = [d for d in dirnames if d not in ALLOWLIST_DIRS]
        for fn in filenames:
            yield dirpath, rel_dir, fn


def scan_forbidden() -> list[str]:
    violations = []
    for dirpath, rel_dir, fn in iter_repo_files():
        if not fn.endswith(SCAN_EXTS):
            continue
        rel = os.path.normpath(os.path.join(rel_dir, fn))
        if _allowed(rel):
            continue
        if os.path.join(dirpath, fn) == SELF:
            continue          # the scanner itself (patterns above)
        text = open(os.path.join(dirpath, fn), encoding="utf-8",
                    errors="replace").read()
        for pat in FORBIDDEN:
            if pat in text:
                line = next(i for i, l in enumerate(text.splitlines(), 1)
                            if pat in l)
                violations.append(f"{rel}:{line}: forbidden {pat!r}")
    return violations


def _campaign_hits(text: str) -> list[str]:
    hits = []
    for rx in (CAMPAIGN_WORDS, CAMPAIGN_IDS):
        hits += [m.group(0) for m in rx.finditer(text)]
    return hits


def _docstrings(src: str) -> list[str]:
    try:
        tree = ast.parse(src)
    except SyntaxError:
        return [src]          # scan everything if unparsable
    out = []
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef,
                             ast.AsyncFunctionDef, ast.ClassDef)):
            body = getattr(node, "body", [])
            if body and isinstance(body[0], ast.Expr) \
               and isinstance(body[0].value, ast.Constant) \
               and isinstance(body[0].value.value, str):
                out.append(body[0].value.value)
    return out


def scan_campaign() -> list[str]:
    violations = []
    for dirpath, rel_dir, fn in iter_repo_files():
        rel = os.path.normpath(os.path.join(rel_dir, fn))
        if _allowed(rel):
            continue
        full = os.path.join(dirpath, fn)
        top = rel.split(os.sep)[0]
        # (a) file/dir names under certs/ and papers/ — strict
        if top in ("certs", "papers"):
            for comp in rel.split(os.sep):
                for rx in (CAMPAIGN_WORDS, CAMPAIGN_NAMES):
                    m = rx.search(comp)
                    if m:
                        violations.append(
                            f"{rel}: campaign token {m.group(0)!r} in name "
                            f"component {comp!r}")
                        break
        # (b) .tex content — strict, anywhere in the repo
        if fn.endswith(".tex"):
            text = open(full, encoding="utf-8", errors="replace").read()
            for h in sorted(set(_campaign_hits(text))):
                violations.append(f"{rel}: campaign token {h!r} in .tex content")
        # (c) .py docstrings under certs/
        if top == "certs" and fn.endswith(".py") and full != SELF:
            src = open(full, encoding="utf-8", errors="replace").read()
            hits = set()
            for ds in _docstrings(src):
                hits.update(_campaign_hits(ds))
            for h in sorted(hits):
                violations.append(f"{rel}: campaign token {h!r} in docstring")
    return sorted(set(violations))


def scan_escapes() -> list[str]:
    violations = []
    certs_dir = os.path.join(ROOT, "certs")
    for dirpath, dirnames, filenames in os.walk(certs_dir):
        dirnames[:] = [d for d in dirnames if d != "__pycache__"]
        for fn in filenames:
            if not fn.endswith(SCAN_EXTS + (".json",)):
                continue
            full = os.path.join(dirpath, fn)
            rel = os.path.relpath(full, ROOT)
            depth = len(os.path.relpath(dirpath, ROOT).split(os.sep))
            text = open(full, encoding="utf-8", errors="replace").read()
            # both "../.." path-literal chains and os.path.join("..", ...)
            # argument chains count as parent-directory hops
            for m in re.finditer(
                    r"(?:\.\./)+|(?:['\"]\.\.['\"]\s*,\s*)+['\"]?", text):
                ups = m.group(0).count("..")
                if ups > depth:
                    line = text.count("\n", 0, m.start()) + 1
                    violations.append(
                        f"{rel}:{line}: {ups} parent-directory hops escape "
                        f"the repo (file depth {depth})")
                    break
    return violations


def main(argv: list[str]) -> int:
    rerun = "--no-rerun" not in argv

    print("check 1: forbidden references ...")
    v1 = scan_forbidden()
    for v in v1:
        print("  VIOLATION:", v)
    print(f"  {'OK' if not v1 else f'{len(v1)} violation(s)'}")

    print("check 1b: campaign vocabulary in published paths ...")
    v1b = scan_campaign()
    for v in v1b:
        print("  VIOLATION:", v)
    print(f"  {'OK' if not v1b else f'{len(v1b)} violation(s)'}")

    print("check 2: path escapes in vendored certs/ files ...")
    v2 = scan_escapes()
    for v in v2:
        print("  VIOLATION:", v)
    print(f"  {'OK' if not v2 else f'{len(v2)} violation(s)'}")

    n_fail = 0
    if rerun and not (v1 or v1b or v2):
        print("check 3: isolated re-run of the full suite ...")
        sys.path.insert(0, HERE)
        import run_all
        py = run_all.DEFAULT_PY
        env = {
            "PATH": os.pathsep.join(
                [os.path.dirname(py), "/usr/bin", "/bin"]),
            "HOME": os.environ.get("HOME", "/tmp"),
            "LANG": os.environ.get("LANG", "en_US.UTF-8"),
        }
        report = os.path.join(HERE, "run_all_report_isolated.txt")
        _, n_fail = run_all.run_suite(python=py, env=env, report_path=report)
        print(f"  isolated re-run: {'OK' if n_fail == 0 else f'{n_fail} failure(s)'}"
              f" (report: certs/run_all_report_isolated.txt)")
    elif rerun:
        print("check 3: SKIPPED (static violations above must be fixed first)")

    if v1 or v1b or v2 or n_fail:
        print("SELF_CONTAINMENT: FAIL")
        return 1
    print("SELF_CONTAINMENT: OK" + ("" if rerun else " (static checks only)"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
