#!/usr/bin/env python3
"""Cert registry for the fano-papers repo (topical layout).

Reads SPINE.md (build metadata, the single source of truth), resolves
every cert pointer of every entry to its published path(s) under
certs/paper1/, certs/paper2/, certs/lib/ or certs/ (consolidated suite
wrappers), assigns each entry a PUBLISHED label keyed to its original
paper and topic (e.g. I-GAUGE-3, II-STARK-7, S-CORE-1 for shared
entries), and
emits the per-paper claim indexes:

    papers/paper1/claim_index.tex
    papers/paper2/claim_index.tex
    papers/paper3/claim_index.tex

The claim indexes contain PUBLISHED labels and published file paths
only — no internal working identifiers.  The mapping internal spine ID
-> published label is written to certs/label_map.json (build metadata)
so the audit trail survives without appearing in any published artifact.

Grouping by paper follows the SPINE.md section-4 index table (Paper
column).  The registry FAILS LOUDLY (nonzero exit, named entry and
token) on any pointer it cannot map to an existing published file,
glob, or directory.

Run:  .venv/bin/python certs/registry.py   (any cwd works)
"""

from __future__ import annotations

import glob as globmod
import json
import os
import re
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))          # certs/
ROOT = os.path.dirname(HERE)                                # repo root
SPINE = os.path.join(ROOT, "SPINE.md")

PAPER1_TOPICS = ("gauge", "anomaly", "weak", "dichotomy", "generation", "family")
PAPER2_TOPICS = ("lattice", "rayclass", "stark", "weld", "spectra")

# The v2 three-paper split preserves stable public labels.  Paper III
# prints selected existing S-/II- rows rather than relabelling them.
# P3_ONLY_IDS move out of Papers I/II; P3_SHARED_IDS remain in the
# rigorous paper that still uses their exact mathematical component.
P3_ONLY_IDS = {
    "W3C-M1-PRED",
    "F1-F2BAR",
    "PZ-QLT-CHANNELS",
    "PZ-DET-WORDS",
    "PZ-NEUTRAL-INC",
    "PZ-NEUTRAL-FORM",
    "W3CR-CHARGED",
    "W3CN-NEUTRAL",
}
P3_SHARED_IDS = {
    "CONV-2.0",
    "CONV-4.1",
    "LAB-2.3",
    "F1-LEMMA-D0",
    "LAB-2.4",
    "F1-NOMAP",
    "F1-D5-PELL",
}
P3_IDS = P3_ONLY_IDS | P3_SHARED_IDS

# paper-section -> topic, for entries whose pointers do not land in a
# topic directory (hand proofs, citations, shared conventions)
SECTION_TOPIC_1 = {1: "gauge", 2: "gauge", 3: "gauge", 4: "weak",
                   5: "dichotomy", 6: "generation", 7: "family",
                   8: "anomaly", 9: "anomaly", 10: "dichotomy"}
SECTION_TOPIC_2 = {1: "lattice", 2: "rayclass", 3: "rayclass", 4: "stark",
                   5: "weld", 6: "stark", 7: "spectra"}


class RegistryError(SystemExit):
    pass


def fail(msg: str) -> None:
    raise RegistryError(f"REGISTRY FAIL: {msg}")


def disk_inventory() -> tuple[set[str], dict[str, list[str]]]:
    files: set[str] = set()
    by_base: dict[str, list[str]] = defaultdict(list)
    for dirpath, dirnames, filenames in os.walk(os.path.join(ROOT, "certs")):
        dirnames[:] = [d for d in dirnames if d != "__pycache__"]
        for fn in filenames:
            rel = os.path.relpath(os.path.join(dirpath, fn), ROOT)
            files.add(rel)
            by_base[fn].append(rel)
    return files, by_base


# --------------------------------------------------------------------------
# SPINE parsing
# --------------------------------------------------------------------------

ENTRY_RE = re.compile(r"^### (?P<id>[A-Z0-9][A-Za-z0-9.\-]*) — (?P<title>.*)$")
FIELD_RE = re.compile(r"^- \*\*(?P<key>[A-Za-z ()\-0-9,]+?):\*\* ?(?P<val>.*)$")


def parse_entries(text: str) -> dict[str, dict[str, str]]:
    entries: dict[str, dict[str, str]] = {}
    cur = None
    for line in text.splitlines():
        m = ENTRY_RE.match(line)
        if m:
            cur = entries.setdefault(m.group("id"), {"title": m.group("title")})
            continue
        if cur is None:
            continue
        f = FIELD_RE.match(line)
        if f:
            key = f.group("key").strip()
            if key.startswith("Editor note") or key.startswith("Absorbed remark"):
                key = "notes"
            cur[key] = (cur.get(key, "") + " " + f.group("val")).strip()
    return entries


INDEX_ROW_RE = re.compile(r"^\| (?P<id>[A-Z0-9][A-Za-z0-9.\-]*) \| ")


def parse_index_table(text: str):
    rows = []
    for line in text.splitlines():
        if not INDEX_ROW_RE.match(line):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if cells and cells[0] == "ID":
            continue
        if len(cells) != 5:
            fail(f"index row with {len(cells)} cells: {line!r}")
        rows.append(dict(zip(("id", "kind", "grade", "paper", "certs"), cells)))
    return rows


# --------------------------------------------------------------------------
# pointer extraction + resolution (published tree)
# --------------------------------------------------------------------------

TOKEN_RE = re.compile(
    r"certs/[A-Za-z0-9_\-./*]*[A-Za-z0-9_*]"
    r"|[A-Za-z0-9_][A-Za-z0-9_\-./*]*\.(?:py|md|json|log|tex|txt)\b"
)


def extract_tokens(certs_line: str) -> list[str]:
    toks = []
    for t in TOKEN_RE.findall(certs_line):
        t = t.strip(".,;")
        if t.startswith("review/") or "/review/" in t:
            continue          # archived provenance (build metadata, not certs)
        if t and t not in toks:
            toks.append(t)
    return toks


def resolve_token(tok: str, files: set[str], by_base: dict[str, list[str]],
                  entry_dirs: list[str], eid: str) -> list[str]:
    if tok in files:
        return [tok]
    if "*" in tok:
        hits = sorted(os.path.relpath(p, ROOT)
                      for p in globmod.glob(os.path.join(ROOT, tok)))
        if hits:
            return hits
        fail(f"{eid}: glob pointer {tok!r} matches nothing")
    d = tok.rstrip("/")
    if os.path.isdir(os.path.join(ROOT, d)) and d.startswith("certs/"):
        return [d + "/"]
    if "/" not in tok:
        hits = by_base.get(tok, [])
        local = [h for h in hits if os.path.dirname(h) in entry_dirs]
        if len(local) >= 1:
            return sorted(local)
        if len(hits) == 1:
            return hits
        if len(hits) > 1:
            fail(f"{eid}: ambiguous bare pointer {tok!r}: {hits}")
    fail(f"{eid}: unmapped pointer {tok!r}")
    return []


# --------------------------------------------------------------------------
# published labels
# --------------------------------------------------------------------------

def paper_tag(paper_field: str) -> str:
    p = paper_field
    both = ("both" in p) or ("shared" in p)
    has1 = bool(re.search(r"\bI\b", p))
    has2 = bool(re.search(r"\bII\b", p))
    if both or (has1 and has2):
        return "S"
    if has2:
        return "II"
    if has1:
        return "I"
    fail(f"cannot classify paper field {paper_field!r}")


def topic_from_paths(paths: list[str]) -> str | None:
    for p in paths:
        m = re.match(r"certs/paper[12]/([a-z0-9]+)/", p)
        if m:
            return m.group(1)
    return None


def topic_from_section(tag: str, paper_field: str) -> str:
    if tag == "S":
        return "core"
    table = SECTION_TOPIC_1 if tag == "I" else SECTION_TOPIC_2
    pat = r"I{1,2}\s*§\s*(\d+)" if tag == "II" else r"\bI\s*§\s*(\d+)"
    if tag == "II":
        m = re.search(r"II\s*§\s*(\d+)", paper_field)
    else:
        m = re.search(r"(?<!I)I\s*§\s*(\d+)", paper_field)
    if m:
        return table.get(int(m.group(1)), "core")
    return "core"


# --------------------------------------------------------------------------
# LaTeX emission
# --------------------------------------------------------------------------

TEX_MAP = {
    "&": r"\&", "%": r"\%", "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}",
    "$": r"\$", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}",
    "§": r"\S{}", "–": "--", "—": "---", "…": r"\dots{}",
    "＋": "+", "→": r"$\to$", "≈": r"$\approx$",
    "ℚ": r"$\mathbb{Q}$", "ℤ": r"$\mathbb{Z}$",
    "×": r"$\times$", "'": "'", "“": "``", "”": "''",
}


def tex_escape(s: str) -> str:
    return "".join(TEX_MAP.get(ch, ch) for ch in s)


# published-cell sanitizer: internal working identifiers may not appear in
# the claim indexes; grade WORDING is otherwise preserved verbatim
_UNIT = {"1": "lambda3", "2": "dictionary", "3": "Clifford", "4": "McKay",
         "5": "selector", "6": "Schur", "7": "colour", "8": "tower"}
_PSUITE = {"1": "generation", "2": "parity", "3": "glue", "4": "gate",
           "5": "PG(6,2)"}
_SANITIZE = [
    (re.compile(r"\bB([1-8])\b"), lambda m: f"{_UNIT[m.group(1)]}-unit"),
    (re.compile(r"\bP([1-5])\b"), lambda m: f"{_PSUITE[m.group(1)]}-suite"),
    (re.compile(r"\bH([1-5])\.(\d[a-z()]*)\b"), r"claim \1.\2"),
    (re.compile(r"\bF1\b"), "Stark-suite"),
    (re.compile(r"\bW2-?([abc])\b"), r"round-2\1"),
    (re.compile(r"\bW3-?([abc])\b"), r"round-3\1"),
    (re.compile(r"\bINV-?(\d)\b"), r"investigation \1"),
    (re.compile(r"(?i)\bprize\b"), "program"),
    (re.compile(r"(?i)\bsynthesis\b"), "cross-corpus"),
    (re.compile(r"(?i)\bwave\b"), "round"),
    (re.compile(r"(?i)\bbridge\b"), "unit"),
    (re.compile(r"\blab\b|\bLab\b|\bLAB\b"), "investigation"),
]


def sanitize_cell(s: str) -> str:
    for rx, rep in _SANITIZE:
        s = rx.sub(rep, s)
    return s


HEADER = r"""%% AUTO-GENERATED by certs/registry.py — do not edit by hand.
%% Claim index for {paper}: published label, kind, grade (abbreviated),
%% and the certificate path(s), printed relative to certs/.  Paths
%% sharing a directory are grouped brace-style: dir/{{a.py, b.py}}
%% abbreviates certs/dir/a.py, certs/dir/b.py.
%% Each printed Label is a named PDF destination for \certref{{LABEL}}.
\begin{{longtable}}{{@{{}}>{{\raggedright\arraybackslash}}p{{0.13\textwidth}}>{{\raggedright\arraybackslash}}p{{0.09\textwidth}}>{{\raggedright\arraybackslash}}p{{0.17\textwidth}}>{{\raggedright\arraybackslash}}p{{0.53\textwidth}}@{{}}}}
\textbf{{Label}} & \textbf{{Kind}} & \textbf{{Grade}} & \textbf{{Certificates}} \\
\hline
\endhead
"""

# fallback display for rows with no machine-checkable pointer
FALLBACK = {
    "hand": "hand proof",
    "citations": "citations",
    "hand + citations": "hand proof + citations",
}


def fallback_cell(cell: str) -> str:
    c = cell.strip()
    if c in FALLBACK:
        return FALLBACK[c]
    low = c.lower()
    if "citation" in low and "cert" not in low:
        return "citations"
    if low.startswith("hand"):
        return "hand proof"
    if "restated in entry" in low:
        return "stated in the text (convention)"
    return "stated in the text"


def group_paths(paths: list[str]) -> list[str]:
    """Group resolved paths brace-style by directory for compact display:
    dir/{a.py, b.py} abbreviates dir/a.py, dir/b.py.  Display only; the
    resolved full paths are unchanged and re-checked on every run."""
    groups: dict[str, list[str]] = {}
    order: list[str] = []
    for p in paths:
        if p.startswith("certs/"):
            p = p[len("certs/"):] or "certs/"
        d, b = os.path.split(p.rstrip("/"))
        if p.endswith("/"):          # directory pointer: print as-is
            d, b = p, ""
        if d not in groups:
            groups[d] = []
            order.append(d)
        if b:
            groups[d].append(b)
    out = []
    for d in order:
        bs = groups[d]
        if not bs:
            out.append(d)
        elif len(bs) == 1:
            out.append(f"{d}/{bs[0]}" if d else bs[0])
        else:
            out.append((d + "/" if d else "") + "{" + ", ".join(bs) + "}")
    return out


def emit(paper_name: str, rows: list[dict], resolved: dict[str, list[str]],
         labels: dict[str, str], out_path: str) -> int:
    lines = [HEADER.format(paper=paper_name)]
    for r in rows:
        paths = resolved[r["id"]]
        if paths:
            certcell = ", ".join(rf"\texttt{{{tex_escape(p)}}}"
                                 for p in group_paths(paths))
        else:
            certcell = tex_escape(fallback_cell(r["certs"]))
        published_label = labels[r["id"]]
        lines.append(
            f"\\hypertarget{{claim:{published_label}}}{{{tex_escape(published_label)}}} & "
            f"{tex_escape(sanitize_cell(r['kind']))} & "
            f"{tex_escape(sanitize_cell(r['grade']))} & {certcell} \\\\"
        )
    lines.append(r"\end{longtable}")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return len(rows)


# --------------------------------------------------------------------------

def main() -> None:
    with open(SPINE, encoding="utf-8") as fh:
        text = fh.read()

    entries = parse_entries(text)
    rows = parse_index_table(text)
    files, by_base = disk_inventory()

    if not rows:
        fail("no index rows parsed from SPINE.md")
    missing = [r["id"] for r in rows if r["id"] not in entries]
    if missing:
        fail(f"index rows without a spine entry: {missing}")

    resolved: dict[str, list[str]] = {}
    n_pointers = 0
    for r in rows:
        eid = r["id"]
        certs_line = entries[eid].get("Certs", "")
        tokens = extract_tokens(certs_line)
        entry_dirs: list[str] = []
        out: list[str] = []
        full = [t for t in tokens if "/" in t]
        bare = [t for t in tokens if "/" not in t]
        for tok in full + bare:
            for p in resolve_token(tok, files, by_base, entry_dirs, eid):
                if p not in out:
                    out.append(p)
                d = p.rstrip("/") if p.endswith("/") else os.path.dirname(p)
                if d not in entry_dirs:
                    entry_dirs.append(d)
        resolved[eid] = out
        n_pointers += len(out)

    # published labels: sequential per (paper tag, topic), index order
    labels: dict[str, str] = {}
    counters: dict[tuple[str, str], int] = defaultdict(int)
    for r in rows:
        tag = paper_tag(r["paper"])
        topic = topic_from_paths(resolved[r["id"]]) \
            or topic_from_section(tag, r["paper"])
        counters[(tag, topic)] += 1
        labels[r["id"]] = f"{tag}-{topic.upper()}-{counters[(tag, topic)]}"

    n1 = emit("Paper I", [r for r in rows
                           if paper_tag(r["paper"]) in ("I", "S")
                           and r["id"] not in P3_ONLY_IDS],
              resolved, labels,
              os.path.join(ROOT, "papers", "paper1", "claim_index.tex"))
    n2 = emit("Paper II", [r for r in rows
                            if paper_tag(r["paper"]) in ("II", "S")
                            and r["id"] not in P3_ONLY_IDS],
              resolved, labels,
              os.path.join(ROOT, "papers", "paper2", "claim_index.tex"))
    n3 = emit("Paper III", [r for r in rows if r["id"] in P3_IDS],
              resolved, labels,
              os.path.join(ROOT, "papers", "paper3", "claim_index.tex"))

    with open(os.path.join(HERE, "label_map.json"), "w", encoding="utf-8") as fh:
        json.dump({"note": ("Build metadata: internal spine ID -> published "
                            "label used in the claim indexes."),
                   "labels": labels}, fh, indent=1)

    print(f"registry: {len(rows)} entries, {n_pointers} published pointers "
          f"resolved; paper1 rows: {n1}; paper2 rows: {n2}; "
          f"paper3 rows: {n3}")
    print("REGISTRY_OK")


if __name__ == "__main__":
    main()
