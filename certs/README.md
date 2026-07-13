# certs/ — self-contained certificate tree (topical layout)

Layout (organized by paper and topic):

- `paper1/{gauge, anomaly, weak, dichotomy, generation, family}/` —
  certificates for Paper I; `paper2/{lattice, rayclass, stark, weld,
  spectra}/` — certificates for Paper II.
- File naming: `cert_<topic>_<slug>.py` (primary certificates),
  `independent_<topic>_<slug>.py` (adversarial-twin / independent
  reimplementations), `lib_<topic>_<slug>.py` (unit libraries).
- `lib/` — shared support code and data: `core/` (cap-algebra /
  category / group / integer-linear-algebra modules), the frozen
  support snapshots `spectral_core/`, `duality_core/`, `category_core/`,
  `colour_core/`, `selector_core/`, plus `lib/data/` (shared data files
  and the registered-target records).
- Consolidated suite wrappers at this level
  (`cert_suite_foundations.py`, `cert_suite_family_tower.py`,
  `cert_suite_stark_twist_weld.py`, `cert_suite_eta_regulator_shadow.py`)
  re-execute whole topical suites end to end.
- `migration_map.json` — build metadata: pre-restructure path ->
  published path for every vendored file, with the internal spine IDs
  each file certifies, the six expected-refutation records, and the
  excluded exploratory probes.
- `registry.py` resolves every SPINE.md cert pointer to the published
  tree and emits `papers/paper*/claim_index.tex` (published labels
  only) plus `label_map.json` (build metadata).
- `run_all.py` executes the full suite (refutation records must
  reproduce their recorded negative signatures exactly);
  `verify_self_containment.py` checks the repo references nothing
  outside itself and re-runs the suite in a path-isolated environment.

Venv recipe (the suite assumes a sibling venv at `../.venv` relative to
the repo root, i.e. `fano-papers/../.venv`):

    python3 -m venv ../.venv
    ../.venv/bin/pip install -r requirements.txt   # sympy==1.14.*, cypari2, mpmath, numpy

Run everything:

    ../.venv/bin/python certs/run_all.py
    ../.venv/bin/python certs/verify_self_containment.py
