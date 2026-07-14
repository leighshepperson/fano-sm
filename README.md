# fano-sm

[![verify](https://github.com/leighshepperson/fano-sm/actions/workflows/verify.yml/badge.svg)](https://github.com/leighshepperson/fano-sm/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21351455.svg)](https://doi.org/10.5281/zenodo.21351455)

Two research papers deriving structure of the Standard Model, and a related
piece of number theory, from a single finite object — the Fano plane — together
with the complete, independently re-runnable certificate suite that backs every
finite computation.

## The papers

- **`papers/paper1`** — *The Standard-Model gauge group and one generation from
  the Fano plane.* The gauge group and its global form, and the minimal chiral
  anomaly-consistent completion of the Fano-derived multiplet as exactly one
  Standard-Model generation.
- **`papers/paper2`** — *The Stark arithmetic of the Fano free layer.* The free
  layer as an ideal lattice, its identification with a ray class field of
  Q(√−7), and the identity L′(0,ψ) = log λ.

Each paper carries an appendix **claim index** mapping every computational
statement to the certificate that verifies it.

## Building the papers

```
cd papers/paper1 && latexmk -pdf main.tex
cd papers/paper2 && latexmk -pdf main.tex
```
A standard TeX Live installation (with `amsmath`, `amsthm`, `hyperref`) suffices.

## Reproducing the certificates

The certificate suite is fully self-contained: it reads and writes only inside
this repository.

```
python3 -m venv .venv
./.venv/bin/pip install -r requirements.txt
./.venv/bin/python certs/run_all.py                 # run every certificate
./.venv/bin/python certs/verify_self_containment.py # confirm nothing reaches outside the repo
```

`run_all.py` reports each named check as pass / fail (a small number of
certificates are *refutation records*: they verify that a registered claim was
correctly refuted, and are reported as such). `verify_self_containment.py`
scans the sources for outside references and re-runs the suite under a
path-isolated environment.

## Layout

```
papers/       the two manuscripts (LaTeX) + shared macros
certs/        the certificate suite, organised by paper and topic; lib/ holds
              shared code; run_all.py, verify_self_containment.py, registry.py
requirements.txt
```

## How to cite

An archived snapshot of this repository is deposited on Zenodo with a permanent
DOI: [10.5281/zenodo.21351455](https://doi.org/10.5281/zenodo.21351455) (this
concept DOI always resolves to the latest version). For example:

> Shepperson, L. (2026). *Standard-Model structure from the Fano plane*.
> Zenodo. https://doi.org/10.5281/zenodo.21351455

A machine-readable `CITATION.cff` is included, so GitHub shows a
"Cite this repository" button in the sidebar.

## Notes

An acknowledgements section in each paper records that the work was carried out
with extensive assistance from large language models; the conceptual framework,
mathematical questions, and research direction are the author's, and the author
accepts full responsibility for the correctness of the results. See `LICENSE`
for reuse terms.
