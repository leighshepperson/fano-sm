# fano-sm

One concise paper: **Steinberg cohomology of the Fano plane and an anchored anomaly-free completion**.

- [Read the paper](paper/main.pdf)
- [LaTeX source](paper/main.tex)
- [Exact verification](verify.py)
- [Revision notes](REVISION.md)

The paper proves an orbit-incidence formula for the first cohomology of a graph's integral cycle lattice. For the standard projective plane PG(2,q), this gives

\[
H^1(\mathrm{GL}_3(\mathbb F_q);\mathrm{St}_q)\cong\mathbb Z/(q+1).
\]

For the Fano plane, it identifies the order-three class integrally with the augmentation lattice of the Singer normaliser's Galois quotient. It also records the classical finite triplet and binary-tetrahedral doublet.

A **separate conditional theorem** proves that a fixed triplet–doublet anchor for the chosen group S(U(3) × U(2)) has a unique totally chiral anomaly-free completion of least dimension: ten added states, giving the familiar fifteen-state fermion content. The proof uses a dimension bound and linear equations, with no bounded hypercharge search.

The finite geometry does **not** derive the continuous gauge group, the matter anchor, spacetime chirality, or the principle of minimality. No masses, couplings, family count, or dynamics are predicted.

## Reproduce

Python 3.10 or newer and SymPy are sufficient; PARI/GP is no longer needed.

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python verify.py
```

Or run `./reproduce.sh`. The verifier rebuilds the finite structures from scratch, uses exact arithmetic, and fails on any discrepancy. It does not read saved certificate outputs or use network access.

To compile the paper, install a standard TeX Live distribution with `latexmk`, `lmodern`, `microtype` and the AMS packages, then run:

```bash
latexmk -cd -pdf -interaction=nonstopmode -halt-on-error paper/main.tex
```

All mathematical proofs are in the paper. The program cross-checks the finite calculations; the cited anomaly classification is an external theorem.

## Previous versions

This rewrite supersedes the earlier multi-paper presentation. The former manuscripts, speculative branches and certificate suite remain recoverable in [Git history at 674f3e1](https://github.com/leighshepperson/fano-sm/tree/674f3e1ee6c99a3d7970dabf91bfa8cac6dbce7e). They are not part of the current paper. The earlier Zenodo deposit does not certify or identify this revision.

The paper is licensed CC BY 4.0; the verification code is additionally MIT licensed. See [LICENSE](LICENSE).
