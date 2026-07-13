#!/usr/bin/env python3
"""the lambda3 unit STEP 0 — rebuild T and w (fresh code).

Registered criteria (slate.json the lambda3 unit final_test, STEP 0):
  - T = E6^(1) + pendant node at the hub; Gram det -27;
  - signature (7,1) by EXACT congruent diagonalization (no eigenvalues);
  - Coxeter charpoly f * Phi_3^2;
  - ordering-independence spot-check (~200 random orderings, seed logged).

Also fixes the run's canonical Coxeter element: the S3-symmetric ordering
SYM_ORDER = [pendant, hub, mids, tips] (mids/tips are pairwise-commuting
blocks, so w commutes with the arm-permutation S3 — verified here).

Run: python cert_weld_lambda3_step0_build_T.py
"""
import random
import sys

import sympy as sp
from sympy import eye

import lib_weld_lambda3 as L

t = sp.symbols("t")
TARGET = sp.Poly((t**4 - t**3 - 3*t**2 - t + 1) * (t**2 + t + 1)**2, t)
SEED = 20260711


def main():
    ck = L.Checks()

    T = L.build_T()
    ck.check("T_symmetric_evendiag_simply_laced",
             T == T.T and all(T[i, i] == 2 for i in range(8))
             and all(T[i, j] in (0, -1) for i in range(8) for j in range(8)
                     if i != j))

    # E6^(1) provenance: nodes 0..6 form affine E6 (det 0, corank 1,
    # marks (1,1,1,2,2,2,3)); node 7 is the pendant at the hub 0.
    E6a = T[:7, :7]
    ns = E6a.nullspace()
    marks = None
    if len(ns) == 1:
        v = ns[0]
        den = sp.ilcm(*[sp.fraction(x)[1] for x in v])
        w_ = [int(x * den) for x in v]
        g = 0
        for x in w_:
            g = sp.igcd(g, x)
        marks = sorted(abs(x) // g for x in w_)
    ck.check("E6_affine_subdiagram_det0_corank1_marks_1112223",
             E6a.det() == 0 and len(ns) == 1
             and marks == [1, 1, 1, 2, 2, 2, 3])
    ck.check("pendant_attached_at_hub_only",
             T[7, 0] == -1 and all(T[7, j] == 0 for j in (1, 2, 3, 4, 5, 6)))

    ck.check("det_T_minus27", T.det() == -27)
    sig = L.congruent_signature(T)
    ck.check("signature_T_(7,1)_exact_congruent_diagonalization",
             sig == (7, 1, 0))

    # canonical S3-symmetric Coxeter element
    w = L.coxeter(T, L.SYM_ORDER)
    ck.check("w_integral_unimodular", L.is_integer_matrix(w)
             and abs(w.det()) == 1)
    ck.check("w_preserves_T_gram", (w.T * T * w - T).is_zero_matrix)
    cp = sp.Poly(w.charpoly(t).as_expr(), t)
    ck.check("charpoly_w_equals_f_times_Phi3_squared", cp == TARGET)

    # mids {1,3,5} and tips {2,4,6} are pairwise non-adjacent (commuting
    # reflection blocks) -> SYM_ORDER product is S3-invariant
    ck.check("mid_and_tip_blocks_independent",
             all(T[i, j] == 0 for i in (1, 3, 5) for j in (1, 3, 5) if i != j)
             and all(T[i, j] == 0 for i in (2, 4, 6) for j in (2, 4, 6)
                     if i != j))
    Prot = L.perm_matrix([L.ROT[i] for i in range(8)])
    Pflip = L.perm_matrix([L.FLIP[i] for i in range(8)])
    ck.check("S3_generators_preserve_gram",
             (Prot.T * T * Prot - T).is_zero_matrix
             and (Pflip.T * T * Pflip - T).is_zero_matrix)
    ck.check("S3_order6_nonabelian",
             Prot**3 == eye(8) and Pflip**2 == eye(8)
             and Prot != eye(8) and Prot * Pflip != Pflip * Prot)
    ck.check("w_sym_commutes_with_S3",
             (w * Prot - Prot * w).is_zero_matrix
             and (w * Pflip - Pflip * w).is_zero_matrix)

    # ordering-independence spot check: 200 random orderings, same charpoly
    rng = random.Random(SEED)
    ok = True
    for _ in range(200):
        order = list(range(8))
        rng.shuffle(order)
        cpr = sp.Poly(L.coxeter(T, order).charpoly(t).as_expr(), t)
        if cpr != TARGET:
            ok = False
            break
    ck.check(f"charpoly_ordering_independent_200_random_orderings_seed_{SEED}",
             ok)

    return ck.finish()


if __name__ == "__main__":
    sys.exit(main())
