#!/usr/bin/env python3
"""the lambda3 unit STEP 3 — Gate 0: S6-as-stated (T =? C + A2 + A2) refuted by
discriminant groups, by SNF comparison ONLY.

Registered criterion (slate.json the lambda3 unit final_test, STEP 3): Gate 0 by SNF
comparison only (no Conway-Sloane 2-adic symbols — the outcome is
predetermined; this is documentation, not a test).  Recorded result:
disc(T) = Z/3 + Z/9 while disc(C + A2 + A2) = (Z/3)^3, so the direct-sum
identification S6-as-stated is REFUTED.  The corrected form (glued
decomposition with index-9 glue) is what the lambda3 unit actually claims.

Run: python cert_weld_lambda3_step3_gate0.py
"""
import sys

import sympy as sp
from sympy import Matrix

import lib_weld_lambda3 as L


def main():
    ck = L.Checks()
    T = L.build_T()
    A2 = Matrix([[2, -1], [-1, 2]])

    snf_T = L.snf_diagonal(T)
    ck.check("SNF_T_gives_disc_Z3_plus_Z9",
             snf_T == [1, 1, 1, 1, 1, 1, 3, 9])

    carts = L.attachment_cartans()
    ok_all = True
    for i, C in enumerate(carts):
        S = sp.diag(C, A2, A2)
        snf_S = L.snf_diagonal(S)
        ok = (snf_S == [1, 1, 1, 1, 1, 3, 3, 3])
        ok_all &= ok
        ck.check(f"SNF_C{i}_plus_A2_plus_A2_gives_disc_(Z3)^3", ok)
        ck.check(f"attachment_cartan_{i}_SNF_1113",
                 L.snf_diagonal(C) == [1, 1, 1, 3])
    ck.check("disc_groups_DIFFER_Z3+Z9_vs_(Z3)^3",
             ok_all and snf_T != [1, 1, 1, 1, 1, 3, 3, 3])

    print("GATE 0 RECORDED: S6-as-stated (T isometric to C + A2 + A2 as a "
          "direct sum) is REFUTED by discriminant groups alone "
          "(Z/3+Z/9 vs (Z/3)^3).  Predetermined; documentation, not test.")
    return ck.finish()


if __name__ == "__main__":
    sys.exit(main())
