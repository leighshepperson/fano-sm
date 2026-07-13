#!/usr/bin/env python3
"""the lambda3 unit STEP 1 — semisimplicity of w: f(w) * Phi_3(w) = 0, minpoly = f*Phi_3.

Registered criterion (slate.json the lambda3 unit final_test, STEP 1): verify
f(w)*Phi_3(w) = 0 (semisimplicity lemma).  The Jordan-block refutation
clause is STRUCK as unreachable in the registration and is not tested.

Since f and Phi_3 are irreducible over Q and charpoly(w) = f*Phi_3^2, the
divisors of f*Phi_3 are 1, f, Phi_3, f*Phi_3; f(w) != 0 and Phi_3(w) != 0
then force minpoly(w) = f*Phi_3 exactly (squarefree => w semisimple).

Promotion sketch (definite-complement argument, recorded in NOTES.md):
the f-part of T (x) R carries signature (3,1) (Salem hyperbolic pair +
definite unit-circle pair), so the Phi_3-primary part is DEFINITE (4,0);
w restricted to it lies in a compact orthogonal group, hence is
semisimple, hence its minpoly is Phi_3, not Phi_3^2.

Run: python cert_weld_lambda3_step1_semisimplicity.py
"""
import sys

import sympy as sp
from sympy import eye

import lib_weld_lambda3 as L

t = sp.symbols("t")


def main():
    ck = L.Checks()
    T = L.build_T()
    w = L.coxeter(T, L.SYM_ORDER)

    f_w = w**4 - w**3 - 3*w**2 - w + eye(8)
    p3_w = w**2 + w + eye(8)

    ck.check("f_irreducible_over_Q",
             len(sp.factor_list(t**4 - t**3 - 3*t**2 - t + 1, t)[1]) == 1)
    ck.check("Phi3_irreducible_over_Q",
             len(sp.factor_list(t**2 + t + 1, t)[1]) == 1)

    ck.check("f(w)_times_Phi3(w)_is_zero", (f_w * p3_w).is_zero_matrix)
    ck.check("Phi3(w)_times_f(w)_is_zero_(commute)",
             (p3_w * f_w).is_zero_matrix)
    ck.check("f(w)_nonzero", not f_w.is_zero_matrix)
    ck.check("Phi3(w)_nonzero", not p3_w.is_zero_matrix)
    # hence minpoly(w) = f * Phi_3 exactly (squarefree): w is semisimple.
    ck.check("Phi3(w)_squared_nonzero_(charpoly_multiplicity_2_but_minpoly_1)",
             not (p3_w * p3_w).is_zero_matrix)

    # rank echo: rank f(w) = 4 = rank Phi_3(w)... over Q
    ck.check("rank_f(w)_is_4", f_w.rank() == 4)
    ck.check("rank_Phi3(w)_is_4", p3_w.rank() == 4)

    print("NOTE: Jordan-block refutation clause STRUCK as unreachable "
          "(per registration); not tested.")
    return ck.finish()


if __name__ == "__main__":
    sys.exit(main())
