#!/usr/bin/env python3
"""the lambda3 unit STEP 7 — glue (RECORD-ONLY) and the two binding negative results.

Registered criteria (slate.json the lambda3 unit final_test, STEP 7 + statement):
  - glue computed as record-only: T/(K_f + K_c) = (Z/3)^2 (zero
    evidential weight; the struck 'Z/9 arithmetic shadow' sentence stays
    struck and is not discussed);
  - negative result recorded as binding in the STATEMENT: "S3 and w act
    trivially on the glue (Z/3)^2 (forced), so NO glue-action unit to
    Sector-I mu_3 exists at this site";
  - negative result (binding): no rational scale k' relates (K_f, w|) to
    (Z^4, k'C, M) — determinant obstruction k'^4 = 9 insoluble over Q.

FINDING (honest-death discipline): the registered w-triviality claim is
FALSE.  Computed exactly: S3 acts trivially on the glue (as registered),
and w is trivial on A_T (the registration's "automatic" ingredient, also
true) — but the inference "w trivial on A_T => w trivial on the glue" is
invalid (Nikulin gives A_T = H^perp/H, not H), and in fact w acts on the
glue (Z/3)^2 with ORDER 3 (unipotent, fixes exactly 3 of 9 cosets), for
the S3-symmetric w AND for every sampled ordering.  The checks below
certify the computed facts; the DISCREPANCY lines certify that the
registered expectation fails in its w-half.  Consequence: the registered
conclusion "no glue-action unit to Sector-I mu_3 at this site" loses
its w-leg; the order-3 w-action on the glue goes to the exploratory
quarantine (unregistered lead), NOT promoted here (status board rule 5).

Run: python cert_weld_lambda3_step7_glue_and_negatives.py
"""
import itertools
import random
import sys

import sympy as sp
from sympy import Matrix, Rational, eye

import lib_weld_lambda3 as L

t = sp.symbols("t")


def frac_label(v):
    return tuple(Rational(x) - sp.floor(Rational(x)) for x in v)


def main():
    ck = L.Checks()
    T = L.build_T()
    w = L.coxeter(T, L.SYM_ORDER)
    f_w = w**4 - w**3 - 3*w**2 - w + eye(8)
    p3_w = w**2 + w + eye(8)
    Bf = L.integer_kernel(f_w)
    Bc = L.integer_kernel(p3_w * p3_w)
    Gf = Bf.T * T * Bf
    Gc = Bc.T * T * Bc
    Wf = (Bf.T * Bf).inv() * Bf.T * (w * Bf)
    Wc = (Bc.T * Bc).inv() * Bc.T * (w * Bc)

    U8 = Matrix.hstack(Bf, Bc)
    U8i = U8.inv()
    ck.check("glue_group_(Z3)^2_SNF",
             L.snf_diagonal(U8) == [1, 1, 1, 1, 1, 1, 3, 3])

    # S3 acts trivially on the glue (registered half that HOLDS)
    Prot = L.perm_matrix([L.ROT[i] for i in range(8)])
    Pflip = L.perm_matrix([L.FLIP[i] for i in range(8)])
    ck.check("S3_trivial_on_glue_(g-1)T_in_KfplusKc_(registered_holds)",
             L.is_integer_matrix(U8i * (Prot - eye(8)))
             and L.is_integer_matrix(U8i * (Pflip - eye(8))))
    ck.check("S3_displacements_land_in_K_c_itself_(forced_form)",
             Matrix.hstack(Bc, (Prot - eye(8))).rank() == 4
             and Matrix.hstack(Bc, (Pflip - eye(8))).rank() == 4)

    # w trivial on A_T (the registration's "automatic" ingredient: TRUE)
    ck.check("w_trivial_on_A_T_((w-1)T^*_in_T)",
             L.is_integer_matrix((w - eye(8)) * T.inv()))

    # DISCREPANCY: registered "w trivial on the glue (forced)" FAILS.
    w_glue_trivial = L.is_integer_matrix(U8i * (w - eye(8)))
    w3_glue_trivial = L.is_integer_matrix(U8i * (w**3 - eye(8)))
    # coset count fixed by w: enumerate the 9 cosets
    seen = {}
    for coeffs in itertools.product(range(3), repeat=8):
        x = Matrix(8, 1, list(coeffs))
        seen.setdefault(frac_label(U8i * x), x)
        if len(seen) == 9:
            break
    fixed = sum(1 for lab, rep in seen.items()
                if frac_label(U8i * (w * rep)) == lab)
    ck.check("DISCREPANCY_registered_w_glue_triviality_REFUTED"
             "_w_acts_with_order_3_fixing_3_of_9",
             (not w_glue_trivial) and w3_glue_trivial
             and len(seen) == 9 and fixed == 3)
    # nontrivial also on the component discriminant groups
    ck.check("w_NONtrivial_on_A_Kf_and_A_Kc_(computed_fact)",
             (not L.is_integer_matrix((Wf - eye(4)) * Gf.inv()))
             and (not L.is_integer_matrix((Wc - eye(4)) * Gc.inv())))
    # ordering-independence of the discrepancy (5 random orderings)
    rng = random.Random(777)
    ok = True
    for _ in range(5):
        order = list(range(8))
        rng.shuffle(order)
        w2 = L.coxeter(T, order)
        fw2 = w2**4 - w2**3 - 3*w2**2 - w2 + eye(8)
        pw2 = w2**2 + w2 + eye(8)
        U2 = Matrix.hstack(L.integer_kernel(fw2),
                           L.integer_kernel(pw2 * pw2))
        ok &= (not L.is_integer_matrix(U2.inv() * (w2 - eye(8))))
        ok &= L.is_integer_matrix(U2.inv() * (w2**3 - eye(8)))
    ck.check("w_glue_nontriviality_holds_for_5_random_orderings_seed_777",
             ok)

    print()
    print("GLUE RECORDED (zero evidential weight): T/(K_f + K_c) = "
          "(Z/3)^2; S3 acts trivially (registered, holds); w is trivial "
          "on A_T (registered ingredient, holds).")
    print("REGISTERED-CLAUSE FAILURE (recorded per honest-death "
          "discipline): 'S3 AND W act trivially on the glue (forced)' is "
          "REFUTED in its w-half — w acts on the glue with order 3 "
          "(unipotent, fixes 3 of 9), for every sampled ordering.  The "
          "'forced' inference from w-triviality on A_T was invalid "
          "(A_T = H^perp/H, not H).")
    print("CONSEQUENCE: the registered negative conclusion 'NO glue-"
          "action bridge to Sector-I mu_3 exists at this site' stands "
          "only in its S3-leg; the w-leg is VOID.  EXPLORATORY "
          "QUARANTINE (unregistered, rule 5): w acts on the glue "
          "(Z/3)^2 as an order-3 unipotent — candidate future "
          "registration, carries no status here.")

    # determinant obstruction: k'^4 = 9 has no rational solution
    k = sp.symbols("k")
    sols = sp.solve(sp.Eq(k**4, 9), k)
    ck.check("k4_eq_9_no_rational_solution",
             [s for s in sols if s.is_rational] == [])
    ck.check("scale_obstruction_det_forces_k4_eq_9",
             Gf.det() == -27
             and all(int(C.det()) == -3 for C in L.attachment_cartans()))
    print("NEGATIVE RESULT (binding, holds): no rational scale k' with "
          "(K_f, w|) isometric to (Z^4, k'C, M): det forces k'^4 = 9, "
          "insoluble over Q.")

    return ck.finish()


if __name__ == "__main__":
    sys.exit(main())
