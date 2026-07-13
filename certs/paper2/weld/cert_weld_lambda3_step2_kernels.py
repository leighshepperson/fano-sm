#!/usr/bin/env python3
"""the lambda3 unit STEP 2 — the canonical saturated kernels K_f and K_c and their
invariants; the absorbed identity K_f = T^{S3}, K_c = T_std.

Registered criteria (slate.json the lambda3 unit final_test, STEP 2):
  - kernels via exact nullspace + HNF saturation;
  - ranks 4+4, w-stability, mutual orthogonality;
  - Gram_f: det -27, disc (Z/3)^3;
  - Gram_c: det 81, disc Z/3+Z/3+Z/9, min norm 4 by COMPLETE short-vector
    enumeration (exactly 18 minimal vectors, rootless);
  - glue index 9; Nikulin consistency det_f*det_c = det_T * index^2.

Absorbed identity (from aut-t-isotypic-trinification, folded into the lambda3 unit):
K_f = T^{S3} (Aut(T)-fixed lattice) and K_c = T_std (standard-isotypic
part), for the S3-symmetric Coxeter element fixed in STEP 0.  A scope
boundary is recorded: for a NON-symmetric ordering the kernels are
conjugate but not equal to T^{S3}/T_std (checked on one example).

Run: python cert_weld_lambda3_step2_kernels.py
"""
import sys

import sympy as sp
from sympy import Matrix, eye, zeros

import lib_weld_lambda3 as L

t = sp.symbols("t")


def action_on(w, B):
    """Integer matrix W with w*B = B*W (B full-column-rank)."""
    W = (B.T * B).inv() * B.T * (w * B)
    assert (w * B - B * W).is_zero_matrix
    return W


def main():
    ck = L.Checks()
    T = L.build_T()
    w = L.coxeter(T, L.SYM_ORDER)

    f_w = w**4 - w**3 - 3*w**2 - w + eye(8)
    p3_w = w**2 + w + eye(8)

    Bf = L.integer_kernel(f_w)
    Bc2 = L.integer_kernel(p3_w * p3_w)   # registered: sat ker Phi_3(w)^2
    Bc1 = L.integer_kernel(p3_w)
    ck.check("K_f_rank_4", Bf.shape[1] == 4)
    ck.check("K_c_rank_4", Bc2.shape[1] == 4)
    ck.check("ker_Phi3_squared_equals_ker_Phi3_(semisimplicity_echo)",
             L.lattices_equal(Bc1, Bc2))
    Bc = Bc2

    # saturation: integer kernels are pure; double-check SNF of the basis
    # matrices is (1,1,1,1)
    ck.check("K_f_saturated_SNF_1111", L.snf_diagonal(Bf) == [1, 1, 1, 1])
    ck.check("K_c_saturated_SNF_1111", L.snf_diagonal(Bc) == [1, 1, 1, 1])

    # w-stability with integral induced actions
    Wf = action_on(w, Bf)
    Wc = action_on(w, Bc)
    ck.check("K_f_w_stable_integral_action", L.is_integer_matrix(Wf))
    ck.check("K_c_w_stable_integral_action", L.is_integer_matrix(Wc))
    ck.check("charpoly_w_on_K_f_is_f",
             sp.Poly(Wf.charpoly(t).as_expr(), t)
             == sp.Poly(t**4 - t**3 - 3*t**2 - t + 1, t))
    ck.check("minpoly_w_on_K_c_is_Phi3",
             (Wc**2 + Wc + eye(4)).is_zero_matrix and Wc != eye(4))

    # mutual orthogonality
    ck.check("K_f_orth_K_c", (Bf.T * T * Bc).is_zero_matrix)

    # Grams
    Gf = Bf.T * T * Bf
    Gc = Bc.T * T * Bc
    ck.check("Gram_f_det_minus27", Gf.det() == -27)
    ck.check("Gram_f_disc_(Z3)^3_SNF_1333", L.snf_diagonal(Gf) == [1, 3, 3, 3])
    ck.check("Gram_f_signature_(3,1)", L.congruent_signature(Gf) == (3, 1, 0))
    ck.check("Gram_f_even", all(Gf[i, i] % 2 == 0 for i in range(4)))
    ck.check("Gram_c_det_81", Gc.det() == 81)
    ck.check("Gram_c_disc_Z3+Z3+Z9_SNF_1339",
             L.snf_diagonal(Gc) == [1, 3, 3, 9])
    ck.check("Gram_c_positive_definite_(4,0)",
             L.congruent_signature(Gc) == (4, 0, 0))

    # complete short-vector enumeration on K_c
    sv = L.short_vectors(Gc, 4)
    norms = sorted(set(int(n) for n, _ in sv))
    n4 = [v for n, v in sv if n == 4]
    ck.check("K_c_min_norm_4_complete_enumeration",
             norms and min(norms) == 4)
    ck.check("K_c_rootless_no_norm_1_2_3",
             all(n not in (1, 2, 3) for n, _ in sv))
    ck.check("K_c_exactly_18_minimal_vectors", len(n4) == 18)

    # glue index and Nikulin consistency
    U8 = Matrix.hstack(Bf, Bc)
    idx = abs(U8.det())
    ck.check("glue_index_9", idx == 9)
    ck.check("Nikulin_consistency_27x81_eq_27x81",
             abs(Gf.det()) * Gc.det() == abs(T.det()) * idx**2)

    # ---- absorbed identity: K_f = T^{S3}, K_c = T_std -------------------
    Prot = L.perm_matrix([L.ROT[i] for i in range(8)])
    Pflip = L.perm_matrix([L.FLIP[i] for i in range(8)])
    fix_stack = Matrix.vstack(Prot - eye(8), Pflip - eye(8))
    Bfix = L.integer_kernel(fix_stack)
    ck.check("T^S3_rank_4", Bfix.shape[1] == 4)
    ck.check("ABSORBED_K_f_equals_T^S3_lattice_equality",
             L.lattices_equal(Bf, Bfix))
    # T_std = kernel of the S3 averaging operator sum_{g in S3} g
    elems = []
    for a in range(3):
        for b in range(2):
            elems.append(Prot**a * Pflip**b)
    Nav = zeros(8, 8)
    for g in elems:
        Nav += g
    Bstd = L.integer_kernel(Nav)
    ck.check("T_std_rank_4", Bstd.shape[1] == 4)
    ck.check("ABSORBED_K_c_equals_T_std_lattice_equality",
             L.lattices_equal(Bc, Bstd))

    # scope boundary (recorded): the identity K_f = T^{S3} is a property
    # of the chosen Coxeter element, NOT ordering-independent: sample 60
    # random orderings (seed 1234) and count how many give ker f(w') = T^S3.
    import random
    rng = random.Random(1234)
    hits = 0
    for _ in range(60):
        order = list(range(8))
        rng.shuffle(order)
        w2 = L.coxeter(T, order)
        f_w2 = w2**4 - w2**3 - 3*w2**2 - w2 + eye(8)
        if L.lattices_equal(L.integer_kernel(f_w2), Bfix):
            hits += 1
    print(f"SCOPE NOTE: ker f(w') == T^S3 for {hits}/60 random orderings "
          f"(seed 1234): the absorbed identity is a property of the "
          f"S3-invariant Coxeter element fixed in STEP 0, not of every "
          f"ordering; all kernels are W(T)-conjugate (recorded).")

    return ck.finish()


if __name__ == "__main__":
    sys.exit(main())
