#!/usr/bin/env python3
"""the glue suite STEP 0 — rebuild the II/IV weld from scratch and recompute every
the lambda3 unit input that the glue suite builds on (program rule: recompute what you build on).

Facts recomputed here (fresh code, exact arithmetic):
  - T = E6^(1) + pendant at hub: det -27, even, signature (7,1);
  - w = Coxeter element in the S3-symmetric ordering SYM_ORDER:
    isometry, charpoly f*Phi_3^2 (f the Salem quartic), commutes with S3;
  - saturated kernels K_f = ker f(w), K_c = ker Phi_3(w)^2 = ker Phi_3(w):
    ranks, Grams, dets, SNFs, signatures, evenness, orthogonality;
  - glue index [T : K_f + K_c] = 9, glue group (Z/3)^2 by SNF;
  - Nikulin consistency |det Kf| * det Kc = |det T| * index^2;
  - ordering-independence spot check of the charpoly (50 random orderings).

Run (cwd = this directory): python cert_weld_glue_step0_rebuild.py
"""
import random
import sys

import sympy as sp
from sympy import Matrix, eye

import lib_weld_glue as L

t = sp.symbols("t")


def main():
    ck = L.Checks()
    pkg = L.weld_package()
    T, w = pkg["T"], pkg["w"]
    Bf, Bc, Gf, Gc = pkg["Bf"], pkg["Bc"], pkg["Gf"], pkg["Gc"]
    Wf, Wc = pkg["Wf"], pkg["Wc"]

    # T
    ck.check("T_det_minus_27", T.det() == -27)
    ck.check("T_even", all(T[i, i] % 2 == 0 for i in range(8)))
    ck.check("T_signature_(7,1)", L.congruent_signature(T) == (7, 1, 0))

    # w
    ck.check("w_isometry_of_T", (w.T * T * w - T).is_zero_matrix)
    cp = sp.Poly(w.charpoly(t).as_expr(), t)
    ck.check("w_charpoly_f_times_Phi3_squared",
             cp == L.F_SALEM * L.PHI3 ** 2)
    Prot = L.perm_matrix([L.ROT[i] for i in range(8)])
    Pflip = L.perm_matrix([L.FLIP[i] for i in range(8)])
    ck.check("S3_isometries_of_T",
             (Prot.T * T * Prot - T).is_zero_matrix
             and (Pflip.T * T * Pflip - T).is_zero_matrix)
    ck.check("S3_relations_rot3_flip2_dihedral",
             (Prot**3 - eye(8)).is_zero_matrix
             and (Pflip**2 - eye(8)).is_zero_matrix
             and (Pflip * Prot * Pflip - Prot**2).is_zero_matrix)
    ck.check("w_commutes_with_S3",
             (w * Prot - Prot * w).is_zero_matrix
             and (w * Pflip - Pflip * w).is_zero_matrix)

    # kernels
    ck.check("K_f_rank4_saturated",
             Bf.shape[1] == 4 and L.snf_diagonal(Bf) == [1, 1, 1, 1])
    ck.check("K_c_rank4_saturated",
             Bc.shape[1] == 4 and L.snf_diagonal(Bc) == [1, 1, 1, 1])
    p3w = w**2 + w + eye(8)
    ck.check("ker_Phi3_sq_equals_ker_Phi3",
             L.lattices_equal(Bc, L.integer_kernel(p3w)))
    ck.check("Wf_integral_action_on_K_f",
             all(sp.Rational(x).q == 1 for x in Wf))
    ck.check("charpoly_Wf_is_f",
             sp.Poly(Wf.charpoly(t).as_expr(), t) == L.F_SALEM)
    ck.check("Wc_satisfies_Phi3_nontrivially",
             (Wc**2 + Wc + eye(4)).is_zero_matrix and Wc != eye(4))
    ck.check("K_f_orth_K_c", (Bf.T * T * Bc).is_zero_matrix)

    ck.check("Gram_f_det_minus27_SNF_1333_sig_31_even",
             Gf.det() == -27 and L.snf_diagonal(Gf) == [1, 3, 3, 3]
             and L.congruent_signature(Gf) == (3, 1, 0)
             and all(Gf[i, i] % 2 == 0 for i in range(4)))
    ck.check("Gram_c_det_81_SNF_1339_posdef_even",
             Gc.det() == 81 and L.snf_diagonal(Gc) == [1, 3, 3, 9]
             and L.congruent_signature(Gc) == (4, 0, 0)
             and all(Gc[i, i] % 2 == 0 for i in range(4)))

    # glue
    U8 = Matrix.hstack(Bf, Bc)
    ck.check("glue_index_9", abs(U8.det()) == 9)
    ck.check("glue_group_(Z3)^2_by_SNF",
             L.snf_diagonal(U8) == [1, 1, 1, 1, 1, 1, 3, 3])
    ck.check("Nikulin_consistency_27_x_81_eq_27_x_9^2",
             abs(Gf.det()) * Gc.det() == abs(T.det()) * 81)

    # ordering-independence of the charpoly (spot check)
    rng = random.Random(20260711)
    ok = True
    for _ in range(50):
        order = list(range(8))
        rng.shuffle(order)
        w2 = L.coxeter(T, order)
        ok &= sp.Poly(w2.charpoly(t).as_expr(), t) == L.F_SALEM * L.PHI3**2
    ck.check("charpoly_f_Phi3sq_for_50_random_orderings_seed_20260711", ok)

    return ck.finish()


if __name__ == "__main__":
    sys.exit(main())
