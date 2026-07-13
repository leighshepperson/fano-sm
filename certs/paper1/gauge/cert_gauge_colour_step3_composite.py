"""the colour unit step 3 — Phase C2 + mandatory colour tracking (anti-same-number-trap).

Registered clauses:
  * St^{C7} recomputed FROM SCRATCH: rank-2 saturated fixed lattice,
    Frobenius (= order-3 Singer-normaliser element g) acting with
    F^2 + F + I = 0, i.e. St^Sigma = Z[zeta_3], Frobenius = x zeta_3;
  * H^1(C3; St^Sigma) = Z/3 (the colour mint);
  * the canonical composite H^1(C3; St^Sigma) -> H^1(C3; St) must be
    INJECTIVE with image in the (-1)-eigenspace of t   [registered];
  * the degree-3 composite nonzero and generating H^3(G; St)_(3)
    [registered];
  * C2 restriction cap: [G : N_G(C7)] = 8 coprime to 3 forces res
    injectivity on 3-parts (transfer, cited); the colour class pushed
    through the composite and its t-eigenvalue READ (registered
    prediction: -1).

Phase-B/C1 ACTUAL results (twice-verified): t = +1 on H^1(C3; St), so the
registered eigenspace clauses are expected to FAIL — they are executed
as written and reported honestly.  The observed structure (composite
injective, t-invariant in degree 1, hence generating H^1(G; St)_(3) =
Z/3 under stable elements) is recorded as the productive-refutation
content: the GROUP-LEVEL colour class is Singer-supported.

SUPPLEMENTARY (non-binding): Fox computation of H^1(F21; St) for
F21 = N_G(C7) = <s, g | s^7, g^3, g s g^-1 = s^k>, as a third
independent consistency point (prediction Z/3 on 3-parts: Sylow-3 is
self-normalising in F21, so all of H^1(C3; St) is stable).
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from math import gcd
from lib_gauge_colour import (build, Checker, mat_mul, mat_eq, mat_id, mat_add,
                       mat_scal, kernel_saturated, cols_to_mat,
                       sublattice_coords, LatticeSolver, QuotientGroup)


def apply(M, x):
    return [sum(M[i][k] * x[k] for k in range(len(x)))
            for i in range(len(M))]


def main():
    ck = Checker()
    D = build()
    mul, inv, orders, e_idx = D["mul"], D["inv"], D["orders"], D["e_idx"]
    g_idx, t_idx, s_idx = D["g_idx"], D["t_idx"], D["s_idx"]
    A = D["rho"][g_idx]
    Tt = D["rho"][t_idx]
    S7 = D["rho"][s_idx]
    I8 = mat_id(8)

    # ---------------- St^{C7} from scratch ----------------
    S7m1 = mat_add(S7, mat_scal(-1, I8))
    Wcols, _ = kernel_saturated(S7m1)
    ck.check("St_C7_fixed_lattice_rank_2", len(Wcols) == 2)
    W = cols_to_mat(Wcols)                       # 8 x 2
    # g preserves St^{C7} (g normalises C7): A W = W F, F integral 2x2
    solverW = LatticeSolver(W)
    AW_cols = [apply(A, [W[i][j] for i in range(8)]) for j in range(2)]
    F = cols_to_mat([solverW.solve(c) for c in AW_cols])   # 2 x 2
    I2 = mat_id(2)
    ck.check("frobenius_F_satisfies_Phi3__F2_plus_F_plus_I_eq_0",
             mat_eq(mat_add(mat_add(mat_mul(F, F), F), I2),
                    [[0, 0], [0, 0]]))
    ck.check("frobenius_nontrivial_F_neq_I", not mat_eq(F, I2))
    print("Frobenius on St^Sigma:", F, " => St^Sigma = Z[zeta_3], "
          "Frobenius = x zeta_3 (RECOMPUTED)")
    # equivariance of the inclusion iota: A W == W F, (A-I) W == W (F-I)
    ck.check("iota_equivariant_AW_eq_WF",
             mat_eq(mat_mul(A, W), mat_mul(W, F)))
    Dm2 = mat_add(F, mat_scal(-1, I2))
    Dm8 = mat_add(A, mat_scal(-1, I8))
    ck.check("iota_maps_coboundaries_to_coboundaries",
             mat_eq(mat_mul(Dm8, W), mat_mul(W, Dm2)))

    # ---------------- H^1(C3; St^Sigma) = Z/3 ----------------
    NF = mat_add(mat_add(mat_mul(F, F), F), I2)
    ck.check("norm_operator_zero_on_St_Sigma",
             all(all(x == 0 for x in r) for r in NF))
    Qsig = QuotientGroup(Dm2)                    # Z^2 / im(F - 1)
    print("H^1(C3; St^Sigma) invariant factors:", Qsig.inv_factors)
    ck.check("H1_C3_StSigma_is_Z3",
             Qsig.free_rank == 0 and
             [d for d in Qsig.inv_factors if d > 1] == [3])
    w_col2 = Qsig.generator_vector()             # in Z^2
    ck.check("colour_generator_class_order_3",
             Qsig.project(w_col2) == (1,))

    # ---------------- ambient H^1/H^3(C3; St) machinery ----------------
    A2 = mat_mul(A, A)
    NA = mat_add(mat_add(I8, A), A2)
    K1cols, _ = kernel_saturated(NA)
    K1 = cols_to_mat(K1cols)
    Dcols8 = [[Dm8[i][j] for i in range(8)] for j in range(8)]
    Q1 = QuotientGroup(sublattice_coords(K1cols, Dcols8))
    solver1 = LatticeSolver(K1)

    def cls(x8):
        return Q1.project(solver1.solve(x8))

    ck.check("ambient_H1_is_Z3",
             Q1.free_rank == 0 and
             [d for d in Q1.inv_factors if d > 1] == [3])

    # ---------------- the canonical composite, degree 1 ----------------
    x_col = apply(W, w_col2)                     # iota(w) in Z^8
    ck.check("composite_image_is_cocycle",
             all(v == 0 for v in apply(NA, x_col)))
    c1 = cls(x_col)
    print("degree-1 composite class in H^1(C3;St) = Z/3:", c1)
    ck.check("REGISTERED_colour_composite_injective_deg1", c1 != (0,))

    # t-eigenvalue of the pushed colour class (registered prediction: -1)
    T1M = mat_mul(Tt, mat_add(I8, A))            # rho(t) rho(1+g)
    tc1 = cls(apply(T1M, x_col))
    print("t action on composite class (deg 1):", c1, "->", tc1)
    in_minus1 = (tc1[0] == (-c1[0]) % 3)
    in_plus1 = (tc1 == c1)
    ck.check("REGISTERED_composite_image_in_minus1_eigenspace_deg1",
             in_minus1 and c1 != (0,))
    ck.check("OBSERVED_composite_image_in_plus1_eigenspace_deg1",
             in_plus1 and c1 != (0,))

    # consequence under stable elements (recorded):
    # t = +1 on the composite class => it IS stable => it generates
    # H^1(G; St)_(3) = Z/3 (matches C1's direct Fox value Z/3):
    ck.check("OBSERVED_group_level_colour_class_singer_supported",
             in_plus1 and c1 != (0,))

    # ---------------- degree 3 ----------------
    # periodic complex: same cocycle group; t acts through u_3 = 2(1+g)
    # (chain identities machine-verified in step 2)
    T3M = mat_mul(Tt, mat_scal(2, mat_add(I8, A)))
    c3 = cls(x_col)                              # degree-3 class of iota(w)
    tc3 = cls(apply(T3M, x_col))
    print("t action on composite class (deg 3):", c3, "->", tc3)
    ck.check("composite_nonzero_deg3", c3 != (0,))
    ck.check("OBSERVED_deg3_composite_antiinvariant",
             tc3[0] == (-c3[0]) % 3)
    # registered: nonzero AND generating H^3(G; St)_(3).
    # H^3(G; St)_(3) = t-invariants of H^3(C3; St); with t = -1 there the
    # invariants are 0, so NOTHING generates it and the registered clause
    # fails as stated:
    h3_G_3part_order = 3 if tc3 == c3 else 1
    print("H^3(G; St)_(3) order (stable elements):", h3_G_3part_order)
    ck.check("REGISTERED_deg3_composite_generates_H3_G_3part",
             c3 != (0,) and h3_G_3part_order == 3)

    # ---------------- C2: restriction cap ----------------
    N7 = D["N7"]
    ck.check("N_G_C7_order_21", len(N7) == 21)
    index = 168 // len(N7)
    ck.check("index_G_over_N_eq_8_coprime_to_3",
             index == 8 and gcd(index, 3) == 1)
    print("[CITED] cor.res = [G:N].id = 8.id invertible on 3-groups =>")
    print("  res: H^n(G; St)_(3) -> H^n(N_G(C7); St)_(3) injective.")
    ck.check("g_lies_in_N_so_sylow3_of_F21_is_<g>",
             g_idx in N7 and len(N7) % 3 == 0 and len(N7) % 9 != 0)

    # ---------------- SUPPLEMENTARY: Fox H^1(F21; St) ----------------
    # find conjugation exponent k: g s g^{-1} = s^k
    conj = mul(mul(g_idx, s_idx), inv(g_idx))
    powers = {}
    x = e_idx
    for k in range(7):
        powers[x] = k
        x = mul(x, s_idx)
    kexp = powers[conj]
    print("SUPP: g s g^{-1} = s^%d" % kexp)
    ck.check("SUPP_k_cubed_1_mod7_nontrivial",
             pow(kexp, 3, 7) == 1 and kexp != 1)
    # closure sanity: <s, g> has 21 elements
    gen = {e_idx}
    frontier = [e_idx]
    while frontier:
        y = frontier.pop()
        for z in (s_idx, g_idx):
            w = mul(y, z)
            if w not in gen:
                gen.add(w)
                frontier.append(w)
    ck.check("SUPP_span_s_g_has_order_21", len(gen) == 21)

    from cert_gauge_colour_step4_fox_c1 import h1_from_presentation
    relF = [[("s", 1)] * 7, [("g", 1)] * 3,
            [("g", 1), ("s", 1), ("g", -1)] + [("s", -1)] * kexp]
    invfF = h1_from_presentation("F21", {"s": s_idx, "g": g_idx},
                                 relF, D, ck)
    torsF = [d for d in invfF if d > 1]
    threeF = sorted(d for d in torsF if d % 3 == 0)
    print("H^1(F21; St) =", "+".join("Z/%d" % d for d in torsF)
          if torsF else "0")
    ck.check("SUPP_H1_F21_3part_Z3_consistent", threeF == [3])

    ok = ck.finish()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
