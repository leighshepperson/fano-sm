"""the colour unit step 1 — Phase A: Fano/Heawood construction and sanity gates.

Registered gates (slate the colour unit final_test, Phase A):
  * St = saturated kernel of the 14 x 21 Heawood boundary, rank 8;
  * rho: G -> GL_8(Z) with the homomorphism property checked on ALL
    168 x 168 pairs, and Steinberg character traces (8,0,-1,0,1,1) on the
    order classes (1,2,3,4,7a,7b);
  * Sylow-3 <g> with C_G(<g>) = <g> (order 3) and N_G(<g>) of order 6
    (VERIFIED in-run, not cited);
  * Singer C7 located with <g> inside its order-21 normaliser, and the
    inverting involution t NOT in that normaliser.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib_gauge_colour import (build, Checker, mat_mul, mat_eq, mat_id,
                       snf_diag, kernel_saturated)


def main():
    ck = Checker()
    D = build()
    els, mul, inv, orders = D["els"], D["mul"], D["inv"], D["orders"]
    rho, B, boundary = D["rho"], D["B"], D["boundary"]

    # --- group and incidence sanity ---
    ck.check("G_order_168", len(els) == 168)
    ck.check("flags_21", len(D["flags"]) == 21)
    from collections import Counter
    line_sizes = Counter(l for (_, l) in D["flags"])
    point_degs = Counter(p for (p, _) in D["flags"])
    ck.check("each_line_3_points", set(line_sizes.values()) == {3})
    ck.check("each_point_3_lines", set(point_degs.values()) == {3})
    order_census = Counter(orders)
    ck.check("order_census_1_21_56_42_48",
             order_census == Counter({1: 1, 2: 21, 3: 56, 4: 42, 7: 48}))

    # --- boundary / Steinberg lattice ---
    ck.check("boundary_shape_14x21",
             len(boundary) == 14 and len(boundary[0]) == 21)
    dB = mat_mul(boundary, B)
    ck.check("boundary_times_B_zero", all(all(x == 0 for x in r) for r in dB))
    _, rank_boundary = kernel_saturated(boundary)
    ck.check("boundary_rank_13_kernel_rank_8", rank_boundary == 13)
    ck.check("B_shape_21x8", len(B) == 21 and len(B[0]) == 8)
    ck.check("B_saturated_invariant_factors_all_1",
             snf_diag(B) == [1] * 8)
    # B[nontree] = identity (basis normalization used for rho)
    sub = [B[k] for k in D["nontree"]]
    ck.check("B_nontree_rows_identity", mat_eq(sub, mat_id(8)))

    # --- rho: integrality is by construction (rows of permuted B);
    #     homomorphism property on ALL pairs (numpy int64, small entries) ---
    R = np.array(rho, dtype=np.int64)
    ck.check("rho_entries_small_no_overflow", int(np.abs(R).max()) <= 4)
    # compose via flag permutations
    perms = [D["flag_perm"](i) for i in range(168)]
    pkey = {tuple(p): i for i, p in enumerate(perms)}
    ck.check("flag_action_faithful", len(pkey) == 168)
    comp = np.zeros((168, 168), dtype=np.int64)
    for i in range(168):
        pi = perms[i]
        for j in range(168):
            pj = perms[j]
            comp[i][j] = pkey[tuple(pi[k] for k in pj)]  # perm of i*j
    hom_ok = True
    for i in range(168):
        Ri = R[i]
        for j in range(168):
            if not np.array_equal(R[comp[i][j]], Ri @ R[j]):
                hom_ok = False
                break
        if not hom_ok:
            break
    ck.check("rho_homomorphism_all_28224_pairs", hom_ok)
    # composition convention check: flag_perm(i*j) == flag_perm(i) o flag_perm(j)
    i0, j0 = 5, 111
    ck.check("perm_composition_convention",
             comp[i0][j0] == mul(i0, j0))

    # --- Steinberg character gate ---
    want = {1: 8, 2: 0, 3: -1, 4: 0, 7: 1}
    traces_ok = all(int(np.trace(R[i])) == want[orders[i]]
                    for i in range(168))
    ck.check("steinberg_traces_8_0_m1_0_1_1", traces_ok)
    ck.check("rho_identity_is_identity",
             np.array_equal(R[D["e_idx"]], np.eye(8, dtype=np.int64)))

    # --- Sylow-3, its normaliser and centraliser (verified in-run) ---
    g = D["g_idx"]
    ck.check("g_has_order_3", orders[g] == 3)
    ck.check("sylow3_is_C3_since_168_eq_8x3x7", 168 % 3 == 0 and 168 % 9 != 0)
    ck.check("centraliser_of_g_is_exactly_<g>",
             set(D["cent_g"]) == D["Cg"] and len(D["cent_g"]) == 3)
    N3 = D["N3"]
    ck.check("normaliser_of_<g>_order_6", len(N3) == 6)
    from collections import Counter as C2_
    ck.check("normaliser_is_S3_order_profile",
             C2_([orders[i] for i in N3]) == C2_({1: 1, 2: 3, 3: 2}))
    t = D["t_idx"]
    ck.check("t_is_involution", orders[t] == 2)
    g2 = mul(g, g)
    ck.check("t_inverts_g", mul(mul(t, g), inv(t)) == g2)

    # --- Singer C7 and its normaliser ---
    s = D["s_idx"]
    ck.check("s_has_order_7", orders[s] == 7)
    ck.check("C7_size_7", len(D["C7"]) == 7)
    N7 = D["N7"]
    ck.check("singer_normaliser_order_21", len(N7) == 21)
    ck.check("g_in_singer_normaliser", g in N7)
    ck.check("t_NOT_in_singer_normaliser", t not in N7)
    ck.check("t_conj_s_outside_C7",
             mul(mul(t, s), inv(t)) not in D["C7"])

    ok = ck.finish()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
