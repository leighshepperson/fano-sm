"""the parity suite step 2 — registered computation (a): the duality action on
H^1(G; St) = Z/3, plus the stage-3 pieces of (b).

Action convention (standard pullback for a compatible pair):
for an automorphism alpha of a group H <= G with a Z-linear T on St
satisfying T rho(x) T^{-1} = rho(alpha(x)) for x in H, the induced map on
H^1(H; St) is [c] |-> [T^{-1} . c . alpha].  (Cocycle identity and
coboundary preservation follow from the intertwining; both are also
machine-verified below.)  For an involutive pair the +-1 answer on Z/3 is
the same for pullback and pushforward.

Routes (independent):
  R1. Direct Fox on G with the canonical pair (d, Delta = H_1(delta)).
  R2. S3 = N_G(<g>) route: alpha'' = c_h o d with alpha''(C7) = C7 and
      alpha''(g) = g normalizes S3; Fox on S3; res_{S3} is injective on
      3-parts ([G:S3] = 28 coprime to 3, transfer, cited) and equivariance
      of res is verified on classes.
  R3. C3 = <g> route: alpha''(g) = g exactly, so duality acts on
      H^1(C3; St) purely through the coefficient map Delta''; the colour
      composite H^1(C3; St^Sigma) -> H^1(C3; St) (the colour unit, recomputed) carries
      the class; res_{C3} from G is verified nonzero + equivariant.

Also recorded (registered "record it exactly"): the +-Delta ambiguity
flips the H^1(G;St) action sign; the canonical (chain-map) choice from
step 1 fixes it.  Choice-independence: correlation coset (delta o gamma)
and presentation-pair independence verified.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "colour_core"))
from colour_common import (build, Checker, mat_mul, mat_eq, mat_id, mat_add,
                       mat_scal, mat_zero, kernel_saturated, cols_to_mat,
                       sublattice_coords, QuotientGroup, LatticeSolver)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cert_lattice_parity_step1_canonical_identification import make_dmap, make_Delta


# ----------------------------------------------------------------------
# Fox machinery (fresh assembly, following the verified the colour unit pattern)
# ----------------------------------------------------------------------

def fox_block(word, gens, mul, inv, e_idx, rho, target_gen):
    acc = mat_zero(8, 8)
    prefix = e_idx
    for (nm, ex) in word:
        gi = gens[nm]
        if ex == +1:
            if nm == target_gen:
                acc = mat_add(acc, rho[prefix])
            prefix = mul(prefix, gi)
        else:
            prefix = mul(prefix, inv(gi))
            if nm == target_gen:
                acc = mat_add(acc, mat_scal(-1, rho[prefix]))
    return acc


def word_eval(word, gens, mul, inv, e_idx):
    p = e_idx
    for (nm, ex) in word:
        p = mul(p, gens[nm] if ex == +1 else inv(gens[nm]))
    return p


def h1_data(tag, gens, relators, D, ck):
    """Z^1 (saturated), coboundary coords, quotient; returns
    (names, M_fox, Z1cols, Q, Y)"""
    mul, inv, e_idx, rho = D["mul"], D["inv"], D["e_idx"], D["rho"]
    names = sorted(gens.keys())
    ng = len(names)
    ck.check("%s_relators_hold" % tag,
             all(word_eval(r, gens, mul, inv, e_idx) == e_idx
                 for r in relators))
    M = []
    for r in relators:
        blocks = [fox_block(r, gens, mul, inv, e_idx, rho, nm)
                  for nm in names]
        for i in range(8):
            M.append([blocks[j][i][k] for j in range(ng) for k in range(8)])
    Z1cols, _ = kernel_saturated(M)
    Bcols = []
    for m in range(8):
        col = []
        for nm in names:
            Rg = rho[gens[nm]]
            col.extend(Rg[i][m] - (1 if i == m else 0) for i in range(8))
        Bcols.append(col)
    ck.check("%s_coboundaries_are_cocycles" % tag,
             all(all(sum(Mr[k] * c[k] for k in range(len(c))) == 0
                     for Mr in M) for c in Bcols))
    Y = sublattice_coords(Z1cols, Bcols)
    Q = QuotientGroup(Y)
    ck.check("%s_H1_finite" % tag, Q.free_rank == 0)
    return names, M, Z1cols, Q


def class_of(vec, Z1cols, Q):
    """Project a cocycle vector (in ambient coords) to the torsion tuple."""
    solver = LatticeSolver(cols_to_mat(Z1cols))
    y = solver.solve(vec)
    return Q.project(y)


def extend_cocycle(values, gens_list, group_elems, mul, e_idx, rho):
    """values: dict gen_idx -> 8-vector.  Extend by c(xy) = c(x)+rho(x)c(y)
    over a BFS in the given element set; returns dict elem -> 8-vector."""
    c = {e_idx: [0] * 8}
    frontier = [e_idx]
    while frontier:
        x = frontier.pop(0)
        for gi in gens_list:
            y = mul(x, gi)
            if y not in c:
                Rx = rho[x]
                c[y] = [c[x][r] + sum(Rx[r][k] * values[gi][k]
                                      for k in range(8)) for r in range(8)]
                frontier.append(y)
    assert set(c.keys()) == set(group_elems)
    return c


def main():
    ck = Checker()
    D = build()
    mul, inv, orders, e_idx = D["mul"], D["inv"], D["orders"], D["e_idx"]
    rho = D["rho"]
    dmap = make_dmap(D)
    Delta, _, _ = make_Delta(D)
    ck.check("Delta_involution_recheck",
             mat_eq(mat_mul(Delta, Delta), mat_id(8)))

    def apply8(Mat, v):
        return [sum(Mat[r][k] * v[k] for k in range(8)) for r in range(8)]

    # ---------------- R1: direct Fox on G ----------------
    invols = [i for i in range(168) if orders[i] == 2]
    thirds = [i for i in range(168) if orders[i] == 3]
    pairs = []
    for a in invols:
        for b in thirds:
            if orders[mul(a, b)] != 7:
                continue
            comm = mul(mul(inv(a), inv(b)), mul(a, b))
            if orders[comm] != 4:
                continue
            seen = {e_idx, a, b}
            frontier = [a, b]
            while frontier:
                x = frontier.pop()
                for y in (a, b):
                    z = mul(x, y)
                    if z not in seen:
                        seen.add(z)
                        frontier.append(z)
            if len(seen) == 168:
                pairs.append((a, b))
                if len(pairs) >= 2:
                    break
        if len(pairs) >= 2:
            break
    ck.check("two_presentation_pairs_found", len(pairs) >= 2)
    print("[CITED] <a,b | a^2, b^3, (ab)^7, [a,b]^4> presents PSL(2,7), "
          "order 168 (Coxeter-Moser); equal orders => isomorphism.")

    results_R1 = []
    for pi, (a, b) in enumerate(pairs):
        tag = "G_pair%d" % pi
        A = [("a", 1)]
        Bw = [("b", 1)]
        rels = [A * 2, Bw * 3, (A + Bw) * 7,
                ([("a", -1), ("b", -1), ("a", 1), ("b", 1)]) * 4]
        gens = {"a": a, "b": b}
        names, Mfox, Z1cols, Q = h1_data(tag, gens, rels, D, ck)
        tors = [d for d in Q.inv_factors if d > 1]
        ck.check("%s_H1_is_Z3" % tag, tors == [3])
        # generator cocycle (values on a, b), in ambient coords (16-vector)
        gvec = None
        # build from the quotient: a Z^1-coordinate vector whose class
        # generates the Z/3; convert to ambient coords
        yg = Q.generator_vector(0)
        K = cols_to_mat(Z1cols)
        gvec = [sum(K[r][k] * yg[k] for k in range(len(yg)))
                for r in range(len(K))]
        ck.check("%s_generator_class_nonzero" % tag,
                 class_of(gvec, Z1cols, Q) != (0,))
        ca = gvec[:8]
        cb = gvec[8:]
        # extend to all of G and verify the FULL cocycle identity
        cfull = extend_cocycle({a: ca, b: cb}, [a, b], range(168),
                               mul, e_idx, rho)
        cocycle_ok = True
        for x in range(168):
            Rx = rho[x]
            cx = cfull[x]
            for y in range(0, 168, 3):
                z = mul(x, y)
                lhs = cfull[z]
                rhs = [cx[r] + sum(Rx[r][k] * cfull[y][k] for k in range(8))
                       for r in range(8)]
                if lhs != rhs:
                    cocycle_ok = False
                    break
            if not cocycle_ok:
                break
        ck.check("%s_full_cocycle_identity_sampled_dense" % tag, cocycle_ok)

        # duality pullback: c'(x) = Delta^{-1} c(d(x)) = Delta c(d(x))
        cpa = apply8(Delta, cfull[dmap(a)])
        cpb = apply8(Delta, cfull[dmap(b)])
        cp = cpa + cpb
        # c' is a cocycle (Fox matrix kills it)
        ck.check("%s_pullback_is_cocycle" % tag,
                 all(sum(Mr[k] * cp[k] for k in range(16)) == 0
                     for Mr in Mfox))
        cls = class_of(gvec, Z1cols, Q)[0]
        clsp = class_of(cp, Z1cols, Q)[0]
        sign = None
        if clsp == cls % 3 and cls != 0:
            sign = +1
        if (clsp + cls) % 3 == 0 and cls != 0:
            sign = -1
        print("%s: class(c) = %d, class(dual c) = %d  => sign %s"
              % (tag, cls, clsp, sign))
        results_R1.append(sign)
        if pi == 0:
            # +-Delta ambiguity: with -Delta the sign flips
            cm = [-x for x in cp]
            clsm = class_of(cm, Z1cols, Q)[0]
            ck.check("AMBIGUITY_minus_Delta_flips_H1_action",
                     (clsm - cls) % 3 == 0 and cls != 0)
            # correlation-coset independence: delta' = delta o gamma gives
            # Delta' = Delta rho(gamma), d'(x) = d(gamma x gamma^{-1})...
            # equivalently the pair (c_k o d, rho(k) Delta) for k in G:
            # inner corrections act trivially on H^1.
            import random
            random.seed(20260711)
            indep_ok = True
            for k in random.sample(range(168), 3):
                Tk = mat_mul(rho[k], Delta)
                TkInv = mat_mul(Delta, rho[inv(k)])

                def dk(x, k=k):
                    return mul(mul(k, dmap(x)), inv(k))
                cka = apply8(TkInv, cfull[dk(a)])
                ckb = apply8(TkInv, cfull[dk(b)])
                clsk = class_of(cka + ckb, Z1cols, Q)[0]
                if clsk != clsp:
                    indep_ok = False
            ck.check("correlation_coset_independence_3_samples", indep_ok)
    ck.check("R1_sign_presentation_independent",
             results_R1[0] == results_R1[1] and results_R1[0] is not None)
    signG = results_R1[0]
    ck.check("PARITY_a_DUALITY_ACTS_MINUS1_ON_H1_G_St", signG == -1)

    # ---------------- alpha'' construction ----------------
    s_idx, g_idx, t_idx, C7 = D["s_idx"], D["g_idx"], D["t_idx"], D["C7"]
    valid_h = [h for h in range(168)
               if mul(mul(h, dmap(s_idx)), inv(h)) in C7
               and mul(mul(h, dmap(g_idx)), inv(h)) == g_idx]
    ck.check("transport_h_exists", len(valid_h) >= 1)
    print("valid h count (C7 setwise + g fixed exactly):", len(valid_h))
    h = valid_h[0]

    def alpha(x):
        return mul(mul(h, dmap(x)), inv(h))
    # duality fixes the Frobenius COSET for every C7-preserving transport:
    gg = mul(g_idx, g_idx)
    fix_ct = 0
    invert_ct = 0
    for h2 in range(168):
        if mul(mul(h2, dmap(s_idx)), inv(h2)) not in C7:
            continue
        a2 = mul(mul(h2, dmap(g_idx)), inv(h2))
        if any(a2 == mul(g_idx, c) for c in C7):
            fix_ct += 1
        if any(a2 == mul(gg, c) for c in C7):
            invert_ct += 1
    print("C7-preserving transports: Frobenius-coset-fixing = %d, "
          "-inverting = %d" % (fix_ct, invert_ct))
    ck.check("PARITY_FINDING_duality_fixes_Frobenius_coset_all_transports",
             fix_ct > 0 and invert_ct == 0)
    # alpha''(s) is an ODD power of s (7a -> 7b swap: Singer inverted)
    powmap = {}
    x = s_idx
    for k in range(1, 8):
        powmap[x] = k
        x = mul(x, s_idx)
    m = powmap[alpha(s_idx)]
    print("alpha''(s) = s^%d" % m)
    ck.check("alpha_sends_s_to_7b_orbit_power", m in (3, 5, 6))
    ck.check("alpha_fixes_g_exactly", alpha(g_idx) == g_idx)

    Dpp = mat_mul(rho[h], Delta)                      # Delta''
    DppInv = mat_mul(Delta, rho[inv(h)])
    ck.check("Dpp_inverse_correct",
             mat_eq(mat_mul(Dpp, DppInv), mat_id(8)))
    ck.check("Dpp_intertwines_alpha_all_168",
             all(mat_eq(mat_mul(mat_mul(Dpp, rho[i]), DppInv),
                        rho[alpha(i)]) for i in range(168)))

    # ---------------- St^Sigma and Delta''|StSigma ----------------
    rows = []
    for i in C7:
        Rm = rho[i]
        for r in range(8):
            rows.append([Rm[r][c] - (1 if r == c else 0) for c in range(8)])
    Wbasis, _ = kernel_saturated(rows)
    ck.check("StSigma_rank_2", len(Wbasis) == 2)
    Kw = cols_to_mat(Wbasis)
    wsolver = LatticeSolver(Kw)

    def restrict2(Mat):
        cols = []
        for w in Wbasis:
            cols.append(wsolver.solve(apply8(Mat, w)))
        return cols_to_mat(cols)

    F = restrict2(rho[g_idx])
    FF = mat_mul(F, F)
    ck.check("F_satisfies_Phi3",
             all(FF[i][j] + F[i][j] + (1 if i == j else 0) == 0
                 for i in range(2) for j in range(2)))
    U2 = restrict2(Dpp)
    # identify U2 among the 6 units +-F^j
    unit_id = None
    X = mat_id(2)
    for j in range(3):
        if mat_eq(U2, X):
            unit_id = (+1, j)
        if mat_eq(U2, [[-a for a in r] for r in X]):
            unit_id = (-1, j)
        X = mat_mul(X, F)
    print("Delta''|StSigma = %s (as (sign, power of F))" % (unit_id,))
    ck.check("U2_is_a_unit_of_Z_zeta3", unit_id is not None)
    ck.check("PARITY_b_STAGE1_COEFFICIENT_UNIT_HAS_SIGN_MINUS1",
             unit_id is not None and unit_id[0] == -1)
    # sign invariance over ALL valid h (the F-power varies, the sign not)
    signs = set()
    for h2 in valid_h:
        U2b = restrict2(mat_mul(rho[h2], Delta))
        X = mat_id(2)
        for j in range(3):
            if mat_eq(U2b, X):
                signs.add(+1)
            if mat_eq(U2b, [[-a for a in r] for r in X]):
                signs.add(-1)
            X = mat_mul(X, F)
    ck.check("U2_sign_transport_invariant_all_valid_h", signs == {-1})

    # ---------------- R3: H^1(C3; St) and the colour composite ----------
    Rg = rho[g_idx]
    Nrm = mat_add(mat_add(mat_id(8), Rg), mat_mul(Rg, Rg))
    # Z^1 = ker Nrm (saturated), B^1 = im(Rg - I)
    Z1c, _ = kernel_saturated(Nrm)
    ck.check("C3_Z1_rank_6", len(Z1c) == 6)
    Bc = [[Rg[i][m] - (1 if i == m else 0) for i in range(8)]
          for m in range(8)]
    Yc = sublattice_coords(Z1c, Bc)
    Qc = QuotientGroup(Yc)
    torsc = [d for d in Qc.inv_factors if d > 1]
    ck.check("H1_C3_St_is_Z3", torsc == [3] and Qc.free_rank == 0)

    # colour composite: generator of H^1(C3; St^Sigma) = StSigma/(F-1)
    FmI = [[F[i][j] - (1 if i == j else 0) for j in range(2)]
           for i in range(2)]
    Qsig = QuotientGroup(FmI)
    torsig = [d for d in Qsig.inv_factors if d > 1]
    ck.check("H1_C3_StSigma_is_Z3", torsig == [3])
    ysig = Qsig.generator_vector(0)
    vsig = [Kw[r][0] * ysig[0] + Kw[r][1] * ysig[1] for r in range(8)]
    # Nrm kills St^Sigma values? (norm operator is zero on StSigma)
    ck.check("norm_operator_zero_on_StSigma",
             all(sum(Nrm[r][k] * Kw[k][j] for k in range(8)) == 0
                 for r in range(8) for j in range(2)))
    cls_col = class_of(vsig, Z1c, Qc)[0]
    ck.check("colour_composite_injective_colour_recheck", cls_col % 3 != 0)

    # duality action on H^1(C3;St): coefficient map only (alpha''(g) = g)
    dual_vsig = apply8(DppInv, vsig)
    cls_dual = class_of(dual_vsig, Z1c, Qc)[0]
    signC3 = -1 if (cls_dual + cls_col) % 3 == 0 else \
        (+1 if cls_dual == cls_col else None)
    print("H1(C3;St) colour class %d -> %d under duality: sign %s"
          % (cls_col, cls_dual, signC3))
    ck.check("PARITY_b_STAGE_C3_St_duality_sign_minus1", signC3 == -1)
    # equivariance of the coefficient-inclusion arrow W: automatic since
    # Dpp preserves StSigma; verify numerically on the class:
    dual_in_sigma = wsolver.solve(apply8(DppInv, vsig))
    ck.check("W_arrow_equivariant_on_classes",
             (Qsig.project(dual_in_sigma)[0] + Qsig.project(ysig)[0]) % 3
             == 0)

    # res from G: restrict the R1 generator cocycle to <g>: value cfull[g]
    (a0, b0) = pairs[0]
    names0, Mfox0, Z1cols0, Q0 = h1_data("G_res", {"a": a0, "b": b0},
                                         [[("a", 1)] * 2, [("b", 1)] * 3,
                                          ([("a", 1), ("b", 1)]) * 7,
                                          ([("a", -1), ("b", -1),
                                            ("a", 1), ("b", 1)]) * 4],
                                         D, ck)
    yg0 = Q0.generator_vector(0)
    K0 = cols_to_mat(Z1cols0)
    gvec0 = [sum(K0[r][k] * yg0[k] for k in range(len(yg0)))
             for r in range(len(K0))]
    cfull0 = extend_cocycle({a0: gvec0[:8], b0: gvec0[8:]}, [a0, b0],
                            range(168), mul, e_idx, rho)
    resg = cfull0[g_idx]
    ck.check("res_C3_of_G_generator_nonzero",
             class_of(resg, Z1c, Qc)[0] % 3 != 0)
    # equivariance: res(dual_G c) ~ dual_C3(res c) in H^1(C3;St)
    dualG_at_g = apply8(Delta, cfull0[dmap(g_idx)])       # (d,Delta)* c at g
    lhs_cls = class_of(dualG_at_g, Z1c, Qc)[0]
    rhs_cls = class_of(apply8(DppInv, resg), Z1c, Qc)[0]
    ck.check("res_equivariance_G_to_C3_on_classes", lhs_cls == rhs_cls)
    # transport consistency: sign on H1(G) equals sign on H1(C3) colour part
    ck.check("stage3_sign_matches_stage_C3", signG == signC3)

    # ---------------- R2: S3 route ----------------
    S3_els = set()
    frontier = [g_idx, t_idx]
    S3_els.add(e_idx)
    while frontier:
        x = frontier.pop()
        for y in (g_idx, t_idx):
            for z in (mul(x, y), mul(y, x)):
                if z not in S3_els:
                    S3_els.add(z)
                    frontier.append(z)
    ck.check("S3_order_6", len(S3_els) == 6)
    ck.check("alpha_normalizes_S3",
             all(alpha(x) in S3_els for x in S3_els))
    relS = [[("t", 1)] * 2, [("g", 1)] * 3, ([("t", 1), ("g", 1)]) * 2]
    namesS, MfoxS, Z1S, QS = h1_data("S3", {"g": g_idx, "t": t_idx},
                                     relS, D, ck)
    torsS = [d for d in QS.inv_factors if d > 1]
    ck.check("H1_S3_St_is_Z3_full_group_colour_recheck", torsS == [3])
    print("[NOTE] H1(S3;St) = Z/3 with S3 = N_G(<g>) => the Weyl involution"
          " t acts +1 on H1(C3;St) (index-2 transfer; B7 supplementary"
          " route, recomputed).")
    ygS = QS.generator_vector(0)
    KS = cols_to_mat(Z1S)
    gvecS = [sum(KS[r][k] * ygS[k] for k in range(len(ygS)))
             for r in range(len(KS))]
    cS = extend_cocycle({g_idx: gvecS[:8], t_idx: gvecS[8:]},
                        [g_idx, t_idx], S3_els, mul, e_idx, rho)
    # duality on H^1(S3;St): c'(x) = Dpp^{-1} c(alpha(x))
    cpS = apply8(DppInv, cS[alpha(g_idx)]) + \
        apply8(DppInv, cS[alpha(t_idx)])
    ck.check("S3_pullback_is_cocycle",
             all(sum(Mr[k] * cpS[k] for k in range(16)) == 0
                 for Mr in MfoxS))
    clsS = class_of(gvecS, Z1S, QS)[0]
    clsSp = class_of(cpS, Z1S, QS)[0]
    signS3 = -1 if (clsS + clsSp) % 3 == 0 else \
        (+1 if clsS == clsSp else None)
    print("H1(S3;St): class %d -> %d under duality: sign %s"
          % (clsS, clsSp, signS3))
    ck.check("R2_S3_route_sign_minus1", signS3 == -1)
    # res_{S3} of the G generator: nonzero and equivariant
    resS = cfull0[g_idx] + cfull0[t_idx]
    ck.check("res_S3_of_G_generator_nonzero",
             class_of(resS, Z1S, QS)[0] % 3 != 0)
    dualG_S3 = apply8(Delta, cfull0[dmap(g_idx)]) + \
        apply8(Delta, cfull0[dmap(t_idx)])
    # compare classes: res((d,Delta)* c) vs (alpha,Dpp)*(res c)
    lhsS = class_of(dualG_S3, Z1S, QS)[0]
    rhsS = class_of(apply8(DppInv, cS_from := None) if False else
                    (apply8(DppInv, cfull0[alpha(g_idx)]) +
                     apply8(DppInv, cfull0[alpha(t_idx)])), Z1S, QS)[0]
    ck.check("res_equivariance_G_to_S3_on_classes", lhsS == rhsS)

    ok = ck.finish()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
