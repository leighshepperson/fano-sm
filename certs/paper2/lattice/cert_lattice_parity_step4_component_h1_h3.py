"""the parity suite step 4 — the degree-1 / degree-3 decision at the Galois component.

Everything in the parity suite's registered even-column for the anomaly rides on how the
REALIZED duality acts on H^3.  Steps 2-3 established (three independent
ways) that duality, transported to preserve the Singer sector, FIXES the
Frobenius coset (acts trivially on Gal(F_8/F_2)) and acts on the
coefficients St^Sigma ~= Z[zeta_3] by the UNIT -zeta_3^j (Z[zeta_3]-LINEAR,
sign -1; NOT the inert conjugation).  This step computes the induced maps
on H^1 and H^3 of the component exactly, on the component bar complex
(claim 4.1(c): this complex IS the Singer block of the category complex), and
adjudicates the registered clause.

Registered-expectation check that this run REFUTES (honest death, exactly
like the colour unit's sign clauses): the H^3(C;St) anomaly class was registered
duality-EVEN; the computed action is -1 (odd), equal to the H^1 sign, and
NO unit transport (nor the global +-1 transport ambiguity) can make the
pair (H^1, H^3) = (odd, even): for Z[zeta_3]-linear coefficient maps the
two degrees always carry the SAME sign.  The (odd-1, even-3) pattern is
realized ONLY by the inert-conjugation family (semilinear over group
inversion) — the model used by the claim 4.2 twin — which the geometry's
duality is now PROVEN not to induce (0 of 168 transports invert the
Frobenius coset; steps 2-3).

Also recomputed here (the dictionary unit rider atoms, fresh code): the group-inversion
pullback on H^{2k}(C_3; Z) is (-1)^k (so y odd, y^2 = Phitilde even,
y^3 = D-home odd — the chi/chibar grammar), and x cup beta(x) is invariant
under x -> -x on the nose.  These live in B-Gamma-land; the finding is
that the geometric duality does NOT implement the group inversion — the
two gradings were conflated in the registered statement.
"""
import os
import sys, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "colour_core"))
from colour_common import (build, Checker, mat_mul, mat_eq, mat_id,
                       kernel_saturated, cols_to_mat, sublattice_coords,
                       QuotientGroup, LatticeSolver, snf_transform)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cert_lattice_parity_step1_canonical_identification import make_dmap, make_Delta


# ----------------------------------------------------------------------
# component bar complex (category-style differentials, matching the
# paper core's d0/d1/d2/d3 formulas — claim 4.1(c) equality of complexes)
# ----------------------------------------------------------------------

def bar_matrices(F, comp_add=True):
    """Differentials d0..d3 for the one-object category with End = Z/3
    (morphisms k = 0,1,2; composition = addition) and coefficient action
    F(k) = F^k (2x2 integer).  Returns (d0, d1, d2, d3) as row-lists."""
    n = len(F)
    Fp = [mat_id(n)]
    for _ in range(2):
        Fp.append(mat_mul(Fp[-1], F))

    def idx(t):
        v = 0
        for k in t:
            v = 3 * v + k
        return v

    def dmatrix(deg):
        """d^deg : C^deg -> C^{deg+1}."""
        rows = 3 ** (deg + 1) * n
        cols = 3 ** deg * n
        Mt = [[0] * cols for _ in range(rows)]

        def add_block(rt, ct, Blk):
            r0 = idx(rt) * n
            c0 = idx(ct) * n
            for i in range(n):
                for j in range(n):
                    Mt[r0 + i][c0 + j] += Blk[i][j]
        I = mat_id(n)
        for t in itertools.product(range(3), repeat=deg + 1):
            m1 = t[0]
            add_block(t, t[1:], Fp[m1])
            for i in range(deg):
                # compose t[i] and t[i+1]
                merged = t[:i] + ((t[i] + t[i + 1]) % 3,) + t[i + 2:]
                sign = -1 if i % 2 == 0 else 1
                add_block(t, merged, [[sign * I[a][b] for b in range(n)]
                                      for a in range(n)])
            last_sign = 1 if (deg + 1) % 2 == 0 else -1
            # the "drop last" term has sign (-1)^{deg+1}
            add_block(t, t[:-1], [[last_sign * I[a][b] for b in range(n)]
                                  for a in range(n)])
        return Mt
    return [dmatrix(k) for k in range(4)]


def mat_apply(M, v):
    return [sum(M[i][j] * v[j] for j in range(len(v)))
            for i in range(len(M))]


def hn_data(dn, dnm1):
    """H^n = ker(dn)/im(dnm1); returns (Zcols, Q)."""
    Zcols, _ = kernel_saturated(dn)
    Bcols = [list(col) for col in zip(*dnm1)]  # columns of dnm1 as images
    Y = sublattice_coords(Zcols, Bcols)
    Q = QuotientGroup(Y)
    return Zcols, Q


def cls_of(vec, Zcols, Q):
    y = LatticeSolver(cols_to_mat(Zcols)).solve(vec)
    return Q.project(y)


def cochain_map(deg, phi, T, n):
    """Matrix of c |-> T o c o phi^{x deg} on C^deg (coefficient dim n).
    phi: function Z/3 -> Z/3."""
    rows = 3 ** deg * n
    Mt = [[0] * rows for _ in range(rows)]

    def idx(t):
        v = 0
        for k in t:
            v = 3 * v + k
        return v
    for t in itertools.product(range(3), repeat=deg):
        src = idx(tuple(phi(k) for k in t))
        dst = idx(t)
        for i in range(n):
            for j in range(n):
                Mt[dst * n + i][src * n + j] += T[i][j]
    return Mt


def sign_on_H(action, Zcols, Q):
    gen_y = Q.generator_vector(0)
    K = cols_to_mat(Zcols)
    gvec = [sum(K[r][k] * gen_y[k] for k in range(len(gen_y)))
            for r in range(len(K))]
    img = mat_apply(action, gvec)
    c0 = Q.project(LatticeSolver(K).solve(gvec))[0]
    c1 = cls_of(img, Zcols, Q)[0]
    if c1 == c0:
        return +1
    if (c1 + c0) % 3 == 0:
        return -1
    return None


def main():
    ck = Checker()
    D = build()
    mul, inv, e_idx, rho = D["mul"], D["inv"], D["e_idx"], D["rho"]
    s_idx, g_idx, C7 = D["s_idx"], D["g_idx"], D["C7"]
    dmap = make_dmap(D)
    Delta, _, _ = make_Delta(D)

    # ---- recompute St^Sigma, F, U2 from the geometry (independent of
    #      steps 2/3 wiring) ----
    rows = []
    for i in C7:
        Rm = rho[i]
        for r in range(8):
            rows.append([Rm[r][c] - (1 if r == c else 0) for c in range(8)])
    Wb, _ = kernel_saturated(rows)
    Kw = cols_to_mat(Wb)
    wsolver = LatticeSolver(Kw)

    def restrict2(Mat):
        return cols_to_mat([wsolver.solve(
            [sum(Mat[r][k] * w[k] for k in range(8)) for r in range(8)])
            for w in Wb])
    F = restrict2(rho[g_idx])
    FF = mat_mul(F, F)
    ck.check("F_Phi3", all(FF[i][j] + F[i][j] + (1 if i == j else 0) == 0
                           for i in range(2) for j in range(2)))
    valid_h = [h for h in range(168)
               if mul(mul(h, dmap(s_idx)), inv(h)) in C7
               and mul(mul(h, dmap(g_idx)), inv(h)) == g_idx]
    ck.check("transport_exists_again", len(valid_h) >= 1)
    U2 = restrict2(mat_mul(rho[valid_h[0]], Delta))
    negF = [[-a for a in r] for r in F]
    units = {}
    X = mat_id(2)
    for j in range(3):
        units[(+1, j)] = X
        units[(-1, j)] = [[-a for a in r] for r in X]
        X = mat_mul(X, F)
    u2_id = next(k for k, v in units.items() if mat_eq(U2, v))
    print("U2 =", u2_id, "(sign, F-power)")
    ck.check("U2_sign_minus1_recomputed", u2_id[0] == -1)
    ck.check("U2_commutes_with_F_ie_linear_not_semilinear",
             mat_eq(mat_mul(U2, F), mat_mul(F, U2)))

    # ---- component bar complex over St^Sigma (in the Wb basis) ----
    d = bar_matrices(F)
    ck.check("bar_d1_d0_zero",
             all(all(x == 0 for x in row)
                 for row in mat_mul(d[1], d[0])))
    ck.check("bar_d2_d1_zero",
             all(all(x == 0 for x in row)
                 for row in mat_mul(d[2], d[1])))
    ck.check("bar_d3_d2_zero",
             all(all(x == 0 for x in row)
                 for row in mat_mul(d[3], d[2])))
    Z1, Q1 = hn_data(d[1], d[0])
    Z3, Q3 = hn_data(d[3], d[2])
    t1 = [x for x in Q1.inv_factors if x > 1]
    t3 = [x for x in Q3.inv_factors if x > 1]
    print("H1 =", t1, "free", Q1.free_rank, "; H3 =", t3,
          "free", Q3.free_rank)
    ck.check("H1_component_Z3", t1 == [3] and Q1.free_rank == 0)
    ck.check("H3_component_Z3_anomaly_recompute", t3 == [3] and Q3.free_rank == 0)
    # H^0 and H^2 vanish (claim 4.1(a) recompute)
    Z0, _r0 = kernel_saturated(d[0])
    ck.check("H0_component_zero", len(Z0) == 0)
    Z2, Q2 = hn_data(d[2], d[1])
    ck.check("H2_component_zero",
             all(x == 1 for x in Q2.inv_factors) and Q2.free_rank == 0)

    # ---- the realized duality: phi = id, T = U2 ----
    ident = lambda k: k
    acts = [cochain_map(deg, ident, U2, 2) for deg in range(4)]
    chain_ok = all(mat_eq(mat_mul(d[deg], acts[deg]),
                          mat_mul(acts[deg + 1], d[deg]))
                   for deg in range(3))
    ck.check("realized_duality_is_chain_map_deg0_3", chain_ok)
    s1 = sign_on_H(acts[1], Z1, Q1)
    s3 = sign_on_H(acts[3], Z3, Q3)
    print("REALIZED duality: sign on H1 = %s, sign on H3 = %s" % (s1, s3))
    ck.check("PARITY_b_STAGE1_H1_Gal_sign_minus1", s1 == -1)
    ck.check("PARITY_c_H3_sign_equals_H1_sign", s1 == s3)
    ck.check("PARITY_c_H3_integral_sign_is_minus1", s3 == -1)
    # THE REGISTERED EVEN-COLUMN CLAUSE — honest test, FAILS by design of
    # the world, not of the script:
    ck.check("PARITY_c_REGISTERED_EXPECTATION_H3_anomaly_class_duality_EVEN",
             s3 == +1)

    # ---- unit sweep: no Z[zeta_3]-linear transport splits the degrees ----
    split_found = False
    table = {}
    for key, Tu in units.items():
        au = [cochain_map(deg, ident, Tu, 2) for deg in range(4)]
        okc = all(mat_eq(mat_mul(d[deg], au[deg]),
                         mat_mul(au[deg + 1], d[deg])) for deg in range(3))
        v1 = sign_on_H(au[1], Z1, Q1)
        v3 = sign_on_H(au[3], Z3, Q3)
        table[key] = (okc, v1, v3)
        if v1 != v3:
            split_found = True
    print("unit sweep (sign,F-power) -> (chain, sH1, sH3):", table)
    ck.check("all_6_units_are_chain_maps",
             all(v[0] for v in table.values()))
    ck.check("PARITY_c_NO_linear_transport_realizes_odd1_even3",
             not split_found)
    ck.check("unit_sign_controls_both_degrees_equally",
             all((v[1] == v[2] == (+1 if k[0] == +1 else -1))
                 for k, v in table.items()))

    # ---- the inert-conjugation family (the claim 4.2-twin MODEL) ----
    # semilinear lifts over group inversion: T F^{-k} = F^k T
    invmap = lambda k: (3 - k) % 3
    F2 = mat_mul(F, F)
    sysrows = []
    for i in range(2):
        for j in range(2):
            row = [0] * 4
            for l in range(2):
                row[i * 2 + l] += F2[l][j]          # (T F^2)_{ij}
            for kk in range(2):
                row[kk * 2 + j] -= F[i][kk]          # (F T)_{ij}
            sysrows.append(row)
    kerC, _ = kernel_saturated(sysrows)
    ck.check("semilinear_solution_space_rank_2", len(kerC) == 2)
    lifts = []
    for a in range(-3, 4):
        for b in range(-3, 4):
            T = [[a * kerC[0][2 * i + j] + b * kerC[1][2 * i + j]
                  for j in range(2)] for i in range(2)]
            det = T[0][0] * T[1][1] - T[0][1] * T[1][0]
            if det in (1, -1):
                lifts.append(T)
    # dedupe
    uniq = []
    for T in lifts:
        if not any(mat_eq(T, S) for S in uniq):
            uniq.append(T)
    print("invertible semilinear lifts found:", len(uniq))
    ck.check("six_inert_lifts", len(uniq) == 6)
    # residue sign: pi o T = s_r * pi, where pi = reduction mod (F - I)M
    FmI = [[F[i][j] - (1 if i == j else 0) for j in range(2)]
           for i in range(2)]
    Ur, Sr, _Vr = snf_transform(FmI)
    # torsion row: the row of Ur with invariant factor 3
    trow = next(i for i in range(2) if Sr[i][i] == 3)

    def residue(vec2):
        return (Ur[trow][0] * vec2[0] + Ur[trow][1] * vec2[1]) % 3

    def residue_sign(T):
        # pi(T e_k) = s * pi(e_k) for both basis vectors, s in {1,2}
        sgs = set()
        for k in range(2):
            e = [1 if i == k else 0 for i in range(2)]
            r0 = residue(e)
            r1 = residue([T[0][k], T[1][k]])
            if r0 != 0:
                sgs.add((r1 * pow(r0, -1, 3)) % 3)
        return sgs
    twin_ok = True
    twin_table = {}
    for T in uniq:
        aT = [cochain_map(deg, invmap, T, 2) for deg in range(4)]
        okc = all(mat_eq(mat_mul(d[deg], aT[deg]),
                         mat_mul(aT[deg + 1], d[deg])) for deg in range(3))
        v1 = sign_on_H(aT[1], Z1, Q1)
        v3 = sign_on_H(aT[3], Z3, Q3)
        sr = residue_sign(T)
        sr = (+1 if sr == {1} else (-1 if sr == {2} else None))
        twin_table[tuple(map(tuple, T))] = (okc, sr, v1, v3)
        if not (okc and sr is not None and v1 == -sr and v3 == sr):
            twin_ok = False
    ck.check("TWIN_MODEL_inert_family_signs_H1_minus_sr_H3_plus_sr",
             twin_ok)
    print("inert family: every lift gives (H1, H3) = (-s_r, +s_r): the"
          " (odd-1, even-3) pattern NEEDS group inversion, which the"
          " realized duality does not perform (steps 2-3: 21 transports"
          " fix the Frobenius coset, 0 invert it).")

    # ---- B-Gamma-land atoms (chi/chibar grammar; the dictionary unit rider recompute) ----
    # periodic resolution of Z over Lambda = Z[g]/(g^3 - 1); sigma: g->g^2;
    # tau_n = u_n * sigma with u = (1, 1+g, 2, 2(1+g), 4, 4(1+g), 8).
    def lam_mul(x, y):
        z = [0, 0, 0]
        for i in range(3):
            for j in range(3):
                z[(i + j) % 3] += x[i] * y[j]
        return z

    def lam_sigma(x):
        # g -> g^2
        return [x[0], x[2], x[1]]
    one = [1, 0, 0]
    gg = [0, 1, 0]
    gm1 = [-1, 1, 0]
    Nrm = [1, 1, 1]
    u = [one, [1, 1, 0], [2, 0, 0], [2, 2, 0], [4, 0, 0],
         [4, 4, 0], [8, 0, 0]]
    dseq = [None, gm1, Nrm, gm1, Nrm, gm1, Nrm]   # d_n, n = 1..6
    ids_ok = True
    for n in range(1, 7):
        lhs = lam_mul(dseq[n], u[n])
        rhs = lam_mul(u[n - 1], lam_sigma(dseq[n]))
        if lhs != rhs:
            ids_ok = False
    ck.check("periodic_chain_identities_n1_6", ids_ok)
    aug = [sum(x) % 3 for x in u]
    print("augmentations of u_n mod 3 (n = 0..6):", aug)
    ck.check("inversion_pullback_H2_minus1", aug[2] % 3 == 2)
    ck.check("inversion_pullback_H4_plus1", aug[4] % 3 == 1)
    ck.check("inversion_pullback_H6_minus1", aug[6] % 3 == 2)
    print("[B2 rider recompute] group-inversion pullback on H^{2k}(C3;Z):"
          " (-1)^k — y odd, y^2 (= Phitilde home) even, y^3 (= D home)"
          " odd.  This is the chi/chibar grammar, NOT the realized"
          " geometric duality (which fixes the group).")

    # x cup beta x invariance under x -> -x (on the nose, coherent lift)
    def xchar(k):
        return k % 3

    def xlift(k):
        return k          # 0,1,2

    def beta_from_lift(lift):
        # (d lift)(k1,k2)/3
        out = {}
        for k1 in range(3):
            for k2 in range(3):
                v = lift(k2) - lift((k1 + k2) % 3) + lift(k1)
                assert v % 3 == 0
                out[(k1, k2)] = v // 3
        return out
    bx = beta_from_lift(xlift)

    def cup13(cf1, cf2):
        return {(a, b, c): (cf1(a) * cf2[(b, c)]) % 3
                for a in range(3) for b in range(3) for c in range(3)}
    u3 = cup13(xchar, bx)
    mlift = lambda k: -k
    bmx = beta_from_lift(mlift)
    u3m = cup13(lambda k: (-k) % 3, bmx)
    ck.check("x_cup_betax_invariant_under_x_to_minus_x_on_the_nose",
             all((u3[key] - u3m[key]) % 3 == 0 for key in u3))

    # ---- anomaly-map bookkeeping ----
    # canonical reduction pi: M -> M/(F-1)M = F_3; after a fixed primitive
    # character vartheta, the full map is Phi_vartheta.
    ck.check("reduction_equivariant_zeta_cong_1",
             all(residue([F[0][k], F[1][k]])
                 == residue([1 if i == k else 0 for i in range(2)])
                 for k in range(2)))
    wt = residue_sign(U2)
    ck.check("PARITY_c_FINDING_Phi_vartheta_transforms_with_weight_minus1",
             wt == {2})
    print("Anomaly-map bookkeeping: the realized duality multiplies the residue"
          " line by -1; with the target H^3(BGal;U(1)) carrying the"
          " TRIVIAL realized action (Gal is fixed pointwise), the fixed-character"
          " map Phi_vartheta is duality-ODD (Phi_vartheta <-> -Phi_vartheta),"
          " and the composed SPT class is fixed only because the two -1s cancel."
          " 'The anomaly map Phi_vartheta"
          " is duality-even' (registered) is REFUTED for the realized"
          " duality; it holds only in the chi/chibar convention grammar.")

    ok = ck.finish()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
