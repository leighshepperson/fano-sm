"""the parity suite step 3 — stage 2 of (b): duality on Pi = H^1(C; St) at the category
level, the free-layer determinant, and the Singer-block structure.

Uses the paper's core builder (allowed input: category.build from
the converged-paper certs core) for the transporter-category complex, but
re-verifies in-run everything it is trusted for: dimensions, d1 d0 = 0,
K in ker d1 and saturated, M integral with Smith (1^15, 3).  The duality
transport matrices are constructed FRESH here (same canonical recipe as
Prop 3.5 / step 1: the oriented-chain transport is the unique chain-map
lift; the plain-permutation transport is its global negation).

Outputs (named checks):
  * torsion sign -1 under the oriented-chain (canonical) transport,
    +1 under plain permutation; the two differ by the global sign.
  * free 4x4 block: integral, involution, balanced eigenvalues
    (+1,+1,-1,-1), DET = +1 under BOTH transports (the free layer /
    Clifford-centre even entry of the parity table; the Clifford unit step 6 recompute).
  * object map fixes six types, swaps the two V4 types.
  * inner conjugation acts trivially (canonicity).
  * SINGER BLOCK: duality maps the Galois component to itself, fixes all
    three End(C7) morphisms (duality acts TRIVIALLY on Gal(F_8/F_2) at
    category level), and acts on the coefficient St^Sigma by a single
    2x2 unit U2 = -(F_cert)^j of Z[zeta_3]: sign -1.  Restriction of the
    torsion generator of Pi to the component is a generator (Thm 3.4
    recompute) and the restriction arrow is duality-equivariant.
"""
import sys, os

CORE = (os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "category_core"))
sys.path.insert(0, CORE)
import sympy as sp                                    # noqa: E402
from category import build, compose_rep               # noqa: E402
from group import (G, ID, INV, PERM, NAMES, POINTS, matmul,   # noqa: E402
                   order_of, EDGES, EDGE_INDEX, apply)
from intlinalg import snf_with_transforms             # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "colour_core"))
from colour_common import Checker                         # noqa: E402


def dot(a, b):
    return (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) % 2


def sigma_point(p):
    return frozenset(q for q in POINTS if dot(q, p) == 0)


def sigma_line(L):
    for p in POINTS:
        if all(dot(q, p) == 0 for q in L):
            return p
    raise RuntimeError


def transpose_inv(g):
    """(g^T)^{-1} in the columns-representation of group.py."""
    rows = tuple(tuple(g[j][i] for j in range(3)) for i in range(3))
    return INV[rows]


def main():
    ck = Checker()
    data = build()
    sub, basis, dim = data["sub"], data["basis"], data["dim"]
    morph, Fmat = data["morph"], data["Fmat"]
    d0, d1, K, M = data["d0"], data["d1"], data["K"], data["M"]
    C0, C0i, C1, C1i = data["C0"], data["C0i"], data["C1"], data["C1i"]
    mor1 = data["mor1"]

    # ---------- re-verify the trusted builder outputs ----------
    ck.check("dims_16_164_1200",
             (len(C0), len(C1), len(data["C2"])) == (16, 164, 1200))
    ck.check("object_dims_match_paper",
             [dim[nm] for nm in NAMES] == [4, 2, 2, 2, 2, 1, 2, 1])
    ck.check("d1_d0_is_zero", (d1 * d0).is_zero_matrix)
    ck.check("K_in_ker_d1", (d1 * K).is_zero_matrix)
    _, SK, _ = snf_with_transforms(K)
    ck.check("K_saturated_snf_all_ones",
             [int(SK[i, i]) for i in range(20)] == [1] * 20)
    U, S, _V = snf_with_transforms(M)
    dfac = [int(S[i, i]) for i in range(min(S.shape))]
    ck.check("M_smith_1x15_then_3", dfac == [1] * 15 + [3])
    Uinv = U.inv()
    ck.check("Uinv_integral", all(sp.Rational(Uinv[i, j]).q == 1
                                  for i in range(20) for j in range(20)))

    # ---------- the duality data ----------
    sperm = [0] * len(EDGES)
    for i, (p, L) in enumerate(EDGES):
        sperm[i] = EDGE_INDEX[(sigma_line(L), sigma_point(p))]
    ck.check("sigma_edge_perm_involution",
             all(sperm[sperm[i]] == i for i in range(21)))
    conj = {g: transpose_inv(g) for g in G}
    # the polarity's conjugation action IS inverse-transpose (all g, on
    # points): sigma g sigma^{-1} p = (g^T)^{-1} p
    conj_ok = True
    for g in G:
        for p in POINTS:
            # sigma^{-1}(p) = the line with 'bitmask' p = sigma_point(p)
            Lp = sigma_point(p)
            gL = frozenset(apply(g, q) for q in Lp)
            if apply(conj[g], p) != sigma_line(gL):
                conj_ok = False
                break
        if not conj_ok:
            break
    ck.check("conjugation_by_sigma_is_inverse_transpose_all_g", conj_ok)

    def type_of(H):
        for nm in NAMES:
            A = sub[nm]
            if len(A) != len(H):
                continue
            for x in G:
                if frozenset(matmul(matmul(x, h), INV[x]) for h in H) == A:
                    return nm, x
        return None, None

    typemap, hmap = {}, {}
    for nm in NAMES:
        Hs = frozenset(conj[g] for g in sub[nm])
        nm2, x = type_of(Hs)
        typemap[nm] = nm2
        hmap[nm] = x
    ck.check("object_map_bijection",
             sorted(typemap.values()) == sorted(NAMES))
    ck.check("swaps_exactly_the_two_V4_types",
             {nm: typemap[nm] for nm in NAMES if typemap[nm] != nm}
             == {"V4 rooted": "V4 transverse",
                 "V4 transverse": "V4 rooted"})

    def phi_perm(nm):
        hp = PERM[hmap[nm]]
        return [hp[sperm[i]] for i in range(21)]

    def phi_matrix(nm, sign):
        nm2 = typemap[nm]
        Ba, Bb = basis[nm], basis[nm2]
        pp = phi_perm(nm)
        cols = []
        for k in range(dim[nm]):
            u = Ba[:, k]
            v = sp.zeros(21, 1)
            for i in range(21):
                v[pp[i], 0] = sign * u[i, 0]
            sol, _ = Bb.gauss_jordan_solve(v)
            cols.append(sol)
        return sp.Matrix.hstack(*cols)

    def morph_image(a, b, g):
        a2, b2 = typemap[a], typemap[b]
        g2 = matmul(hmap[b], matmul(conj[g], INV[hmap[a]]))
        key = frozenset(matmul(x, g2) for x in sub[b2])
        for gg in morph[(a2, b2)]:
            if frozenset(matmul(x, gg) for x in sub[b2]) == key:
                return (a2, b2, gg)
        raise RuntimeError("morphism image not found")

    def transport_action(sign, tag):
        Phi = {nm: phi_matrix(nm, sign) for nm in NAMES}
        ck.check("phi_integral[%s]" % tag,
                 all(sp.Rational(Phi[nm][i, j]).q == 1 for nm in NAMES
                     for i in range(Phi[nm].rows)
                     for j in range(Phi[nm].cols)))
        T0 = sp.zeros(len(C0), len(C0))
        for a in NAMES:
            a2 = typemap[a]
            Pm = Phi[a]
            for i in range(dim[a]):
                for j in range(dim[a2]):
                    T0[C0i[(a2, j)], C0i[(a, i)]] += Pm[j, i]
        T1 = sp.zeros(len(C1), len(C1))
        for (a, b, g) in mor1:
            m2 = morph_image(a, b, g)
            Pm = Phi[a]
            for i in range(dim[a]):
                for j in range(dim[m2[0]]):
                    T1[C1i[(m2, j)], C1i[((a, b, g), i)]] += Pm[j, i]
        ck.check("functoriality_T1d0_eq_d0T0[%s]" % tag,
                 (T1 * d0 - d0 * T0).is_zero_matrix)
        TK = T1 * K
        Xcols = [K.gauss_jordan_solve(TK[:, j])[0] for j in range(K.cols)]
        X = sp.Matrix.hstack(*Xcols)
        ck.check("T_preserves_ker_d1[%s]" % tag,
                 all(sp.Rational(X[i, j]).q == 1
                     for i in range(20) for j in range(20)))
        im_ok = True
        for j in range(M.cols):
            sol, _p = M.gauss_jordan_solve(X * M[:, j])
            if any(sp.Rational(x).q != 1 for x in sol):
                im_ok = False
        ck.check("T_preserves_im_d0[%s]" % tag, im_ok)
        Q = U * X * Uinv
        ck.check("Q_integral[%s]" % tag,
                 all(sp.Rational(Q[i, j]).q == 1
                     for i in range(20) for j in range(20)))
        ck.check("torsion_to_torsion[%s]" % tag,
                 all(int(Q[i, 15]) == 0 for i in range(16, 20)))
        Fq = Q[16:20, 16:20]
        Q2 = Q * Q
        ck.check("involution_on_H1[%s]" % tag,
                 (int(Q2[15, 15]) % 3) == 1
                 and (Fq * Fq - sp.eye(4)).is_zero_matrix)
        eigs = sorted(int(k) for k, v in Fq.eigenvals().items()
                      for _ in range(v))
        tors = int(Q[15, 15]) % 3
        detF = int(Fq.det())
        return T1, Q, tors, eigs, detF

    T1c, Qc, tors_c, eig_c, det_c = transport_action(-1, "oriented-chain")
    T1p, Qp, tors_p, eig_p, det_p = transport_action(+1, "plain-perm")

    ck.check("PARITY_b_STAGE2_TORSION_MINUS1_ORIENTED_CHAIN", tors_c == 2)
    ck.check("torsion_plus1_plain_permutation", tors_p == 1)
    ck.check("transports_differ_by_global_sign", (Qp + Qc).is_zero_matrix)
    ck.check("free_eigenvalues_balanced_both",
             eig_c == eig_p == [-1, -1, 1, 1])
    ck.check("PARITY_c_FREE_LAYER_DET_PLUS1_BOTH_TRANSPORTS",
             det_c == 1 and det_p == 1)

    # ---------- inner conjugation acts trivially ----------
    g0 = next(g for g in G if order_of(g) == 7)
    conj0 = {g: matmul(g0, matmul(g, INV[g0])) for g in G}
    typemap0, hmap0 = {}, {}
    for nm in NAMES:
        Hs = frozenset(conj0[g] for g in sub[nm])
        nm2, x = type_of(Hs)
        typemap0[nm] = nm2
        hmap0[nm] = x
    ck.check("inner_types_fixed", all(typemap0[nm] == nm for nm in NAMES))
    p0 = PERM[g0]

    def phi_matrix0(nm):
        Ba, Bb = basis[nm], basis[typemap0[nm]]
        hp = PERM[hmap0[nm]]
        pp = [hp[p0[i]] for i in range(21)]
        cols = []
        for k in range(dim[nm]):
            u = Ba[:, k]
            v = sp.zeros(21, 1)
            for i in range(21):
                v[pp[i], 0] = u[i, 0]
            sol, _ = Bb.gauss_jordan_solve(v)
            cols.append(sol)
        return sp.Matrix.hstack(*cols)

    def morph_image0(a, b, g):
        a2, b2 = typemap0[a], typemap0[b]
        g2 = matmul(hmap0[b], matmul(conj0[g], INV[hmap0[a]]))
        key = frozenset(matmul(x, g2) for x in sub[b2])
        for gg in morph[(a2, b2)]:
            if frozenset(matmul(x, gg) for x in sub[b2]) == key:
                return (a2, b2, gg)
        raise RuntimeError

    Phi0 = {nm: phi_matrix0(nm) for nm in NAMES}
    T1_0 = sp.zeros(len(C1), len(C1))
    for (a, b, g) in mor1:
        m2 = morph_image0(a, b, g)
        Pm = Phi0[a]
        for i in range(dim[a]):
            for j in range(dim[m2[0]]):
                T1_0[C1i[(m2, j)], C1i[((a, b, g), i)]] += Pm[j, i]
    TK0 = T1_0 * K
    X0 = sp.Matrix.hstack(*[K.gauss_jordan_solve(TK0[:, j])[0]
                            for j in range(20)])
    Q0 = U * X0 * Uinv
    ck.check("inner_trivial_on_H1",
             int(Q0[15, 15]) % 3 == 1
             and all(int(Q0[i, 15]) == 0 for i in range(16, 20))
             and (Q0[16:20, 16:20] - sp.eye(4)).is_zero_matrix)

    # ---------- SINGER BLOCK ----------
    CN = "C7 Singer"
    singer_mor = [m for m in mor1 if m[0] == CN and m[1] == CN]
    ck.check("End_C7_has_3_morphisms", len(singer_mor) == 3)
    ck.check("no_morphisms_between_C7_and_rest",
             all((m[0] == CN) == (m[1] == CN) for m in mor1
                 if CN in (m[0], m[1])))
    # duality fixes the component and every End(C7) morphism
    ck.check("duality_fixes_component",
             all(morph_image(*m)[0] == CN and morph_image(*m)[1] == CN
                 for m in singer_mor))
    ck.check("PARITY_FINDING_duality_fixes_all_EndC7_morphisms_CATEGORY_LEVEL",
             all(morph_image(*m) == m for m in singer_mor))
    # coefficient block: with the oriented-chain transport, T1 restricted
    # to each End(C7) coordinate pair is one and the same 2x2 matrix U2
    PhiC = phi_matrix(CN, -1)
    U2 = PhiC.T  # T1 block uses Pm[j,i] with rows j = image coords
    # extract the actual T1 blocks and compare
    blocks_equal = True
    for m in singer_mor:
        Bl = sp.zeros(2, 2)
        for i in range(2):
            for j in range(2):
                Bl[j, i] = T1c[C1i[(m, j)], C1i[(m, i)]]
        if not (Bl - PhiC).is_zero_matrix:
            blocks_equal = False
    ck.check("T1_singer_blocks_all_equal_PhiC", blocks_equal)
    # identify PhiC as a unit +-F^j of Z[zeta_3], F = action of the
    # Frobenius generator on St^Sigma in the cert basis
    # find the generator morphism g_frob in N(C7) acting nontrivially
    Fcert = None
    for m in singer_mor:
        Fm = Fmat[m]
        if not (Fm - sp.eye(2)).is_zero_matrix:
            Fcert = Fm
            break
    ck.check("Fcert_found_nontrivial", Fcert is not None)
    ck.check("Fcert_satisfies_Phi3",
             (Fcert * Fcert + Fcert + sp.eye(2)).is_zero_matrix)
    unit_id = None
    X2 = sp.eye(2)
    for j in range(3):
        if (PhiC - X2).is_zero_matrix:
            unit_id = (+1, j)
        if (PhiC + X2).is_zero_matrix:
            unit_id = (-1, j)
        X2 = X2 * Fcert
    print("Singer coefficient block (oriented-chain) = %s as +-Fcert^j"
          % (unit_id,))
    ck.check("PARITY_b_SINGER_COEFF_UNIT_SIGN_MINUS1_ORIENTED",
             unit_id is not None and unit_id[0] == -1)

    # ---------- component H^1 and the restriction arrow ----------
    # small complex of the component (one object, End = C3, coeffs St^Sigma
    # via the cert's own Fmat matrices)
    ends = singer_mor
    idm = None
    for m in ends:
        if (Fmat[m] - sp.eye(2)).is_zero_matrix:
            idm = m
    ck.check("identity_endomorphism_found", idm is not None)

    def comp(m1, m2):
        """m2 o m1 as a morphism triple."""
        g3 = compose_rep(data, CN, m1[2], CN, m2[2], CN)
        return (CN, CN, g3)

    # d0s: M2 -> M^3 (three morphisms), d0(u)(m) = F(m) u - u
    # d1s: M^3 -> M^9, d1(c)(m1,m2) = F(m1) c(m2) - c(m2 o m1) + c(m1)
    import itertools
    idx3 = {m: k for k, m in enumerate(ends)}
    d0s = sp.zeros(6, 2)
    for m in ends:
        Fm = Fmat[m]
        for i in range(2):
            for j in range(2):
                d0s[idx3[m] * 2 + i, j] += Fm[i, j]
            d0s[idx3[m] * 2 + i, i] += -1
    d1s = sp.zeros(18, 6)
    for (m1, m2) in itertools.product(ends, ends):
        r0 = (idx3[m1] * 3 + idx3[m2]) * 2
        Fm1 = Fmat[m1]
        mc = comp(m1, m2)
        for i in range(2):
            for j in range(2):
                d1s[r0 + i, idx3[m2] * 2 + j] += Fm1[i, j]
            d1s[r0 + i, idx3[mc] * 2 + i] += -1
            d1s[r0 + i, idx3[m1] * 2 + i] += 1
    ck.check("component_d1_d0_zero", (d1s * d0s).is_zero_matrix)
    from intlinalg import saturated_kernel
    Ks = saturated_kernel(d1s)
    Mcols = [Ks.gauss_jordan_solve(d0s[:, j])[0] for j in range(2)]
    Ms = sp.Matrix.hstack(*Mcols)
    Us, Ss, _ = snf_with_transforms(Ms)
    sfac = [int(Ss[i, i]) for i in range(min(Ss.shape))]
    print("component H^1 presentation Smith:", sfac,
          "free rank", Ks.cols - len(sfac))
    tor_pos = [i for i, v in enumerate(sfac) if v > 1]
    ck.check("component_H1_is_Z3",
             sfac.count(3) == 1 and all(v in (1, 3) for v in sfac)
             and Ks.cols == len(sfac))

    def comp_class(vec6):
        """class of a component 1-cocycle in Z/3."""
        sol, _p = Ks.gauss_jordan_solve(sp.Matrix(vec6))
        y = Us * sol
        return int(y[tor_pos[0]]) % 3

    # torsion generator of Pi: y with U y = e_15; cocycle = K y
    e15 = sp.zeros(20, 1)
    e15[15] = 1
    ygen = Uinv * e15
    cgen = K * ygen                                     # 164-vector
    restr = [cgen[C1i[(m, i)], 0] for m in ends for i in range(2)]
    # reorder into idx3 layout
    restr6 = [0] * 6
    for m in ends:
        for i in range(2):
            restr6[idx3[m] * 2 + i] = cgen[C1i[(m, i)], 0]
    cls_restr = comp_class(restr6)
    ck.check("Thm3_4_recompute_restriction_of_torsion_gen_generates",
             cls_restr % 3 != 0)
    # equivariance: restrict(T1 c) vs component-action(restrict c)
    Tc = T1c * cgen
    restrT = [0] * 6
    for m in ends:
        for i in range(2):
            restrT[idx3[m] * 2 + i] = Tc[C1i[(m, i)], 0]
    # component action: morphisms fixed, coefficient PhiC (contravariant
    # coefficient map applied per value, same convention as T1 block)
    act6 = [0] * 6
    for m in ends:
        for j in range(2):
            act6[idx3[m] * 2 + j] = sum(
                PhiC[j, i] * restr6[idx3[m] * 2 + i] for i in range(2))
    ck.check("restriction_arrow_equivariant",
             comp_class(restrT) == comp_class(act6))
    ck.check("component_duality_sign_minus1_matches_stage2",
             (comp_class(restrT) + cls_restr) % 3 == 0
             and tors_c == 2)

    ok = ck.finish()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
