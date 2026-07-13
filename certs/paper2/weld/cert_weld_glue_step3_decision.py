#!/usr/bin/env python3
"""the glue suite STEP 3 — the registered DECISION: does a CANONICAL (basis-free,
natural) w-equivariant isomorphism exist from a colour-derived F_3-module
(St^Sigma/p3 St^Sigma with its Frobenius action, or the H^1 torsion
residue) ONTO a canonical subquotient of Gamma?

Structure of the decision (all ingredients machine-verified; the two-line
hand proofs are printed and recorded in NOTES.md):

  (A) SOURCE: St^Sigma = Z[zeta3], Frobenius = mult by zeta3 (paper
      Thm 3.3, recomputed here as a module fact).  H^1(C_3; St^Sigma) =
      coker(zeta3 - 1) = St^Sigma/p3 St^Sigma canonically (evaluation at
      the canonical Frobenius generator; the norm N = 1+zeta3+zeta3^2 is
      ZERO, so every value is a cocycle).  The residual Frobenius action
      is TRIVIAL (zeta3 == 1 mod p3).  The module automorphisms mu_6 act
      on the residue line through {+-1}, ONTO.  The documented chi/chi-bar
      flip acts TRIVIALLY on the residue line.  So the source is an
      F_3-line with trivial w-action whose generator carries an
      irreducible +-1 ambiguity, and the only documented convention that
      moves it is the projective-duality side (paper: duality = -1 on the
      H^1 colour class; IMPORTED).

  (B) TARGET MENU: by STEP 1, Gamma^w is the unique w-stable line, so the
      canonical 1-dimensional subquotients of Gamma are exactly Gamma^w
      and Gamma/Gamma^w (and the registered example targets coincide with
      Gamma^w by STEP 2).  Both carry trivial w-action, so ANY linear map
      from the source is automatically w-equivariant: equivariance cannot
      discriminate; the entire question is canonicity.  Gamma itself
      (dim 2) admits no isomorphism from a 1-dim source.

  (C) THE -I OBSTRUCTION (decisive): -I is an automorphism of the ENTIRE
      registered weld datum (isometry of T commuting with w and S3,
      stabilizing K_f, K_c, preserving q_f, q_c, b, and H) while fixing
      the colour object, and it acts as -1 != +1 on Gamma^w and on
      Gamma/Gamma^w.  HAND PROOF: if m is any map natural in the pair
      (weld datum, colour module), applying the automorphism (-I, id)
      gives m = (-1) o m, i.e. 2m = 0, so m = 0 over F_3.  The only
      natural map is ZERO; no natural isomorphism exists.  A fortiori
      every candidate isomorphism requires choosing a generator (= a
      basis) of an F_3-line, and no documented convention orbit supplies
      that choice on the weld side.

  (D) IDENTIFICATION-ORBIT WITNESS: the lambda3 unit identification
      K_c ~= St^Sigma (x) St^Sigma is defined only up to
      U = Aut(K_c, B) cap Comm(sigma).  We enumerate O(Gram_c) and U
      exactly and compute the character eps: U -> {+-1} on the canonical
      line 3A_c (= proj_c Gamma^w).  eps is ONTO (half the group acts by
      -1, including -I itself and elements PRESERVING H_c), so every
      route through the colour square inherits the same irreducible sign.

  (E) DOCUMENTED-CONVENTION AUDIT: chi/chi-bar trivial on the source
      residue (machine); the lambda3 unit's factor-swap acts +1 on the 3A line of the
      standard model (machine); duality side acts -1 on the SOURCE
      (imported, documented) but has NO verified action on the weld side;
      marked point / U vs Ubar / hypercharge orientation do not act on T.
      Hence the residual +-1 on the target side is NOT in any documented
      convention orbit: the registered refute clause fires.

  (F) EXPLORATORY (quarantine, no status): the +-1 obstruction cancels in
      the tensor SQUARE: v (x) v is independent of the choice of generator
      v on any F_3-line, so (St/p3)^{(x)2} and (Gamma^w)^{(x)2} both have
      canonical generators ( ((w-1)gamma)^{(x)2} independent of
      gamma outside Gamma^w ) — machine-verified here.  A canonical
      SQUARED identification is therefore constructible; it is NOT the
      registered claim and carries no status.

Run (cwd = this directory): python cert_weld_glue_step3_decision.py
"""
import itertools
import sys

import sympy as sp
from sympy import Matrix, Rational, eye, zeros

import lib_weld_glue as L
from cert_weld_glue_step1_module import glue_setup


def orthogonal_group(G):
    """All P in GL_n(Z) with P^T G P = G (positive definite G), by
    backtracking over vectors of the required norms."""
    n = G.shape[0]
    cands = {}
    maxnorm = max(G[i, i] for i in range(n))
    sv = L.short_vectors(G, maxnorm)
    for i in range(n):
        cands[i] = [Matrix(n, 1, list(v)) for nm, v in sv if nm == G[i, i]]
    out = []

    def rec(cols):
        i = len(cols)
        if i == n:
            P = Matrix.hstack(*cols)
            out.append(P)
            return
        for v in cands[i]:
            ok = True
            for j, u in enumerate(cols):
                if (u.T * G * v)[0, 0] != G[j, i]:
                    ok = False
                    break
            if ok:
                rec(cols + [v])

    rec([])
    return out


def main():
    ck = L.Checks()
    pkg = L.weld_package()
    T, w, Bf, Bc = pkg["T"], pkg["w"], pkg["Bf"], pkg["Bc"]
    Gf, Gc, Wf, Wc = pkg["Gf"], pkg["Gc"], pkg["Wf"], pkg["Wc"]
    Prot = L.perm_matrix([L.ROT[i] for i in range(8)])
    Pflip = L.perm_matrix([L.FLIP[i] for i in range(8)])

    # ================= (A) SOURCE FACTS =================================
    Mz = Matrix([[0, -1], [1, -1]])        # mult by zeta3 on (1, zeta3)
    ck.check("A_zeta3_matrix_order_3_minpoly_Phi3",
             (Mz**2 + Mz + eye(2)).is_zero_matrix and Mz != eye(2))
    Nrm = eye(2) + Mz + Mz**2
    ck.check("A_norm_element_zero_so_all_values_are_cocycles",
             Nrm.is_zero_matrix)
    # H^1(C3; Z[zeta3]) = coker(Mz - I) = Z/3, and im(Mz-I) = p3*Z[zeta3]
    D1 = L.snf_diagonal(Mz - eye(2))
    ck.check("A_H1_C3_Zzeta3_is_Z3_coker_SNF_(1,3)", D1 == [1, 3])
    # p3 = (zeta3 - 1): mult-by-(zeta3-1) matrix = Mz - I; image lattice
    # equals the kernel of the residue map a+b*zeta3 -> a+b mod 3
    im = L.col_hnf(Mz - eye(2))
    resker = L.integer_kernel(Matrix([[1, 1]]))  # a+b = 0 won't give all...
    # kernel of residue = {(a,b): a+b == 0 mod 3} = lattice gen by (1,-1),(3,0)
    resker = Matrix([[1, 3], [-1, 0]])
    ck.check("A_im(zeta3-1)_equals_residue_kernel_p3St",
             L.lattices_equal(im, resker))
    # residual Frobenius action on the residue line trivial: for any u,
    # residue(Mz u) = residue(u) mod 3  (zeta3 == 1 mod p3)
    resmap = lambda u: (int(u[0]) + int(u[1])) % 3
    ck.check("A_Frobenius_TRIVIAL_on_residue_line",
             all(resmap(Mz * Matrix(2, 1, [a, b])) == resmap(
                 Matrix(2, 1, [a, b]))
                 for a in range(3) for b in range(3)))
    # mu_6 units: +-Mz^k, act on residue by +-1, ONTO
    units = [s * Mz**k for s in (1, -1) for k in range(3)]
    scalars = set()
    ok_scalar = True
    for u in units:
        found = None
        for s in (1, 2):
            if all((resmap(u * Matrix(2, 1, [a, b]))
                    - s * resmap(Matrix(2, 1, [a, b]))) % 3 == 0
                   for a in range(3) for b in range(3)):
                found = s
        if found is None:
            ok_scalar = False
        else:
            scalars.add(found)
    ck.check("A_mu6_acts_on_residue_by_scalars_ONTO_{+1,-1}",
             ok_scalar and scalars == {1, 2})
    # chi-conjugation: trivial on the residue line
    C = Matrix([[1, -1], [0, -1]])
    ck.check("A_chi_conj_involution_conjugates_zeta3_to_zeta3^2",
             (C**2 - eye(2)).is_zero_matrix
             and (C * Mz - Mz**2 * C).is_zero_matrix)
    ck.check("A_chi_conj_TRIVIAL_on_residue_line",
             all(resmap(C * Matrix(2, 1, [a, b])) == resmap(
                 Matrix(2, 1, [a, b]))
                 for a in range(3) for b in range(3)))
    print("   (A) source = F_3-line, trivial Frobenius action; generator")
    print("       ambiguity = +-1 (mu_6 onto); chi/chi-bar acts trivially;")
    print("       duality side acts by -1 on the H^1 colour class")
    print("       (paper Prop., IMPORTED-verified; not recomputable here).")

    # ================= (B) TARGET MENU ==================================
    proj, gens, act = glue_setup(T, w, Bf, Bc)
    mod3 = lambda M: M.applyfunc(lambda x: x % 3)
    I2 = eye(2)
    W = act(w)
    els = list(itertools.product(range(3), repeat=2))
    apply2 = lambda M, v: tuple(int((M * Matrix(2, 1, list(v)))[i]) % 3
                                for i in range(2))
    fix = {v for v in els if apply2(W, v) == v}
    lines = []
    for v in els:
        if v != (0, 0):
            ln = frozenset({(0, 0), v, apply2(2 * I2, v)})
            if ln not in lines:
                lines.append(ln)
    stable = [ln for ln in lines if all(apply2(W, x) in ln for x in ln)]
    ck.check("B_unique_w_stable_line_so_menu_is_{Gamma^w,Gamma/Gamma^w}",
             len(stable) == 1 and set(stable[0]) == fix)
    ck.check("B_w_trivial_on_Gamma^w_and_on_Gamma/Gamma^w",
             all(apply2(W, v) == v for v in fix)
             and mod3(W - I2) != zeros(2, 2)
             and all(apply2(mod3(W - I2), v) in fix for v in els))
    ck.check("B_no_iso_from_1dim_source_onto_Gamma_itself_dim_2",
             len(els) == 9 and len(fix) == 3)  # |source| = 3 < 9

    # ================= (C) THE -I OBSTRUCTION ===========================
    mI = -eye(8)
    ck.check("C_minus_I_isometry_commutes_with_w_and_S3",
             (mI.T * T * mI - T).is_zero_matrix
             and (mI * w - w * mI).is_zero_matrix
             and (mI * Prot - Prot * mI).is_zero_matrix
             and (mI * Pflip - Pflip * mI).is_zero_matrix)
    ck.check("C_minus_I_stabilizes_K_f_and_K_c",
             L.lattices_equal(Bf, -Bf) and L.lattices_equal(Bc, -Bc))
    Af = L.Disc(Gf)
    Ac = L.Disc(Gc)
    ck.check("C_minus_I_preserves_q_f_and_q_c",
             all(Af.quad(-e) == Af.quad(e) for e in Af.elements())
             and all(Ac.quad(-e) == Ac.quad(e) for e in Ac.elements()))
    # H preserved: pair_of(-x) = -pair_of(x), and -H = H as a set
    pair_of = lambda x: (Af.coords(Bf.T * T * x), Ac.coords(Bc.T * T * x))
    H = {}
    for xt in itertools.product(range(3), repeat=8):
        x = Matrix(8, 1, list(xt))
        H.setdefault(pair_of(x), x)
        if len(H) == 9:
            break
    negH = {(Af.coords(-Af.lift(cf)), Ac.coords(-Ac.lift(cc)))
            for (cf, cc) in H}
    ck.check("C_minus_I_preserves_glue_graph_H", negH == set(H))
    MnegG = act(mI)
    ck.check("C_minus_I_acts_as_minus_1_on_Gamma^w_and_quotient_NONtrivially",
             mod3(MnegG + I2) == zeros(2, 2)
             and any(apply2(MnegG, v) != v for v in fix if v != (0, 0)))
    print("   (C) HAND PROOF (ingredients above all machine-verified):")
    print("       (-I, id) is an automorphism of the input pair; any")
    print("       natural m: source -> Gamma^w (or Gamma/Gamma^w)")
    print("       satisfies m = (-1) o m, so 2m = 0, so m = 0 over F_3.")
    print("       The ONLY natural map is zero; no natural isomorphism")
    print("       exists from the registered sources onto any canonical")
    print("       1-dim subquotient of Gamma.")

    # ================= (D) IDENTIFICATION-ORBIT WITNESS =================
    OG = orthogonal_group(Gc)
    ck.check("D_O(Gram_c)_computed_nonempty_contains_minus_I",
             any((P + eye(4)).is_zero_matrix for P in OG))
    U = [P for P in OG if (P * Wc - Wc * P).is_zero_matrix]
    print(f"   (D) |O(Gram_c)| = {len(OG)}, |U = Comm(sigma) cap O| = "
          f"{len(U)}")
    ck.check("D_U_contains_minus_I_and_sigma",
             any((P + eye(4)).is_zero_matrix for P in U)
             and any((P - Wc).is_zero_matrix for P in U))
    # canonical line 3A_c: generator = 3 * (Z/9 SNF generator)
    d = Ac.group_structure()          # [3, 3, 9]
    gen9_coords = tuple(0 if i < len(d) - 1 else 1 for i in range(len(d)))
    g9 = Ac.lift(gen9_coords)
    g3 = 3 * g9
    c_plus = Ac.coords(g3)
    c_minus = Ac.coords(-g3)
    ck.check("D_3A_c_line_well_formed_order_3",
             c_plus != c_minus and Ac.coords(3 * g3) == Ac.coords([0] * 4))
    eps = {1: 0, -1: 0, 0: 0}
    for P in U:
        Phat = Ac.act_matrix(P)
        img = Ac.coords(Phat * g3)
        if img == c_plus:
            eps[1] += 1
        elif img == c_minus:
            eps[-1] += 1
        else:
            eps[0] += 1
    print(f"       eps on 3A_c over U: +1 for {eps[1]}, -1 for {eps[-1]}, "
          f"non-scalar {eps[0]}")
    ck.check("D_all_U_act_scalar_on_3A_c", eps[0] == 0)
    ck.check("D_eps_ONTO_{+-1}_half_half",
             eps[1] == eps[-1] and eps[-1] > 0)
    # elements preserving H_c still realize eps = -1 (e.g. -I)
    Hc_set = {cc for (cf, cc) in H}
    U_H = []
    for P in U:
        Phat = Ac.act_matrix(P)
        if {Ac.coords(Phat * Ac.lift(cc)) for cc in Hc_set} == Hc_set:
            U_H.append(P)
    epsH = {1: 0, -1: 0}
    for P in U_H:
        Phat = Ac.act_matrix(P)
        epsH[1 if Ac.coords(Phat * g3) == c_plus else -1] += 1
    print(f"       |U_H (preserving H_c)| = {len(U_H)}; eps: +1 for "
          f"{epsH[1]}, -1 for {epsH[-1]}")
    ck.check("D_even_H_preserving_subgroup_realizes_eps_minus_1",
             epsH[-1] > 0)

    # ================= (E) DOCUMENTED-CONVENTION AUDIT ==================
    # the lambda3 unit's beta convention orbit = chi-conjugation x factor-swap.
    # Standard model: basis (0,0),(1,0),(0,1),(1,1), G_std from A2 x A2,
    # W_std = zeta3 on left factor; swap = permutation (0)(3)(1 2).
    A2 = Matrix([[2, -1], [-1, 2]])
    basis_idx = [(0, 0), (1, 0), (0, 1), (1, 1)]
    G_std = zeros(4, 4)
    for a in range(4):
        for b in range(4):
            (i1, j1), (i2, j2) = basis_idx[a], basis_idx[b]
            G_std[a, b] = A2[i1, i2] * A2[j1, j2]
    Pswap = L.perm_matrix([0, 2, 1, 3])
    ck.check("E_factor_swap_is_isometry_of_std_model",
             (Pswap.T * G_std * Pswap - G_std).is_zero_matrix)
    Astd = L.Disc(G_std)
    dstd = Astd.group_structure()
    ck.check("E_std_model_disc_(3,3,9)", dstd == [3, 3, 9])
    gen9s = Astd.lift(tuple(0 if i < len(dstd) - 1 else 1
                            for i in range(len(dstd))))
    g3s = 3 * gen9s
    Pswap_hat = Astd.act_matrix(Pswap)
    ck.check("E_factor_swap_acts_PLUS_1_on_3A_of_std_model",
             Astd.coords(Pswap_hat * g3s) == Astd.coords(g3s))
    print("   (E) documented flips: chi/chi-bar -> +1 on source residue")
    print("       (A); factor-swap -> +1 on the 3A line (above); duality")
    print("       side -> -1 on the SOURCE only (imported paper fact);")
    print("       marked point / U vs Ubar / hypercharge orientation have")
    print("       no action on the weld.  None supplies the weld-side -1:")
    print("       the residual sign is an UNDOCUMENTED basis choice.")

    # ================= (F) EXPLORATORY: squares are canonical ===========
    # source: v (x) v independent of the generator v of the residue line
    res_nonzero = [1, 2]
    sq_src = {(v * v) % 3 for v in res_nonzero}
    ck.check("F_source_line_square_canonical_generator", sq_src == {1})
    # target: ((w-1)gamma)^{(x)2} independent of gamma outside Gamma^w
    WmI = mod3(W - I2)
    sq_tgt = set()
    for v in els:
        if v not in fix:
            u = apply2(WmI, v)
            # coordinates of u in the fixed line w.r.t. its own generator:
            gfix = next(x for x in fix if x != (0, 0))
            for c in (1, 2):
                if (c * gfix[0] % 3, c * gfix[1] % 3) == u:
                    sq_tgt.add((c * c) % 3)
    ck.check("F_target_fixed_line_square_canonical_generator",
             sq_tgt == {1})
    print("   (F) EXPLORATORY QUARANTINE (no status): the sign obstruction")
    print("       cancels in the tensor square; (St/p3)^{(x)2} and")
    print("       (Gamma^w)^{(x)2} both carry canonical generators, so a")
    print("       canonical SQUARED identification is constructible.")
    print("       Candidate future registration; carries no status here.")

    print()
    print("DECISION (registered clause): NO canonical basis-free natural")
    print("w-equivariant isomorphism exists from St^Sigma/p3 St^Sigma (=")
    print("the H^1 torsion residue) onto any canonical subquotient of")
    print("Gamma.  Every candidate map requires an undocumented +-1")
    print("generator (= basis) choice on an F_3-line; the registered")
    print("Refute/NUMEROLOGICAL clause FIRES.  (Structural content beyond")
    print("cardinalities — the position identities of STEP 2 — is real,")
    print("but it lives at the level of subgroups and squares, not of a")
    print("choice-free line isomorphism.)")

    return ck.finish()


if __name__ == "__main__":
    sys.exit(main())
