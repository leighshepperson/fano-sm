#!/usr/bin/env python3
"""the weld-quadratic suite STEP 0 -- BASE LAYER (L2): the anti-isometry naturality theorem at
the p3-radical level (registered_targets_2.md the weld-quadratic suite, base layer; BINDING).

THEOREM (L2, registered).  The glue Gamma of the II/IV weld is the graph
of a w-equivariant ANTI-ISOMETRY between the p3-radicals of the two
discriminant forms,
        phi : p3 A_f  ->  p3 A_c   (q_c(phi x) = -q_f(x)),
with A_f ~= O_L/p3^3 (cyclic) and A_c ~= Z[zeta3]/p3 (+) Z[zeta3]/p3^3,
as a SUBGROUP-LEVEL naturality statement (subgroups are -I-invariant),
all choices quotiented by documented convention orbits.

This script recomputes every ingredient from scratch (fresh checks; the
p3 scripts are named allowed input, and lib_weld_glue is imported for exact
machinery only -- every FACT is re-certified here) and certifies the NEW
naturality ingredients that upgrade the glue suite descriptive layer to a
theorem-with-hand-proof:

  N1.  w acts trivially on A_T  <=>  (w-1) T^{-1} is an integer matrix
       (so (w-1) T^* <= T);
  N2.  the canonical image of T^* in A_f (+) A_c projects ONTO A_f and
       ONTO A_c;
  N3.  hence p3 A_f = (w-1)A_f <= H_f and p3 A_c = (sigma-1)A_c <= H_c;
  N4.  |H_f| = |H_c| = 9 = |p3 A_f| = |p3 A_c|  ==>  equality (the
       position identities PROVED, not just observed);
  N5.  isotropy of H is forced by evenness of T (hand line: for x in T,
       q_f(x_f) + q_c(x_c) = B(x,x) mod 2Z = 0), certified;
  N6.  stability of the whole statement under -I, S3, w, and all 36
       elements of U = O(Gram_c) cap Comm(sigma); reproduction under 5
       random Coxeter orderings (subgroup-level, no SNF used anywhere in
       the statement).

Run (cwd = this directory): python cert_weld_quadratic_step0_base_layer.py
"""
import itertools
import random
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp
from sympy import Matrix, Rational, eye

import lib_weld_glue as L

t = sp.symbols("t")


def build_all(order=None):
    """Rebuild the weld and all discriminant data (fresh, exact)."""
    pkg = L.weld_package(order)
    T, w, Bf, Bc = pkg["T"], pkg["w"], pkg["Bf"], pkg["Bc"]
    Gf, Gc, Wf, Wc = pkg["Gf"], pkg["Gc"], pkg["Wf"], pkg["Wc"]
    Af, Ac = L.Disc(Gf), L.Disc(Gc)
    Wf_hat, Wc_hat = Af.act_matrix(Wf), Ac.act_matrix(Wc)
    # glue graph H = image of T in A_f (+) A_c
    pair_of = lambda x: (Af.coords(Bf.T * T * x), Ac.coords(Bc.T * T * x))
    H = {}
    for xt in itertools.product(range(3), repeat=8):
        x = Matrix(8, 1, list(xt))
        H.setdefault(pair_of(x), x)
        if len(H) == 9:
            break
    return dict(pkg, Af=Af, Ac=Ac, Wf_hat=Wf_hat, Wc_hat=Wc_hat, H=H,
                pair_of=pair_of)


def op_image(disc, M):
    els = disc.elements()
    return set(disc.subgroup([M * e for e in els]).keys())


def op_kernel(disc, M):
    return {disc.coords(e) for e in disc.elements()
            if disc.is_zero(M * e)}


def base_layer_certificate(data, ck, tag, full=True):
    """Certify the L2 statement on one weld build.  tag prefixes names."""
    T, w = data["T"], data["w"]
    Bf, Bc, Gf, Gc = data["Bf"], data["Bc"], data["Gf"], data["Gc"]
    Wf, Wc = data["Wf"], data["Wc"]
    Af, Ac = data["Af"], data["Ac"]
    Wf_hat, Wc_hat = data["Wf_hat"], data["Wc_hat"]
    H = data["H"]

    # -- rebuild sanity (recompute-what-you-build-on) -------------------
    if full:
        ck.check(f"{tag}T_det_-27_even_sig71",
                 T.det() == -27
                 and all(T[i, i] % 2 == 0 for i in range(8))
                 and L.congruent_signature(T) == (7, 1, 0))
        cp = sp.Poly(w.charpoly(t).as_expr(), t)
        ck.check(f"{tag}w_isometry_charpoly_f_Phi3sq",
                 (w.T * T * w - T).is_zero_matrix
                 and cp == L.F_SALEM * L.PHI3 ** 2)
        ck.check(f"{tag}kernels_orthogonal_glue_index_9",
                 (Bf.T * T * Bc).is_zero_matrix
                 and abs(Matrix.hstack(Bf, Bc).det()) == 9)
        ck.check(f"{tag}disc_groups_(3,3,3)_(3,3,9)_(3,9)",
                 Af.group_structure() == [3, 3, 3]
                 and Ac.group_structure() == [3, 3, 9]
                 and L.Disc(T).group_structure() == [3, 9])

    # -- module identifications -----------------------------------------
    Nf = Wf_hat - eye(4)
    Nc = Wc_hat - eye(4)
    imf = [op_image(Af, Nf ** k) for k in (1, 2, 3)]
    imc = [op_image(Ac, Nc ** k) for k in (1, 2, 3)]
    ck.check(f"{tag}A_f_p3_chain_27_9_3_1",
             [len(s) for s in imf] == [9, 3, 1])
    ck.check(f"{tag}A_c_p3_chain_81_9_3_1",
             [len(s) for s in imc] == [9, 3, 1])
    ker1c = op_kernel(Ac, Nc)
    ck.check(f"{tag}A_c_p3_torsion_9_so_invariants_p3_p3cubed",
             len(ker1c) == 9)
    # A_f cyclic: dim A_f/p3A_f = 1 (Nakayama => cyclic over the local ring)
    ck.check(f"{tag}A_f_over_p3A_f_order_3_so_CYCLIC_O_L/p3^3",
             27 // len(imf[0]) == 3)
    if full:
        ck.check(f"{tag}Phi3(sigma)_zero_on_A_c",
                 all(Ac.is_zero((Wc_hat ** 2 + Wc_hat + eye(4)) * e)
                     for e in Ac.elements()))
        three = set(Ac.subgroup([3 * e for e in Ac.elements()]).keys())
        ck.check(f"{tag}unit_relation_3A_c_equals_(sigma-1)^2A_c",
                 three == imc[1])

    # -- glue graph: injective projections, isotropy, anti-isometry ------
    ck.check(f"{tag}H_order_9_projections_injective",
             len(H) == 9
             and len({p[0] for p in H}) == 9
             and len({p[1] for p in H}) == 9)
    ok_iso = all((Af.quad(Af.lift(cf)) + Ac.quad(Ac.lift(cc))) % 2 == 0
                 for (cf, cc) in H)
    ck.check(f"{tag}H_isotropic_(hand_line:_T_even)", ok_iso)
    phi = {cf: cc for (cf, cc) in H}
    ck.check(f"{tag}phi_graph_bijective_anti_isometry",
             len(phi) == 9 and len(set(phi.values())) == 9 and ok_iso)
    # b-version of the anti-isometry: b_c(phi x, phi y) = -b_f(x, y)
    ok_b = True
    for cf1 in phi:
        for cf2 in phi:
            bf = Af.bilinear(Af.lift(cf1), Af.lift(cf2))
            bc = Ac.bilinear(Ac.lift(phi[cf1]), Ac.lift(phi[cf2]))
            ok_b &= (bf + bc) % 1 == 0
    ck.check(f"{tag}phi_anti_isometry_for_b_as_well", ok_b)
    ok_w = all(phi[Af.coords(Wf_hat * Af.lift(cf))] ==
               Ac.coords(Wc_hat * Ac.lift(phi[cf])) for cf in phi)
    ck.check(f"{tag}phi_w_equivariant", ok_w)

    # -- NEW naturality ingredients (N1-N4): the hand proof's certs ------
    Tinv = T.inv()
    ck.check(f"{tag}N1_(w-1)Tinv_integral_so_(w-1)Tstar_in_T",
             all(Rational(x).q == 1 for x in (w - eye(8)) * Tinv))
    # image of T^* in A_f (+) A_c: u_f = Bf^T m, u_c = Bc^T m  (x*=T^-1 m)
    img_f, img_c = set(), set()
    imgTstar = set()
    for mt in itertools.product(range(9), repeat=8):
        m = Matrix(8, 1, list(mt))
        cf, cc = Af.coords(Bf.T * m), Ac.coords(Bc.T * m)
        img_f.add(cf)
        img_c.add(cc)
        imgTstar.add((cf, cc))
        if len(img_f) == 27 and len(img_c) == 81 and len(imgTstar) == 243:
            break
    ck.check(f"{tag}N2_image_of_Tstar_projects_ONTO_A_f_and_A_c",
             len(img_f) == 27 and len(img_c) == 81)
    Hf = {p[0] for p in H}
    Hc = {p[1] for p in H}
    ck.check(f"{tag}N3_p3A_f_inside_H_f_and_p3A_c_inside_H_c",
             imf[0] <= Hf and imc[0] <= Hc)
    ck.check(f"{tag}N4_orders_9_9_9_9_force_POSITION_identities",
             len(Hf) == 9 and len(Hc) == 9
             and Hf == imf[0] and Hc == imc[0])
    # fixed line = p3^2 layer on both sides (needed by the upper layer)
    fixH = {(cf, cc) for (cf, cc) in H
            if Af.coords(Wf_hat * Af.lift(cf)) == cf
            and Ac.coords(Wc_hat * Ac.lift(cc)) == cc}
    ck.check(f"{tag}fixed_line_is_p3sq_layer_on_both_sides",
             len(fixH) == 3
             and {p[0] for p in fixH} == imf[1]
             and {p[1] for p in fixH} == imc[1])
    return dict(Hf=Hf, Hc=Hc, fixH=fixH, imf=imf, imc=imc)


def main():
    ck = L.Checks()
    data = build_all()
    T, w = data["T"], data["w"]
    Bf, Bc, Gc, Wc = data["Bf"], data["Bc"], data["Gc"], data["Wc"]
    Af, Ac = data["Af"], data["Ac"]
    H = data["H"]

    out = base_layer_certificate(data, ck, "")

    # ---- N6: stability under the documented convention orbit ----------
    Prot = L.perm_matrix([L.ROT[i] for i in range(8)])
    Pflip = L.perm_matrix([L.FLIP[i] for i in range(8)])
    mI = -eye(8)

    def induced_pair_action(P):
        """(P acts on T, stabilizing K_f, K_c) -> action on A_f, A_c."""
        Pf = (Bf.T * Bf).inv() * Bf.T * (P * Bf)
        Pc = (Bc.T * Bc).inv() * Bc.T * (P * Bc)
        return Af.act_matrix(Pf), Ac.act_matrix(Pc)

    for name, P in [("minus_I", mI), ("S3_rot", Prot), ("S3_flip", Pflip),
                    ("w_itself", w)]:
        ck.check(f"N6_{name}_isometry_commutes_w_stabilizes_kernels",
                 (P.T * T * P - T).is_zero_matrix
                 and (P * w - w * P).is_zero_matrix
                 and L.lattices_equal(Bf, P * Bf)
                 and L.lattices_equal(Bc, P * Bc))
        Pf_hat, Pc_hat = induced_pair_action(P)
        Hmoved = {(Af.coords(Pf_hat * Af.lift(cf)),
                   Ac.coords(Pc_hat * Ac.lift(cc))) for (cf, cc) in H}
        ck.check(f"N6_{name}_preserves_glue_graph_H_setwise",
                 Hmoved == set(H))

    # all 36 u in U = O(Gram_c) cap Comm(sigma) preserve H_c and 3A_c
    from cert_weld_glue_step3_decision import orthogonal_group
    OG = orthogonal_group(Gc)
    U = [P for P in OG if (P * Wc - Wc * P).is_zero_matrix]
    ck.check("N6_U_has_36_elements_(B1_identification_orbit)",
             len(OG) == 144 and len(U) == 36)
    okH = ok3 = True
    for P in U:
        Phat = Ac.act_matrix(P)
        okH &= {Ac.coords(Phat * Ac.lift(cc))
                for cc in out["Hc"]} == out["Hc"]
        ok3 &= {Ac.coords(Phat * Ac.lift(cc))
                for cc in out["imc"][1]} == out["imc"][1]
    ck.check("N6_all_36_U_preserve_H_c_and_3A_c_(subgroups_intrinsic)",
             okH and ok3)

    # 5 random Coxeter orderings: the WHOLE base layer reproduces
    rng = random.Random(20260711)
    for k in range(5):
        order = list(range(8))
        rng.shuffle(order)
        d2 = build_all(order)
        base_layer_certificate(d2, ck, f"ord{k}_", full=False)

    print()
    print("BASE LAYER L2 CERTIFIED: the glue is the graph of a")
    print("w-equivariant anti-isometry p3A_f ~= p3A_c between the")
    print("p3-radicals; A_f ~= O_L/p3^3, A_c ~= Z[zeta3]/p3 + Z[zeta3]/p3^3;")
    print("positions PROVED via (w-1)T* <= T + surjectivity + order count")
    print("(hand proof in NOTES.md); everything -I/S3/w/U-stable and")
    print("ordering-independent at the subgroup level (no SNF anywhere).")
    return ck.finish()


if __name__ == "__main__":
    sys.exit(main())
