#!/usr/bin/env python3
"""the glue suite STEP 1 — the canonical <w, S3>-module structure of the glue
Gamma = T/(K_f + K_c) ~= (Z/3)^2  (registered descriptive layer, part 1).

Computed exactly:
  - Gamma via Smith coordinates of U8 = [Bf | Bc] (coker of the sublattice
    inclusion);
  - the induced actions of w, the S3 generators, and -I on Gamma;
  - w acts as an order-3 unipotent with a single Jordan block J_2(1):
    W != I, W^3 = I, rank(W - I) = 1, (W - I)^2 = 0;
  - S3 acts trivially; -I acts as -1 (nontrivially: exponent 3);
  - the canonical filtration 0 < Gamma^w < Gamma with
    Gamma^w = ker(W - I) = im(W - I)  ==> (w - 1) is a CANONICAL
    isomorphism Gamma/Gamma^w -> Gamma^w;
  - Gamma^w is the UNIQUE w-stable line (so the canonical 1-dim
    subquotients of Gamma are exactly Gamma^w and Gamma/Gamma^w);
  - module classification: Gamma ~= F_3[C_3]-indecomposable of dim 2
    ~= Z[zeta_3]/(3) with w acting as multiplication by zeta_3
    (an isomorphism exists; its ambiguity group = units of the local ring,
    order 6 — the STRUCTURE is canonical, the isomorphism is not);
  - the program/CONTEXT.md record "[[2,1],[2,0]] mod 3 in SNF coordinates":
    the matrix is basis-dependent; certified GL_2(F_3)-conjugate to the
    matrix computed here (same class: nonidentity unipotent);
  - ordering-robustness: 5 random Coxeter orderings (seed 20260711)
    reproduce glue (Z/3)^2 with order-3 unipotent w-action.

Run (cwd = this directory): python cert_weld_glue_step1_module.py
"""
import itertools
import random
import sys

import sympy as sp
from sympy import Matrix, eye, zeros

import lib_weld_glue as L

t = sp.symbols("t")


def glue_setup(T, w, Bf, Bc):
    """Return (proj, gens, act) where proj maps x in Z^8 to Gamma-coords
    (2-tuple mod 3), gens are lifts of the two SNF generators, and
    act(P) is the induced 2x2 matrix mod 3 of a lattice map P with
    P(K_f + K_c) <= K_f + K_c."""
    U8 = Matrix.hstack(Bf, Bc)
    U, D, V = L.smith_transforms(U8)
    assert (U * U8 * V - D).is_zero_matrix
    d = [int(D[i, i]) for i in range(8)]
    idx = [i for i in range(8) if d[i] > 1]
    assert [d[i] for i in idx] == [3, 3]
    Uinv = U.inv()

    def proj(x):
        v = U * Matrix(x)
        return tuple(int(v[i]) % 3 for i in idx)

    gens = [Uinv[:, i] for i in idx]

    def act(P):
        cols = []
        for g in gens:
            cols.append(proj(P * g))
        return Matrix(2, 2, lambda r, c: cols[c][r])

    return proj, gens, act


def main():
    ck = L.Checks()
    pkg = L.weld_package()
    T, w, Bf, Bc = pkg["T"], pkg["w"], pkg["Bf"], pkg["Bc"]
    Prot = L.perm_matrix([L.ROT[i] for i in range(8)])
    Pflip = L.perm_matrix([L.FLIP[i] for i in range(8)])

    proj, gens, act = glue_setup(T, w, Bf, Bc)

    # sanity: proj is well defined on Gamma and kills K_f + K_c
    ok = all(proj(Bf[:, j]) == (0, 0) for j in range(4))
    ok &= all(proj(Bc[:, j]) == (0, 0) for j in range(4))
    ck.check("proj_kills_K_f_and_K_c", ok)
    ck.check("Gamma_has_9_elements",
             len({proj(Matrix(8, 1, x)) for x in
                  itertools.product(range(3), repeat=8)}) == 9)

    W = act(w)
    R1 = act(Prot)
    R2 = act(Pflip)
    Mneg = act(-eye(8))
    print(f"   W_Gamma (w on Gamma, SNF coords) = {W.tolist()} mod 3")
    print(f"   S3 rot on Gamma = {R1.tolist()},  flip = {R2.tolist()}")
    print(f"   -I on Gamma = {Mneg.tolist()}")

    mod3 = lambda M: M.applyfunc(lambda x: x % 3)
    I2 = eye(2)
    ck.check("w_on_glue_NOT_identity", mod3(W - I2) != zeros(2, 2))
    ck.check("w_on_glue_order_3", mod3(W**3 - I2) == zeros(2, 2))
    WmI = mod3(W - I2)
    ck.check("w_minus_1_rank_1_on_glue",
             WmI != zeros(2, 2) and WmI.det() % 3 == 0)
    ck.check("(w_minus_1)^2_zero_single_Jordan_block_J2",
             mod3(WmI * WmI) == zeros(2, 2))
    ck.check("S3_trivial_on_glue",
             mod3(R1 - I2) == zeros(2, 2) and mod3(R2 - I2) == zeros(2, 2))
    ck.check("minus_I_acts_as_minus_1_on_glue_nontrivially",
             mod3(Mneg + I2) == zeros(2, 2) and mod3(Mneg - I2) != zeros(2, 2))
    ck.check("det_of_all_glue_actions_is_1_mod_3",
             W.det() % 3 == 1 and R1.det() % 3 == 1
             and R2.det() % 3 == 1 and Mneg.det() % 3 == 1)

    # canonical filtration: Gamma^w = ker(W-I) = im(W-I), a line
    els = list(itertools.product(range(3), repeat=2))
    apply2 = lambda M, v: tuple(int((M * Matrix(2, 1, list(v)))[i]) % 3
                                for i in range(2))
    fix = {v for v in els if apply2(W, v) == v}
    img = {apply2(WmI, v) for v in els}
    ck.check("Gamma^w_is_a_line_3_elements", len(fix) == 3)
    ck.check("Gamma^w_equals_im(w-1)_canonical_iso_quotient_to_fixed",
             fix == img)
    # unique w-stable line -> canonical subquotient menu complete
    lines = []
    for v in els:
        if v != (0, 0):
            ln = {(0, 0), v, apply2(2 * I2, v)}
            if ln not in lines:
                lines.append(ln)
    stable = [ln for ln in lines
              if all(apply2(W, x) in ln for x in ln)]
    ck.check("exactly_4_lines_in_Gamma", len(lines) == 4)
    ck.check("Gamma^w_is_the_UNIQUE_w_stable_line",
             len(stable) == 1 and stable[0] == fix)

    # module classification: pick gamma not in Gamma^w, basis
    # (gamma, (w-1)gamma) gives W = [[1,0],[1,1]]; same for Z[zeta3]/3
    # with basis (1, zeta3 - 1).
    gamma = next(v for v in els if v not in fix)
    b2 = apply2(WmI, gamma)
    B = Matrix(2, 2, [gamma[0], b2[0], gamma[1], b2[1]])
    ck.check("basis_(gamma,(w-1)gamma)_invertible", B.det() % 3 != 0)
    Binv = B.inv_mod(3)
    Wstd = mod3(Binv * W * B)
    ck.check("W_in_adapted_basis_is_[[1,0],[1,1]]",
             Wstd == Matrix([[1, 0], [1, 1]]))
    # Z[zeta3]/(3), basis (1, zeta3-1): zeta3*1 = 1 + (zeta3-1);
    # zeta3*(zeta3-1) = zeta3^2-zeta3 = (zeta3-1) - 3*zeta3 == (zeta3-1)
    Mz = Matrix([[0, -1], [1, -1]])   # mult by zeta3 in basis (1, zeta3)
    Cb = Matrix([[1, -1], [0, 1]])    # basis change (1,zeta3)->(1,zeta3-1)
    Mz_std = mod3(Cb.inv() * Mz * Cb)
    ck.check("zeta3_on_Z[zeta3]/3_in_basis_(1,zeta3-1)_is_[[1,0],[1,1]]",
             Mz_std == Matrix([[1, 0], [1, 1]]))
    ck.check("MODULE_ID_Gamma_iso_Z[zeta3]/(3)_with_w_as_zeta3",
             Wstd == Mz_std)
    # ambiguity group of that isomorphism: commutant of W in GL_2(F_3)
    comm = 0
    for a, b, c, d in itertools.product(range(3), repeat=4):
        M = Matrix([[a, b], [c, d]])
        if M.det() % 3 != 0 and mod3(M * W - W * M) == zeros(2, 2):
            comm += 1
    ck.check("iso_ambiguity_group_order_6_(units_of_F3[C3]_local_ring)",
             comm == 6)

    # program/CONTEXT record: [[2,1],[2,0]] mod 3 in SNF coordinates.
    # Matrix is basis-dependent; certify conjugacy (same GL_2(F_3) class).
    Wrec = Matrix([[2, 1], [2, 0]])
    conj = None
    for a, b, c, d in itertools.product(range(3), repeat=4):
        g = Matrix([[a, b], [c, d]])
        if g.det() % 3 != 0 and mod3(g * W - Wrec * g) == zeros(2, 2):
            conj = g
            break
    ck.check("prize_CONTEXT_matrix_[[2,1],[2,0]]_GL2F3_conjugate_to_W",
             conj is not None)
    print(f"   conjugator g with g W g^-1 = [[2,1],[2,0]]: {conj.tolist()}"
          f" (matrix form is SNF-transform-dependent; class certified)")

    # ordering robustness (5 random orderings)
    rng = random.Random(20260711)
    ok = True
    for _ in range(5):
        order = list(range(8))
        rng.shuffle(order)
        pkg2 = L.weld_package(order)
        _, _, act2 = glue_setup(pkg2["T"], pkg2["w"], pkg2["Bf"],
                                pkg2["Bc"])
        W2 = act2(pkg2["w"])
        W2mI = mod3(W2 - I2)
        ok &= mod3(W2**3 - I2) == zeros(2, 2)
        ok &= W2mI != zeros(2, 2)
        ok &= mod3(W2mI * W2mI) == zeros(2, 2)
    ck.check("order3_unipotent_glue_action_for_5_random_orderings", ok)

    print()
    print("DESCRIPTIVE LAYER (part 1): Gamma = (Z/3)^2; w acts as the")
    print("order-3 regular unipotent (single Jordan block J_2(1)); S3 acts")
    print("trivially; as an F_3<w,S3>-module Gamma is the unique 2-dim")
    print("indecomposable F_3[C_3]-module = Z[zeta3]/(3) with w = zeta3,")
    print("S3 trivial.  Canonical filtration 0 < Gamma^w < Gamma with the")
    print("CANONICAL isomorphism (w-1): Gamma/Gamma^w -> Gamma^w.")
    print("Gamma^w is the unique w-stable line: the canonical 1-dim")
    print("subquotients are exactly Gamma^w and Gamma/Gamma^w.")

    return ck.finish()


if __name__ == "__main__":
    sys.exit(main())
