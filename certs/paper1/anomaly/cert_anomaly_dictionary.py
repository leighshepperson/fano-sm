#!/usr/bin/env python3
"""claim 4.2 — the anomaly dictionary: a NATURAL map from the Galois component's
odd cohomology to a standard anomaly-classification group, nonzero on the
paper's H^3 class.

THE MAP (candidate (i) of the registration, made precise).  Write
Gal = Gal(F_8/F_2) = C_3, M = St^Sigma (the rank-one Z[zeta_3]-module of
Thm 3.3, Frobenius acting as a primitive cube root F, F^2 + F + I = 0), and
p_3 = (1 - zeta_3) the UNIQUE prime of Z[zeta_3] above 3 (the ramified
prime; no choice is made).  The composite

  Phi_vartheta : H^3(C; St_Z)
        --(1)--> H^3(Singer block) = H^3(C_3; M)          [summand projection]
        --(2)--> H^3(C_3; L),  L = M/p_3 M                 [canonical quotient]
        --(3)--> H^3(C_3; U(1))  ~=  H^4(C_3; Z)           [after choosing a
                                                            primitive character
                                                            vartheta: L -> mu_3
                                                            subset U(1),
                                                            computed by the
                                                            integral Bockstein]

lands in H^3(B Gal; U(1)) ~= Z/3, the standard group-cohomology
classification of (2+1)d bosonic SPT phases for a Z/3 symmetry,
equivalently of 't Hooft anomalies of a (1+1)d Z/3 symmetry
(Chen-Gu-Liu-Wen group-cohomology classification).

NATURALITY of the first two arrows, and the one declared orientation:
  (1) is projection onto a direct summand of the cochain complex; the
      splitting is a THEOREM (Thm 3.3, isolation of the Singer object) and
      cert_anomaly_localisation verifies d^2, d^3 are block diagonal and that the
      complementary block has H^3 = 0, so (1) is an isomorphism.
  (2) is induced by the coefficient map M -> M/p_3M (reduction at the unique
      prime above 3).  It is a map of C_3-modules BECAUSE zeta_3 = 1 mod p_3:
      the Galois action becomes trivial on the residue line.  The commuting
      square (coefficient functoriality) is verified as an exact matrix
      identity on the bar cochain complexes in every relevant degree.  The
      coordinate row used below represents this quotient map; it is not an
      additional generator choice.
  (3) uses either primitive character vartheta: L -> mu_3 subset U(1).
      Its two choices differ by complex conjugation, hence by the sole
      inversion in Phi_vartheta.  After that specified character identifies
      mu_3 with an additive Z/3 coordinate, injectivity on H^3 follows from
      the long exact sequence of
      0 -> Z/3 -> Q/Z -3-> Q/Z -> 0 because H^2(C_3;Q/Z) ~= H^3(C_3;Z) = 0
      (computed below); concretely the U(1) class is computed integrally as
      the Bockstein beta: H^3(C_3;Z/3) -> H^4(C_3;Z) of
      0 -> Z -3-> Z -> Z/3 -> 0, using the canonical iso
      H^3(-;U(1)) ~= H^4(-;Z) (R coefficients are cohomologically trivial
      for a finite group).

RESULT: for either primitive character, Phi_vartheta is an isomorphism onto
H^3(BGal;U(1)) ~= Z/3 — the generator of the paper's H^3(C;St_Z) = Z/3
maps to a GENERATOR (verified: nonzero Bockstein image hitting the order-3
invariant factor of the H^4(C_3;Z) presentation).  Verified ambiguity
accounting:
  * arrows (1) and (2) are canonical.  In particular, the reduction is the
    quotient at the unique ramified prime p_3; choosing coordinates for its
    one-dimensional residue space does not alter the quotient map.
  * the only non-canonical ingredient is the primitive character
    vartheta: L -> mu_3 subset U(1).  Its two choices differ by complex
    conjugation and act by -1 on H^3, so Phi_vartheta is canonical up to
    exactly one inversion.
    Nontriviality (and the subgroup generated) is canonical outright.
  * transporting the target from B Gal to B mu_3 along the tautological
    character Gal -> mu_3(Z[zeta_3]), Frob |-> zeta_3 (vs the conjugate
    embedding Frob |-> zeta_3^2) changes the identification by the group
    automorphism g |-> g^{-1} of Z/3; pullback by inversion acts TRIVIALLY
    on H^3(BZ/3;U(1)) ~= H^4(BZ/3;Z) (u |-> -u so u^2 |-> u^2) — verified
    computationally below.  So the induced map into the mu_3 = Z(SU(3))
    anomaly group does not depend on which of the two canonical embeddings
    is used; the mu_3 reading has no ambiguity beyond the chosen vartheta.

RECORDED NEGATIVE (candidate (iii) of the registration): the restriction
H^4(BSU(3);Z) -> H^4(B mu_3;Z) along the central inclusion is the ZERO map:
the scalar embedding mu_3 c SU(3) is chi (+) chi (+) chi, so by Whitney
c_2 |-> C(3,2) u^2 = 3 u^2 = 0 in H^4(BZ/3;Z) ~= Z/3 (while c_1 |-> 3u = 0,
consistent, and c_3 |-> u^3 != 0).  So the c_2 route cannot detect the
class; the degree-3 route above is the one that works.  (Ring structure
H^*(BZ/3;Z) = Z[u]/(3u), |u| = 2: standard; the check here is the exact
binomial arithmetic.)

STATUS TARGET: COMPUTED (natural map constructed, commuting squares exact,
nonzero on the class; adversarial twin required for CONFIRMED).
"""
from __future__ import annotations

import itertools
import os
import sys

_PC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "spectral_core")
sys.path.insert(0, _PC)
sys.path.insert(0, os.path.join(_PC, "core"))

import sympy as sp  # noqa: E402
from sympy.matrices.normalforms import smith_normal_form  # noqa: E402

from category import build, d2_columns, d3_columns  # noqa: E402
from group import ID, matmul  # noqa: E402
from intlinalg import (saturated_kernel, snf_with_transforms,  # noqa: E402
                       solve_integer, to_int_rows, rank_mod)

SINGER = "C7 Singer"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cert_anomaly_localisation import chain_indices, dense_block  # noqa: E402


# ---------------------------------------------------------------------------
# bar complex of a finite group with integer coefficient matrices, in the
# EXACT summand conventions of core.category (verified against its blocks)
# ---------------------------------------------------------------------------

def bar_D(n, elems, table, rho, k):
    """Matrix of d^n : C^n -> C^{n+1} for the one-object bar complex,
    C^n = (+)_{(g_1..g_n)} Z^k, chains enumerated lexicographically
    (leftmost slot most significant), coefficient index fastest.
    (d w)(g_1..g_{n+1}) = rho(g_1) w(g_2..g_{n+1})
                          + sum_i (-1)^i w(.., g_{i+1} o g_i, ..)
                          + (-1)^{n+1} w(g_1..g_n)."""
    tup_n = list(itertools.product(elems, repeat=n))
    tup_n1 = list(itertools.product(elems, repeat=n + 1))
    idx_n = {t: i for i, t in enumerate(tup_n)}
    D = sp.zeros(len(tup_n1) * k, len(tup_n) * k)
    for t in tup_n1:
        r0 = tup_n1.index(t) * k
        F1 = rho[t[0]]
        c0 = idx_n[t[1:]] * k
        for i in range(k):
            for j in range(k):
                D[r0 + i, c0 + j] += F1[i, j]
        for pos in range(1, n + 1):
            merged = t[:pos - 1] + (table[(t[pos], t[pos - 1])],) + t[pos + 1:]
            c = idx_n[merged] * k
            sgn = (-1) ** pos
            for i in range(k):
                D[r0 + i, c + i] += sgn
        c = idx_n[t[:n]] * k
        sgn = (-1) ** (n + 1)
        for i in range(k):
            D[r0 + i, c + i] += sgn
    return D


def presentation(Dout, Din):
    """Presentation of ker(Dout)/im(Din): returns (K, Mpres, U, factors)."""
    K = saturated_kernel(Dout)
    cols = []
    for j in range(Din.cols):
        sol, params = K.gauss_jordan_solve(Din[:, j])
        if params.rows > 0:
            sol = sol.subs({p_: 0 for p_ in params})
        cols.append(sol)
    Mpres = sp.Matrix.hstack(*cols) if cols else sp.zeros(K.shape[1], 0)
    U, S, _V = snf_with_transforms(Mpres)
    dfac = [int(S[i, i]) for i in range(min(S.shape))]
    return K, Mpres, U, dfac


def class_coord(K, U, dfac, vec, factor=3):
    """Coordinate of the cocycle vec at the order-`factor` invariant slot of
    the presentation (K, U, dfac); None if vec is not in ker."""
    sol, params = K.gauss_jordan_solve(vec)
    if params.rows > 0:
        sol = sol.subs({p_: 0 for p_ in params})
    if not all(sp.Rational(x).q == 1 for x in sol):
        return None
    y = U * sol
    tor = next(i for i, f in enumerate(dfac) if f == factor)
    return int(y[tor]) % factor


def run():
    checks = {}
    data = build()
    dim, morph, sub = data["dim"], data["morph"], data["sub"]
    Sigma = sub[SINGER]
    endos = morph[(SINGER, SINGER)]

    def ckey(g):
        return frozenset(matmul(x, g) for x in Sigma)

    def comp(g2, g1):
        key = ckey(matmul(g2, g1))
        return next(g for g in endos if ckey(g) == key)

    table = {(g2, g1): comp(g2, g1) for g1 in endos for g2 in endos}
    idrep = next(g for g in endos if ckey(g) == ckey(ID))
    elems = [idrep] + [g for g in endos if g != idrep]
    rho = {g: data["Fmat"][(SINGER, SINGER, g)] for g in endos}
    F = rho[elems[1]]
    checks["F_primitive_cube_root"] = (F ** 2 + F + sp.eye(2)).is_zero_matrix

    # ---- source = Singer summand of the big complex (arrow (1)) ----
    d2cols, _n3, n2, _ = d2_columns()
    d3cols, _n4, _n3b, _ = d3_columns()
    sing2, sing3, sing4, _, _, _, _ = chain_indices(data)
    d2s = dense_block(d2cols, sing2, sing3)
    d3s = dense_block(d3cols, sing3, sing4)
    D2M = bar_D(2, elems, table, rho, 2)
    D3M = bar_D(3, elems, table, rho, 2)
    # NB: category enumerates chains in mor-list order = endos-list order;
    # elems reorders (identity first), so compare via the induced permutation
    def perm_matrix(nlev, k):
        src = list(itertools.product(elems, repeat=nlev))
        dst = list(itertools.product(endos, repeat=nlev))
        di = {t: i for i, t in enumerate(dst)}
        Q = sp.zeros(len(src) * k, len(src) * k)
        for i, t in enumerate(src):
            for c in range(k):
                Q[di[t] * k + c, i * k + c] = 1
        return Q

    Q2, Q3, Q4 = (perm_matrix(n, 2) for n in (2, 3, 4))
    checks["bar_matches_singer_block_d2"] = Q3 * D2M * Q2.T == d2s
    checks["bar_matches_singer_block_d3"] = Q4 * D3M * Q3.T == d3s

    # H^3(C_3; M) = Z/3 with explicit generator cocycle z
    K3M, _MpM, UM, dfacM = presentation(D3M, D2M)
    torsM = [f for f in dfacM if f > 1]
    checks["H3_M_is_Z3"] = (torsM == [3]
                            and K3M.shape[1] == len(dfacM))  # free rank 0
    tor = next(i for i, f in enumerate(dfacM) if f == 3)
    z = K3M * UM.inv()[:, tor]
    checks["z_integral_cocycle"] = (all(sp.Rational(x).q == 1 for x in z)
                                    and (D3M * z).is_zero_matrix)
    checks["z_order_3"] = (solve_integer(D2M, z) is None
                           and solve_integer(D2M, 3 * z) is not None)

    # ---- arrow (2): reduction mod p_3 = (1 - zeta_3) ----
    Uq, Sq, _Vq = snf_with_transforms(F - sp.eye(2))
    checks["SNF_F_minus_I_1_3"] = ([int(Sq[i, i]) for i in range(2)] == [1, 3])
    qvec = Uq[1, :]  # coordinates for the canonical quotient M -> M/p_3M
    checks["q_kills_image"] = all(
        int(x) % 3 == 0 for x in qvec * (F - sp.eye(2)))
    checks["q_equivariant_action_trivial_mod_p3"] = all(
        all(int(x) % 3 == 0 for x in (qvec * rho[g] - qvec)) for g in endos)

    triv = {g: sp.eye(1) for g in endos}
    D = {n: bar_D(n, elems, table, triv, 1) for n in (0, 1, 2, 3, 4)}

    def P(nlev):  # componentwise q : C^n(M) -> C^n(Z/3-line)
        return sp.Matrix(sp.BlockDiagMatrix(*([qvec] * 3 ** nlev)))

    ok = True
    for n in (0, 1, 2, 3):
        DM = bar_D(n, elems, table, rho, 2)
        lhs = D[n] * P(n)
        rhs = P(n + 1) * DM
        ok = ok and all(int(x) % 3 == 0 for x in (lhs - rhs))
    checks["commuting_square_reduction_all_degrees_0_3"] = ok

    zbar = sp.Matrix([[int(x) % 3] for x in P(3) * z])
    checks["zbar_cocycle_mod3"] = all(
        int(x) % 3 == 0 for x in D[3] * zbar)
    rows_D2 = to_int_rows(D[2])
    r_plain = rank_mod(rows_D2, 3)
    rows_aug = [row + [int(zbar[i, 0])] for i, row in enumerate(rows_D2)]
    checks["zbar_not_coboundary_mod3"] = rank_mod(rows_aug, 3) == r_plain + 1
    rows_D3 = to_int_rows(D[3])
    dimH3_F3 = 27 - rank_mod(rows_D3, 3) - r_plain
    checks["H3_C3_F3_dim_1"] = dimH3_F3 == 1
    checks["arrow2_iso_nonzero"] = (checks["zbar_not_coboundary_mod3"]
                                    and dimH3_F3 == 1)

    # ---- arrow (3): 3-torsion inclusion into U(1), via integral Bockstein --
    # H^3(C_3;Z) = 0 (LES input) and H^4(C_3;Z) = Z/3 (target), exact
    K3Z, _M3Z, _U3Z, dfac3Z = presentation(D[3], D[2])
    checks["H3_C3_Z_zero"] = (all(f == 1 for f in dfac3Z)
                              and K3Z.shape[1] == len(dfac3Z))
    K4Z, _M4Z, U4Z, dfac4Z = presentation(D[4], D[3])
    checks["H4_C3_Z_is_Z3"] = (sorted(f for f in dfac4Z if f > 1) == [3]
                               and K4Z.shape[1] == len(dfac4Z))

    w = sp.Matrix([[int(zbar[i, 0]) % 3] for i in range(27)])  # integer lift
    u = D[3] * w
    checks["bockstein_divisible_by_3"] = all(int(x) % 3 == 0 for x in u)
    b = u / 3
    checks["bockstein_is_integral_cocycle"] = (
        all(sp.Rational(x).q == 1 for x in b)
        and (D[4] * b).is_zero_matrix)
    c = class_coord(K4Z, U4Z, dfac4Z, b)
    checks["PHI_HITS_GENERATOR_of_H4_C3_Z"] = c is not None and c % 3 != 0

    # lift-independence of the Bockstein class
    w2 = w + 3 * sp.Matrix([[1]] * 27)
    b2 = (D[3] * w2) / 3
    c2 = class_coord(K4Z, U4Z, dfac4Z, b2)
    checks["bockstein_lift_independent"] = c2 == c

    # ---- inversion invariance of the target identification ----
    inv_map = {elems[0]: elems[0], elems[1]: elems[2], elems[2]: elems[1]}
    checks["inversion_is_automorphism"] = all(
        table[(inv_map[g2], inv_map[g1])] == inv_map[table[(g2, g1)]]
        for g1 in elems for g2 in elems)

    def pullback(nlev):
        src = list(itertools.product(elems, repeat=nlev))
        si = {t: i for i, t in enumerate(src)}
        Q = sp.zeros(len(src), len(src))
        for i, t in enumerate(src):
            Q[i, si[tuple(inv_map[g] for g in t)]] = 1
        return Q

    Q3a, Q4a = pullback(3), pullback(4)
    checks["pullback_chain_map_deg3"] = Q4a * D[3] == D[3] * Q3a
    # H^3(-;Z/3): alpha^* zbar ~ zbar (difference a coboundary mod 3)
    diff = Q3a * zbar - zbar
    rows_aug2 = [row + [int(diff[i, 0])] for i, row in enumerate(rows_D2)]
    checks["inversion_acts_trivially_H3_Z3"] = (
        rank_mod(rows_aug2, 3) == r_plain)
    # H^4(-;Z): alpha^* b has the same class coordinate
    cb = class_coord(K4Z, U4Z, dfac4Z, Q4a * b)
    checks["inversion_acts_trivially_H4_Z"] = cb == c

    # ---- recorded negative: c_2 restriction to the centre is ZERO ----
    # (1+u)^3 = 1 + 3u + 3u^2 + u^3 in Z[u]/(3u)
    binoms = [sp.binomial(3, k) for k in range(4)]
    checks["whitney_c1_3u_is_0_mod_3"] = int(binoms[1]) % 3 == 0
    checks["NEGATIVE_c2_restriction_zero_mod_3"] = int(binoms[2]) % 3 == 0
    checks["c3_restriction_nonzero_u_cubed"] = int(binoms[3]) % 3 != 0

    return checks


def main():
    checks = run()
    print("=== inv4 / H4.2: natural map to H^3(B Gal; U(1)) ~= H^4(B Gal; Z) ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
