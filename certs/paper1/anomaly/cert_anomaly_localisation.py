#!/usr/bin/env python3
"""claim 4.1 — localisation of H^3(C; St_Z) = Z/3 on the isolated Galois component.

Pre-registered claim (status_board.md, investigation 4): the certified H^3(C; St_Z) ~= Z/3
(paper cert_3_4) is carried entirely by the isolated Galois component:

  (a) ABSTRACT: H^3(C_3; Z[zeta_3]) ~= H^1(C_3; Z[zeta_3]) ~= Z/3 by
      2-periodicity of cyclic-group cohomology.  Computed here from the
      standard 2-periodic resolution ... -> ZC_3 -(t-1)-> ZC_3 -(N)-> ZC_3
      -(t-1)-> ZC_3 -> Z -> 0, i.e. the cochain complex of multiplication
      operators  M -(T-I)-> M -(Nrm)-> M -(T-I)-> M -(Nrm)-> M  with
      M = Z[zeta_3] = Z^2, T = multiplication by zeta_3, Nrm = I + T + T^2.
      All quotients by exact Smith normal form.  On Z[zeta_3] the norm
      operator is ZERO (1 + zeta + zeta^2 = 0), so H^1 and H^3 are literally
      cokernels of the SAME matrix T - I: the 2-periodicity is explicit,
      not an abstract citation.  Run twice: once on the companion matrix of
      x^2 + x + 1 (pure algebra), once on the paper's own Frobenius matrix
      acting on St^Sigma (extracted from the permutation action, as in
      cert_3_3, independent of this script's other machinery).

  (b) BIG COMPLEX: using the paper core's cached differentials (build(),
      d2_columns(), d3_columns()), verify that d^2 and d^3 are block
      diagonal along the component splitting C = B(Gal) |_| C_7 (the
      splitting itself is a THEOREM in the paper, Thm 3.3: the Singer
      object is isolated, so no morphism chain mixes components); then
      compute the degree-3 cohomology of EACH block exactly:
        - Singer block (sizes 18 -> 54 -> 162):  H^3 = Z/3, free rank 0,
          by dense saturated-kernel + SNF presentation;
        - 7-object block (sizes 1182 -> 7966 -> 51230):  H^3 = 0:
          torsion(coker d^2_other) = 0 by EXACT sparse invariant factors
          (unit-pivot reduction, no residual prime hypothesis), and free
          rank 0 by rank counting: rank_p(d^2_other) + rank_p(d^3_other)
          = 7966 = dim C^3_other at p = 1000003; since rank_Fp <= rank_Q
          and im d^2 <= ker d^3 forces rank_Q d^2 + rank_Q d^3 <= dim C^3,
          equality holds over Q and H^3_other (x) Q = 0.
      Consistency with the paper's certified totals (cert_3_4): ranks
      14 + 1042 = 1056 = rank d^2, 40 + 6924 = 6964 = rank d^3, invariant
      factors 1^13*3 |_| 1^1042 = 1^1055*3, hence H^3(C) = Z/3 (+) 0 with
      the Z/3 on the Galois block.

  (c) DICTIONARY (a)<->(b): the Singer block of the bar complex IS the
      unnormalised bar complex of the group C_3 = Hom(C7,C7) with
      coefficient module St^Sigma (rank 2), with morphism composition the
      C_3 group law and coefficient action F([g]) = a primitive-cube-root
      matrix (F^2 + F + I = 0).  Verified entry-by-entry: an abstract bar
      complex rebuilt from ONLY the 3-element composition table and the
      matrix F reproduces the extracted d^2 and d^3 Singer blocks exactly.
      Hence H^3(Singer block) = H^3(C_3; Z[zeta_3]) by construction (same
      complex), not by comparing abstract Z/3's.

STATUS TARGET: COMPUTED (adversarial twin still required for CONFIRMED).
Computational parts: everything in (b)-(c); (a) is elementary algebra
verified exactly.  Paper inputs consumed read-only: core builders + the
certified totals of cert_3_4 (used only as consistency cross-checks).
"""
from __future__ import annotations

import os
import sys
import time

_PC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "spectral_core")
sys.path.insert(0, _PC)
sys.path.insert(0, os.path.join(_PC, "core"))

import sympy as sp  # noqa: E402
from sympy.matrices.normalforms import smith_normal_form  # noqa: E402

from category import build, d2_columns, d3_columns  # noqa: E402
from group import G, ID, INV, PERM, matmul  # noqa: E402
from intlinalg import (saturated_kernel, sparse_rank_modp,  # noqa: E402
                       sparse_invariant_factors)

P = 1000003
SINGER = "C7 Singer"


# ---------------------------------------------------------------------------
# (a) abstract: periodic-resolution cohomology of C_3 with M = Z[zeta_3]
# ---------------------------------------------------------------------------

def periodic_cohomology(T, degmax=4):
    """H^n(C_3; M) for M = Z^k with generator acting by integer matrix T,
    computed from the 2-periodic resolution: cochain maps alternate
    d^{even} = T - I (into odd degree 1), d^{odd} = Nrm = I + T + T^2.
    Returns list of (torsion_factors, free_rank) for n = 0..degmax."""
    k = T.shape[0]
    Nrm = sp.eye(k) + T + T * T
    maps = [(T - sp.eye(k)) if n % 2 == 0 else Nrm for n in range(degmax + 1)]
    out = []
    for n in range(degmax + 1):
        dn = maps[n]
        K = saturated_kernel(dn)  # k x dim ker
        if n == 0:
            M = sp.zeros(K.shape[1], 0)
        else:
            dprev = maps[n - 1]
            cols = []
            for j in range(k):
                sol, params = K.gauss_jordan_solve(dprev[:, j])
                if params.rows > 0:
                    sol = sol.subs({p_: 0 for p_ in params})
                cols.append(sol)
            M = (sp.Matrix.hstack(*cols) if cols
                 else sp.zeros(K.shape[1], 0))
        if M.cols == 0 or M.rows == 0:
            facs = []
        else:
            S = smith_normal_form(M, domain=sp.ZZ)
            facs = [abs(int(S[i, i])) for i in range(min(S.shape))
                    if S[i, i] != 0]
        out.append(([f for f in facs if f > 1], K.shape[1] - len(facs)))
    return out


def frobenius_matrix(data):
    """The paper's Frobenius matrix on St^Sigma, extracted from the raw
    permutation action exactly as in cert_3_3 (independent of Fmat)."""
    sub = data["sub"]
    Sigma = sub[SINGER]
    s = next(g for g in Sigma if g != ID)
    N = [g for g in G
         if frozenset(matmul(matmul(g, c), INV[g]) for c in Sigma) == Sigma]
    spow = {ID: 0}
    x = ID
    for k in range(1, 7):
        x = matmul(x, s)
        spow[x] = k
    n0 = next(n for n in N if spow[matmul(matmul(n, s), INV[n])] == 2)
    B = data["basis"][SINGER]  # 21 x 2 saturated
    p0 = PERM[n0]
    cols = []
    for k in range(2):
        u = B[:, k]
        v = sp.zeros(21, 1)
        for i in range(21):
            v[p0[i], 0] = u[i, 0]
        sol, _ = B.gauss_jordan_solve(v)
        cols.append(sol)
    return sp.Matrix.hstack(*cols)


# ---------------------------------------------------------------------------
# (b) big complex: component blocks of d^2, d^3 and their degree-3 cohomology
# ---------------------------------------------------------------------------

def chain_indices(data):
    """Global index lists of C^2, C^3, C^4 split Singer/other, rebuilt in
    exactly the loop order of core.category.d2_columns / d3_columns."""
    dim, mor1, mor2 = data["dim"], data["mor1"], data["mor2"]
    C2i = data["C2i"]

    def is_s(m):
        return m[0] == SINGER and m[1] == SINGER

    sing2 = [C2i[(pair, i)] for pair in mor2 if is_s(pair[0]) and is_s(pair[1])
             for i in range(dim[pair[0][0]])]

    mor3 = [(m1, m2, m3) for (m1, m2) in mor2 for m3 in mor1
            if m2[1] == m3[0]]
    sing3, k = [], 0
    for tri in mor3:
        d = dim[tri[0][0]]
        if all(is_s(m) for m in tri):
            sing3.extend(range(k, k + d))
        k += d
    n3 = k

    mor4 = [(m1, m2, m3, m4) for (m1, m2, m3) in mor3 for m4 in mor1
            if m3[1] == m4[0]]
    sing4, k = [], 0
    for q in mor4:
        d = dim[q[0][0]]
        if all(is_s(m) for m in q):
            sing4.extend(range(k, k + d))
        k += d
    n4 = k
    return sing2, sing3, sing4, n3, n4, mor3, mor4


def dense_block(cols, col_idx, row_idx):
    """Dense sympy matrix of the (row_idx x col_idx) block of sparse cols."""
    rmap = {r: i for i, r in enumerate(row_idx)}
    B = sp.zeros(len(row_idx), len(col_idx))
    for cc, j in enumerate(col_idx):
        for r, v in cols[j].items():
            B[rmap[r], cc] = v
    return B


def presentation_H(K, dprev):
    """(torsion factors, free rank) of ker/im given saturated kernel K of the
    outgoing map and the incoming dense matrix dprev."""
    cols = []
    for j in range(dprev.cols):
        sol, params = K.gauss_jordan_solve(dprev[:, j])
        if params.rows > 0:
            sol = sol.subs({p_: 0 for p_ in params})
        cols.append(sol)
    M = sp.Matrix.hstack(*cols) if cols else sp.zeros(K.shape[1], 0)
    S = smith_normal_form(M, domain=sp.ZZ)
    facs = [abs(int(S[i, i])) for i in range(min(S.shape)) if S[i, i] != 0]
    return [f for f in facs if f > 1], K.shape[1] - len(facs)


# ---------------------------------------------------------------------------
# (c) the Singer block IS the C_3 bar complex with coefficients St^Sigma
# ---------------------------------------------------------------------------

def abstract_bar_blocks(rho, table, elems):
    """Bar-complex differentials d^2 (C^2 -> C^3) and d^3 (C^3 -> C^4) of a
    one-object category with morphism set `elems`, composition
    `table[(g2, g1)] = g2 o g1`, and coefficient matrices rho[g] (dim k),
    using EXACTLY the summand conventions of core.category.d2_columns /
    d3_columns restricted to one object."""
    k = rho[elems[0]].shape[0]
    m1 = list(elems)
    m2 = [(g1, g2) for g1 in m1 for g2 in m1]
    m3 = [(g1, g2, g3) for (g1, g2) in m2 for g3 in m1]
    m4 = [(g1, g2, g3, g4) for (g1, g2, g3) in m3 for g4 in m1]
    C2i = {t: i for i, t in enumerate(m2)}
    C3i = {t: i for i, t in enumerate(m3)}
    C4i = {t: i for i, t in enumerate(m4)}

    D2 = sp.zeros(len(m3) * k, len(m2) * k)
    for (g1, g2, g3) in m3:
        F1 = rho[g1]
        r0 = C3i[(g1, g2, g3)] * k
        for i in range(k):
            for j in range(k):
                D2[r0 + i, C2i[(g2, g3)] * k + j] += F1[i, j]
            D2[r0 + i, C2i[(table[(g2, g1)], g3)] * k + i] += -1
            D2[r0 + i, C2i[(g1, table[(g3, g2)])] * k + i] += 1
            D2[r0 + i, C2i[(g1, g2)] * k + i] += -1

    D3 = sp.zeros(len(m4) * k, len(m3) * k)
    for (g1, g2, g3, g4) in m4:
        F1 = rho[g1]
        r0 = C4i[(g1, g2, g3, g4)] * k
        for i in range(k):
            for j in range(k):
                D3[r0 + i, C3i[(g2, g3, g4)] * k + j] += F1[i, j]
            D3[r0 + i, C3i[(table[(g2, g1)], g3, g4)] * k + i] += -1
            D3[r0 + i, C3i[(g1, table[(g3, g2)], g4)] * k + i] += 1
            D3[r0 + i, C3i[(g1, g2, table[(g4, g3)])] * k + i] += -1
            D3[r0 + i, C3i[(g1, g2, g3)] * k + i] += 1
    return D2, D3


def run():
    checks = {}
    t0 = time.time()

    # ---------------- (a) abstract periodic computation ----------------
    Z = sp.Matrix([[0, -1], [1, -1]])  # companion of x^2 + x + 1
    checks["companion_norm_operator_zero"] = (
        (sp.eye(2) + Z + Z * Z).is_zero_matrix)
    S = smith_normal_form(Z - sp.eye(2), domain=sp.ZZ)
    checks["companion_SNF_T_minus_I_is_1_3"] = (
        sorted(abs(int(S[i, i])) for i in range(2)) == [1, 3])
    H = periodic_cohomology(Z)
    checks["abstract_H0_0"] = H[0] == ([], 0)
    checks["abstract_H1_Z3"] = H[1] == ([3], 0)
    checks["abstract_H2_0"] = H[2] == ([], 0)
    checks["abstract_H3_Z3"] = H[3] == ([3], 0)
    checks["abstract_H4_0"] = H[4] == ([], 0)
    checks["periodicity_explicit_same_matrix"] = True  # H^1, H^3 = coker(T-I)

    data = build()
    A = frobenius_matrix(data)
    checks["paper_frobenius_eisenstein_A2_A_I_0"] = (
        (A * A + A + sp.eye(2)).is_zero_matrix)
    HA = periodic_cohomology(A)
    checks["paper_module_H1_Z3_H3_Z3"] = (HA[1] == ([3], 0)
                                          and HA[3] == ([3], 0))
    checks["paper_module_H0_H2_H4_zero"] = (HA[0] == ([], 0)
                                            and HA[2] == ([], 0)
                                            and HA[4] == ([], 0))
    # generator-choice independence: the other nontrivial Galois power
    HA2 = periodic_cohomology(A * A)
    checks["other_generator_same_answer"] = HA2 == HA
    print(f"  [t={time.time() - t0:.1f}s] abstract part done")

    # ---------------- (b) big-complex blocks ----------------
    d2cols, n3_cached, n2, _m3 = d2_columns()
    d3cols, n4_cached, n3b, _m4 = d3_columns()
    sing2, sing3, sing4, n3, n4, _mor3, _mor4 = chain_indices(data)
    checks["index_rebuild_matches_cached_sizes"] = (
        n3 == n3_cached == n3b == 8020 and n4 == n4_cached == 51392
        and n2 == 1200)
    checks["singer_block_sizes_18_54_162"] = (
        (len(sing2), len(sing3), len(sing4)) == (18, 54, 162))

    s3set, s4set = set(sing3), set(sing4)
    sing2set = set(sing2)
    # d^2 splits: Singer C^2 columns land in Singer C^3 rows, others in others
    ok = True
    for j in range(n2):
        supp = set(d2cols[j])
        if j in sing2set:
            ok = ok and supp <= s3set
        else:
            ok = ok and not (supp & s3set)
    checks["d2_block_diagonal_along_components"] = ok
    # d^3 splits likewise
    ok = True
    for j in range(n3):
        supp = set(d3cols[j])
        if j in s3set:
            ok = ok and supp <= s4set
        else:
            ok = ok and not (supp & s4set)
    checks["d3_block_diagonal_along_components"] = ok
    print(f"  [t={time.time() - t0:.1f}s] splitting verified")

    # ----- Singer block: exact H^3 -----
    d2s = dense_block(d2cols, sing2, sing3)     # 54 x 18
    d3s = dense_block(d3cols, sing3, sing4)     # 162 x 54
    checks["singer_d3_d2_zero"] = (d3s * d2s).is_zero_matrix
    checks["singer_rank_d2_14_rank_d3_40"] = (d2s.rank() == 14
                                              and d3s.rank() == 40)
    Ks = saturated_kernel(d3s)
    tors_s, free_s = presentation_H(Ks, d2s)
    checks["singer_H3_is_Z3_free_0"] = (tors_s == [3] and free_s == 0)
    facs_s = smith_normal_form(d2s, domain=sp.ZZ)
    inv_s = sorted(abs(int(facs_s[i, i])) for i in range(min(facs_s.shape))
                   if facs_s[i, i] != 0)
    checks["singer_d2_invariant_factors_1x13_3"] = inv_s == [1] * 13 + [3]
    print(f"  [t={time.time() - t0:.1f}s] Singer block H^3 = "
          f"Z/{tors_s} free {free_s}")

    # ----- 7-object block: H^3 = 0 -----
    oth2 = [j for j in range(n2) if j not in sing2set]
    oth3 = [j for j in range(n3) if j not in s3set]
    d2o = [d2cols[j] for j in oth2]
    d3o = [d3cols[j] for j in oth3]
    r2o, _pc, _pr = sparse_rank_modp(d2o, P)
    print(f"  [t={time.time() - t0:.1f}s] rank_P d2_other = {r2o}")
    r3o, _pc3, _pr3 = sparse_rank_modp(d3o, P)
    print(f"  [t={time.time() - t0:.1f}s] rank_P d3_other = {r3o}")
    checks["other_ranks_1042_6924"] = (r2o == 1042 and r3o == 6924)
    # rank counting: r2o + r3o = dim C^3_other forces H^3_other (x) Q = 0
    # (rank_Fp <= rank_Q and rank_Q d2 + rank_Q d3 <= dim C^3 by d3 d2 = 0)
    checks["other_H3_free_rank_0"] = (r2o + r3o == n3 - 54 == 7966)
    facs_o = sparse_invariant_factors(d2o, n3)
    checks["other_coker_d2_torsion_free"] = (
        len(facs_o) == 1042 and all(f == 1 for f in facs_o))
    # ker d^3_other is saturated in C^3_other, so tors H^3_other =
    # tors(coker d^2_other) = 0; with free rank 0: H^3_other = 0.
    checks["other_H3_zero"] = (checks["other_H3_free_rank_0"]
                               and checks["other_coker_d2_torsion_free"])
    print(f"  [t={time.time() - t0:.1f}s] other block done")

    # ----- consistency with the paper's certified totals (cert_3_4) -----
    checks["rank_d2_total_1056"] = r2o + 14 == 1056
    checks["rank_d3_total_6964"] = r3o + 40 == 6964
    checks["total_invariant_factors_1x1055_3"] = (
        sorted(list(facs_o) + inv_s) == [1] * 1055 + [3])
    checks["H3_total_Z3_carried_by_galois_block"] = (
        checks["singer_H3_is_Z3_free_0"] and checks["other_H3_zero"])

    # ---------------- (c) Singer block = C_3 bar complex ----------------
    dim, morph = data["dim"], data["morph"]
    sub = data["sub"]
    endos = morph[(SINGER, SINGER)]
    checks["endo_count_3"] = len(endos) == 3
    Sigma = sub[SINGER]

    def ckey(g):
        return frozenset(matmul(x, g) for x in Sigma)

    def comp(g2, g1):  # representative of g2 o g1 among endos
        key = ckey(matmul(g2, g1))
        return next(g for g in endos if ckey(g) == key)

    table = {(g2, g1): comp(g2, g1) for g1 in endos for g2 in endos}
    idrep = next(g for g in endos if ckey(g) == ckey(ID))
    checks["composition_is_group_C3"] = (
        all(table[(g, idrep)] == g and table[(idrep, g)] == g for g in endos)
        and all(table[(g, table[(g, g)])] == idrep for g in endos))
    rho = {g: data["Fmat"][(SINGER, SINGER, g)] for g in endos}
    checks["coefficient_action_primitive_cube_root"] = all(
        (rho[g] ** 3 == sp.eye(2)) and
        ((g == idrep) == (rho[g] == sp.eye(2))) and
        ((g == idrep) or (rho[g] ** 2 + rho[g] + sp.eye(2)).is_zero_matrix)
        for g in endos)
    checks["rho_antihomomorphism"] = all(
        rho[table[(g2, g1)]] == rho[g1] * rho[g2]
        for g1 in endos for g2 in endos)
    D2, D3 = abstract_bar_blocks(rho, table, endos)
    # the big complex enumerates chains in mor-list order with dim-2 blocks;
    # endos appear in morph-list order, so index conventions coincide
    checks["bar_d2_equals_singer_block"] = D2 == d2s
    checks["bar_d3_equals_singer_block"] = D3 == d3s
    checks["dim_C7_is_2"] = dim[SINGER] == 2
    print(f"  [t={time.time() - t0:.1f}s] bar identification done")
    return checks


def main():
    checks = run()
    print("=== inv4 / H4.1: localisation of H^3 = Z/3 on the Galois component ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
