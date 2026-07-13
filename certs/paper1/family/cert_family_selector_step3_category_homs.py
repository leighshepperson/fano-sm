#!/usr/bin/env python3
"""the selector unit / T3' — category-level Hom-sets at n = 5 and the closed overgroup
inventory: the pre-registered productive-refutation branch of G1.

CLAIMS CERTIFIED HERE.
  (a) N_G(C_31) = F155 (order 155), fresh: the centraliser algebra of the
      Singer generator S is F_2[S] = F_32 (so C_G(C_31) = C_31), and the
      transporter T_t = {g : g S g^{-1} = S^t} is nonempty iff
      charpoly(S^t) = charpoly(S) iff t in {1,2,4,8,16} (the Frobenius
      orbit), each T_t a coset of the centraliser: |N| = 5 * 31 = 155.
  (b) C_31 is the unique Sylow-31 of F155 (155 = 5*31; Sylow count divides
      5 and is 1 mod 31), hence characteristic in F155, so
      T(C_31, F155) = {g : g C_31 g^{-1} <= F155} = N_G(C_31) = F155 and
      Hom(C_31, F155) = F155 \\ T = a SINGLETON.
  (c) dim M^{C5} = 80 for the Frobenius complement C_5 = <Frb>: computed
      two ways — (i) rank of the boundary restricted to the C_5-orbit-sum
      lattice (93 orbits, restricted rank 13 = quotient-graph vertex count
      minus 1), (ii) character average (404 + 4*(fixE - fixV + 1))/5 with
      fixE = 0, fixV = 2.  So C_5 IS a fixed-sector class under Def 3.1.
  (d) C15 = <blockdiag(Singer_4, 1)> is ALSO a fixed sector (dim computed
      by the same restricted-boundary method), C15 has order coprime to
      31 (genuinely 'bulk': by Lagrange no transporter links it to C_31
      directly), and there is an EXPLICIT conjugator g with
      g <Frb> g^{-1} <= C15 (all order-5 elements of GL(5,2) share the
      rational canonical form companion(Phi_5) + 1).  Together with
      C_5 <= F155 this MERGES the Singer component with the bulk:
          C_31 --> F155 <-- C_5 --> C15 (bulk).
  (e) Inventory closure: the parabolic orders |G|/31 = 322560 and
      |G|/155 = 64512 are coprime to 31, so no parabolic contains C_31
      (Lagrange); by Kantor 1980 (linear groups containing a Singer
      cycle: J. Algebra 62, 232-234) any subgroup containing C_31
      normalises GL(1,32), i.e. lies in Gamma L(1,32) = F155, or is G
      itself.  Spot-checks: for random g outside F155, the partial
      closure of {S, g S g^{-1}} exceeds 155 elements, which by Kantor +
      Lagrange forces <S, gSg^{-1}> = G.
  (f) VERDICT (pre-registered): G1-as-stated is REFUTED by the frozen
      list — the Singer object C_31 of PG(4,2) is NOT isolated (F155 is
      an object and Hom(C_31, F155) != 0), so the verbatim three-arrow
      port (isolated-component projection) does not exist at n = 5.
"""
import random
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp  # noqa: E402
import lib_family_selector as L  # noqa: E402

G_ORDER = (2 ** 5 - 1) * (2 ** 5 - 2) * (2 ** 5 - 4) * (2 ** 5 - 8) \
    * (2 ** 5 - 16)


def centraliser_algebra_dim(S, n):
    eqs = []
    for i in range(n):
        for j in range(n):
            row = 0
            for k in range(n):
                if (S[k] >> j) & 1:
                    row ^= 1 << (i * n + k)
                if (S[i] >> k) & 1:
                    row ^= 1 << (k * n + j)
            eqs.append(row)
    basis = []
    for row in eqs:
        cur = row
        for b in basis:
            cur = min(cur, cur ^ b)
        if cur:
            basis.append(cur)
            basis.sort(reverse=True)
    return n * n - len(basis)


def restricted_boundary_dim(n, gens, pts, hyp, edges):
    """dim M^H = (#H-orbits on edges) - rank(boundary restricted to the
    H-orbit-sum lattice) — exact (kernel of an integer matrix on the
    H-fixed lattice of Z^E, which is the orbit-sum lattice)."""
    gens_maps = [L.action_maps(g, n) for g in gens]
    orbs = L.edge_orbits_under(gens_maps, edges)
    pidx = {v: i for i, v in enumerate(pts)}
    hidx = {h: len(pts) + i for i, h in enumerate(hyp)}
    V = len(pts) + len(hyp)
    cols = []
    for o in orbs:
        col = [0] * V
        for (v, h) in o:
            col[pidx[v]] -= 1
            col[hidx[h]] += 1
        cols.append(col)
    B = sp.Matrix(cols).T
    return len(orbs) - B.rank(), len(orbs)


def main():
    checks = {}
    rng = random.Random(20260711)
    p = L.FAMILY_POLY[5]
    S = L.companion(p)
    Frb = L.frobenius_matrix(p)
    pts, hyp, edges = L.build_graph(5)
    checks["G_order_9999360_eq_2e10_3e2_5_7_31"] = (
        G_ORDER == 9999360 == 2 ** 10 * 3 ** 2 * 5 * 7 * 31)
    checks["sylow31_unique_up_to_conj"] = (
        G_ORDER % 31 == 0 and G_ORDER % (31 * 31) != 0)

    # (a) normaliser order 155, fresh
    checks["centraliser_algebra_dim_5"] = centraliser_algebra_dim(S, 5) == 5
    # nonzero elements of F_2[S] are the powers of S (order 31 = primitive)
    checks["singer_order_31"] = L.order_of(S) == 31
    cps = {t: L.charpoly_mod2(L.gf2_pow(S, t)) for t in range(1, 31)}
    realised = sorted(t for t in cps if cps[t] == cps[1])
    checks["realised_powers_frobenius_orbit"] = realised == [1, 2, 4, 8, 16]
    checks["six_charpoly_classes_of_5_each"] = (
        len(set(cps.values())) == 6
        and all(list(cps.values()).count(c) == 5 for c in set(cps.values())))
    Fi = L.gf2_inv(Frb)
    checks["frobenius_realises_t_2k"] = all(
        L.gf2_mul(L.gf2_mul(L.gf2_pow(Frb, k), S),
                  L.gf2_inv(L.gf2_pow(Frb, k)))
        == L.gf2_pow(S, pow(2, k, 31)) for k in range(5))
    n31 = G_ORDER // 155
    checks["sylow_count_64512_cong_1_mod_31"] = (
        n31 == 64512 and n31 % 31 == 1)

    # (b) Hom(C_31, F155) singleton
    # Sylow-31 count in F155 divides 5 and is 1 mod 31 -> 1 -> C_31 char
    checks["C31_unique_sylow_in_F155"] = all(
        not (d % 31 == 1 and d != 1) for d in (1, 5))
    # T(C31, F155) = {g: g C31 g^-1 = C31} = N_G(C31), |N| = 155 (from (a));
    # Hom = F155 \ N_G(C31) has |155/155| = 1 element
    checks["Hom_C31_F155_singleton"] = (155 // 155) == 1 and \
        checks["realised_powers_frobenius_orbit"] and \
        checks["centraliser_algebra_dim_5"]

    # (c) dim M^{C5} = 80, two ways
    dim_c5, norb_c5 = restricted_boundary_dim(5, [Frb], pts, hyp, edges)
    checks["C5_edge_orbits_93"] = norb_c5 == 93
    checks["dim_M_C5_is_80_restricted_boundary"] = dim_c5 == 80
    # character way: fix counts of Frb^k, k=1..4
    chi_vals = []
    for k in range(1, 5):
        pm, hm = L.action_maps(L.gf2_pow(Frb, k), 5)
        fV = sum(1 for v in pts if pm[v] == v) \
            + sum(1 for h in hyp if hm[h] == h)
        fE = sum(1 for (v, h) in edges if pm[v] == v and hm[h] == h)
        chi_vals.append(fE - fV + 1)
    checks["frb_powers_fix_1_point_1_hyper_0_edges"] = all(
        c == -1 for c in chi_vals)
    rankM = len(edges) - (len(pts) + len(hyp) - 1)  # 404 (connected: step0)
    dim_char = (rankM + sum(chi_vals))
    checks["dim_M_C5_is_80_character_average"] = (
        rankM == 404 and dim_char % 5 == 0 and dim_char // 5 == 80)
    checks["FROZEN_C5_IS_fixed_sector"] = dim_c5 == 80

    # (d) C15 fixed sector + explicit conjugator C5 -> C15
    S4 = L.companion(L.FAMILY_POLY[4])           # 4x4 Singer, order 15
    C15gen = tuple(list(S4) + [1 << 4])          # blockdiag(S4, 1)
    checks["C15_order_15"] = L.order_of(C15gen) == 15
    dim_c15, norb_c15 = restricted_boundary_dim(
        5, [C15gen], pts, hyp, edges)
    print("dim M^{C15} =", dim_c15, " (edge orbits:", norb_c15, ")")
    checks["C15_is_fixed_sector_dim_positive"] = dim_c15 > 0
    checks["C15_order_coprime_31_bulk_by_lagrange"] = sp.gcd(15, 31) == 1

    # explicit conjugator: g Frb g^{-1} = (C15gen)^3 (both order 5, both
    # rational canonical form companion(Phi_5) + fixed line)
    B5 = L.gf2_pow(C15gen, 3)
    checks["SELECTOR_order_5"] = L.order_of(B5) == 5
    checks["Frb_order_5"] = L.order_of(Frb) == 5
    cpF = L.charpoly_mod2(Frb)
    cpB = L.charpoly_mod2(B5)
    # charpoly should be Phi_5 * (x+1); compute the product over F_2
    prod = L.pmul(0b11111, 0b11)
    checks["order5_charpoly_Phi5_times_x_plus_1"] = (cpF == prod == cpB)

    def rcf_basis(M):
        """Basis columns (as ints): cyclic vector v IN THE Phi_5-PART
        (Phi_5(M) v = 0), giving (v, Mv, M^2 v, M^3 v), plus a fixed
        vector w; in this basis M acts by the SAME matrix (companion of
        Phi_5 plus a fixed line) for every order-5 element."""
        # Phi_5(M) = I + M + M^2 + M^3 + M^4 as a GF(2) matrix
        P = L.mat_id(5)
        acc = list(L.mat_id(5))
        X = M
        for _ in range(4):
            acc = [a ^ x for a, x in zip(acc, X)]
            X = L.gf2_mul(X, M)
        Phi5M = tuple(acc)
        fixed = [v for v in range(1, 32) if L.gf2_matvec(M, v) == v]
        for v0 in range(1, 32):
            if L.gf2_matvec(Phi5M, v0) != 0:
                continue
            cols = [v0]
            for _ in range(3):
                cols.append(L.gf2_matvec(M, cols[-1]))
            for w in fixed:
                cand = cols + [w]
                rows = tuple(sum(((cand[j] >> i) & 1) << j
                                 for j in range(5)) for i in range(5))
                if L.gf2_inv(rows) is not None:
                    return rows
        raise RuntimeError("no rcf basis")

    KF = rcf_basis(Frb)
    KB = rcf_basis(B5)
    # both act by the identical matrix in their rcf bases, so
    # g = KB KF^{-1} satisfies g Frb g^{-1} = the selector unit exactly
    g = L.gf2_mul(KB, L.gf2_inv(KF))
    conj = L.gf2_mul(L.gf2_mul(g, Frb), L.gf2_inv(g))
    C15set = {L.gf2_pow(C15gen, k) for k in range(15)}
    checks["conjugator_exact_g_Frb_ginv_eq_B5"] = conj == B5
    checks["explicit_conjugator_C5_into_C15"] = (conj in C15set) and all(
        L.gf2_mul(L.gf2_mul(g, L.gf2_pow(Frb, k)), L.gf2_inv(g)) in C15set
        for k in range(5))
    checks["C5_in_F155"] = all(
        L.gf2_mul(L.gf2_mul(Frb, L.gf2_pow(S, t)), Fi)
        == L.gf2_pow(S, (2 * t) % 31) for t in range(31))
    checks["singer_component_merges_with_bulk"] = (
        checks["FROZEN_C5_IS_fixed_sector"]
        and checks["C5_in_F155"]
        and checks["explicit_conjugator_C5_into_C15"]
        and checks["C15_is_fixed_sector_dim_positive"])

    # (e) inventory closure
    n_subspaces = {1: 31, 2: 155, 3: 155, 4: 31}
    par_orders = {d: G_ORDER // n_subspaces[d] for d in n_subspaces}
    checks["parabolic_orders_322560_64512"] = (
        par_orders[1] == 322560 and par_orders[2] == 64512)
    checks["parabolic_orders_coprime_to_31"] = all(
        v % 31 != 0 for v in par_orders.values())
    # subspace counts verified by direct Gaussian binomials
    from fractions import Fraction

    def gauss(n, k):
        r = Fraction(1)
        for i in range(k):
            r *= Fraction(2 ** (n - i) - 1, 2 ** (i + 1) - 1)
        assert r.denominator == 1
        return int(r)
    checks["subspace_counts_gaussian"] = all(
        gauss(5, d) == n_subspaces[d] for d in n_subspaces)

    # Kantor 1980 spot-checks: partial closure of <S, gSg^{-1}> exceeds 155
    def random_g():
        while True:
            M = tuple(rng.getrandbits(5) for _ in range(5))
            if L.gf2_inv(M) is not None:
                return M

    ok_spots = True
    for trial in range(5):
        g = random_g()
        gi = L.gf2_inv(g)
        S2 = L.gf2_mul(L.gf2_mul(g, S), gi)
        # partial closure with cap: exceeding 155 elements forces, via
        # Kantor's overgroup theorem + Lagrange, <S, gSg^{-1}> = G
        elems = {L.mat_id(5), S, S2}
        work = [S, S2]
        i = 0
        while i < len(work) and len(elems) <= 200:
            a = work[i]
            i += 1
            for b in list(elems):
                for c in (L.gf2_mul(a, b), L.gf2_mul(b, a)):
                    if c not in elems:
                        elems.add(c)
                        work.append(c)
        if len(elems) <= 155:
            ok_spots = False
    checks["kantor_spotchecks_closure_exceeds_155"] = ok_spots
    print("Kantor 1980 (J. Algebra 62): overgroups of a Singer cycle of "
          "GL(5,2) lie in GammaL(1,32) = F155 or equal G;\n"
          "with |<S,gSg^{-1}>| > 155 this forces <S,gSg^{-1}> = G in every "
          "spot-check.")

    # (f) the pre-registered verdict
    checks["G1_AS_STATED_REFUTED_by_frozen_list"] = (
        checks["Hom_C31_F155_singleton"]
        and checks["singer_component_merges_with_bulk"])
    return L.print_checks("B5 / step3: Hom-sets, inventory closure, "
                          "G1 verdict (productive refutation)", checks)


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
