#!/usr/bin/env python3
"""the PG(6,2) suite / step 2 — prediction (ii): rank M^{N(Sigma)} at PG(6,2), the
the selector unit-lemma value, computed independently both ways, and NONZERO.

REGISTERED TEXT (certs/lib/data/status_board.md, the PG(6,2) suite(ii), BINDING):
  "rank M^{N(Sigma)} equals the selector unit-lemma value (#Frobenius orbits on
   nontrivial classes - norm correction), computed independently both
   ways, and is NONZERO (the Singer normaliser IS a fixed sector:
   2^6 - 1 = 63 > 7, so the anomaly-carrier isolation FAILS — Fano
   stays unique)"
REFUTE: any prediction fails -> program-level alarm.

THE the selector unit LEMMA (PROVEN, recomputed here, not trusted):
  M^{N(Sigma)} = ker(boundary restricted to the N-orbit-sum lattice Z^k),
  k = #Frobenius(Gal) orbits on the 2^{n-1}-1 Singer edge-orbits; every
  N-orbit-sum has boundary m_i (H - P) with m_i >= 1, so the restricted
  boundary has rank exactly 1 (the "norm correction" = 1), giving
      rank M^{N(Sigma)} = k - 1 .
  N(Sigma) fails to be a fixed sector iff Gal = C_n is TRANSITIVE on the
  edge-orbits, which requires 2^{n-1}-1 <= n, i.e. n = 3 only.

AT n = 7: 63 Singer edge-orbits, Frobenius C_7 orbits k = 9 (step 1's
cycle type [7]*9), so the predicted value is 9 - 1 = 8 != 0.

THE TWO INDEPENDENT WAYS (as registered):
  (way 1) the lemma value: k - (rank of the restricted boundary), with
          the restricted boundary rank COMPUTED LITERALLY (not assumed)
          from the 9 N-orbit-sum boundary vectors in Z^254;
  (way 2) the saturated Frobenius-fixed rank on M^Sigma: the rank of
          ker(A - 1) on the rank-62 lattice via SNF with transforms
          (cross-checked against sympy's rank of A - 1 over Q).

ALSO CERTIFIED FRESH:
  * |N(Sigma)| = 7 * 127 = 889: the centraliser algebra of S is
    F_2[S] ~= F_128 (dim 7; all 127 nonzero elements invertible and
    equal to the powers of S), so C(Singer) = the Singer itself; and
    charpoly(S^t) = charpoly(S) exactly for t in {1,2,4,8,16,32,64}
    (the realised powers = the Frobenius orbit of 1), so
    N/C ~= C_7 realised by Frobenius;
  * the family control row: the same fresh pipeline reproduces the
    PROVEN values rank M^{N(Sigma)} = 0, 2, 2, 6 at n = 3, 4, 5, 6
    (any mismatch = program-level alarm), then appends n = 7;
  * the uniqueness-selector clauses: 2^{n-1}-1 <= n iff n = 3 for
    n = 3..12; at n = 7, 63 > 7 and all C_7-orbit sizes are <= 7 < 63,
    so transitivity is impossible and the isolation FAILS — the Fano
    plane stays the unique family member whose Singer normaliser is
    NOT a fixed sector.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sympy as sp                                      # noqa: E402
import lib_family_pg62 as L                                      # noqa: E402

# frozen family polynomials (each verified primitive by companion order)
POLY = {3: 0b1011,       # x^3 + x + 1
        4: 0b10011,      # x^4 + x + 1
        5: 0b100101,     # x^5 + x^2 + 1
        6: 0b1000011,    # x^6 + x + 1
        7: None}         # smallest irreducible, found below
PROVEN_ROW = {3: 0, 4: 2, 5: 2, 6: 6}   # the selector unit/the colour unit, PROVEN — must reproduce


def family_row(n, poly, checks):
    """Fresh rank M^{N(Sigma)} at PG(n-1,2), both ways; returns the rank."""
    q = 2 ** n - 1
    deg = 2 ** (n - 1) - 1
    pts, hyp, edges, S, Frb, orbits, perm, A = L.singer_package(n, poly)
    checks["n%d_singer_primitive_order_%d" % (n, q)] = L.order_of(S) == q
    checks["n%d_frobenius_order_%d" % (n, n)] = L.order_of(Frb) == n
    checks["n%d_orbit_count_%d" % (n, deg)] = (
        len(orbits) == deg and all(len(o) == q for o in orbits))
    ct = L.perm_cycle_type(perm)
    k = len(ct)
    print("n=%d: Frobenius cycle type on the %d Singer edge-orbits: %s "
          "(k = %d Frobenius orbits)" % (n, deg, ct, k))

    # ---- way 1: lemma value with the restricted boundary rank computed --
    pidx = {v: i for i, v in enumerate(pts)}
    hidx = {h: q + i for i, h in enumerate(hyp)}
    HP = [0] * (2 * q)
    for v in pts:
        HP[pidx[v]] -= 1
    for h in hyp:
        HP[hidx[h]] += 1
    gens_maps = [L.action_maps(S, n), L.action_maps(Frb, n)]
    Norbits = L.edge_orbits_under(gens_maps, edges)
    checks["n%d_N_orbit_count_matches_k" % n] = len(Norbits) == k
    checks["n%d_N_orbit_sizes_are_multiples_of_%d" % (n, q)] = all(
        len(o) % q == 0 for o in Norbits)
    bcols = []
    mults = []
    ok_mult = True
    for o in Norbits:
        col = [0] * (2 * q)
        for (v, h) in o:
            col[pidx[v]] -= 1
            col[hidx[h]] += 1
        m_i = len(o) // q
        mults.append(m_i)
        ok_mult = ok_mult and col == [m_i * x for x in HP] and m_i >= 1
        bcols.append(col)
    checks["n%d_every_N_orbit_sum_boundary_mi_H_minus_P" % n] = ok_mult
    rres = sp.Matrix(bcols).T.rank()
    checks["n%d_restricted_boundary_rank_1" % n] = rres == 1
    dim_way1 = k - rres

    # ---- way 2: saturated Frobenius-fixed rank on M^Sigma via SNF ------
    AmI = L.int_sub(A, L.int_id(deg - 1))
    fixed_basis = L.saturated_kernel_cols(AmI)
    dim_way2 = len(fixed_basis)
    checks["n%d_sympy_rank_AmI_crosscheck" % n] = (
        sp.Matrix(AmI).rank() == (deg - 1) - dim_way2)

    checks["n%d_both_ways_agree" % n] = dim_way1 == dim_way2
    print("n=%d: rank M^{N(Sigma)} = %d (lemma: k - 1 = %d - %d) = %d "
          "(saturated fixed rank)" % (n, dim_way1, k, rres, dim_way2))
    return dim_way1, ct, mults


def main():
    checks = {}
    checks["snf_selftest_vs_sympy"] = L.snf_selftest()

    POLY[7] = L.smallest_irreducibles(7, 1)[0]

    # ---- family control rows n = 3..6 must reproduce the PROVEN values --
    row = {}
    for n in (3, 4, 5, 6):
        row[n], _, _ = family_row(n, POLY[n], checks)
        checks["n%d_reproduces_PROVEN_value_%d" % (n, PROVEN_ROW[n])] = (
            row[n] == PROVEN_ROW[n])

    # ---- the registered n = 7 prediction --------------------------------
    dim7, ct7, mults7 = family_row(7, POLY[7], checks)
    checks["n7_cycle_type_7x9"] = ct7 == [7] * 9
    checks["n7_lemma_value_is_9_minus_1"] = dim7 == 9 - 1
    checks["n7_rank_MN_is_8"] = dim7 == 8
    checks["n7_rank_MN_NONZERO_normaliser_IS_fixed_sector"] = dim7 != 0

    # ---- |N(Sigma)| = 889 fresh (centraliser algebra + charpoly cosets) -
    n, q = 7, 127
    S = L.companion(POLY[7])
    eqs = []
    for i in range(n):
        for j in range(n):
            rowmask = 0
            for k_ in range(n):
                if (S[k_] >> j) & 1:
                    rowmask ^= 1 << (i * n + k_)
                if (S[i] >> k_) & 1:
                    rowmask ^= 1 << (k_ * n + j)
            eqs.append(rowmask)
    rank = L.gf2_rank(eqs)
    cent_dim = n * n - rank
    checks["n7_centraliser_algebra_dim_7"] = cent_dim == 7
    # centraliser algebra basis = powers of S (F_2[S] ~= F_128): check that
    # I, S, ..., S^6 are independent solutions, hence a basis; and that all
    # 127 nonzero combinations are invertible and are exactly the S^k
    pows = [L.gf2_pow(S, t) for t in range(q)]
    basis7 = [L.gf2_pow(S, t) for t in range(7)]
    flat = [sum(((B[i] >> j) & 1) << (i * n + j) for i in range(n)
                for j in range(n)) for B in basis7]
    checks["n7_powers_of_S_independent"] = L.gf2_rank(flat) == 7
    powset = set(pows)
    ok = True
    for mask in range(1, 1 << 7):
        comb = tuple(0 for _ in range(n))
        acc = [0] * n
        for b in range(7):
            if (mask >> b) & 1:
                acc = [acc[i] ^ basis7[b][i] for i in range(n)]
        comb = tuple(acc)
        ok = ok and (L.gf2_inv(comb) is not None) and comb in powset
    checks["n7_nonzero_centraliser_elements_are_the_127_powers"] = ok
    # realised powers: charpoly(S^t) = charpoly(S) iff t in <2> mod 127
    cp1 = L.charpoly_mod2(S)
    realised = sorted(t for t in range(1, q)
                      if L.charpoly_mod2(pows[t]) == cp1)
    checks["n7_realised_powers_frobenius_orbit"] = (
        realised == sorted(pow(2, k_, q) for k_ in range(7)))
    Nord = 7 * 127
    checks["n7_normaliser_order_889"] = Nord == 889
    print("n=7: |N(Sigma)| = %d = 7*127; realised powers %s"
          % (Nord, realised))

    # ---- uniqueness-selector clauses ------------------------------------
    checks["lemma_2pow_le_n_iff_n3_range_3_12"] = all(
        ((2 ** (m - 1) - 1) <= m) == (m == 3) for m in range(3, 13))
    checks["n7_63_gt_7_transitivity_impossible"] = (
        2 ** 6 - 1 == 63 and 63 > 7 and max(ct7) <= 7)
    checks["fano_isolation_stands_row_0_2_2_6_8"] = (
        row[3] == 0 and row[4] == 2 and row[5] == 2 and row[6] == 6
        and dim7 == 8)

    print()
    print("family row rank M^{N(Sigma)}: n=3..7 -> %s, %s, %s, %s, %s"
          % (row[3], row[4], row[5], row[6], dim7))
    print("=> the Singer normaliser of PG(6,2) IS a fixed sector; the")
    print("   anomaly-carrier isolation FAILS at n = 7; Fano stays unique.")

    return L.print_checks(
        "P5 / step2: rank M^{N(Sigma)} = 8 != 0 at PG(6,2), both ways",
        checks)


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
