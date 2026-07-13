#!/usr/bin/env python3
"""the selector unit / T0 — freeze the PG(n-1,2) object lists per Def 3.1 (n = 3, 4, 5),
compute dim M^{N(Singer)} three independent ways, and certify the
replacement uniqueness selector.

Def 3.1 rule (paper, sec3): a nontrivial subgroup A <= G is a FIXED SECTOR
iff V^A != 0, where V = M (x) Q and M = ker(boundary) of the point-hyperplane
incidence graph of PG(n-1,2) (for n = 3 this is the Heawood Steinberg lattice
St, rank 8).  Objects: one subgroup per conjugacy type with V^A != 0.

WHAT IS FROZEN HERE (no list surgery afterward):
  n = 3 : the full object list, recomputed by exhaustive subgroup enumeration
          of GL(3,2) — exactly the paper's eight types; F21 = N(Singer) has
          dim V^{F21} = 0 and is NOT an object (Singer isolation stands).
  n = 4 : N(Singer) = C15:C4 (order 60) IS an object (dim recorded).
  n = 5 : F155 = N(Singer) = C31:C5 (order 155) IS an object, dim = 2.

dim M^{N(Sigma)} — three independent computations:
  (1) Gal-orbit count on the Singer edge-orbits: dim = k - 1 where k =
      #Gal-orbits (elementary exact argument: M^N = ker(boundary restricted
      to the N-orbit-sum lattice Z^k); every N-orbit-sum has boundary
      m_i (H - P), m_i >= 1, so the restricted boundary has rank exactly 1).
  (2) that restricted-boundary rank computed literally (rank of an integer
      matrix over Q).
  (3) the saturated Frobenius-fixed rank on M^Sigma (kernel of A - I on the
      rank (2^{n-1}-2) lattice, computed via SNF transforms) — the
      registration's named cross-check.

HAND LEMMA (recorded; the uniqueness selector):
  Gal = C_n acts on the 2^{n-1}-1 Singer edge-orbits; dim V^{N(Sigma)} =
  (#Gal-orbits) - 1 = 0 iff Gal is transitive, which requires
  2^{n-1}-1 <= n, and 2^{n-1}-1 <= n iff n = 3 (n >= 3; induction:
  2^n - 1 = 2(2^{n-1}-1) + 1 > 2n + 1 > n + 1 for n >= 4).  At n = 3
  transitivity HOLDS (computed).  Hence for every n >= 4 the Singer
  normaliser IS a fixed sector, and the Fano plane is the UNIQUE family
  member whose Singer normaliser is NOT a fixed sector — i.e. the unique
  member where the isolated B(Gal) domain of the anomaly functor can exist.

Early-exit rule used in the subgroup enumeration (hand argument): GL(3,2) is
simple (paper Prop 2.2, classical), so a proper subgroup of index k gives a
faithful action on k cosets, G into S_k, forcing 168 | k!; 168 does not
divide 6! = 720, so every proper subgroup has index >= 7, i.e. order <= 24.
Any closure exceeding 24 elements is therefore the whole group.
"""
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp  # noqa: E402
import lib_family_selector as L  # noqa: E402


# ===========================================================================
# Part A — Fano (n = 3): exhaustive frozen object list
# ===========================================================================

def fano_elements():
    p = L.FAMILY_POLY[3]
    S = L.companion(p)
    t = list(L.mat_id(3))
    t[0] |= 1 << 1          # transvection e1 -> e1 (adds x2 to x1)
    gens = [S, tuple(t)]
    elems = set(gens) | {L.mat_id(3)}
    frontier = list(elems)
    while frontier:
        a = frontier.pop()
        for g in gens:
            for c in (L.gf2_mul(a, g), L.gf2_mul(g, a)):
                if c not in elems:
                    elems.add(c)
                    frontier.append(c)
    return sorted(elems), S


def close_indices(base, x, tbl, cap=24):
    """Closure of base (set of indices, a subgroup) with x; None if > cap."""
    elems = set(base)
    if x in elems:
        return frozenset(elems)
    elems.add(x)
    work = [x]
    while work:
        a = work.pop()
        for b in list(elems):
            for c in (tbl[a][b], tbl[b][a]):
                if c not in elems:
                    elems.add(c)
                    work.append(c)
                    if len(elems) > cap:
                        return None
    return frozenset(elems)


def part_A(checks):
    elems, S3 = fano_elements()
    n_e = len(elems)
    checks["fano_group_order_168"] = n_e == 168
    idx = {e: i for i, e in enumerate(elems)}
    tbl = [[idx[L.gf2_mul(a, b)] for b in elems] for a in elems]
    id_i = idx[L.mat_id(3)]

    # element orders via the table
    def elt_order(i):
        k, x = 1, i
        while x != id_i:
            x = tbl[x][i]
            k += 1
        return k

    orders = [elt_order(i) for i in range(n_e)]

    # chi_M per element: fixE - fixV + 1 on the Fano incidence graph
    points, hypers, edges = L.build_graph(3)
    chi = []
    fixdim = []
    for e in elems:
        pm, hm = L.action_maps(e, 3)
        fV = sum(1 for v in points if pm[v] == v) \
            + sum(1 for h in hypers if hm[h] == h)
        fE = sum(1 for (v, h) in edges if pm[v] == v and hm[h] == h)
        chi.append(fE - fV + 1)
        # fixed subspace of F_2^3 (vectors), for V4^r/V4^t disambiguation
        fixdim.append(sum(1 for v in points if pm[v] == v))
    by_order = {}
    for i in range(n_e):
        by_order.setdefault(orders[i], set()).add(chi[i])
    checks["fano_chi_matches_paper_by_order"] = (
        by_order.get(1) == {8} and by_order.get(2) == {0}
        and by_order.get(3) == {-1} and by_order.get(4) == {0}
        and by_order.get(7) == {1} and set(by_order) == {1, 2, 3, 4, 7})

    # ---- exhaustive subgroup enumeration (BFS, double-coset pruning) ----
    triv = frozenset([id_i])
    subgroups = {triv}
    queue = [triv]
    full_seen = False
    while queue:
        Sf = queue.pop()
        done = set(Sf)
        for x in range(n_e):
            if x in done:
                continue
            T = close_indices(Sf, x, tbl)
            # mark the whole double coset S x S (generates the same subgroup)
            for s1 in Sf:
                a = tbl[s1][x]
                for s2 in Sf:
                    done.add(tbl[a][s2])
            if T is None:
                full_seen = True
                continue
            if T not in subgroups:
                subgroups.add(T)
                queue.append(T)
    checks["fano_full_group_reached_in_enumeration"] = full_seen
    # sanity: all orders divide 168 and are <= 24 (the early-exit hand bound)
    checks["fano_subgroup_orders_divide_168_max_24"] = all(
        168 % len(s) == 0 and len(s) <= 24 for s in subgroups)

    # conjugacy classes of subgroups
    inv_i = [next(j for j in range(n_e) if tbl[i][j] == id_i)
             for i in range(n_e)]
    classes = []
    seen = set()
    for s in subgroups:
        if s in seen:
            continue
        orb = set()
        for g in range(n_e):
            cs = frozenset(tbl[tbl[g][a]][inv_i[g]] for a in s)
            orb.add(cs)
        seen |= orb
        classes.append((s, len(orb)))

    # per class: order, order profile, dim V^A, fixed-space size
    rows = []
    for (s, count) in classes:
        m = len(s)
        tot = sum(chi[a] for a in s)
        assert tot % m == 0, "non-integral character average"
        dim = tot // m
        prof = tuple(sorted(orders[a] for a in s))
        # common fixed vectors of the subgroup on F_2^3
        fixed_pts = [v for v in points
                     if all(L.gf2_matvec(elems[a], v) == v for a in s)]
        rows.append({"order": m, "count": count, "dim": dim, "prof": prof,
                     "fixpts": len(fixed_pts), "rep": s})
    rows.sort(key=lambda r: (r["order"], r["prof"], r["fixpts"]))
    print("--- Fano subgroup classes (order, #subs, dim V^A, order profile,"
          " #common fixed pts) ---")
    for r in rows:
        print("  order %3d  x%3d   dim V^A = %d   profile %s   fix %d"
              % (r["order"], r["count"], r["dim"], r["prof"], r["fixpts"]))

    nontriv = [r for r in rows if r["order"] > 1]
    objects = [r for r in nontriv if r["dim"] > 0]
    checks["fano_exactly_8_nontrivial_object_types"] = len(objects) == 8
    checks["fano_object_dims_sum_16"] = sum(r["dim"] for r in objects) == 16

    def find(order, prof=None):
        out = [r for r in nontriv if r["order"] == order
               and (prof is None or r["prof"] == prof)]
        return out

    c2 = find(2)
    c3 = find(3)
    c4 = find(4, (1, 2, 4, 4))
    v4 = find(4, (1, 2, 2, 2))
    s3 = find(6)
    c7 = find(7)
    d8 = find(8)
    checks["fano_frozen_list_matches_paper"] = (
        len(c2) == 1 and c2[0]["dim"] == 4
        and len(c3) == 1 and c3[0]["dim"] == 2
        and len(c4) == 1 and c4[0]["dim"] == 2
        and len(v4) == 2 and all(r["dim"] == 2 for r in v4)
        and len(s3) == 1 and s3[0]["dim"] == 1
        and len(c7) == 1 and c7[0]["dim"] == 2
        and len(d8) == 1 and d8[0]["dim"] == 1)
    checks["fano_two_V4_classes_distinguished_centre_vs_axis"] = (
        len(v4) == 2 and sorted(r["fixpts"] for r in v4) == [1, 3])

    # excluded types: F21 (= N(Singer)), A4, S4, and G itself
    f21 = find(21)
    checks["fano_F21_exists_and_excluded_dim_0"] = (
        len(f21) == 1 and f21[0]["dim"] == 0 and f21[0]["count"] == 8)
    big = [r for r in nontriv if r["order"] in (12, 24)]
    checks["fano_A4_S4_excluded_dim_0"] = (
        len(big) >= 2 and all(r["dim"] == 0 for r in big))
    chiG = sum(chi[i] for i in range(n_e))
    checks["fano_dim_V_G_is_0"] = chiG == 0

    # F21 really is <Singer, Frobenius>
    Frb3 = L.frobenius_matrix(L.FAMILY_POLY[3])
    NS = close_indices(frozenset([id_i]), idx[S3], tbl)
    NS = close_indices(NS, idx[Frb3], tbl)
    checks["fano_singer_normaliser_is_the_order21_class"] = (
        NS is not None and len(NS) == 21)
    return checks


# ===========================================================================
# Part B — family T0: n = 3, 4, 5
# ===========================================================================

def boundary_rank_checks(n, points, hypers, edges, checks):
    V = len(points) + len(hypers)
    E = len(edges)
    pidx = {v: i for i, v in enumerate(points)}
    hidx = {h: len(points) + i for i, h in enumerate(hypers)}
    rows = [[0] * E for _ in range(V)]
    for j, (v, h) in enumerate(edges):
        rows[pidx[v]][j] -= 1
        rows[hidx[h]][j] += 1
    r3 = L.rank_mod(rows, 3)
    r1009 = L.rank_mod(rows, 1009)
    # rank over Q: >= max(mod-p ranks); <= V - 1 (all-ones covector kills
    # every column e_h - e_v).  Equality iff both equal V - 1.
    checks["n%d_boundary_rank_V_minus_1" % n] = (r3 == V - 1 == r1009)
    checks["n%d_M_rank" % n] = (E - (V - 1)) == \
        (2 ** n - 1) * (2 ** (n - 1) - 1) - 2 * (2 ** n - 1) + 1
    return rows, pidx, hidx


def part_B(checks):
    results = {}
    for n in (3, 4, 5):
        pts, hyp, edges, S, Frb, orbits, perm, A = L.family_package(n)
        q = 2 ** n - 1
        deg = 2 ** (n - 1) - 1
        checks["n%d_singer_order" % n] = L.order_of(S) == q
        checks["n%d_frobenius_order" % n] = L.order_of(Frb) == n
        Fi = L.gf2_inv(Frb)
        checks["n%d_frobenius_squares_all_powers" % n] = all(
            L.gf2_mul(L.gf2_mul(Frb, L.gf2_pow(S, t)), Fi)
            == L.gf2_pow(S, (2 * t) % q) for t in range(1, q))
        checks["n%d_graph_sizes" % n] = (
            len(pts) == q and len(hyp) == q and len(edges) == q * deg)
        # degrees + connectivity
        checks["n%d_degrees" % n] = all(
            sum(1 for h in hyp if not L.popparity(v & h)) == deg
            for v in pts)
        # connectivity via BFS
        adj = {}
        for (v, h) in edges:
            adj.setdefault(("p", v), []).append(("h", h))
            adj.setdefault(("h", h), []).append(("p", v))
        start = ("p", pts[0])
        seen = {start}
        stack = [start]
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        checks["n%d_connected" % n] = len(seen) == 2 * q

        rows, pidx, hidx = boundary_rank_checks(n, pts, hyp, edges, checks)

        # Singer freeness + orbit structure
        checks["n%d_singer_free_on_points" % n] = all(
            L.gf2_matvec(L.gf2_pow(S, k), v) != v
            for k in range(1, q) for v in pts)
        checks["n%d_edge_orbit_count_2pow_minus_1" % n] = (
            len(orbits) == deg and all(len(o) == q for o in orbits))
        checks["n%d_orbits_cover_each_point_and_hyper_once" % n] = all(
            sorted(v for v, _ in o) == sorted(pts)
            and sorted(h for _, h in o) == sorted(hyp) for o in orbits)

        # Frobenius cycle type on the Singer edge-orbits
        ct = L.perm_cycle_type(perm)
        k_gal = len(ct)
        print("n=%d: Frobenius cycle type on the %d Singer edge-orbits: %s"
              % (n, deg, ct))

        # dim M^N, method (1): k - 1
        dim1 = k_gal - 1

        # method (2): boundary restricted to the N-orbit-sum lattice
        gens_maps = [L.action_maps(S, n), L.action_maps(Frb, n)]
        Norbits = L.edge_orbits_under(gens_maps, edges)
        assert len(Norbits) == k_gal
        Vn = 2 * q
        bmat = []
        for o in Norbits:
            col = [0] * Vn
            for (v, h) in o:
                col[pidx[v]] -= 1
                col[hidx[h]] += 1
            bmat.append(col)
        Bres = sp.Matrix(bmat).T
        rres = Bres.rank()
        checks["n%d_restricted_boundary_rank_1" % n] = rres == 1
        dim2 = k_gal - rres

        # method (3): saturated Frobenius-fixed rank on M^Sigma
        m = len(orbits)
        AmI = L.int_sub(A, L.int_id(m - 1))
        dim3 = len(L.saturated_kernel_cols(AmI))

        checks["n%d_dimMN_three_methods_agree" % n] = dim1 == dim2 == dim3
        print("n=%d: dim M^{N(Sigma)} = %d (Gal-orbit count) = %d "
              "(restricted boundary) = %d (saturated fixed rank)"
              % (n, dim1, dim2, dim3))
        results[n] = dim1

        # normaliser order, fresh (centraliser algebra + charpoly cosets)
        # centraliser algebra {X : XS = SX} over F_2: kernel of n^2 x n^2 map
        nn = n
        eqs = []
        Scols = L.mat_cols(S)
        for i in range(nn):
            for j in range(nn):
                # (XS - SX)[i][j] = sum_k X[i][k] S[k][j] - S[i][k] X[k][j]
                row = 0
                for k in range(nn):
                    if (S[k] >> j) & 1:
                        row ^= 1 << (i * nn + k)
                    if (S[i] >> k) & 1:
                        row ^= 1 << (k * nn + j)
                eqs.append(row)
        # kernel dim over F_2 by bit elimination
        rank = 0
        basis = []
        for row in eqs:
            cur = row
            for b in basis:
                cur = min(cur, cur ^ b)
            if cur:
                basis.append(cur)
                basis.sort(reverse=True)
                rank += 1
        cent_dim = nn * nn - rank
        checks["n%d_centraliser_algebra_dim_n" % n] = cent_dim == nn
        cps = {t: L.charpoly_mod2(L.gf2_pow(S, t)) for t in range(1, q)}
        realised = sorted(t for t in cps if cps[t] == cps[1]
                          and sp.gcd(t, q) == 1)
        checks["n%d_realised_powers_are_frobenius_orbit" % n] = (
            realised == sorted(pow(2, k, q) for k in range(n)))
        Nord = n * q
        print("n=%d: |N(Sigma)| = %d (= n(2^n - 1)); realised powers %s"
              % (n, Nord, realised))
        results[(n, "Nord")] = Nord

    # frozen decisions
    checks["FROZEN_n3_normaliser_NOT_object"] = results[3] == 0
    checks["FROZEN_n4_normaliser_IS_object"] = results[4] >= 1
    checks["FROZEN_n5_F155_IS_object_dim_2"] = results[5] == 2

    # hand-lemma numerics
    checks["lemma_2pow_le_n_iff_n_eq_3"] = all(
        ((2 ** (nn - 1) - 1) <= nn) == (nn == 3) for nn in range(3, 13))
    checks["uniqueness_selector_isolation_locus_is_fano"] = (
        (results[3] == 0) and (results[4] >= 1) and (results[5] >= 1))
    return results


def main():
    checks = {}
    ok_snf = L.snf_selftest()
    checks["snf_selftest_vs_sympy"] = ok_snf
    part_A(checks)
    results = part_B(checks)
    print()
    print("T0 frozen values: dim M^{N} at n=3,4,5 = %s, %s, %s"
          % (results[3], results[4], results[5]))
    return L.print_checks("B5 / step0: frozen object lists + T0 + "
                          "uniqueness selector", checks)


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
