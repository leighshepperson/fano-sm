#!/usr/bin/env python3
"""claim 3.3 — GL(4,F_2) / PG(3,2): Singer C_15 pipeline, isolation FIRST.

Registered prediction: component torsion Z/2 (via Z[i]/(1-i)) != Z(SU(4)) =
Z/4; pre-registered caveat: C_15 is composite (15 = 3*5) and isolation may
fail — if so, that IS the finding.

Steps:
 1. Singer machinery: F_16 = F_2[x]/(x^4+x+1), S = mult-by-x, order 15;
    centraliser algebra = F_16 => C_G(S) = C_15; charpoly classification of
    S^t => N_G(C_15) has order 4*15 = 60, N/C = C_4 = Gal(F_16/F_2)
    (Frobenius squaring, generator-independent).  Cross-check by FULL
    enumeration of GL(4,2) (20160 elements): count of order-15 elements
    = 2688 = 8 * (20160/60), consistent with 336 Singer subgroups all
    conjugate (S and S^7 have the two primitive quartic charpolys, so every
    C_15 contains generators of both classes => single conjugacy class).
 2. Isolation (honest, exhaustive over element classes): for each small
    fixed-sector-type object B (C_2, both classes of C_3, C_5, C_7,
    elementary abelians, Sylow-2 of order 64) decide emptiness of
    T(B, C_15) = {g : g B g^{-1} <= C_15} and T(C_15, B) EXACTLY:
      * T(C_15, B) = empty for all listed B (needs an order-15 element,
        Lagrange: 15 | |B| fails);
      * T(B, C_15): C_15 contains subgroups of order 3 and 5.  Using the
        full enumeration we classify ALL order-3 and order-5 elements of
        GL(4,2) by charpoly.  Every order-5 element has charpoly Phi_5 —
        the SAME class as S^3 — and we construct an explicit conjugator
        (Krylov basis / rational canonical form) carrying an independently
        built C_5 = <companion(Phi_5)> into C_15: T(C_5, C_15) NONEMPTY.
        Order-3 elements split into two classes: (x^2+x+1)(x+1)^2 (fixes a
        plane pointwise) and (x^2+x+1)^2 (= class of S^5, fixed-point-free);
        the second maps into C_15 (explicit conjugator), the first cannot
        (charpoly is a conjugacy invariant).  => ISOLATION FAILS at the
        primes 3 and 5.
 3. Module pipeline anyway (scope stated): PG(3,2) incidence graph 15+15,
    each point on 7 hyperplanes, 105 edges, Betti 76; Sigma = C_15 free on
    edges, 7 orbits; M^Sigma = sum-zero lattice Z^6; Frobenius C_4 action
    on the 7 orbits (cycle type computed — parity forces a fixed orbit);
    minimal polynomial of A; H^1(C_4; M^Sigma) by exact integer SNF.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp
from lib_family import (gf2_identity, gf2_mul, gf2_inv, gf2_pow, order_of,
                      charpoly_mod2, poly_irreducible, poly_str, companion,
                      frobenius_matrix, block_diag, closure,
                      centralizer_algebra_basis, incidence_graph,
                      graph_connected, group_action_on_graph, edge_orbits,
                      rank_gfp, gf2_matvec, popparity, h1_cyclic,
                      saturated_kernel, commutator)

QUART = 0b10011               # x^4 + x + 1
G_ORDER = (16 - 1) * (16 - 2) * (16 - 4) * (16 - 8)  # 20160
x = sp.Symbol("x")


def krylov_conjugator(A, B):
    """g with g B g^{-1} = A, valid when A, B share an irreducible charpoly:
    both are conjugate to the companion matrix via a Krylov (cyclic) basis;
    returns g = K_A * K_B^{-1} where K_M has columns v, Mv, M^2 v, ...."""
    n = len(A)

    def krylov(M):
        for v0 in range(1, 1 << n):
            cols = []
            v = v0
            for _ in range(n):
                cols.append(v)
                v = gf2_matvec(M, v)
            rows = tuple(sum(((cols[j] >> i) & 1) << j for j in range(n))
                         for i in range(n))
            if gf2_inv(rows) is not None:
                return rows
        raise RuntimeError("no cyclic vector")

    KA, KB = krylov(A), krylov(B)
    return gf2_mul(KA, gf2_inv(KB))


def step1():
    print("--- 1. Singer C_15 in GL(4,2) ---")
    assert G_ORDER == 20160 and G_ORDER == 2**6 * 3**2 * 5 * 7
    assert poly_irreducible(QUART)
    S = companion(QUART)
    assert order_of(S) == 15
    assert charpoly_mod2(S) == QUART
    Frb = frobenius_matrix(QUART)
    assert order_of(Frb) == 4
    Fi = gf2_inv(Frb)
    for t in range(1, 15):
        St = gf2_pow(S, t)
        assert gf2_mul(gf2_mul(Frb, St), Fi) == gf2_pow(S, (2 * t) % 15)
    print("q(x) = %s primitive; order(S) = 15; Frb order 4; "
          "Frb S^t Frb^{-1} = S^{2t} for all t" % poly_str(QUART))

    cab = centralizer_algebra_basis(S)
    assert len(cab) == 4
    span = set()
    for mask in range(1 << 4):
        M = tuple(0 for _ in range(4))
        for k in range(4):
            if (mask >> k) & 1:
                M = tuple(a ^ b for a, b in zip(M, cab[k]))
        span.add(M)
    powers = {gf2_pow(S, k) for k in range(15)}
    assert {M for M in span if any(M)} == powers
    print("centraliser algebra = F_2[S] = F_16 => C_G(S) = C_G(C_15) = C_15")

    # charpoly classes of the generators-and-subgroup-elements S^t
    cps = {t: charpoly_mod2(gf2_pow(S, t)) for t in range(1, 15)}
    frob_orbit = lambda t: frozenset((t * pow(2, k, 15)) % 15 for k in range(4))
    by_cp = {}
    for t, cp in cps.items():
        by_cp.setdefault(cp, set()).add(t)
    for cp, ts in by_cp.items():
        assert frozenset(ts) == frob_orbit(min(ts))
    same = sorted(by_cp[QUART])
    assert same == [1, 2, 4, 8]
    # normaliser: N = union over t coprime to 15 of T_t; T_t nonempty iff
    # charpoly(S^t) = charpoly(S) (irreducible charpoly => companion RCF)
    units = [t for t in range(1, 15) if sp.gcd(t, 15) == 1]
    realised = [t for t in units if cps[t] == QUART]
    assert sorted(realised) == [1, 2, 4, 8]
    other_prim = cps[7]
    assert poly_irreducible(other_prim) and other_prim != QUART
    for k in range(4):
        Fk = gf2_pow(Frb, k)
        assert gf2_mul(gf2_mul(Fk, S), gf2_inv(Fk)) == gf2_pow(S, pow(2, k, 15))
    print("charpoly(S^t) = q iff t in {1,2,4,8}; S^7 etc. carry the other "
          "primitive quartic %s (not conjugate to S)" % poly_str(other_prim))
    print("=> |N_G(C_15)| = 4 * 15 = 60, N/C = C_4 = Gal(F_16/F_2), "
          "realised by Frb^k")

    # full enumeration cross-check
    t = list(gf2_identity(4))
    t[0] |= 1 << 1
    GL4 = closure([S, tuple(t)])
    assert len(GL4) == G_ORDER
    n15 = sum(1 for g in GL4 if order_of(g) == 15)
    assert n15 == 2688 == 8 * (G_ORDER // 60)
    print("full enumeration: 2688 order-15 elements = phi(15) * |G|/|N| "
          "with |N| = 60  (and every C_15 contains both primitive classes, "
          "so all 336 Singer subgroups are conjugate)  OK")
    return S, Frb, GL4


def step2(S, GL4):
    print()
    print("--- 2. isolation of C_15 (the honest check) ---")
    I4 = gf2_identity(4)
    C15 = {gf2_pow(S, k) for k in range(15)}

    # exhaustive classification of order-3 and order-5 elements by charpoly
    cls3, cls5 = {}, {}
    for g in GL4:
        o = order_of(g)
        if o == 3:
            cls3.setdefault(charpoly_mod2(g), []).append(g)
        elif o == 5:
            cls5.setdefault(charpoly_mod2(g), []).append(g)
    P111 = 0b111                      # x^2+x+1
    cp_sq = charpoly_mod2(gf2_pow(S, 5))       # (x^2+x+1)^2
    cp_fix = None
    for cp in cls3:
        if cp != cp_sq:
            cp_fix = cp
    Phi5 = 0b11111
    assert list(cls5) == [Phi5]
    assert set(cls3) == {cp_sq, cp_fix}
    print("order-5 elements: %d, ALL with charpoly Phi_5 = %s (single class)"
          % (sum(len(v) for v in cls5.values()), poly_str(Phi5)))
    print("order-3 elements: two charpoly classes: %s (%d elts, fixes a "
          "plane) and %s (%d elts, fixed-point-free; the class of S^5)"
          % (poly_str(cp_fix), len(cls3[cp_fix]),
             poly_str(cp_sq), len(cls3[cp_sq])))

    # (i) T(C_15, B) for small B: empty by Lagrange (needs 15 | |B|).
    print()
    print("T(C_15, B): empty for every object with 15 ∤ |B| (orders "
          "2,3,4,5,7,8,16,64 in the standard small collection) — Lagrange")

    # (ii) T(B, C_15): explicit transporters.
    # C_5 built independently of the Singer chain:
    B5 = companion(Phi5)
    assert order_of(B5) == 5
    g5 = krylov_conjugator(gf2_pow(S, 3), B5)       # g5 the selector unit g5^{-1} = S^3
    assert gf2_mul(gf2_mul(g5, B5), gf2_inv(g5)) == gf2_pow(S, 3)
    assert all(gf2_mul(gf2_mul(g5, gf2_pow(B5, k)), gf2_inv(g5)) in C15
               for k in range(5))
    print("T(C_5, C_15) NONEMPTY: explicit g with g <companion(Phi_5)> g^{-1}"
          " = <S^3>  (and since ALL order-5 elements share charpoly Phi_5,")
    print("  EVERY order-5 subgroup of GL(4,2) is conjugate into C_15)")

    # C_3, fixed-point-free class:
    B3 = block_diag([(companion(P111), 2), (companion(P111), 2)], 4)
    assert order_of(B3) == 3 and charpoly_mod2(B3) == cp_sq
    # (x^2+x+1)^2 is not irreducible (no cyclic vector), so the Krylov
    # construction does not apply; search the full enumeration instead.
    g3 = next(g for g in GL4
              if gf2_mul(gf2_mul(g, B3), gf2_inv(g)) in
              {gf2_pow(S, 5), gf2_pow(S, 10)})
    conj = gf2_mul(gf2_mul(g3, B3), gf2_inv(g3))
    assert conj in {gf2_pow(S, 5), gf2_pow(S, 10)}
    print("T(C_3^{(x^2+x+1)^2}, C_15) NONEMPTY: explicit conjugator found")

    # C_3, plane-fixing class: charpoly obstruction
    B3f = block_diag([(companion(P111), 2), (gf2_identity(2), 2)], 4)
    assert order_of(B3f) == 3 and charpoly_mod2(B3f) == cp_fix
    assert charpoly_mod2(gf2_pow(S, 5)) == cp_sq != cp_fix
    assert charpoly_mod2(gf2_pow(S, 10)) == cp_sq
    print("T(C_3^{(x^2+x+1)(x+1)^2}, C_15) EMPTY: charpoly is a conjugacy "
          "invariant and both order-3 elements of C_15 have charpoly "
          "(x^2+x+1)^2")

    # C_2 / 2-groups / C_7: order obstruction
    elt_orders = sorted({order_of(g) for g in C15})
    assert elt_orders == [1, 3, 5, 15]
    print("T(B, C_15) EMPTY for B in {C_2, V_4, Sylow-2, C_7}: element "
          "orders of C_15 are %s" % elt_orders)

    print()
    print("FINDING: isolation FAILS for the composite Singer C_15 — the")
    print("fixed-sector transporter category has nonempty incoming morphism")
    print("sets at the primes 3 and 5 (every C_5, and the fixed-point-free")
    print("C_3 class, conjugate into C_15).  Contrast: C_7 < GL(3,2) and")
    print("C_31 < GL(5,2) are fully isolated (prime Singer order coprime to")
    print("everything else).")


def step3(S, Frb):
    print()
    print("--- 3. module pipeline (scope: run despite isolation failure) ---")
    points, hypers, edges = incidence_graph(4)
    assert len(points) == 15 and len(hypers) == 15
    assert len(edges) == 15 * 7 == 105
    for v in points:
        assert sum(1 for f in hypers if not popparity(v & f)) == 7
    assert graph_connected(points, hypers, edges)
    print("PG(3,2) incidence graph: 15+15 vertices, each point on 7 "
          "hyperplanes, 105 edges, connected  OK")

    pidx = {v: i for i, v in enumerate(points)}
    hidx = {f: 15 + i for i, f in enumerate(hypers)}
    bd_rows = [[0] * 105 for _ in range(30)]
    for j, (v, f) in enumerate(edges):
        bd_rows[pidx[v]][j] = -1
        bd_rows[hidx[f]][j] = 1
    r3 = rank_gfp([r[:] for r in bd_rows], 105, 3)
    r_big = rank_gfp([r[:] for r in bd_rows], 105, 1009)
    assert r3 == 29 and r_big == 29
    assert 105 - 29 == 76
    print("boundary rank 29 => Betti (cycle rank) = 76  OK")

    for k in range(1, 15):
        Sk = gf2_pow(S, k)
        assert all(gf2_matvec(Sk, v) != v for v in points)
    orbits = edge_orbits(S, points, hypers, edges)
    assert len(orbits) == 7 and all(len(o) == 15 for o in orbits)
    for o in orbits:
        assert sorted(p for p, _ in o) == sorted(points)
        assert sorted(h for _, h in o) == sorted(hypers)
    print("Sigma = C_15 free on edges; 7 orbits of size 15; each covers "
          "every point/hyperplane once => M^Sigma = sum-zero Z^7, rank 6")

    pmapF, hmapF = group_action_on_graph(Frb, points, hypers)
    orb_of = {}
    for i, o in enumerate(orbits):
        for e in o:
            orb_of[e] = i
    perm = []
    for i, o in enumerate(orbits):
        imgs = {orb_of[(pmapF[v], hmapF[f])] for (v, f) in o}
        assert len(imgs) == 1
        perm.append(imgs.pop())
    assert sorted(perm) == list(range(7))
    seen, cycles = set(), []
    for i in range(7):
        if i in seen:
            continue
        c, j = 1, perm[i]
        seen.add(i)
        while j != i:
            c += 1
            seen.add(j)
            j = perm[j]
        cycles.append(c)
    cycles.sort()
    print("Frobenius C_4 on the 7 edge orbits: cycle type %s "
          "(fixed orbits: %d — parity forces >= 1)" % (cycles,
                                                       cycles.count(1)))

    m = 7
    rank_MS = m - 1
    A = sp.zeros(rank_MS, rank_MS)
    for i in range(rank_MS):
        if perm[i] != m - 1:
            A[perm[i], i] += 1
        if perm[m - 1] != m - 1:
            A[perm[m - 1], i] -= 1
    assert A ** 4 == sp.eye(rank_MS)

    divisors = {"x-1": x - 1, "x+1": x + 1, "x^2+1": x**2 + 1,
                "(x-1)(x+1)": (x - 1) * (x + 1),
                "(x-1)(x^2+1)": (x - 1) * (x**2 + 1),
                "(x+1)(x^2+1)": (x + 1) * (x**2 + 1),
                "x^4-1": x**4 - 1}
    ann = {}
    for name, poly in divisors.items():
        coeffs = sp.Poly(poly, x).all_coeffs()
        R = sp.zeros(rank_MS, rank_MS)
        for c in coeffs:
            R = R * A + sp.eye(rank_MS) * c
        ann[name] = R.is_zero_matrix
    minpoly = min((n for n, v in ann.items() if v),
                  key=lambda n: sp.Poly(divisors[n], x).degree())
    print("minimal polynomial of A on M^Sigma: %s   (Z[i]-module iff x^2+1; "
          "annihilators: %s)" % (minpoly,
                                 sorted(n for n, v in ann.items() if v)))

    tors, freerk = h1_cyclic(A, 4)
    grp = "0" if not tors else " x ".join("Z/%d" % t for t in tors)
    print()
    print("H^1(C_4; M^Sigma) = %s   (free rank %d)" % (grp, freerk))
    print()
    print("registered prediction was Z/2 (via Z[i]/(1-i));  Z(SU(4)) = Z/4")
    print("computed: %s" % grp)
    return grp


def main():
    S, Frb, GL4 = step1()
    step2(S, GL4)
    grp = step3(S, Frb)
    print()
    print("H3.3 computation complete: isolation FAILS (finding), "
          "H^1(C_4; M^Sigma) = %s" % grp)


if __name__ == "__main__":
    main()
