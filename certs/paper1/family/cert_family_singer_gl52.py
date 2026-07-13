#!/usr/bin/env python3
"""claim 3.2 (a),(b) — Singer cycle C_31 in G = GL(5,F_2): normaliser, centraliser,
Galois action, and isolation against fixed-sector-type subgroups.

(a) F_32 = F_2[x]/(x^5+x^2+1); S = multiplication by x (Singer generator,
    order 31).  Verify:
      * C_G(C_31) = C_31: the centraliser algebra of S in M_5(F_2) is
        F_2[S] = F_32 (dimension 5, computed as an exact GF(2) nullspace),
        whose 31 nonzero elements are exactly the powers of S; hence
        C_G(S) = F_32^x = C_31, and C_G(C_31) = C_G(S) since S generates.
      * |N_G(C_31)| = 155 WITHOUT enumerating G: N_G(C_31) is the disjoint
        union over t in (Z/31)^x of T_t = {g : g S g^{-1} = S^t}; each
        nonempty T_t is a coset of C_G(S) (31 elements); T_t is nonempty
        iff S ~ S^t in G, iff charpoly(S^t) = charpoly(S) (both charpolys
        are irreducible so the rational canonical form is the companion
        matrix of the charpoly).  Computation: charpoly(S^t) for t = 1..30
        gives 6 irreducible quintics, each on one Frobenius orbit
        {t*2^k mod 31}; charpoly(S^t) = charpoly(S) iff t in {1,2,4,8,16}.
        Explicit conjugators: the Frobenius matrix Frb (v -> v^2) satisfies
        Frb S^t Frb^{-1} = S^{2t} for ALL t (generator-independent), and
        Frb^k realises t = 2^k.  So |N| = 5 * 31 = 155, N/C = C_5 acting by
        the five field automorphisms r -> r^{2^k}.
      * Cross-checks: 31 || |G| = 9999360 (so C_31 is a Sylow 31-subgroup,
        canonical up to conjugacy), and n_31 = |G|/155 = 64512 == 1 mod 31.

(b) Isolation.  For ANY subgroup B <= G with 31 coprime to |B|:
      T(C_31, B) = {g : g C_31 g^{-1} <= B} is empty (an injective image of
        C_31 in B needs 31 | |B|, Lagrange);
      T(B, C_31) = {g : g B g^{-1} <= C_31} is empty for B nontrivial (a
        subgroup of C_31 has order 1 or 31, so needs |B| in {1,31}).
    We instantiate representative subgroups of every small order that occurs
    in a standard fixed-sector collection — C_2, C_3, C_5, C_7, elementary
    abelian 2-groups E_4 and E_16, and a full Sylow 2-subgroup (unitriangular
    matrices, order 2^10 = 1024) — verify their orders and full element-order
    spectra by direct closure, and confirm both emptiness arguments apply.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from lib_family import (gf2_identity, gf2_mul, gf2_inv, gf2_pow, order_of,
                      charpoly_mod2, poly_irreducible, poly_str, companion,
                      frobenius_matrix, block_diag, closure,
                      centralizer_algebra_basis)

N_DIM = 5
PENT = 0b100101          # x^5 + x^2 + 1
G_ORDER = (2**5 - 1) * (2**5 - 2) * (2**5 - 4) * (2**5 - 8) * (2**5 - 16)


def part_a():
    print("--- (a) Singer C_31, centraliser, normaliser ---")
    assert G_ORDER == 9999360
    # 9999360 = 2^10 * 3^2 * 5 * 7 * 31, so 31 || |G|
    assert G_ORDER % 31 == 0 and G_ORDER % (31 * 31) != 0
    print("|GL(5,2)| = %d = 2^10*3^2*5*7*31; 31 exactly divides once "
          "(C_31 = Sylow-31, unique up to conjugacy)" % G_ORDER)

    assert poly_irreducible(PENT)
    S = companion(PENT)
    assert order_of(S) == 31
    cp = charpoly_mod2(S)
    assert cp == PENT
    print("p(x) = %s irreducible; S = companion(p), order(S) = 31, "
          "charpoly(S) = p" % poly_str(PENT))

    Frb = frobenius_matrix(PENT)
    assert gf2_inv(Frb) is not None
    assert gf2_pow(Frb, 5) == gf2_identity(N_DIM)
    assert order_of(Frb) == 5
    Fi = gf2_inv(Frb)
    # generator-independent Galois action: Frb S^t Frb^{-1} = S^{2t} for all t
    for t in range(1, 31):
        St = gf2_pow(S, t)
        assert gf2_mul(gf2_mul(Frb, St), Fi) == gf2_pow(S, (2 * t) % 31)
    print("Frobenius matrix Frb: order 5, Frb S^t Frb^{-1} = S^{2t} for all "
          "t = 1..30 (generator-independent squaring)")

    # centraliser algebra
    cab = centralizer_algebra_basis(S)
    assert len(cab) == 5, "centraliser algebra dim != 5"
    span = set()
    for mask in range(1 << 5):
        M = tuple(0 for _ in range(N_DIM))
        for k in range(5):
            if (mask >> k) & 1:
                M = tuple(a ^ b for a, b in zip(M, cab[k]))
        span.add(M)
    powers = {gf2_pow(S, k) for k in range(31)}
    nonzero = {M for M in span if any(M)}
    assert len(span) == 32 and nonzero == powers
    print("centraliser algebra {X : XS = SX}: dim 5 = F_2[S] = F_32; its 31 "
          "nonzero elements are exactly the powers of S")
    print("=> C_G(S) = C_G(C_31) = C_31 (self-centralising)")

    # charpoly classes of S^t
    frob_orbit = lambda t: frozenset((t * pow(2, k, 31)) % 31 for k in range(5))
    charpolys = {}
    for t in range(1, 31):
        cpt = charpoly_mod2(gf2_pow(S, t))
        assert poly_irreducible(cpt)
        charpolys.setdefault(cpt, set()).add(t)
    assert len(charpolys) == 6
    assert all(len(v) == 5 for v in charpolys.values())
    for cpt, ts in charpolys.items():
        assert frozenset(ts) == frob_orbit(min(ts))
    same = sorted(charpolys[PENT])
    assert same == [1, 2, 4, 8, 16]
    print("charpoly(S^t), t = 1..30: 6 distinct irreducible quintics, one per "
          "Frobenius orbit {t*2^k}; charpoly(S^t) = charpoly(S) iff "
          "t in {1,2,4,8,16}")

    # explicit conjugators for the five realised powers
    for k in range(5):
        Fk = gf2_pow(Frb, k)
        assert gf2_mul(gf2_mul(Fk, S), gf2_inv(Fk)) == gf2_pow(S, pow(2, k, 31))
    print("T_t nonempty iff t in {1,2,4,8,16} (charpoly is a conjugacy "
          "invariant; irreducible charpoly => conjugacy class = charpoly "
          "class); explicit members Frb^k for t = 2^k")
    print("each nonempty T_t = coset of C_G(S), |T_t| = 31")
    print("=> |N_G(C_31)| = 5 * 31 = 155;  N/C = C_5 = Gal(F_32/F_2), all "
          "five automorphisms r -> r^(2^k) realised")

    n31 = G_ORDER // 155
    assert n31 == 64512 and n31 % 31 == 1
    print("Sylow cross-check: n_31 = |G|/|N| = %d == 1 (mod 31)  OK" % n31)
    return S


def part_b(S):
    print()
    print("--- (b) isolation of C_31 against small fixed-sector orders ---")
    I5 = gf2_identity(N_DIM)

    def transvection(i, j):
        rows = list(I5)
        rows[i] |= 1 << j
        return tuple(rows)

    C2 = closure([transvection(0, 4)])
    C3 = closure([block_diag([(companion(0b111), 2), (gf2_identity(3), 3)], 5)])
    # Phi_5 = x^4+x^3+x^2+x+1 = 0b11111
    C5 = closure([block_diag([(companion(0b11111), 4), (gf2_identity(1), 1)], 5)])
    C7 = closure([block_diag([(companion(0b1011), 3), (gf2_identity(2), 2)], 5)])
    E4 = closure([transvection(0, 4), transvection(1, 4)])
    E16 = closure([transvection(i, 4) for i in range(4)])
    syl2 = closure([transvection(i, j) for i in range(5) for j in range(i + 1, 5)])

    subs = [("C_2", C2, 2), ("C_3", C3, 3), ("C_5", C5, 5), ("C_7", C7, 7),
            ("E_4 elem-ab", E4, 4), ("E_16 elem-ab", E16, 16),
            ("Sylow-2 (unitriangular)", syl2, 1024)]

    print("%-26s %6s %-22s %10s %10s" %
          ("B", "|B|", "element orders", "T(C31,B)", "T(B,C31)"))
    for name, B, expected in subs:
        assert len(B) == expected, (name, len(B))
        orders = sorted({order_of(g) for g in B})
        # Lagrange facts, verified numerically:
        assert 31 % len(B) != 0 or len(B) == 1        # |B| does not divide 31
        assert len(B) % 31 != 0                        # 31 does not divide |B|
        assert 31 not in orders                        # no order-31 element
        assert G_ORDER % len(B) == 0                   # genuinely a subgroup order
        print("%-26s %6d %-22s %10s %10s" %
              (name, len(B), str(orders), "empty", "empty"))
    print()
    print("proof of emptiness (both directions, ALL orders coprime to 31,")
    print("not only the representatives): g C_31 g^{-1} <= B forces 31 | |B|;")
    print("g B g^{-1} <= C_31 forces |B| | 31, i.e. |B| in {1,31}.  Every")
    print("fixed-sector-type object above has order in {2,3,4,5,7,16,1024},")
    print("all coprime to 31, so every transporter T(C_31,B), T(B,C_31) is")
    print("empty.  Since 31 || |G|, ANY subgroup of order coprime to 31 works:")
    print("isolation of the Singer object is complete, exactly as in the")
    print("GL(3,2)/C_7 case.")


def main():
    S = part_a()
    part_b(S)
    print()
    print("H3.2(a,b) PASS")


if __name__ == "__main__":
    main()
