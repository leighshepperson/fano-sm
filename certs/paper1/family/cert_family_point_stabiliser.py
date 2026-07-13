#!/usr/bin/env python3
"""claim 3.2 (e) — does PG(4,2) have an analogue of the Fano point-stabiliser
weak-partner mechanism?

Fano case (paper): the point stabiliser of GL(3,2) is S_4 (order 24 =
168/7); its abelianisation is Z/2 (even part A_4 of index 2), and that
canonical C_2 quotient / double-cover structure is what seeded the weak
(spin-doublet) partner sector, with |S_4| coprime to... — the relevant
canonical datum is the NONTRIVIAL abelianisation.

PG(4,2) case: the stabiliser P of a point of PG(4,2) in G = GL(5,2) has
order |G|/31 = 322560 and structure 2^4 : GL(4,2) (unipotent radical U =
{I + e_0 f^T : f(e_0) = 0} of order 16, quotient GL(4,2) ~ A_8 acting on
the complement).  We verify the structure and prove P is PERFECT:
  (i)   GL(4,2) is perfect (commutator subgroup computed as the normal
        closure of generator commutators = all 20160 elements);
  (ii)  [P, U] = U (the F_2-span of commutators [g, u], g in gens(P),
        u in U, is all of U);
  (iii) hence [P,P] contains U and surjects onto [GL(4,2),GL(4,2)] =
        GL(4,2), so [P,P] = P.
A perfect group has trivial abelianisation, hence NO index-2 subgroup, no
canonical C_2 quotient, no "even part": the Fano weak-partner mechanism has
no analogue at rank 5.  For contrast we recompute the Fano numbers from
scratch (stabiliser 24, derived subgroup 12, abelianisation Z/2).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from lib_family import (gf2_identity, gf2_mul, gf2_inv, gf2_pow, order_of,
                      companion, closure, derived_subgroup, commutator,
                      poly_irreducible, block_diag, gf2_matvec)

G_ORDER = 9999360
P_ORDER = G_ORDER // 31            # 322560
GL42_ORDER = (16 - 1) * (16 - 2) * (16 - 4) * (16 - 8)   # 20160


def gl42_generators():
    """Singer generator + a transvection generate GL(4,2)."""
    QUART = 0b10011  # x^4 + x + 1
    assert poly_irreducible(QUART)
    s = companion(QUART)
    assert order_of(s) == 15
    t = list(gf2_identity(4))
    t[0] |= 1 << 1
    return [s, tuple(t)]


def embed_block(D):
    """[[1,0],[0,D]] in GL(5,2), fixing e_0."""
    return block_diag([(gf2_identity(1), 1), (D, 4)], 5)


def u_gen(i):
    """I + E_{0,i} for i in 1..4 : the unipotent radical generators."""
    rows = list(gf2_identity(5))
    rows[0] |= 1 << i
    return tuple(rows)


def main():
    e0 = 1  # the vector e_0
    I5 = gf2_identity(5)

    # ---- order of the stabiliser (orbit-stabiliser; Singer is transitive) --
    PENT = 0b100101
    S = companion(PENT)
    orbit = set()
    v = e0
    for _ in range(31):
        orbit.add(v)
        v = gf2_matvec(S, v)
    assert len(orbit) == 31 == (1 << 5) - 1
    assert P_ORDER == 322560
    print("Singer orbit of e_0 = all 31 points => |Stab_G(pt)| = "
          "9999360/31 = 322560")

    # ---- structure P = U : GL(4,2) -----------------------------------------
    U = closure([u_gen(i) for i in range(1, 5)])
    assert len(U) == 16
    assert all(gf2_mul(u, u) == I5 for u in U)          # elementary abelian
    assert all(gf2_matvec(u, e0) == e0 for u in U)
    gl4gens = gl42_generators()
    GL4 = closure(gl4gens)
    assert len(GL4) == GL42_ORDER == 20160
    blocks = [embed_block(D) for D in gl4gens]
    assert all(gf2_matvec(b, e0) == e0 for b in blocks)
    # U is normalised by the block subgroup (checked on generators + closure)
    p_gens = [u_gen(i) for i in range(1, 5)] + blocks
    for b in blocks:
        bi = gf2_inv(b)
        for u in U:
            assert gf2_mul(gf2_mul(b, u), bi) in U
    # decomposition: every element of P is [[1,b],[0,D]] = u . block(D):
    # |U| * |GL(4,2)| = 322560 = |P| and U cap block = 1 (a U-element in
    # block form has top row e_0, i.e. is the identity).
    assert [u for u in U if u[0] == 1] == [gf2_identity(5)]
    assert 16 * 20160 == P_ORDER
    print("P = U : GL(4,2) with U = 2^4 elementary abelian normal "
          "(unipotent radical), quotient GL(4,2) ~ A_8; "
          "16 * 20160 = 322560  OK")

    # ---- (i) GL(4,2) is perfect --------------------------------------------
    D4 = derived_subgroup(gl4gens, full_order=GL42_ORDER)
    assert len(D4) == GL42_ORDER
    print("[GL(4,2), GL(4,2)] = GL(4,2) (order %d): perfect  OK" % len(D4))

    # ---- (ii) [P, U] = U ----------------------------------------------------
    span = {I5}
    comms = []
    for g in p_gens:
        for u in U:
            c = commutator(g, u)
            assert c in U
            comms.append(c)
    spanU = closure([c for c in comms if c != I5])
    assert spanU == U
    print("[P, U] = U (commutators of generators with U span all of U)  OK")

    # ---- (iii) P perfect -----------------------------------------------------
    # [P,P] >= U; and the image of [P,P] in P/U = GL(4,2) is
    # [GL(4,2),GL(4,2)] = GL(4,2). So |[P,P]| >= 16*20160 = |P|.
    print("=> [P,P] contains U and maps onto GL(4,2) => [P,P] = P: "
          "P is PERFECT, abelianisation 0")
    print("=> P has NO index-2 subgroup, no canonical C_2 quotient, "
          "no 'even part'")

    # ---- Fano contrast, recomputed from scratch ----------------------------
    TRI = 0b1011  # x^3 + x + 1
    s3 = companion(TRI)
    t3 = list(gf2_identity(3))
    t3[0] |= 1 << 1
    GL3 = closure([s3, tuple(t3)])
    assert len(GL3) == 168
    stab = [g for g in GL3 if gf2_matvec(g, 1) == 1]
    assert len(stab) == 24
    # derived subgroup of the stabiliser by brute force (all commutators)
    dgens = list({commutator(a, b) for a in stab for b in stab})
    Dst = closure([d for d in dgens if d != gf2_identity(3)])
    assert len(Dst) == 12
    print()
    print("Fano contrast (recomputed): |Stab_{GL(3,2)}(pt)| = 24 (S_4), "
          "derived subgroup order 12 (A_4), abelianisation Z/2")
    print()
    print("VERDICT (e): the Fano point-stabiliser mechanism used the")
    print("canonical C_2 quotient S_4 -> Z/2; the PG(4,2) point stabiliser")
    print("2^4:GL(4,2) is perfect, so NO canonical coprime partner-sector")
    print("mechanism of that kind exists at rank 5.")
    print()
    print("H3.2(e) PASS")


if __name__ == "__main__":
    main()
