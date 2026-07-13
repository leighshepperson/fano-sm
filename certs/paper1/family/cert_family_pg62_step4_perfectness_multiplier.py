#!/usr/bin/env python3
"""the PG(6,2) suite / step 4 — prediction (iv): the Schur unit iff extends to n = 7 — no
partner at PG(6,2).

REGISTERED TEXT (certs/lib/data/status_board.md, the PG(6,2) suite(iv), BINDING):
  "the Schur unit iff extends: 2^7:GL(7,2) perfect and M(L_7(2)) = 1
   (citation-grade row as in the Schur unit), so no partner at n = 7"
REFUTE: any prediction fails -> program-level alarm.

PART A — 2^7 : GL(7,2) IS PERFECT (constructive certificate, fresh).
Hand lemma (the selector unit/the Schur unit, recorded): for the split extension E_n = N : Q with
abelian kernel N = F_2^n and Q = GL(n,2),
    E_n^{ab} = N_Q (+) Q^{ab}
where N_Q is the module of Q-coinvariants.  At n = 7:
  (1) N_Q = 0: the Singer companion S has det(S - 1) = p(1) = 1 over
      F_2 (p irreducible of degree 7 is not divisible by x + 1), so
      S - 1 is INVERTIBLE and {(S-1)v} already spans F_2^7 — certified
      by exact rank computation;
  (2) Q^{ab} = 0: every elementary transvection is a commutator of
      transvections (Steinberg identity t_ik = [t_ij, t_jk], verified
      for ALL 210 ordered distinct triples), and Gaussian elimination
      writes every element of GL(7,2) as a product of elementary
      transvections (row swap = three transvections) — witnessed on the
      identity, the reversal permutation, and 25 seeded pseudorandom
      elements with EXACT reassembly; hence GL(7,2) = <transvections>
      <= [Q,Q];
  (3) the translations also lie in the derived subgroup:
      (e_i, 1) = [(0, t_ij), (e_j, 1)] verified for all i != j as an
      exact identity of 8x8 GF(2) matrices.
  So E_7^{ab} = 0 (+) 0 = 0: 2^7:GL(7,2) is PERFECT.

PART B — M(L_7(2)) = 1: CITATION-GRADE ROW (exactly as the Schur unit's n >= 5
rows; the registration licenses citation here, so this is NOT a
blocked ingredient):
  [CITED, Steinberg] the Schur multiplier of the universal Chevalley
    group A_{n-1}(q) is generically the centre gcd(n, q-1); at q = 2,
    gcd(7, 1) = 1 — no generic part;
  [CITED, Griess 1972 / ATLAS exceptional-multiplier table] the only
    L_n(2) with exceptional multipliers are L_3(2) (Z/2) and
    L_4(2) ~= A_8 (Z/2); L_7(2) = A_6(2) is NOT in the table.
  => M(L_7(2)) = 1.  (Numeric wrappers checked: gcd(7,1) = 1 and
  7 not in {3,4}.)

PART C — NO PARTNER AT n = 7 (the Schur unit L3 UCT exclusion lemma, recorded):
  L_7(2) is perfect (Part A gives GL(7,2) = L_7(2) perfect directly)
  and M(L_7(2)) = 1 (Part B), so by universal coefficients
      H^2(L_7(2); mu) ~= Ext^1(L_7(2)^{ab}, mu) (+) Hom(M(L_7(2)), mu)
                     = 0 (+) 0 = 0
  for EVERY abelian mu: every central extension splits, the ambient
  cover class is zero, and its restriction to every subgroup is zero.
  No weak/spin partner exists at n = 7.  Combined with step 1
  (colour(7) = Z/7 != 0): the pair (nonzero colour mint AND coprime
  ambient-restriction partner) still holds EXACTLY at n = 3 — the Schur unit
  iff extends, Fano stays unique.

All identities exact over F_2; the citation row carries its provenance
tags in the output, as in the Schur unit step 6.
"""
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sympy as sp                                      # noqa: E402
import lib_family_pg62 as L                                      # noqa: E402

N = 7


def elementary(n, i, j):
    t = list(L.mat_id(n))
    t[i] |= 1 << j
    return tuple(t)


def commutator(a, b):
    return L.gf2_mul(L.gf2_mul(a, b),
                     L.gf2_mul(L.gf2_inv(a), L.gf2_inv(b)))


def gauss_decompose(g, n):
    """g in GL(n,2) as an exact product of elementary transvections."""
    M = list(g)
    ops = []
    for col in range(n):
        piv = None
        for r in range(col, n):
            if (M[r] >> col) & 1:
                piv = r
                break
        assert piv is not None
        if piv != col:
            for (i, j) in ((col, piv), (piv, col), (col, piv)):
                M[i] ^= M[j]
                ops.append(elementary(n, i, j))
        for r in range(n):
            if r != col and ((M[r] >> col) & 1):
                M[r] ^= M[col]
                ops.append(elementary(n, r, col))
    assert tuple(M) == L.mat_id(n)
    # (E_k ... E_1) g = I  =>  g = E_1 E_2 ... E_k (each E is its own
    # inverse over F_2)
    return ops


def emb(A, v, n):
    """[[A, v], [0, 1]] as an (n+1)x(n+1) GF(2) matrix."""
    rows = [A[i] | (((v >> i) & 1) << n) for i in range(n)]
    rows.append(1 << n)
    return tuple(rows)


def main():
    checks = {}
    rng = random.Random(127)

    # ---- Part A(2): Steinberg identities, ALL ordered distinct triples --
    ok = True
    count = 0
    for i in range(N):
        for j in range(N):
            for k in range(N):
                if len({i, j, k}) == 3:
                    ok = ok and (commutator(elementary(N, i, j),
                                            elementary(N, j, k))
                                 == elementary(N, i, k))
                    count += 1
    checks["steinberg_identities_all_210_triples"] = ok and count == 210

    # ---- Part A(2): Gaussian decomposition into transvections ----------
    def is_transvection(f):
        return bin(sum((f[i] ^ (1 << i)) for i in range(N))).count("1") == 1

    samples = [L.mat_id(N),
               tuple(1 << (N - 1 - i) for i in range(N))]   # reversal
    while len(samples) < 27:
        g = tuple(rng.getrandbits(N) for _ in range(N))
        if L.gf2_inv(g) is not None:
            samples.append(g)
    ok = True
    for g in samples:
        fac = gauss_decompose(g, N)
        prod = L.mat_id(N)
        for f in fac:
            prod = L.gf2_mul(prod, f)
        ok = ok and prod == g and all(is_transvection(f) for f in fac)
    checks["gauss_decomposition_27_witnesses_exact"] = ok
    checks["GL72_perfect_transvections_are_commutators"] = (
        checks["steinberg_identities_all_210_triples"]
        and checks["gauss_decomposition_27_witnesses_exact"])

    # ---- Part A(3): translation identity in the affine group ------------
    ok = True
    for i in range(N):
        for j in range(N):
            if i != j:
                # identity to verify: (e_i, 1) = [(0, t_ij), (e_j, 1)]
                # with t_ij = I + E_ij (adds coordinate j to coordinate i)
                a = emb(elementary(N, i, j), 0, N)
                b = emb(L.mat_id(N), 1 << j, N)
                lhs = commutator(a, b)
                ok = ok and lhs == emb(L.mat_id(N), 1 << i, N)
    checks["translation_identity_all_42_pairs"] = ok

    # ---- Part A(1): coinvariants vanish ---------------------------------
    poly = L.smallest_irreducibles(N, 1)[0]
    S = L.companion(poly)
    checks["poly_odd_weight_p1_eq_1"] = L.popparity(poly) == 1
    SmI_rows = [S[i] ^ (1 << i) for i in range(N)]
    checks["S_minus_1_invertible_rank_7"] = L.gf2_rank(SmI_rows) == N
    span = [L.gf2_matvec(S, v) ^ v for v in range(1, 1 << N)]
    checks["coinvariants_zero_span_full"] = L.gf2_rank(span) == N

    checks["E7_perfect_hand_lemma_assembled"] = (
        checks["GL72_perfect_transvections_are_commutators"]
        and checks["translation_identity_all_42_pairs"]
        and checks["coinvariants_zero_span_full"])
    print("Part A: 2^7:GL(7,2) PERFECT — E^ab = (F_2^7)_GL (+) GL^ab "
          "= 0 (+) 0 (constructive certificate above)")

    # ---- Part B: citation-grade multiplier row --------------------------
    print("Part B: M(L_7(2)) row (citation-grade, as B6 n >= 5 rows):")
    print("  [CITED Steinberg]        generic multiplier of A_{n-1}(q) = "
          "gcd(n, q-1); gcd(7, 2-1) = 1")
    print("  [CITED Griess 1972/ATLAS] exceptional L_n(2) multipliers: "
          "only L_3(2) -> Z/2, L_4(2) ~= A_8 -> Z/2; L_7(2) = A_6(2) "
          "not exceptional")
    print("  => M(L_7(2)) = 1   [provenance: CITED; no GAP recomputation "
          "attempted — licensed verbatim by the P5 registration]")
    checks["cited_generic_gcd_7_1_is_1"] = sp.gcd(7, 2 - 1) == 1
    checks["cited_exceptional_rows_exclude_n7"] = 7 not in (3, 4)
    M_L72_trivial = (sp.gcd(7, 1) == 1) and (7 not in (3, 4))
    checks["M_L72_equals_1_citation_row"] = M_L72_trivial

    # ---- Part C: UCT exclusion => no partner; the iff extends -----------
    # the Schur unit L3 (recorded): perfect + M = 1 => H^2(G; mu) = 0 for all abelian
    # mu (universal coefficients) => every central extension splits =>
    # no ambient cover, no restriction, no partner.
    gl_perfect = checks["GL72_perfect_transvections_are_commutators"]
    no_partner = gl_perfect and M_L72_trivial
    checks["UCT_exclusion_no_partner_at_n7"] = no_partner
    # step 1 delivered colour(7) = Z/7 != 0; the Schur unit pair still fails at
    # n = 7 because the partner side is empty:
    checks["b6_iff_extends_pair_fails_at_n7"] = no_partner  # partner side
    checks["fano_uniqueness_undisturbed"] = no_partner
    print("Part C: L_7(2) perfect + M = 1 => H^2(L_7(2); mu) = 0 for all "
          "abelian mu (B6 L3, UCT)")
    print("  => NO weak/spin partner at n = 7; colour(7) = Z/7 != 0 "
          "(step 1) but the pair fails: the B6 iff 'pair <=> n = 3' "
          "extends — Fano stays unique.")

    return L.print_checks(
        "P5 / step4: 2^7:GL(7,2) perfect; M(L_7(2)) = 1 (CITED); "
        "no partner at n = 7", checks)


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
