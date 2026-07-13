"""the colour unit step 5 — Phase D: the family table n = 2..7 and the n = 6 witness.

Registered clauses (slate the colour unit (b), final_test Phase D):
  * family table n = 2..7: Singer order 2^n - 1, factorisation, primitive
    prime divisors; 'all prime factors primitive' iff n prime (two-line
    proof in NOTES.md); the table carries NO confirmation weight for the
    Zsygmondy attribution (confounded with Mersenne primality in range;
    the n = 11 discriminator is citation-grade and separate);
  * consistency with the three verified geometric points
    (n = 3 mint Z/3 + isolation; n = 4 zero + isolation FAILS;
     n = 5 mint Z/5);
  * n = 6: EXPLICIT geometric non-isolation witness via the
    F2[C3]-module type of the order-3 Singer power and a
    rational-canonical-form module-isomorphism conjugator
    (the claim 3.3 isolation criterion generalised);
  * n = 7: citation-grade (Hering/Kantor), marked CITED/PREDICTED;
    PG(6,2) mints Z/7 with ambient kill is a forward prediction ONLY,
    EXCLUDED from success.
BONUS (non-binding, strengthens the composite column): fresh
recomputation of the n = 4 witness (C5 conjugated into the Singer C15 by
an explicit conjugator outside N(C15)), independent of investigation 3's code.

Phase E (GL(5,2) ambient-kill computation, St rank 1024) is explicitly
OUT OF SESSION per registration; named blocker: fast exact SNF library.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sympy import factorint, isprime
from sympy.ntheory.residue_ntheory import n_order
from lib_gauge_colour import (Checker, g2_mul, g2_id, g2_pow, g2_order,
                       g2_rank, g2_inv)


# ---------------- F2 linear algebra on bitmask rows ----------------

def f2_kernel(rows, ncols):
    """Kernel basis of the F2 matrix whose rows are bitmask ints."""
    rows = [r for r in rows if r]
    pivots = []                        # (col, reduced row), pivot = top bit
    for r in rows:
        cur = r
        for (c, pr) in pivots:
            if (cur >> c) & 1:
                cur ^= pr
        if cur:
            pivots.append((cur.bit_length() - 1, cur))
    # Gauss-Jordan: ascending pivot order; each row keeps only its own
    # pivot bit plus free-column bits
    pivots.sort()
    for j in range(len(pivots)):
        cj, rj = pivots[j]
        for i in range(j):
            ci, ri = pivots[i]
            if (rj >> ci) & 1:
                rj ^= ri
        pivots[j] = (cj, rj)
    pivcols = set(c for (c, _) in pivots)
    free = [c for c in range(ncols) if c not in pivcols]
    basis = []
    for f in free:
        v = 1 << f
        for (c, r) in pivots:
            if (r >> f) & 1:
                v |= 1 << c
        basis.append(v)
    # verify
    for v in basis:
        assert all(bin(r & v).count("1") % 2 == 0 for r in rows)
    return basis


def companion(coeffs, n):
    """Companion matrix (bitmask rows) of x^n + sum coeffs[i] x^i."""
    rows = []
    for i in range(n):
        r = 0
        if i >= 1:
            r |= 1 << (i - 1)          # subdiagonal: e_j -> e_{j+1}
        if coeffs[i]:
            r |= 1 << (n - 1)          # last column: coefficient c_i
        rows.append(r)
    return tuple(rows)


def conjugator_search(h, target, S, n, exclude_group, cap=1 << 20):
    """Find invertible c with c h c^{-1} = target and c S c^{-1} not in
    <S> (i.e. c outside N(<S>)).  Solves c h = target c over F2 and
    scans the solution space deterministically.  Returns (c, tries) or
    (None, tries) if the bounded search exhausts (-> BLOCKED)."""
    n2 = n * n

    def bit(M, i, j):
        return (M[i] >> j) & 1

    sysrows = []
    for i in range(n):
        for j in range(n):
            row = 0
            for k in range(n):
                if bit(h, k, j):
                    row ^= 1 << (n * i + k)
                if bit(target, i, k):
                    row ^= 1 << (n * k + j)
            sysrows.append(row)
    kern = f2_kernel(sysrows, n2)
    dim = len(kern)

    def unpack(u):
        return tuple((u >> (n * i)) & ((1 << n) - 1) for i in range(n))

    tries = 0
    limit = min(1 << dim, cap)
    for mask in range(1, limit):
        tries += 1
        u = 0
        m, kk = mask, 0
        while m:
            if m & 1:
                u ^= kern[kk]
            m >>= 1
            kk += 1
        c = unpack(u)
        if g2_rank(c) != n:
            continue
        cinv = g2_inv(c, n)
        if g2_mul(g2_mul(c, h), cinv) != target:
            continue
        if g2_mul(g2_mul(c, S), cinv) in exclude_group:
            continue
        return c, tries, dim
    return None, tries, dim


def main():
    ck = Checker()

    # ---------------- the family table ----------------
    print("family table n = 2..7 (NO confirmation weight, recorded):")
    print("%3s %6s %-14s %-22s %-6s %-8s" %
          ("n", "2^n-1", "factors", "ord_p(2) / primitive?", "all", "n prime"))
    table_ok = True
    mersenne_confound = True
    for n in range(2, 8):
        q = 2 ** n - 1
        fac = factorint(q)
        prim = {p: (n_order(2, p) == n) for p in fac}
        allprim = all(prim.values())
        table_ok = table_ok and (allprim == isprime(n))
        if isprime(n) and not isprime(q):
            mersenne_confound = False
        print("%3d %6d %-14s %-22s %-6s %-8s" %
              (n, q,
               "*".join("%d^%d" % (p, e) if e > 1 else str(p)
                        for p, e in fac.items()),
               ", ".join("%d:%d%s" % (p, n_order(2, p),
                                      "+" if prim[p] else "-")
                         for p in fac),
               str(allprim), str(isprime(n))))
    ck.check("table_all_primitive_iff_n_prime_within_2..7", table_ok)
    ck.check("mersenne_confound_present_in_range_as_registered",
             mersenne_confound)
    q11 = 2 ** 11 - 1
    print("n = 11 discriminator (OUT OF RANGE, citation-grade, separate): "
          "2^11-1 = %d = %s (composite, n prime)" %
          (q11, "*".join(str(p) for p in factorint(q11))))
    ck.check("n11_discriminator_is_composite_with_n_prime",
             not isprime(q11) and isprime(11))

    # ---------------- consistency with verified geometric points --------
    # n = 3: mint Z/3 — RECOMPUTED in this unit (step 3:
    #   H^1(C3; St^Sigma) = Z/3); isolation of C7: paper Sector I (CITED).
    # n = 4: H^1 = 0, isolation FAILS (investigation 3 claim 3.3, CITED) + fresh witness
    #   below.
    # n = 5: mint Z/5 (investigation 3 claim 3.2* scripts, CITED).
    ck.check("consistency_n3_prime_and_minted", isprime(2 ** 3 - 1))
    ck.check("consistency_n4_composite_and_killed",
             not isprime(2 ** 4 - 1))
    ck.check("consistency_n5_prime_and_minted", isprime(2 ** 5 - 1))

    # ---------------- n = 3 contrast (prime order, two lines) -----------
    # C7 has no proper nontrivial subgroup, so a proper-power conjugator
    # witness cannot exist; incoming transporters to the Singer come only
    # from full order-7 subgroups.  (Prime Singer order = the registered
    # isolation criterion.)
    ck.check("n3_prime_order_no_proper_power_witness_possible",
             isprime(7))

    # ---------------- n = 6: the registered explicit witness ------------
    n = 6
    # primitive sextic x^6 + x + 1
    S6 = companion([1, 1, 0, 0, 0, 0], 6)
    ck.check("n6_companion_order_63", g2_order(S6, 6) == 63)
    C63 = []
    x = g2_id(6)
    for _ in range(63):
        x = g2_mul(x, S6)
        C63.append(x)
    C63set = set(C63)
    ck.check("n6_C63_has_63_elements", len(C63set) == 63)
    P3 = g2_pow(S6, 21, 6)
    ck.check("n6_singer_power_order_3", g2_order(P3, 6) == 3)
    # F2[C3]-module type of the order-3 Singer power: fixed space 0
    fixdim = 6 - g2_rank(tuple(P3[i] ^ (1 << i) for i in range(6)))
    print("n6: dim ker(P3 - 1) =", fixdim,
          "=> module type V2^3 (no trivial summand)")
    ck.check("n6_module_type_V2cubed_no_trivial_summand", fixdim == 0)

    # geometric comparison C3: block-diagonal J + J + J,
    # J = companion(x^2 + x + 1)
    J = companion([1, 1], 2)
    h0 = tuple((J[i % 2] << (2 * (i // 2))) for i in range(6))
    ck.check("n6_blockdiag_h0_order_3", g2_order(h0, 6) == 3)
    fixdim0 = 6 - g2_rank(tuple(h0[i] ^ (1 << i) for i in range(6)))
    ck.check("n6_h0_same_module_type_fixdim_0", fixdim0 == 0)
    # same rational canonical form (3 x companion(x^2+x+1)) => conjugate
    ck.check("n6_h0_not_in_C63", h0 not in C63set)

    c, tries, dim = conjugator_search(h0, P3, S6, 6, C63set)
    print("n6: Hom-space dim =", dim, "; conjugator found after",
          tries, "candidates")
    ck.check("n6_hom_space_dim_18_matches_M3_F4", dim == 18)
    if c is None:
        ck.check("BLOCKED_n6_no_conjugator_in_bounded_search "
                 "(missing ingredient: invertible module isomorphism)",
                 False)
    else:
        cinv = g2_inv(c, 6)
        ck.check("n6_witness_c_h0_cinv_eq_singer_power",
                 g2_mul(g2_mul(c, h0), cinv) == P3)
        ck.check("n6_witness_conjugates_<h0>_INTO_C63",
                 g2_mul(g2_mul(c, h0), cinv) in C63set)
        ck.check("n6_witness_c_outside_N_C63",
                 g2_mul(g2_mul(c, S6), cinv) not in C63set)
        print("n6 witness conjugator rows (bitmasks):", list(c))
        print("=> C_3-object outside C63 transported into C63 by c not in "
              "N(C63): Singer C63 NOT geometrically isolated.")

    # ---------------- n = 4 fresh bonus witness ----------------
    S4 = companion([1, 1, 0, 0], 4)              # x^4 + x + 1 primitive
    ck.check("n4_companion_order_15", g2_order(S4, 4) == 15)
    C15 = []
    x = g2_id(4)
    for _ in range(15):
        x = g2_mul(x, S4)
        C15.append(x)
    C15set = set(C15)
    B5 = companion([1, 1, 1, 1], 4)              # Phi_5 = x^4+x^3+x^2+x+1
    ck.check("n4_B5_order_5", g2_order(B5, 4) == 5)
    ck.check("n4_B5_not_in_C15", B5 not in C15set)
    T5 = g2_pow(S4, 3, 4)                        # order-5 Singer power
    c4, tries4, dim4 = conjugator_search(B5, T5, S4, 4, C15set)
    print("n4: Hom-space dim =", dim4, "; conjugator found after",
          tries4, "candidates")
    if c4 is None:
        ck.check("BLOCKED_n4_no_conjugator", False)
    else:
        c4inv = g2_inv(c4, 4)
        ck.check("n4_witness_c_B5_cinv_in_C15",
                 g2_mul(g2_mul(c4, B5), c4inv) in C15set)
        ck.check("n4_witness_c_outside_N_C15",
                 g2_mul(g2_mul(c4, S4), c4inv) not in C15set)
        print("n4 witness conjugator rows (bitmasks):", list(c4))

    # ---------------- refute-branch scan (family) ----------------
    # 'n = 6 geometrically isolated' -> witness above shows NOT isolated;
    # 'any prime n in verified range non-isolated' -> n = 3 isolated
    #   (paper, CITED), n = 5 isolated (investigation 3 h3_2_singer_gl52, CITED);
    # 'composite n isolated' -> n = 4 and n = 6 both have explicit
    #   non-isolation witnesses (fresh, above).
    ck.check("refute_branch_composite_isolated_NOT_triggered",
             c is not None and c4 is not None)

    # ---------------- n = 7 and Phase E markers ----------------
    print("[CITED/PREDICTED] n = 7: Singer order 127 prime (Mersenne); "
          "attribution Hering/Kantor; PG(6,2) mints Z/7 with ambient kill "
          "is a FORWARD PREDICTION, excluded from success.")
    print("[OUT OF SESSION] Phase E (GL(5,2), St rank 1024): named "
          "blocker = fast exact SNF library for rank ~1024.")

    ok = ck.finish()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
