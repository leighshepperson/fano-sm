#!/usr/bin/env python3
"""the selector unit twin -- Claim 3 (clean form): the Frobenius C5 of GL(5,2) is NOT
isolated -- an explicit conjugator carries it inside a cyclic C15.

What is verified exactly:
  (i)   |GL(5,2)| = 9999360 and v_5(|GL(5,2)|) = 1, so a Sylow
        5-subgroup is C5 and ALL order-5 subgroups are conjugate;
  (ii)  c = diag(companion of x^4+x^3+1, 1) has order 15: <c> = C15 in
        GL(5,2); c^3 generates its unique C5;
  (iii) explicit g in GL(5,2) with g F g^{-1} = c^3 (cyclic-vector method:
        both F and c^3 are cyclic with minimal polynomial x^5 + 1 over F_2);
        hence g <F> g^{-1} <= <c>, i.e. the transporter Hom-set
        Hom(<F>, <c>) = {h : h<F>h^{-1} <= <c>} is NON-EMPTY;
  (iv)  <c> is a non-Singer object: 15 divides neither 31 = |Sigma| nor
        155 = |F155|, so <c> embeds in no conjugate of the Singer tower;
        the C5 complement of Sigma therefore has a Hom-set connection to a
        non-Singer object -- the PG(3,2) isolation-failure pattern
        reproduced at PG(4,2) level (clean formulation).

NOT reconstructed blind: the investigation's exact transporter-category bookkeeping
(object list, coefficient functor) at PG(4,2); only the clean statement the
spec designates as the fallback is certified here.
"""
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from lib_family_selector_twin import (Reporter, singer_pipeline, companion_matrix, gmatvec,
                   gmul, ginv, gorder, gpow, geye, grank, gclosure)


def cyclic_vector(M, n):
    """v with {v, Mv, ..., M^{n-1}v} a basis of F_2^n, or None."""
    for v in range(1, 1 << n):
        rows_as_cols = []
        w = v
        for _ in range(n):
            rows_as_cols.append(w)
            w = gmatvec(M, w)
        # rank of the n vectors
        if grank(rows_as_cols, n) == n:
            return v
    return None


def basis_matrix(M, v, n):
    """Matrix whose j-th column is M^j v."""
    cols = []
    w = v
    for _ in range(n):
        cols.append(w)
        w = gmatvec(M, w)
    return tuple(sum(((cols[j] >> i) & 1) << j for j in range(n))
                 for i in range(n))


def main():
    rep = Reporter()
    log = []
    P = singer_pipeline(5, checks=log)
    for name, ok in log:
        rep.check("pipeline: " + name, ok)
    F = P["F"]

    # (i) Sylow arithmetic, exact
    order = 1
    for i in range(5):
        order *= (1 << 5) - (1 << i)
    v5 = 0
    o = order
    while o % 5 == 0:
        o //= 5
        v5 += 1
    rep.check("|GL(5,2)| = prod(2^5 - 2^i) = %d = 9999360" % order,
              order == 9999360)
    rep.check("v_5(|GL(5,2)|) = %d = 1 => Sylow-5 = C5, all C5 conjugate"
              % v5, v5 == 1)

    # (ii) C15 from the GL(4,2) Singer block
    c4 = companion_matrix(0b11001)          # x^4 + x^3 + 1, primitive
    rep.check("companion(x^4+x^3+1) has order 15 in GL(4,2)",
              gorder(c4) == 15)
    c = tuple(list(c4) + [1 << 4])          # block diag(c4, 1) in GL(5,2)
    rep.check("c = diag(Singer_15, 1) has order 15 in GL(5,2)",
              gorder(c) == 15)
    c3 = gpow(c, 3)
    rep.check("c^3 has order 5", gorder(c3) == 5)

    # (iii) explicit conjugator by matching cyclic bases
    w = cyclic_vector(F, 5)
    u = cyclic_vector(c3, 5)
    rep.check("F and c^3 are both cyclic (explicit cyclic vectors found: "
              "w=%s, u=%s)" % (w, u), w is not None and u is not None)
    BF = basis_matrix(F, w, 5)
    Bc = basis_matrix(c3, u, 5)
    rep.check("cyclic bases invertible",
              ginv(BF) is not None and ginv(Bc) is not None)
    g = gmul(Bc, ginv(BF))
    rep.check("g invertible", ginv(g) is not None)
    conj = gmul(gmul(g, F), ginv(g))
    rep.check("EXPLICIT WITNESS: g F g^{-1} = c^3 exactly", conj == c3)
    rep.check("hence g <F> g^{-1} = <c^3> <= <c>: Hom(<F>, <c>) nonempty "
              "in the transporter sense", conj == c3)
    # sanity: the conjugated subgroup really sits inside <c>
    C15 = gclosure([c])
    rep.check("<c> has 15 elements and contains g F^k g^{-1} for all k",
              len(C15) == 15 and all(gmul(gmul(g, gpow(F, k)), ginv(g))
                                     in C15 for k in range(5)))

    # (iv) <c> is not a Singer-tower object
    rep.check("15 does not divide 31 and does not divide 155: <c> = C15 "
              "embeds in no conjugate of Sigma = C31 or F155 = C31:C5 "
              "(Lagrange) => non-Singer object; C5 complement NOT isolated",
              31 % 15 != 0 and 155 % 15 != 0)

    ok = rep.finish()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
