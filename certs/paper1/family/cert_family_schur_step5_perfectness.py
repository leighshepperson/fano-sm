#!/usr/bin/env python3
"""the Schur unit Step 5 — perfectness of E_n = 2^n : GL(n,2) for n = 3..8,
constructive certificate (+ n = 2 boundary).

Hand proof (3 lines, recorded in NOTES.md):
  (1) Steinberg commutator identity t_ik = [t_ij, t_jk] (i,j,k distinct,
      possible iff n >= 3) puts every elementary transvection in [E,E];
      Gaussian elimination writes every g in GL(n,2) as a product of
      elementary transvections (row swaps = three transvections), so the
      whole Levi GL(n,2) lies in [E,E].
  (2) (e_i, 1) = [(0, t_ij), (e_j, 1)] puts every translation in [E,E].
  (3) E_n = <transvections, translations>, so E_n = [E_n, E_n].  QED
  n = 2 boundary: GL(2,2) ~= S3 is not perfect; E_2 ~= S4 has
  abelianisation Z/2.

This certificate verifies each ingredient constructively and exactly:
  * the Steinberg identity for ALL distinct triples (i,j,k), n = 3..8,
    as a literal commutator identity inside E_n;
  * the translation identity for all i != j, n = 3..8, inside E_n;
  * the Gaussian factorization: explicit transvection factorizations
    reproduced for the identity, the reversal permutation, and 40
    deterministic pseudorandom elements of GL(n,2) per n;
  * generation of E_n: 10 random elements (v, g) rebuilt literally from
    translation and transvection generators;
  * independent brute-force cross-check at n = 3: the closure of sampled
    commutators of E_3 (order 1344) is all of E_3;
  * n = 2 boundary: closure of ALL commutators of E_2 (order 24) has
    order 12: abelianisation Z/2 != 1, not perfect.

Convention: semidirect product V:G with (v, A)(w, B) = (v + A w, A B).
Exact F2 arithmetic on bitmask integers.  Re-runnable.
"""
import random
import sys

CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                          ("  -- " + detail) if detail else ""))


# ------------------------------------------------------------ F2 matrices --
def popparity(x):
    return bin(x).count("1") & 1


def matvec(M, v, n):
    w = 0
    for i in range(n):
        if popparity(M[i] & v):
            w |= 1 << i
    return w


def vecmat(w, M, n):
    out = 0
    for i in range(n):
        if (w >> i) & 1:
            out ^= M[i]
    return out


def mat_mul(A, B, n):
    return tuple(vecmat(A[i], B, n) for i in range(n))


def mat_eye(n):
    return tuple(1 << i for i in range(n))


def transvection(i, j, n):
    """t_ij = I + E_ij: adds coordinate j to coordinate i (column action)."""
    rows = list(mat_eye(n))
    rows[i] |= 1 << j
    return tuple(rows)


def is_invertible(M, n):
    A = list(M)
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, n) if (A[i] >> c) & 1), None)
        if piv is None:
            return False
        A[r], A[piv] = A[piv], A[r]
        for i in range(n):
            if i != r and (A[i] >> c) & 1:
                A[i] ^= A[r]
        r += 1
    return True


def gauss_factor(M, n):
    """Return a list of (i, j) with  M = product of t_ij's (left to right).
    Row swaps are expanded as three transvections."""
    A = list(M)
    ops = []          # left-multiplications applied, in order

    def lmul(i, j):    # apply t_ij on the left: row_i += row_j
        A[i] ^= A[j]
        ops.append((i, j))

    for c in range(n):
        piv = next((i for i in range(c, n) if (A[i] >> c) & 1), None)
        assert piv is not None, "singular"
        if piv != c:
            # swap rows c, piv = t_{c,piv} t_{piv,c} t_{c,piv}
            lmul(c, piv)
            lmul(piv, c)
            lmul(c, piv)
        for i in range(n):
            if i != c and (A[i] >> c) & 1:
                lmul(i, c)
    assert tuple(A) == mat_eye(n)
    # ops_m ... ops_1 M = I  =>  M = t(ops_1) t(ops_2) ... t(ops_m)
    return list(ops)


# ------------------------------------------------------- semidirect E_n ----
def e_mul(x, y, n):
    (v, A), (w, B) = x, y
    return (v ^ matvec(A, w, n), mat_mul(A, B, n))


def e_inv(x, n):
    v, A = x
    # A^-1 by Gauss; then (v,A)^-1 = (A^-1 v, A^-1)
    Ai = list(mat_eye(n))
    B = list(A)
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, n) if (B[i] >> c) & 1), None)
        B[r], B[piv] = B[piv], B[r]
        Ai[r], Ai[piv] = Ai[piv], Ai[r]
        for i in range(n):
            if i != r and (B[i] >> c) & 1:
                B[i] ^= B[r]
                Ai[i] ^= Ai[r]
        r += 1
    Ai = tuple(Ai)
    return (matvec(Ai, v, n), Ai)


def comm(x, y, n):
    return e_mul(e_mul(x, y, n), e_inv(e_mul(y, x, n), n), n)


def closure(gens, n):
    seen = set(gens)
    frontier = list(gens)
    while frontier:
        nxt = []
        for a in frontier:
            for b in list(seen):
                for c in (e_mul(a, b, n), e_mul(b, a, n)):
                    if c not in seen:
                        seen.add(c)
                        nxt.append(c)
        frontier = nxt
    return seen


def random_gl(n, rng):
    while True:
        M = tuple(rng.getrandbits(n) for _ in range(n))
        if is_invertible(M, n):
            return M


def main():
    rng = random.Random(20260711)

    for n in range(3, 9):
        I = mat_eye(n)
        eI = (0, I)

        # (1) Steinberg identity inside E_n, all distinct triples
        ok1 = True
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    if len({i, j, k}) != 3:
                        continue
                    lhs = (0, transvection(i, k, n))
                    rhs = comm((0, transvection(i, j, n)),
                               (0, transvection(j, k, n)), n)
                    if lhs != rhs:
                        ok1 = False
        check("n%d_steinberg_t_ik_eq_comm_tij_tjk" % n, ok1,
              "all %d distinct triples" % (n * (n - 1) * (n - 2)))

        # (2) translations are commutators inside E_n
        ok2 = True
        for i in range(n):
            for j in range(n):
                if i == j:
                    continue
                lhs = (1 << i, I)
                rhs = comm((0, transvection(i, j, n)), (1 << j, I), n)
                if lhs != rhs:
                    ok2 = False
        check("n%d_translations_are_commutators" % n, ok2,
              "(e_i,1) = [(0,t_ij),(e_j,1)] for all i != j")

        # (3) Gaussian factorization into transvections
        tests = [I, tuple(1 << (n - 1 - i) for i in range(n))]
        tests += [random_gl(n, rng) for _ in range(40)]
        ok3 = True
        nfac = 0
        for M in tests:
            ops = gauss_factor(M, n)
            nfac = max(nfac, len(ops))
            P = I
            for (i, j) in ops:
                P = mat_mul(P, transvection(i, j, n), n)
            if P != M:
                ok3 = False
        check("n%d_gauss_transvection_factorization" % n, ok3,
              "identity + reversal permutation + 40 pseudorandom elements; "
              "max factorization length %d" % nfac)

        # (4) generation of E_n from translations + transvections
        ok4 = True
        for _ in range(10):
            v = rng.getrandbits(n)
            g = random_gl(n, rng)
            target = (v, g)
            prod = eI
            for i in range(n):
                if (v >> i) & 1:
                    prod = e_mul(prod, (1 << i, I), n)
            for (i, j) in gauss_factor(g, n):
                prod = e_mul(prod, (0, transvection(i, j, n)), n)
            if prod != target:
                ok4 = False
        check("n%d_generation_translations_transvections" % n, ok4,
              "(v,g) = prod of (e_i,1) times transvection factorization")

        conclusion = ok1 and ok2 and ok3 and ok4
        check("n%d_E_perfect_constructive" % n, conclusion,
              "every generator of E_%d is a literal commutator "
              "=> E_%d = [E_%d, E_%d]" % (n, n, n, n))

    # ---- independent brute-force cross-check at n = 3 ----------------------
    n = 3
    I = mat_eye(n)
    els = []
    for bits in range(2 ** 9):
        M = (bits & 7, (bits >> 3) & 7, (bits >> 6) & 7)
        if is_invertible(M, n):
            for v in range(8):
                els.append((v, M))
    check("n3_order_1344", len(els) == 1344)
    sample = rng.sample(els, 60)
    comms = {comm(a, b, n) for a in sample for b in sample}
    D = closure(comms, n)
    check("n3_bruteforce_derived_subgroup_is_E3", len(D) == 1344,
          "closure of sampled commutators has order %d = |E_3| "
          "(so [E,E] = E independently of the constructive route)" % len(D))

    # ---- n = 2 boundary -----------------------------------------------------
    n = 2
    els2 = []
    for bits in range(2 ** 4):
        M = (bits & 3, (bits >> 2) & 3)
        if is_invertible(M, n):
            for v in range(4):
                els2.append((v, M))
    comms2 = {comm(a, b, n) for a in els2 for b in els2}
    D2 = closure(comms2, n)
    check("n2_boundary_E2_not_perfect",
          len(els2) == 24 and len(D2) == 12,
          "|E_2| = 24 (E_2 ~= S4), [E_2,E_2] has order 12, "
          "abelianisation Z/2 != 1: the Steinberg identity needs a third "
          "index — boundary recorded")

    n_fail = sum(1 for _, ok_ in CHECKS if not ok_)
    print()
    print("checks passed: %d / %d" % (len(CHECKS) - n_fail, len(CHECKS)))
    if n_fail == 0:
        print("ALL_CHECKS_PASSED")
    else:
        print("CHECKS_FAILED")
        sys.exit(1)


if __name__ == "__main__":
    main()
