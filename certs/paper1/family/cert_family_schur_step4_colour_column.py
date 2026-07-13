#!/usr/bin/env python3
"""the Schur unit Step 4 — the colour column, recomputed FROM SCRATCH (fresh code,
no imports from lib_family / paper certs).

For n = 3, 4, 5 (ambient L_n(2), geometry PG(n-1, 2)):
  * point-hyperplane incidence graph; boundary map; cycle lattice M;
  * Singer cycle acts freely; edge orbits; Singer-fixed sublattice
    M^Sigma = zero-sum lattice on the orbit space (saturated, verified
    by SNF);
  * Frobenius (Galois) action on the orbit space; A on M^Sigma;
  * colour(n) := H^1(Gal; M^Sigma) = ker(Norm)/im(A - 1) by exact integer
    linear algebra (Smith normal form; no floats).

Registered expectations (VERIFIED colour entries only):
    n = 3  ->  Z/3     (Fano mu_3; M^Sigma ~= Z[zeta_3], Frobenius = x zeta_3)
    n = 4  ->  0
    n = 5  ->  Z/5     (single copy, SNF collapse, free rank 0)
All other n: OPEN and UNUSED (n = 7 DESCOPED: missing ingredient is the
Mersenne-prime Singer isolation lemma for C_127 — separate registration).

Exact arithmetic only (python ints + sympy Matrix over ZZ/QQ).
"""
import itertools
import sys

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                          ("  -- " + detail) if detail else ""))


# ------------------------------------------------------- GF(2) machinery ---
def popparity(x):
    return bin(x).count("1") & 1


def matvec(M, v, n):
    """M: list of n row-bitmasks; v: column-vector bitmask (bit i = coord i).
    Returns bitmask of M @ v over F2."""
    w = 0
    for i in range(n):
        if popparity(M[i] & v):
            w |= 1 << i
    return w


def vecmat(w, M, n):
    """Row vector w times M over F2 (for covector/hyperplane transport)."""
    out = 0
    for i in range(n):
        if (w >> i) & 1:
            out ^= M[i]
    return out


def mat_mul(A, B, n):
    return [vecmat(A[i], B, n) for i in range(n)]


def mat_eye(n):
    return [1 << i for i in range(n)]


def mat_inv(M, n):
    A = [(M[i] << n) | (1 << i) for i in range(n)]  # [M | I] row-augmented
    r = 0
    for c in range(n):                    # left-block columns in order
        cb = n + c
        piv = next((i for i in range(r, n) if (A[i] >> cb) & 1), None)
        if piv is None:
            raise ValueError("singular")
        A[r], A[piv] = A[piv], A[r]
        for i in range(n):
            if i != r and (A[i] >> cb) & 1:
                A[i] ^= A[r]
        r += 1
    return [A[i] & ((1 << n) - 1) for i in range(n)]


def companion(poly_bits, n):
    """Companion matrix of x^n + ... (poly_bits has bit n set) acting on
    basis 1, x, ..., x^{n-1}: multiplication by x."""
    low = poly_bits & ((1 << n) - 1)
    rows = []
    for i in range(n):
        r = 0
        if i >= 1:
            r |= 1 << (i - 1)          # x * x^{i-1} contributes x^i
        if (low >> i) & 1:
            r |= 1 << (n - 1)          # x * x^{n-1} = poly tail
        rows.append(r)
    return rows


def gf_mul(a, b, poly_bits, n):
    res = 0
    while b:
        if b & 1:
            res ^= a
        b >>= 1
        a <<= 1
        if a >> n:
            a ^= poly_bits
    return res


def frobenius_matrix(poly_bits, n):
    """F2-linear matrix of x -> x^2 on basis 1, x, ..., x^{n-1}."""
    cols = []
    for i in range(n):
        e = 1 << i
        cols.append(gf_mul(e, e, poly_bits, n))
    rows = []
    for i in range(n):
        r = 0
        for j in range(n):
            if (cols[j] >> i) & 1:
                r |= 1 << j
        rows.append(r)
    return rows


def mat_order(M, n):
    I = mat_eye(n)
    X, k = M, 1
    while X != I:
        X = mat_mul(X, M, n)
        k += 1
    return k


# ------------------------------------------------ integer linear algebra ---
def integer_kernel_basis(N):
    """Columns of returned matrix form a Z-basis of {x in Z^r : N x = 0}
    (automatically saturated).  Unimodular column reduction with transform."""
    N = sp.Matrix(N)
    m, r = N.shape
    T = sp.eye(r)
    row = 0
    c0 = 0
    for row in range(m):
        # eliminate among columns c0..r-1 on this row
        while True:
            nz = [j for j in range(c0, r) if N[row, j] != 0]
            if len(nz) <= 1:
                break
            j0 = min(nz, key=lambda j: abs(N[row, j]))
            for j in nz:
                if j == j0:
                    continue
                q = N[row, j] // N[row, j0]
                if q:
                    N[:, j] -= q * N[:, j0]
                    T[:, j] -= q * T[:, j0]
        nz = [j for j in range(c0, r) if N[row, j] != 0]
        if nz:
            j = nz[0]
            if j != c0:
                N.col_swap(j, c0)
                T.col_swap(j, c0)
            c0 += 1
    return T[:, c0:]  # columns spanning the kernel lattice


def h1_cyclic(A, m):
    """H^1(C_m; L) for the C_m-lattice L = Z^r with generator acting by the
    integer matrix A (A^m = 1): ker(Norm)/im(A-1).
    Returns (torsion_invariants, free_rank)."""
    A = sp.Matrix(A)
    r = A.shape[0]
    assert A ** m == sp.eye(r)
    N = sp.zeros(r, r)
    X = sp.eye(r)
    for _ in range(m):
        N += X
        X = A * X
    K = integer_kernel_basis(N)              # r x k, basis of ker N
    k = K.shape[1]
    if k == 0:
        return [], 0
    rel = (A - sp.eye(r))                     # image generators in Z^r
    # coordinates of (A-1)e_j in the kernel basis (must be integral)
    coords = K.solve(rel) if K.is_square else None
    if coords is None:
        aug = K.row_join(rel)
        # solve K y = rel column-wise via least squares over QQ (exact)
        coords = (K.T * K).inv() * K.T * rel
    assert K * coords == rel, "im(A-1) not inside ker(Norm)?"
    assert all(x.is_integer for x in coords), "non-integral coordinates"
    snf = smith_normal_form(sp.Matrix(coords))
    diag = [snf[i, i] for i in range(min(snf.shape))]
    diag = [abs(d) for d in diag if d != 0]
    rank_rel = len(diag)
    tors = [d for d in diag if d != 1]
    free_rank = k - rank_rel
    return tors, free_rank


def perm_cycles(perm):
    n = len(perm)
    seen, cyc = set(), []
    for i in range(n):
        if i in seen:
            continue
        c, j = 0, i
        while j not in seen:
            seen.add(j)
            j = perm[j]
            c += 1
        cyc.append(c)
    return sorted(cyc)


# ----------------------------------------------------------- the pipeline --
def colour_of(n, poly_bits, expect_orbits):
    tag = "n%d_PG%d2" % (n, n - 1)
    npts = 2 ** n - 1
    deg = 2 ** (n - 1) - 1
    points = list(range(1, 2 ** n))
    hypers = list(range(1, 2 ** n))
    edges = [(v, f) for v in points for f in hypers
             if not popparity(v & f)]
    check(tag + "_graph_shape",
          len(edges) == npts * deg and
          all(sum(1 for f in hypers if not popparity(v & f)) == deg
              for v in points),
          "%d+%d vertices, %d edges, degree %d"
          % (npts, npts, len(edges), deg))

    # connectivity
    adj = {}
    for v, f in edges:
        adj.setdefault(("p", v), []).append(("h", f))
        adj.setdefault(("h", f), []).append(("p", v))
    seen = {("p", points[0])}
    stack = [("p", points[0])]
    while stack:
        x = stack.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                stack.append(y)
    check(tag + "_connected", len(seen) == 2 * npts)

    # boundary rank over Q (exact)
    pidx = {v: i for i, v in enumerate(points)}
    hidx = {f: npts + i for i, f in enumerate(hypers)}
    bd = sp.zeros(2 * npts, len(edges))
    for j, (v, f) in enumerate(edges):
        bd[pidx[v], j] = -1
        bd[hidx[f], j] = 1
    from sympy.polys.matrices import DomainMatrix
    from sympy import QQ
    dm = DomainMatrix.from_Matrix(bd).convert_to(QQ)
    rk = dm.rank()
    check(tag + "_cycle_lattice_rank",
          rk == 2 * npts - 1 and len(edges) - rk ==
          len(edges) - (2 * npts - 1),
          "rank d = %d, rank M = %d" % (rk, len(edges) - rk))

    # Singer + Frobenius, incidence-preserving; free Singer action
    S = companion(poly_bits, n)
    F = frobenius_matrix(poly_bits, n)
    check(tag + "_singer_frobenius_orders",
          mat_order(S, n) == npts and mat_order(F, n) == n)

    def graph_maps(M):
        Mi = mat_inv(M, n)
        pmap = {v: matvec(M, v, n) for v in points}
        hmap = {f: vecmat(f, Mi, n) for f in hypers}
        return pmap, hmap

    okinc = True
    for M in (S, F):
        pmap, hmap = graph_maps(M)
        for (v, f) in edges:
            if popparity(pmap[v] & hmap[f]):
                okinc = False
    check(tag + "_actions_preserve_incidence", okinc)

    pmapS, hmapS = graph_maps(S)
    Xp = mat_eye(n)
    free = True
    for k in range(1, npts):
        Xp = mat_mul(S, Xp, n)
        if any(matvec(Xp, v, n) == v for v in points):
            free = False
    check(tag + "_singer_free", free)

    # edge orbits under Singer
    orb_of, orbits = {}, []
    for e in edges:
        if e in orb_of:
            continue
        o, cur = [], e
        while cur not in orb_of:
            orb_of[cur] = len(orbits)
            o.append(cur)
            cur = (pmapS[cur[0]], hmapS[cur[1]])
        orbits.append(o)
    m = len(orbits)
    check(tag + "_edge_orbit_count", m == expect_orbits and
          all(len(o) == npts for o in orbits),
          "%d free orbits of size %d" % (m, npts))
    covers = all(sorted(p for p, _ in o) == points and
                 sorted(h for _, h in o) == hypers for o in orbits)
    check(tag + "_orbit_sums_map_to_H_minus_P", covers,
          "every orbit covers each point once and each hyperplane once "
          "=> d(orbit-sum) = H - P != 0 => M^Sigma = zero-sum lattice, "
          "rank %d" % (m - 1))

    # saturation of M^Sigma inside Z^edges: SNF of embedded basis
    basis = sp.zeros(len(edges), m - 1)
    eidx = {e: j for j, e in enumerate(edges)}
    for i in range(m - 1):
        for e in orbits[i]:
            basis[eidx[e], i] += 1
        for e in orbits[m - 1]:
            basis[eidx[e], i] -= 1
    snf = smith_normal_form(basis)
    inv_facs = sorted(abs(snf[i, i]) for i in range(m - 1))
    check(tag + "_MSigma_saturated", inv_facs == [1] * (m - 1),
          "SNF invariant factors of the embedded basis: %s" % inv_facs)

    # Frobenius permutation of the orbit space
    pmapF, hmapF = graph_maps(F)
    perm = []
    for o in orbits:
        imgs = {orb_of[(pmapF[v], hmapF[f])] for (v, f) in o}
        assert len(imgs) == 1
        perm.append(imgs.pop())
    check(tag + "_frobenius_permutes_orbits", sorted(perm) == list(range(m)),
          "cycle type %s" % (perm_cycles(perm),))

    # A on the zero-sum lattice in basis b_i = e_i - e_{m-1}
    A = sp.zeros(m - 1, m - 1)
    for i in range(m - 1):
        if perm[i] != m - 1:
            A[perm[i], i] += 1
        if perm[m - 1] != m - 1:
            A[perm[m - 1], i] -= 1
    tors, freerk = h1_cyclic(A, n)
    return A, tors, freerk, perm


def main():
    # ---------------- n = 3 : PG(2,2), Fano, Gal = C_3 ----------------------
    A3, tors3, free3, perm3 = colour_of(3, 0b1011, 3)
    check("n3_colour_Z3", tors3 == [3] and free3 == 0,
          "H^1(C_3; M^Sigma) = %s, free rank %d"
          % (tors3 or "0", free3))
    x = sp.Symbol("x")
    phi3_zero = (A3 ** 2 + A3 + sp.eye(2)).is_zero_matrix
    check("n3_MSigma_is_Zzeta3_frobenius_zeta3",
          phi3_zero and A3 != sp.eye(2),
          "Phi_3(A) = 0 on rank-2 M^Sigma and A != 1: M^Sigma ~= Z[zeta_3], "
          "Frobenius = x zeta_3 (the Sector-I colour module); "
          "H^1 = Z[zeta_3]/(1 - zeta_3) = Z/3 = mu_3")

    # ---------------- n = 4 : PG(3,2), Gal = C_4 ---------------------------
    A4, tors4, free4, perm4 = colour_of(4, 0b10011, 7)
    check("n4_colour_zero", tors4 == [] and free4 == 0,
          "H^1(C_4; M^Sigma) = 0 (free rank 0, no torsion)")

    # ---------------- n = 5 : PG(4,2), Gal = C_5 ---------------------------
    A5, tors5, free5, perm5 = colour_of(5, 0b100101, 15)
    check("n5_colour_Z5_single_copy", tors5 == [5] and free5 == 0,
          "H^1(C_5; M^Sigma) = Z/5 (SINGLE copy: SNF collapse), free rank 0")
    # isotypic bookkeeping for the collapse statement
    fix_rank = 14 - sp.Matrix(A5 - sp.eye(14)).rank()
    phi5 = A5 ** 4 + A5 ** 3 + A5 ** 2 + A5 + sp.eye(14)
    phi5_rank = 14 - sp.Matrix(phi5).rank()
    check("n5_isotypic_split_2_plus_12",
          fix_rank == 2 and phi5_rank == 12,
          "fixed part rank 2, Phi_5-part rank 12 = Z[zeta_5]-rank 3: "
          "three isotypic copies collapse to a single Z/5")

    print()
    print("colour column (VERIFIED entries): n=3 -> Z/3, n=4 -> 0, "
          "n=5 -> Z/5")
    print("DESCOPED: n = 7 row (missing ingredient: Mersenne-prime Singer")
    print("  isolation lemma for C_127; separate future registration).")
    print("OPEN/UNUSED: n = 2, n = 6 colour rows.")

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
