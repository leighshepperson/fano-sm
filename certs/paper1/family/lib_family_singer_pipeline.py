"""ADVERSARIAL TWIN (investigation 3) -- Singer fixed-sector pipeline, written fresh.

One pipeline, run identically on PG(d-1,2) for d = 3, 4, 5 (twin tasks 1-3).
Written against the status board statements only; no code from lib_family.py / h3_*.py.

Construction (direct analogue of the Heawood construction, as registered):
  * points  = nonzero vectors of F_2^d      (identified with F_{2^d}^*)
  * hyperplanes = nonzero functionals; incidence f(p) = 0
  * bipartite point-hyperplane incidence graph; M = cycle lattice = ker(boundary)
  * Singer Sigma = C_{2^d-1}: multiplication by x on F_{2^d} = F_2[x]/(fpoly)
    acting on points as p -> s.p and on functionals as f -> f.s^{-1}
  * Frobenius phi: v -> v^2, normalises Sigma (phi s phi^{-1} = s^2)
  * M^Sigma = Sigma-fixed sublattice of M; C_dg = <phi> acts on M^Sigma
  * H^1(C_dg; M^Sigma) = ker(1 + S + ... + S^{dg-1}) / im(S - 1), exact SNF
"""

from independent_family_intlinalg import (
    g2_identity, g2_mul, g2_pow, g2_inv, g2_apply, g2_row_apply, g2_minpoly,
    p2_mulmod, p2_powmod, p2_irreducible, mult_order,
    int_identity, int_matmul, int_matadd, int_matsub, int_matpow, int_mat_eq,
    integer_kernel, solve_int, cokernel_structure, smith_normal_form,
    snf_diagonal, rational_rank, rational_minpoly,
)


def field_matrices(d, fpoly):
    """Return (s, phi): multiplication-by-x and Frobenius as GF(2) matrices
    in the power basis {1, x, ..., x^{d-1}} of F_2[x]/(fpoly)."""
    assert fpoly.bit_length() - 1 == d
    assert p2_irreducible(fpoly), "field polynomial must be irreducible"
    q = (1 << d) - 1
    assert mult_order(2, fpoly, q) == q, "x must be primitive (single Singer orbit)"

    def from_cols(cols):
        rows = [0] * d
        for j, col in enumerate(cols):
            for i in range(d):
                if (col >> i) & 1:
                    rows[i] |= 1 << j
        return tuple(rows)

    s = from_cols([p2_mulmod(2, 1 << j, fpoly) for j in range(d)])
    phi = from_cols([p2_powmod(1 << j, 2, fpoly) for j in range(d)])
    return s, phi


def h1_cyclic(S, order):
    """H^1(C_order; L) for L = Z^r with generator acting by integer matrix S,
    S^order = 1: ker(N)/im(S-1) by exact integer SNF.
    Returns (torsion_invariant_factors, free_rank, r_kerN)."""
    r = len(S)
    Ident = int_identity(r)
    assert int_mat_eq(int_matpow(S, order), Ident), "S^order != 1"
    N = [[0] * r for _ in range(r)]
    for e in range(order):
        N = int_matadd(N, int_matpow(S, e))
    K = integer_kernel(N)                      # r x k, saturated
    k = len(K[0]) if K and K[0] else 0
    SmI = int_matsub(S, Ident)
    # sanity: N (S - 1) = 0
    assert all(all(v == 0 for v in row) for row in int_matmul(N, SmI))
    if k == 0:
        # im(S-1) must be 0 too for H^1 to be 0; but ker N = 0 => H^1 = 0
        return [], 0, 0
    C = solve_int(K, SmI)                      # k x r coords of im(S-1) in K
    tors, free = cokernel_structure(C, k)
    return tors, free, k


def run_pg(d, fpoly, verbose=True):
    """Full pipeline for PG(d-1,2). Returns results dict."""
    q = (1 << d) - 1
    s, phi = field_matrices(d, fpoly)
    s_inv, phi_inv = g2_inv(s), g2_inv(phi)
    Ident = g2_identity(d)

    # -- Frobenius normalises Singer: phi s phi^{-1} = s^2, phi^d = 1
    assert g2_mul(g2_mul(phi, s), phi_inv) == g2_mul(s, s)
    assert g2_pow(phi, d) == Ident
    assert phi != Ident and g2_pow(s, q) == Ident and s != Ident

    # -- geometry
    points = list(range(1, 1 << d))
    hyps = list(range(1, 1 << d))
    edges = [(p, f) for p in points for f in hyps
             if (p & f).bit_count() % 2 == 0]
    E, NP = len(edges), len(points)
    V = 2 * NP
    eidx = {e: i for i, e in enumerate(edges)}

    def act(M, Minv, e):
        p, f = e
        return (g2_apply(M, p), g2_row_apply(f, Minv))

    # incidence preserved
    for e in edges[:50]:
        assert act(s, s_inv, e) in eidx and act(phi, phi_inv, e) in eidx

    # -- connectivity => Betti = E - V + 1
    adj = {v: [] for v in range(V)}
    for (p, f) in edges:
        a, b = p - 1, NP + f - 1
        adj[a].append(b)
        adj[b].append(a)
    seen, stack = {0}, [0]
    while stack:
        v = stack.pop()
        for w in adj[v]:
            if w not in seen:
                seen.add(w)
                stack.append(w)
    assert len(seen) == V, "incidence graph not connected"
    betti = E - V + 1

    # -- Singer orbits on edges (all free => orbit sums are a Z-basis of fixed lattice)
    orbit_of, orbits = {}, []
    for e in edges:
        if e in orbit_of:
            continue
        o, cur = [], e
        oid = len(orbits)
        while cur not in orbit_of:
            orbit_of[cur] = oid
            o.append(cur)
            cur = act(s, s_inv, cur)
        assert cur == e and len(o) == q, "Singer edge orbit not free"
        orbits.append(o)
    k_orb = len(orbits)
    assert k_orb * q == E

    # -- boundary restricted to the invariant lattice (orbit-sum basis)
    Binv = [[0] * k_orb for _ in range(V)]
    for j, o in enumerate(orbits):
        for (p, f) in o:
            Binv[NP + f - 1][j] += 1
            Binv[p - 1][j] -= 1

    Bk = integer_kernel(Binv)                  # k_orb x rank, saturated
    rank_fixed = len(Bk[0]) if Bk and Bk[0] else 0

    # -- Frobenius permutation on orbits (well-defined on every edge)
    pmap = [None] * k_orb
    for j, o in enumerate(orbits):
        images = {orbit_of[act(phi, phi_inv, e)] for e in o}
        assert len(images) == 1, "Frobenius does not permute Singer orbits"
        pmap[j] = images.pop()
    P = [[0] * k_orb for _ in range(k_orb)]
    for j, i in enumerate(pmap):
        P[i][j] = 1

    # -- induced integer action S on M^Sigma, S^d = 1
    PBk = int_matmul(P, Bk)
    S = solve_int(Bk, PBk)
    assert int_mat_eq(int_matpow(S, d), int_identity(rank_fixed))

    # -- rational minimal polynomial and isotypic dimensions
    mp = rational_minpoly(S)
    dim_fix = rank_fixed - rational_rank(int_matsub(S, int_identity(rank_fixed)))

    # -- H^1(C_d; M^Sigma)
    tors, free, kN = h1_cyclic(S, d)

    res = dict(d=d, q=q, E=E, V=V, betti=betti, n_orbits=k_orb,
               rank_fixed=rank_fixed, minpoly=mp, dim_fix=dim_fix,
               h1_torsion=tors, h1_free=free, ker_norm_rank=kN,
               s=s, phi=phi)
    if verbose:
        mp_str = " + ".join(f"{c}*x^{i}" for i, c in enumerate(mp) if c != 0)
        print(f"PG({d-1},2): E={E} V={V} Betti={betti}; Singer C_{q} edge orbits={k_orb} (all free)")
        print(f"  rank M^Sigma = {rank_fixed}; Frobenius minpoly on M^Sigma: {mp_str}")
        print(f"  dim fixed(Frobenius) = {dim_fix}")
        h1 = " x ".join(f"Z/{t}" for t in tors) + (f" x Z^{free}" if free else "")
        print(f"  H^1(C_{d}; M^Sigma) = {h1 if (tors or free) else '0'}   "
              f"(rank ker N = {kN})")
    return res
