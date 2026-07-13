"""
the PG(6,2) suite adversarial twin: the family construction (my own, documented in NOTES.md).

For PG(n-1,2):
  points   = nonzero elements of F_{2^n} (own primitive polynomial)
  Sigma    = Singer C_{2^n-1} = multiplication by x
  phi      = Frobenius v -> v^2 (generates N(Sigma)/Sigma = C_n)
  X        = unordered pairs of distinct points (2-subsets)
  B        = Sigma-orbits on X  (Sigma acts freely on X: |B| = 2^{n-1}-1)
  M^Sigma  = Sigma-fixed sector of the REDUCED pair module:
             SUB model:  ker( aug : Z[B] -> Z ),  aug(b) = 1 per basis elt
                         (equivalently ker of Z[X]_0 pairing, see NOTES)
             QUOT model: Z[B] / Z*(sum of all basis elements)
  Frobenius acts on B; both models are Z[C_n]-lattices of rank |B|-1.

Anchor: for n=3 the SUB model is Z[C_3]-isomorphic to the augmentation
ideal I_{C_3} ~ Z[zeta_3] with Frobenius acting as zeta_3 — exactly the
paper's PROVEN St^Sigma (Thm 3.3).  See NOTES.md for the full argument
and for the convention forks tested.
"""

from lib_family_pg62_twin import F2n, kernel_basis, solve_int, snf_transforms


def build_pair_orbit_data(n, poly):
    """Returns dict with the field, points, Sigma-orbits on 2-subsets,
    Frobenius permutation on orbits, and consistency data."""
    F = F2n(n, poly)
    q1 = F.q - 1  # number of points
    points = list(range(1, F.q))

    # --- Sigma-orbits on unordered pairs, by direct closure under mult-by-x
    pair_orbit = {}     # frozenset -> orbit index
    orbits = []         # list of list-of-pairs
    for p in points:
        for r in points:
            if r <= p:
                continue
            key = (p, r)
            if key in pair_orbit:
                continue
            # new orbit: close under multiplication by x
            orb = []
            a, b = p, r
            seen = set()
            while True:
                k = (min(a, b), max(a, b))
                if k in seen:
                    break
                seen.add(k)
                orb.append(k)
                a, b = F.mul(a, 2), F.mul(b, 2)
            idx = len(orbits)
            orbits.append(sorted(orb))
            for k in orb:
                pair_orbit[k] = idx

    # freeness check data: all orbits full length q1
    orbit_sizes = [len(o) for o in orbits]

    # invariant cross-check: {r, 1/r} with r = p*q^{-1} is orbit-constant
    def pair_invariant(p, r):
        t = F.mul(p, F.inv(r))
        return frozenset((t, F.inv(t)))

    inv_by_orbit = []
    invariant_ok = True
    for orb in orbits:
        invs = {pair_invariant(p, r) for (p, r) in orb}
        if len(invs) != 1:
            invariant_ok = False
        inv_by_orbit.append(next(iter(invs)))
    invariant_distinct = len(set(map(tuple, map(sorted, inv_by_orbit)))) == len(orbits)

    # --- Frobenius permutation on orbits
    def frob_orbit_image(i):
        p, r = orbits[i][0]
        return pair_orbit[(min(F.sq(p), F.sq(r)), max(F.sq(p), F.sq(r)))]

    pi = [frob_orbit_image(i) for i in range(len(orbits))]

    # cycle type of pi
    seen = [False] * len(pi)
    cycles = []
    for s in range(len(pi)):
        if seen[s]:
            continue
        c, j = 0, s
        while not seen[j]:
            seen[j] = True
            j = pi[j]
            c += 1
        cycles.append(c)
    cycles.sort(reverse=True)

    return {
        "F": F, "points": points, "orbits": orbits, "pair_orbit": pair_orbit,
        "orbit_sizes": orbit_sizes, "invariant_ok": invariant_ok,
        "invariant_distinct": invariant_distinct,
        "pi": pi, "cycle_type": cycles,
    }


def frobenius_orbits_on_B(pi):
    """orbits of the permutation pi (Frobenius on B)."""
    seen = [False] * len(pi)
    orbs = []
    for s in range(len(pi)):
        if seen[s]:
            continue
        cur, j = [], s
        while not seen[j]:
            seen[j] = True
            cur.append(j)
            j = pi[j]
        orbs.append(cur)
    return orbs


def perm_matrix(pi):
    """matrix rows P with (P v)_i = v_{pi^{-1}(i)} i.e. P e_j = e_{pi(j)};
    returned as list-of-rows integer matrix."""
    N = len(pi)
    P = [[0] * N for _ in range(N)]
    for j in range(N):
        P[pi[j]][j] = 1
    return P


def action_on_sub_model(pi):
    """SUB model: M = ker(aug) inside Z[B], basis  v_j = e_j - e_{N-1},
    j = 0..N-2.  Returns (A, T) where A is the (N-1)x(N-1) integer matrix of
    the Frobenius action in this basis and T the (N x N-1) embedding."""
    N = len(pi)
    # embedding columns
    T = [[0] * (N - 1) for _ in range(N)]
    for j in range(N - 1):
        T[j][j] = 1
        T[N - 1][j] = -1
    # phi(v_j) = e_{pi(j)} - e_{pi(N-1)} ; express in basis:
    # e_a - e_b = v_a - v_b  (with v_{N-1} = 0)
    A = [[0] * (N - 1) for _ in range(N - 1)]
    for j in range(N - 1):
        a, b = pi[j], pi[N - 1]
        if a != N - 1:
            A[a][j] += 1
        if b != N - 1:
            A[b][j] -= 1
    return A, T


def action_on_quot_model(pi):
    """QUOT model: M = Z[B]/Z*s, s = sum of all e_i; basis = images of
    e_0..e_{N-2}, with e_{N-1} == -(e_0+...+e_{N-2}) mod s."""
    N = len(pi)
    A = [[0] * (N - 1) for _ in range(N - 1)]
    for j in range(N - 1):
        a = pi[j]
        if a != N - 1:
            A[a][j] += 1
        else:
            for i in range(N - 1):
                A[i][j] -= 1
    return A


def mat_mul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    assert len(A[0]) == k
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)]
            for i in range(n)]


def mat_pow_sum(A, order):
    """N = I + A + A^2 + ... + A^{order-1}"""
    n = len(A)
    I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    S = [row[:] for row in I]
    P = [row[:] for row in I]
    for _ in range(order - 1):
        P = mat_mul(A, P)
        S = [[S[i][j] + P[i][j] for j in range(n)] for i in range(n)]
    return S, P  # P = A^{order-1} on exit (not used, but cheap)


def mat_sub_id(A):
    n = len(A)
    return [[A[i][j] - (1 if i == j else 0) for j in range(n)] for i in range(n)]


def group_cohomology_cyclic(A, order):
    """H^1 = ker(N)/im(A-I)  and  Hhat^0 = ker(A-I)/im(N)  for the cyclic
    group of given order acting by integer matrix A on Z^n.
    Exact SNF of the periodic-resolution differentials.
    Returns dict with invariant factors and free ranks of both, plus the
    saturated fixed-part rank."""
    n = len(A)
    Nmat, _ = mat_pow_sum(A, order)
    d0 = mat_sub_id(A)  # A - I

    # sanity: N*(A-I) = (A-I)*N = 0
    z1 = mat_mul(Nmat, d0)
    z2 = mat_mul(d0, Nmat)
    assert all(all(v == 0 for v in row) for row in z1)
    assert all(all(v == 0 for v in row) for row in z2)

    # H^1
    K = kernel_basis(Nmat)                     # saturated basis of ker N
    im_cols = [[d0[i][j] for i in range(n)] for j in range(n)]
    from lib_family_pg62_twin import quotient_invariants
    inv1, free1 = quotient_invariants(im_cols, K) if K else ([], 0)

    # Hhat^0
    Kf = kernel_basis(d0)                      # saturated fixed part
    imN_cols = [[Nmat[i][j] for i in range(n)] for j in range(n)]
    inv0, free0 = quotient_invariants(imN_cols, Kf) if Kf else ([], 0)

    return {
        "H1_torsion": inv1, "H1_free_rank": free1,
        "H0hat_torsion": inv0, "H0hat_free_rank": free0,
        "fixed_rank": len(Kf), "fixed_basis": Kf,
        "kerN_rank": len(K),
    }
