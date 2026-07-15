#!/usr/bin/env python3
"""Adversarial fresh verification of v8_deck_conductor.py claims.

ONLY repo import: the 20x16 cap-gauge matrix G from v3_cap_algebra.
Everything else (SNF with transforms, determinants, adjugates, charpoly,
HNF sublattice enumeration in BOTH triangular conventions, mod-3 linear
algebra) is rebuilt here in pure integer arithmetic.

Also probes hidden dependence on the CHOICE of Smith decomposition by
running the whole pipeline with two genuinely different unimodular Smith
decompositions of G.
"""
import itertools
import random
import sys
from math import gcd

import os
VERIF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core")
sys.path.insert(0, VERIF)
from capalgebra import G as G_repo  # noqa: E402  (the ONLY shared-core import)

RESULTS = {}


def check(name, ok, extra=""):
    RESULTS[name] = bool(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({extra})" if extra else ""))


# ---------------- pure-integer linear algebra, written fresh ----------------

def eye(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def zeros(m, n):
    return [[0] * n for _ in range(m)]


def matmul(A, B):
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) for col in Bt] for row in A]


def mat_sub(A, B):
    return [[a - b for a, b in zip(r1, r2)] for r1, r2 in zip(A, B)]


def transpose(A):
    return [list(r) for r in zip(*A)]


def is_zero(A):
    return all(all(x == 0 for x in row) for row in A)


def det_bareiss(Min):
    A = [row[:] for row in Min]
    n = len(A)
    sign, prev = 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for i in range(k + 1, n):
                if A[i][k]:
                    A[k], A[i] = A[i], A[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def det3(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


def adj4(M):
    """Adjugate of a 4x4 integer matrix: M @ adj4(M) == det(M) I."""
    adj = zeros(4, 4)
    for i in range(4):
        for j in range(4):
            minor = [[M[r][c] for c in range(4) if c != i]
                     for r in range(4) if r != j]
            adj[i][j] = (-1) ** (i + j) * det3(minor)
    return adj


def trace(M):
    return sum(M[i][i] for i in range(len(M)))


def charpoly4(M):
    """Faddeev-LeVerrier: coefficients [1,a3,a2,a1,a0] of t^4+a3 t^3+..."""
    def minus_scal(A, c):
        B = [row[:] for row in A]
        for i in range(4):
            B[i][i] -= c
        return B
    A1 = [row[:] for row in M]
    c1 = trace(A1)
    A2 = matmul(M, minus_scal(A1, c1))
    assert trace(A2) % 2 == 0
    c2 = trace(A2) // 2
    A3 = matmul(M, minus_scal(A2, c2))
    assert trace(A3) % 3 == 0
    c3 = trace(A3) // 3
    A4 = matmul(M, minus_scal(A3, c3))
    assert trace(A4) % 4 == 0
    c4 = trace(A4) // 4
    return [1, -c1, -c2, -c3, -c4]


def smith_with_transforms(Ain):
    """U A V = S over Z, with U,V products of elementary (unimodular) ops."""
    A = [row[:] for row in Ain]
    m, n = len(A), len(A[0])
    U, V = eye(m), eye(n)
    t = 0
    while t < min(m, n):
        piv = None
        for i in range(t, m):
            for j in range(t, n):
                if A[i][j] and (piv is None or abs(A[i][j]) < abs(A[piv[0]][piv[1]])):
                    piv = (i, j)
        if piv is None:
            break
        pi, pj = piv
        A[t], A[pi] = A[pi], A[t]
        U[t], U[pi] = U[pi], U[t]
        for r in range(m):
            A[r][t], A[r][pj] = A[r][pj], A[r][t]
        for r in range(n):
            V[r][t], V[r][pj] = V[r][pj], V[r][t]
        while True:
            changed = False
            for i in range(t + 1, m):
                if A[i][t]:
                    k = A[i][t] // A[t][t]
                    if k:
                        A[i] = [a - k * b for a, b in zip(A[i], A[t])]
                        U[i] = [a - k * b for a, b in zip(U[i], U[t])]
                    if A[i][t]:
                        A[t], A[i] = A[i], A[t]
                        U[t], U[i] = U[i], U[t]
                        changed = True
            if changed:
                continue
            for j in range(t + 1, n):
                if A[t][j]:
                    k = A[t][j] // A[t][t]
                    if k:
                        for r in range(m):
                            A[r][j] -= k * A[r][t]
                        for r in range(n):
                            V[r][j] -= k * V[r][t]
                    if A[t][j]:
                        for r in range(m):
                            A[r][t], A[r][j] = A[r][j], A[r][t]
                        for r in range(n):
                            V[r][t], V[r][j] = V[r][j], V[r][t]
                        changed = True
            if changed:
                continue
            bad = None
            for i in range(t + 1, m):
                if any(A[i][j] % A[t][t] for j in range(t + 1, n)):
                    bad = i
                    break
            if bad is None:
                break
            A[t] = [a + b for a, b in zip(A[t], A[bad])]
            U[t] = [a + b for a, b in zip(U[t], U[bad])]
        if A[t][t] < 0:
            for r in range(m):
                A[r][t] = -A[r][t]
            for r in range(n):
                V[r][t] = -V[r][t]
        t += 1
    return U, A, V


def rank_mod3(rows, ncols):
    A = [[x % 3 for x in row] for row in rows]
    r = 0
    for c in range(ncols):
        piv = next((i for i in range(r, len(A)) if A[i][c] % 3), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, 3)
        A[r] = [(x * inv) % 3 for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % 3:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % 3 for j in range(ncols)]
        r += 1
    return r


def nullspace_mod3(rows, ncols):
    """Right kernel basis mod 3 of the row-stack (list of int vectors)."""
    A = [[x % 3 for x in row] for row in rows]
    pivots = []
    r = 0
    for c in range(ncols):
        piv = next((i for i in range(r, len(A)) if A[i][c] % 3), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, 3)
        A[r] = [(x * inv) % 3 for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % 3:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % 3 for j in range(ncols)]
        pivots.append(c)
        r += 1
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for fc in free:
        v = [0] * ncols
        v[fc] = 1
        for rr, pc in enumerate(pivots):
            v[pc] = (-A[rr][fc]) % 3
        basis.append(v)
    return basis


def lattice_key(gen_rows, n=4):
    """Unique row-HNF (upper triangular, positive pivots, reduced above) of the
    lattice spanned by the given generator rows (full rank n assumed)."""
    A = [row[:] for row in gen_rows]
    m = len(A)
    for c in range(n):
        r = c
        while True:
            nz = [i for i in range(r, m) if A[i][c]]
            assert nz, "unexpected rank deficiency"
            i0 = min(nz, key=lambda i: abs(A[i][c]))
            if i0 != r:
                A[r], A[i0] = A[i0], A[r]
            done = True
            for i in range(r + 1, m):
                if A[i][c]:
                    k = A[i][c] // A[r][c]
                    A[i] = [a - k * b for a, b in zip(A[i], A[r])]
                    if A[i][c]:
                        done = False
            if done:
                break
        if A[r][c] < 0:
            A[r] = [-x for x in A[r]]
        for i in range(r):
            k = A[i][c] // A[r][c]
            if k:
                A[i] = [a - k * b for a, b in zip(A[i], A[r])]
    return tuple(tuple(row) for row in A[:n])


def lattice_key_of_colmat(H):
    """Canonical key of the lattice spanned by the COLUMNS of H."""
    return lattice_key(transpose(H))


def rand_unimodular(n, ops, rng):
    Um = eye(n)
    for _ in range(ops):
        t = rng.randrange(3)
        i, j = rng.randrange(n), rng.randrange(n)
        if t == 0 and i != j:
            k = rng.choice([-1, 1])
            Um[i] = [a + k * b for a, b in zip(Um[i], Um[j])]
        elif t == 1:
            Um[i], Um[j] = Um[j], Um[i]
        else:
            Um[i] = [-x for x in Um[i]]
    return Um


# ------------------------- self-tests of the toolkit ------------------------

def selftest():
    # charpoly4 on the companion matrix of t^4 - t^3 - 3t^2 - t + 1
    Cc = [[0, 0, 0, -1], [1, 0, 0, 1], [0, 1, 0, 3], [0, 0, 1, 1]]
    assert charpoly4(Cc) == [1, -1, -3, -1, 1]
    rng = random.Random(7)
    for _ in range(5):
        M = [[rng.randrange(-4, 5) for _ in range(4)] for _ in range(4)]
        d = det_bareiss(M)
        P = matmul(M, adj4(M))
        assert P == [[d if i == j else 0 for j in range(4)] for i in range(4)]
    # smith self-check on a random matrix
    M = [[rng.randrange(-5, 6) for _ in range(5)] for _ in range(7)]
    U, S, V = smith_with_transforms(M)
    assert matmul(U, matmul(M, V)) == S
    assert abs(det_bareiss(U)) == 1 and abs(det_bareiss(V)) == 1


# ---------------------------- claim (1): affine A2 --------------------------

def claim1():
    # integral symmetric, diagonal 2, Q.(1,1,1)=0 =>
    # rows: 2+x+y=0, x+2+z=0, y+z+2=0  (x=Q01, y=Q02, z=Q12)
    sols = []
    for x in range(-20, 21):
        for y in range(-20, 21):
            for z in range(-20, 21):
                if 2 + x + y == 0 and x + 2 + z == 0 and y + z + 2 == 0:
                    sols.append((x, y, z))
    # exact uniqueness over Q: coefficient matrix [[1,1,0],[1,0,1],[0,1,1]]
    dcoef = det_bareiss([[1, 1, 0], [1, 0, 1], [0, 1, 1]])
    check("c1_unique_solution_over_Q", dcoef != 0, f"coef det = {dcoef}")
    check("c1_unique_integral_solution_is_minus1s",
          sols == [(-1, -1, -1)], f"sols={sols}")
    A2 = [[2, -1, -1], [-1, 2, -1], [-1, -1, 2]]
    Q = [[2, -1, -1], [-1, 2, -1], [-1, -1, 2]]
    check("c1_equals_affine_A2_cartan", Q == A2)


# ------------------- claim (2): attachments and 72 returns ------------------

def build_returns():
    J = [[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    carts, returns = [], []
    for i in range(3):
        C0 = [[2, -1, -1, 0], [-1, 2, -1, 0], [-1, -1, 2, 0], [0, 0, 0, 2]]
        C0[i][3] = -1
        C0[3][i] = -1
        C = matmul(J, matmul(C0, J))
        carts.append(C)
        refs = []
        for k in range(4):
            S = eye(4)
            for j in range(4):
                S[k][j] -= C[k][j]
            refs.append(S)
        for order in itertools.permutations(range(4)):
            M = eye(4)
            for k in order:
                M = matmul(M, refs[k])
            returns.append((i, C, M))
    return carts, returns


def claim2(carts, returns):
    check("c2_three_attachments_det_minus3",
          all(det_bareiss(C) == -3 for C in carts),
          f"dets={[det_bareiss(C) for C in carts]}")
    check("c2_72_products", len(returns) == 72)
    ok_form = all(matmul(transpose(M), matmul(C, M)) == C
                  for _, C, M in returns)
    check("c2_all_preserve_their_cartan", ok_form)
    polys = {tuple(charpoly4(M)) for _, _, M in returns}
    check("c2_all_charpoly_salem", polys == {(1, -1, -3, -1, 1)},
          f"charpolys={sorted(polys)}")
    snfs = set()
    for _, _, M in returns:
        D = mat_sub(M, eye(4))
        _, S, _ = smith_with_transforms(D)
        snfs.add(tuple(abs(S[i][i]) for i in range(4)))
    check("c2_all_SNF_MminusI_1113", snfs == {(1, 1, 1, 3)}, f"snfs={sorted(snfs)}")
    attachment_sets = [
        {tuple(map(tuple, M)) for j, _, M in returns if j == i}
        for i in range(3)
    ]
    check("c2_12_distinct_returns_per_attachment",
          all(len(S) == 12 for S in attachment_sets),
          f"counts={[len(S) for S in attachment_sets]}")
    check("c2_no_return_shared_between_attachments",
          all(attachment_sets[i].isdisjoint(attachment_sets[j])
              for i in range(3) for j in range(i + 1, 3)))
    multiplicities = {}
    for _, _, M in returns:
        key = tuple(map(tuple, M))
        multiplicities[key] = multiplicities.get(key, 0) + 1
    profile = {}
    for n in multiplicities.values():
        profile[n] = profile.get(n, 0) + 1
    check("c2_global_multiplicity_profile_12x1_12x2_12x3",
          profile == {1: 12, 2: 12, 3: 12}, f"profile={profile}")


# ------------------------ pipeline for a given q -----------------------------

R4 = [0, -2, -1, 2, -12, 6, -3, 6, 0, 0, -3, 6, 6, -3, 6, 6, -6, 0, 0, 0]


def build_R():
    R = zeros(20, 4)
    R[1][0] = 1
    R[2][1] = 1
    R[3][2] = -1
    for i in range(20):
        R[i][3] = R4[i]
    return R


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def diag_tuples(nval, k):
    if k == 1:
        return [(nval,)]
    out = []
    for d in divisors(nval):
        for rest in diag_tuples(nval // d, k - 1):
            out.append((d,) + rest)
    return out


def hnf_reps(index, convention):
    reps = []
    for d in diag_tuples(index, 4):
        if convention == "upper":
            pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
        else:
            pairs = [(i, j) for i in range(4) for j in range(i)]
        bounds = [d[i] for (i, _) in pairs]
        for vals in itertools.product(*[range(b) for b in bounds]):
            H = zeros(4, 4)
            for k in range(4):
                H[k][k] = d[k]
            for (p, v) in zip(pairs, vals):
                H[p[0]][p[1]] = v
            reps.append(H)
    return reps


def pipeline(tag, q, GZ, returns, target_plane):
    """Everything downstream of the choice of q. Returns invariant summary."""
    out = {}
    print(f"--- pipeline [{tag}] ---")
    check(f"{tag}_q_kills_G", is_zero(matmul(q, GZ)))

    R = build_R()
    F = matmul(q, R)
    dF = det_bareiss(F)
    check(f"{tag}_detF_abs_9", abs(dF) == 9, f"det F = {dF}")
    _, SF, _ = smith_with_transforms(F)
    sf = tuple(abs(SF[i][i]) for i in range(4))
    check(f"{tag}_SNF_F_1133", sf == (1, 1, 3, 3), f"SNF(F)={sf}")
    out["snf_F"] = sf

    adjF = adj4(F)
    Ns = [matmul(F, matmul(M, adjF)) for _, _, M in returns]  # A_i = N_i / dF

    dens = set()
    for N in Ns:
        for row in N:
            for x in row:
                dens.add(abs(dF) // gcd(x, abs(dF)))
    check(f"{tag}_denominator_set_1_3", dens == {1, 3}, f"dens={sorted(dens)}")
    out["dens"] = tuple(sorted(dens))

    # --- exhaustive sublattice hunt, indices 1..9, upper convention ---
    def is_stable(H):
        dH = det_bareiss(H)
        adjH = adj4(H)
        mod = abs(dF * dH)
        for N in Ns:
            X = matmul(adjH, matmul(N, H))
            for row in X:
                for x in row:
                    if x % mod:
                        return False
        return True

    stable_by_index = {}
    for idx in range(1, 10):
        reps = hnf_reps(idx, "upper")
        keys = {lattice_key_of_colmat(H) for H in reps}
        # exhaustiveness sanity: distinct-lattice count for a few known indices
        known = {1: 1, 2: 15, 3: 40, 5: 156, 9: 1210}
        if idx in known:
            check(f"{tag}_enum_count_index{idx}",
                  len(keys) == known[idx] == len(reps),
                  f"reps={len(reps)} distinct={len(keys)} expected={known[idx]}")
        stable = [H for H in reps if is_stable(H)]
        stable_by_index[idx] = stable
    counts = {i: len(stable_by_index[i]) for i in range(1, 10)}
    check(f"{tag}_stable_counts_only_index9_one",
          all(counts[i] == 0 for i in range(1, 9)) and counts[9] == 1,
          f"counts={counts}")
    out["stable_counts"] = tuple(counts[i] for i in range(1, 10))

    # --- cross-check convention: lower-triangular enumeration at 3 and 9 ---
    for idx in (3, 9):
        up = {lattice_key_of_colmat(H) for H in hnf_reps(idx, "upper")}
        lo = {lattice_key_of_colmat(H) for H in hnf_reps(idx, "lower")}
        check(f"{tag}_upper_equals_lower_convention_index{idx}",
              up == lo, f"|up|={len(up)} |lo|={len(lo)}")
        stab_lo = [H for H in hnf_reps(idx, "lower") if is_stable(H)]
        expect = {3: 0, 9: 1}[idx]
        check(f"{tag}_lower_convention_stable_count_index{idx}",
              len(stab_lo) == expect, f"n={len(stab_lo)}")
        if idx == 9 and stab_lo:
            check(f"{tag}_conventions_agree_on_the_deck",
                  lattice_key_of_colmat(stab_lo[0])
                  == lattice_key_of_colmat(stable_by_index[9][0]))

    Hdeck = stable_by_index[9][0]
    dH = det_bareiss(Hdeck)
    check(f"{tag}_deck_index_9", abs(dH) == 9, f"det={dH}")
    _, SL, _ = smith_with_transforms(Hdeck)
    q33 = tuple(abs(SL[i][i]) for i in range(4))
    check(f"{tag}_deck_quotient_Z3xZ3", q33 == (1, 1, 3, 3), f"SNF={q33}")
    out["deck_quotient"] = q33

    # --- kernel construction of the universal integrality domain agrees ---
    # v in L iff A_i v integral for all i; since dens <= {1,3} this is
    # ((3*N_i/dF) v = 0 mod 3) for all i.
    stack = []
    for N in Ns:
        for i in range(4):
            row = []
            for j in range(4):
                num = 3 * N[i][j]
                assert num % dF == 0
                row.append((num // dF) % 3)
            stack.append(row)
    check(f"{tag}_stacked_congruence_rank2_mod3", rank_mod3(stack, 4) == 2,
          f"rank={rank_mod3(stack, 4)}")
    ker = nullspace_mod3(stack, 4)
    gens = [list(v) for v in ker] + [[3 if i == j else 0 for j in range(4)]
                                     for i in range(4)]
    check(f"{tag}_kernel_lattice_equals_deck",
          lattice_key(gens) == lattice_key_of_colmat(Hdeck))

    # --- on the deck: integral, regular unipotent mod 3, order 9 ---
    adjH = adj4(Hdeck)
    modH = dF * dH
    reg_ok, ord_ok, int_ok = True, True, True
    for N in Ns:
        X = matmul(adjH, matmul(N, Hdeck))
        Xi = zeros(4, 4)
        for i in range(4):
            for j in range(4):
                if X[i][j] % modH:
                    int_ok = False
                Xi[i][j] = X[i][j] // modH
        Xm = [[x % 3 for x in row] for row in Xi]
        Nn = mat_sub(Xm, eye(4))
        P = eye(4)
        ranks = []
        for _ in range(4):
            P = [[sum(a * b for a, b in zip(row, col)) % 3
                  for col in zip(*Nn)] for row in P]
            ranks.append(rank_mod3(P, 4))
        if ranks != [3, 2, 1, 0]:
            reg_ok = False
        Y = eye(4)
        o = 0
        for _ in range(9):
            Y = [[sum(a * b for a, b in zip(row, col)) % 3
                  for col in zip(*Xm)] for row in Y]
            o += 1
            if Y == eye(4):
                break
        if o != 9 or Y != eye(4):
            ord_ok = False
    check(f"{tag}_returns_integral_on_deck", int_ok)
    check(f"{tag}_regular_unipotent_mod3_on_deck", reg_ok)
    check(f"{tag}_order_9_mod3_on_deck", ord_ok)
    out["unipotent"] = (int_ok, reg_ok, ord_ok)

    # --- conductor pullback ---
    ann = []
    for y in itertools.product(range(3), repeat=4):
        if y == (0, 0, 0, 0):
            continue
        if all(sum(y[k] * Hdeck[k][j] for k in range(4)) % 3 == 0
               for j in range(4)):
            ann.append(list(y))
    check(f"{tag}_annihilator_dim2", rank_mod3(ann, 4) == 2,
          f"|ann\\0|={len(ann)}, rank={rank_mod3(ann, 4)}")
    pulled = [[sum(y[k] * q[k][j] for k in range(4)) % 3 for j in range(20)]
              for y in ann]
    rk_p = rank_mod3(pulled, 20)
    rk_both = rank_mod3(pulled + target_plane, 20)
    check(f"{tag}_pullback_equals_target_plane", rk_p == 2 and rk_both == 2,
          f"rank(pulled)={rk_p}, rank(pulled+target)={rk_both}")
    out["pullback_is_target"] = (rk_p == 2 and rk_both == 2)

    # conductor = pulled + tau
    tau = [0] * 20
    tau[18], tau[19] = 1, 2
    cond = pulled + [tau]
    rk_c = rank_mod3(cond, 20)
    check(f"{tag}_conductor_dim3", rk_c == 3, f"rank={rk_c}")
    out["conductor_dim"] = rk_c
    out["deck_key"] = lattice_key_of_colmat(Hdeck)
    return out


# ----------------------------------- main ------------------------------------

def main():
    selftest()
    print("=== fresh adversarial verification of v8_deck_conductor claims ===")

    GZ = [[int(G_repo[i, j]) for j in range(16)] for i in range(20)]
    check("G_shape_20x16", len(GZ) == 20 and len(GZ[0]) == 16)

    claim1()
    carts, returns = build_returns()
    claim2(carts, returns)

    # distinct return matrices (informational)
    print(f"  (info) distinct return matrices among 72: "
          f"{len({tuple(map(tuple, M)) for _, _, M in returns})}")

    # --- our own Smith decomposition #1 of G ---
    U1, S1, V1 = smith_with_transforms(GZ)
    check("smith1_reconstructs", matmul(U1, matmul(GZ, V1)) == S1)
    check("smith1_U_V_unimodular",
          abs(det_bareiss(U1)) == 1 and abs(det_bareiss(V1)) == 1)
    facs = [S1[i][i] for i in range(16)]
    check("G_invariant_factors_1x15_6", facs == [1] * 15 + [6], f"{facs}")
    q1 = [row[:] for row in U1[16:20]]

    # --- a genuinely different Smith decomposition #2 ---
    rng = random.Random(20260710)
    WL = rand_unimodular(20, 60, rng)
    WR = rand_unimodular(16, 50, rng)
    Gp = matmul(matmul(WL, GZ), WR)
    U2p, S2, V2p = smith_with_transforms(Gp)
    check("smith2_reconstructs", matmul(U2p, matmul(Gp, V2p)) == S2)
    facs2 = [S2[i][i] for i in range(16)]
    check("smith2_same_invariant_factors", facs2 == [1] * 15 + [6])
    U2 = matmul(U2p, WL)   # U2 . G . (WR V2p) = S2
    check("smith2_valid_decomposition_of_G",
          matmul(U2, matmul(GZ, matmul(WR, V2p))) == S2)
    q2 = [row[:] for row in U2[16:20]]
    check("q2_differs_from_q1", q1 != q2)

    # q2 = T q1 with T unimodular?
    for cols in itertools.combinations(range(20), 4):
        qJ = [[q1[i][c] for c in cols] for i in range(4)]
        dq = det_bareiss(qJ)
        if dq:
            break
    q2J = [[q2[i][c] for c in cols] for i in range(4)]
    P = matmul(q2J, adj4(qJ))
    T_int = all(x % dq == 0 for row in P for x in row)
    T = [[x // dq for x in row] for row in P] if T_int else None
    check("q2_equals_T_q1_T_unimodular",
          T is not None and matmul(T, q1) == q2 and abs(det_bareiss(T)) == 1,
          f"det T = {det_bareiss(T) if T else '-'}")

    target_plane = [
        [0] * 15 + [2, 0, 1, 0, 0],   # 2 c15 + c17
        [0] * 12 + [2, 1, 0, 0, 0, 0, 0, 0],  # 2 c12 + c13
    ]

    out1 = pipeline("q1", q1, GZ, returns, target_plane)
    out2 = pipeline("q2", q2, GZ, returns, target_plane)

    # invariance of the conclusions under change of Smith decomposition
    inv_keys = ["snf_F", "dens", "stable_counts", "deck_quotient",
                "unipotent", "pullback_is_target", "conductor_dim"]
    check("invariants_agree_between_decompositions",
          all(out1[k] == out2[k] for k in inv_keys))
    print(f"  (info) deck key q1: {out1['deck_key']}")
    print(f"  (info) deck key q2: {out2['deck_key']}")

    # --- tau and W (independent of q) ---
    tau = [0] * 20
    tau[18], tau[19] = 1, 2
    tauG = [sum(tau[i] * GZ[i][j] for i in range(20)) % 3 for j in range(16)]
    check("tau_kills_G_mod3", all(x == 0 for x in tauG))
    rkG3 = rank_mod3(GZ, 16)
    check("G_rank_mod3_is_15_so_W_dim_5", rkG3 == 15, f"rank={rkG3}, W dim={20 - rkG3}")
    # conductor rows all lie in W (left-null of G mod 3): pulled rows are (y q),
    # and qG=0 exactly; tau checked above. So W/C_cond has dim 5-3=2.
    check("W_mod_conductor_dim_2", (20 - rkG3) - 3 == 2)

    nfail = sum(1 for v in RESULTS.values() if not v)
    print(f"=== {len(RESULTS)} checks, {nfail} failures ===")
    print(f"ALL_CHECKS_PASSED = {nfail == 0}")
    return nfail == 0


if __name__ == "__main__":
    ok = main()
    raise SystemExit(0 if ok else 1)
