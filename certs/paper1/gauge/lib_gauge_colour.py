"""the colour unit common library — singer-isolation-zsygmondy-fusion.

Shared exact machinery for unit the colour unit:
  * exact integer SNF with unimodular transforms (pure python ints),
    saturated kernels, lattice solves, quotient-group projections;
  * GF(2) bitmask matrix algebra (arbitrary n);
  * the Fano/Heawood construction: G = GL(3,2) (168 elements), the 21
    point-line flags, the Heawood boundary, the rank-8 Steinberg lattice
    St = saturated ker(boundary) via a spanning-tree fundamental-cycle
    basis, and rho: G -> GL_8(Z);
  * the registered subgroup choices: Singer s (first order-7 element in
    the deterministic enumeration), C7 = <s>, N_G(C7); g = first order-3
    element of N_G(C7); t = first involution of N_G(<g>).

All choices are convention-orbit choices (any conjugate works); the
enumeration order is deterministic so every step script is re-runnable
and reproduces identical matrices.

EXACT ARITHMETIC ONLY: python ints / integer matrices throughout.
numpy int64 is used solely for the all-pairs homomorphism speed check
(entries are tiny; exactness asserted by magnitude bounds).
"""

# ----------------------------------------------------------------------
# exact integer linear algebra (pure python ints)
# ----------------------------------------------------------------------

def mat_mul(A, B):
    n, k = len(A), len(B)
    m = len(B[0]) if k else 0
    assert len(A[0]) == k
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)]
            for i in range(n)]


def mat_eq(A, B):
    return len(A) == len(B) and all(ra == rb for ra, rb in zip(A, B))


def mat_id(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def mat_zero(m, n):
    return [[0] * n for _ in range(m)]


def mat_add(A, B):
    return [[a + b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def mat_scal(c, A):
    return [[c * a for a in row] for row in A]


def mat_T(A):
    return [list(col) for col in zip(*A)]


def snf_transform(M):
    """Return (U, S, V) with U (m x m), V (n x n) unimodular (products of
    elementary integer ops), S = U*M*V in Smith normal form (diagonal,
    nonneg, divisibility chain).  Verified: U*M*V == S before returning."""
    m = len(M)
    n = len(M[0]) if m else 0
    S = [row[:] for row in M]
    U = mat_id(m)
    V = mat_id(n)

    def rswap(i, j):
        S[i], S[j] = S[j], S[i]
        U[i], U[j] = U[j], U[i]

    def cswap(i, j):
        for r in S:
            r[i], r[j] = r[j], r[i]
        for r in V:
            r[i], r[j] = r[j], r[i]

    def radd(i, j, c):          # row_i += c*row_j
        S[i] = [a + c * b for a, b in zip(S[i], S[j])]
        U[i] = [a + c * b for a, b in zip(U[i], U[j])]

    def cadd(i, j, c):          # col_i += c*col_j
        for r in S:
            r[i] += c * r[j]
        for r in V:
            r[i] += c * r[j]

    t = 0
    while t < min(m, n):
        piv = None
        for i in range(t, m):
            for j in range(t, n):
                if S[i][j] != 0 and (piv is None or
                                     abs(S[i][j]) < abs(S[piv[0]][piv[1]])):
                    piv = (i, j)
        if piv is None:
            break
        rswap(t, piv[0])
        cswap(t, piv[1])
        while True:
            for i in range(t + 1, m):
                if S[i][t] != 0:
                    radd(i, t, -(S[i][t] // S[t][t]))
            col = [i for i in range(t + 1, m) if S[i][t] != 0]
            if col:
                i = min(col, key=lambda i: abs(S[i][t]))
                rswap(t, i)
                continue
            for j in range(t + 1, n):
                if S[t][j] != 0:
                    cadd(j, t, -(S[t][j] // S[t][t]))
            row = [j for j in range(t + 1, n) if S[t][j] != 0]
            if row:
                j = min(row, key=lambda j: abs(S[t][j]))
                cswap(t, j)
                continue
            break
        bad = None
        for i in range(t + 1, m):
            for j in range(t + 1, n):
                if S[i][j] % S[t][t] != 0:
                    bad = (i, j)
                    break
            if bad:
                break
        if bad:
            radd(t, bad[0], 1)
            continue
        if S[t][t] < 0:
            S[t] = [-a for a in S[t]]
            U[t] = [-a for a in U[t]]
        t += 1
    assert mat_eq(mat_mul(mat_mul(U, M), V), S), "SNF transform check failed"
    return U, S, V


def snf_diag(M):
    _, S, _ = snf_transform(M)
    k = min(len(S), len(S[0]) if S else 0)
    return [S[i][i] for i in range(k)]


def kernel_saturated(M):
    """Saturated integer kernel basis of M (m x n): columns (as vectors in
    Z^n) of the unimodular V beyond the rank.  Saturated because V is
    unimodular.  Each basis vector verified to satisfy M*v == 0."""
    m = len(M)
    n = len(M[0]) if m else 0
    U, S, V = snf_transform(M)
    r = sum(1 for i in range(min(m, n)) if S[i][i] != 0)
    basis = []
    for j in range(r, n):
        v = [V[i][j] for i in range(n)]
        assert all(sum(M[i][k] * v[k] for k in range(n)) == 0
                   for i in range(m))
        basis.append(v)
    return basis, r          # list of n-vectors, and rank of M


def cols_to_mat(cols):
    """List of vectors -> matrix with these as columns."""
    if not cols:
        return []
    n = len(cols[0])
    return [[c[i] for c in cols] for i in range(n)]


class LatticeSolver:
    """Solve K*y = b exactly for K (m x r) of full column rank, y in Z^r.
    Uses the SNF transforms of K; raises if no integral solution."""

    def __init__(self, K):
        self.K = K
        self.m = len(K)
        self.r = len(K[0]) if K else 0
        self.U, self.S, self.V = snf_transform(K)
        self.rank = sum(1 for i in range(min(self.m, self.r))
                        if self.S[i][i] != 0)
        assert self.rank == self.r, "K not of full column rank"

    def solve(self, b):
        Ub = [sum(self.U[i][k] * b[k] for k in range(self.m))
              for i in range(self.m)]
        z = []
        for i in range(self.r):
            d = self.S[i][i]
            assert Ub[i] % d == 0, "no integral solution (divisibility)"
            z.append(Ub[i] // d)
        for i in range(self.r, self.m):
            assert Ub[i] == 0, "no solution (inconsistent)"
        y = [sum(self.V[i][k] * z[k] for k in range(self.r))
             for i in range(self.r)]
        Ky = [sum(self.K[i][k] * y[k] for k in range(self.r))
              for i in range(self.m)]
        assert Ky == list(b), "solve verification failed"
        return y


class QuotientGroup:
    """Z^r / im(Y) for Y an r x s integer matrix of coordinates.
    Provides invariant factors and exact projection maps onto the
    nontrivial cyclic factors Z/d_i (and detects free rank)."""

    def __init__(self, Y):
        self.r = len(Y)
        self.s = len(Y[0]) if Y else 0
        self.U, self.S, self.V = snf_transform(Y)
        self.rankY = sum(1 for i in range(min(self.r, self.s))
                         if self.S[i][i] != 0)
        self.inv_factors = [self.S[i][i] for i in range(self.rankY)]
        self.free_rank = self.r - self.rankY
        # indices of nontrivial finite cyclic factors
        self.tor_idx = [i for i in range(self.rankY)
                        if self.inv_factors[i] > 1]

    def project(self, x):
        """Class of x in the product of nontrivial finite factors,
        as a tuple of residues (U x)_i mod d_i.  (Only valid as a full
        invariant when free_rank == 0.)"""
        assert len(x) == self.r
        out = []
        for i in self.tor_idx:
            v = sum(self.U[i][k] * x[k] for k in range(self.r))
            out.append(v % self.S[i][i])
        return tuple(out)

    def generator_vector(self, which=0):
        """Integer vector in Z^r whose class generates the which-th
        nontrivial finite cyclic factor (projection = unit vector)."""
        i0 = self.tor_idx[which]
        # need x with U x = e_{i0}: x = U^{-1} e_{i0}; get U^{-1} via SNF
        # of U ... cheaper: solve U x = e by Gaussian elim over Q with
        # exact ints: U unimodular -> integral solution via adjugate;
        # easiest exact route: LatticeSolver on U (square, full rank).
        e = [1 if i == i0 else 0 for i in range(self.r)]
        return LatticeSolver(self.U).solve(e)


def sublattice_coords(K_cols, gens):
    """K_cols: basis (list of ambient vectors) of a saturated lattice L.
    gens: ambient vectors lying in L.  Returns integer coordinate matrix
    Y (r x s) with K*Y = gens columnwise."""
    K = cols_to_mat(K_cols)
    solver = LatticeSolver(K)
    cols = [solver.solve(g) for g in gens]
    return cols_to_mat(cols)


# ----------------------------------------------------------------------
# GF(2) bitmask matrices (rows as ints), arbitrary n
# ----------------------------------------------------------------------

def g2_mul(A, B):
    return tuple(_xor_rows(a, B) for a in A)


def _xor_rows(mask, B):
    acc = 0
    j = 0
    while mask:
        if mask & 1:
            acc ^= B[j]
        mask >>= 1
        j += 1
    return acc


def g2_id(n):
    return tuple(1 << i for i in range(n))


def g2_pow(A, k, n):
    R = g2_id(n)
    while k:
        if k & 1:
            R = g2_mul(R, A)
        A = g2_mul(A, A)
        k >>= 1
    return R


def g2_order(A, n, cap=100000):
    R = A
    for k in range(1, cap + 1):
        if R == g2_id(n):
            return k
        R = g2_mul(R, A)
    raise RuntimeError("order cap exceeded")


def g2_rank(rows):
    rs = list(rows)
    r = 0
    piv = []
    for row in rs:
        cur = row
        for p, prow in piv:
            if (cur >> p) & 1:
                cur ^= prow
        if cur:
            p = cur.bit_length() - 1
            piv.append((p, cur))
            r += 1
    return r


def g2_inv(A, n):
    # Gauss-Jordan on [A | I]
    rows = [(A[i], 1 << i) for i in range(n)]
    for col in range(n):
        pr = None
        for i in range(col, n):
            if (rows[i][0] >> col) & 1:
                pr = i
                break
        if pr is None:
            return None
        rows[col], rows[pr] = rows[pr], rows[col]
        for i in range(n):
            if i != col and ((rows[i][0] >> col) & 1):
                rows[i] = (rows[i][0] ^ rows[col][0],
                           rows[i][1] ^ rows[col][1])
    return tuple(r[1] for r in rows)


def g2_vecmul(A, v, n):
    """A (rows over cols j), v bitmask column vector -> A*v bitmask."""
    out = 0
    for i in range(n):
        if bin(A[i] & v).count("1") & 1:
            out |= 1 << i
    return out


# ----------------------------------------------------------------------
# GL(3,2) and the Heawood/Steinberg construction
# ----------------------------------------------------------------------

def gl32_elements():
    """Deterministic enumeration of GL(3,2) as tuples of 3 row-bitmasks."""
    els = []
    for r0 in range(1, 8):
        for r1 in range(1, 8):
            for r2 in range(1, 8):
                M = (r0, r1, r2)
                if g2_rank(M) == 3:
                    els.append(M)
    assert len(els) == 168
    return els


def build():
    """Construct everything deterministically.  Returns a dict."""
    els = gl32_elements()
    idx = {M: i for i, M in enumerate(els)}
    ident = g2_id(3)
    e_idx = idx[ident]

    def mul(i, j):
        return idx[g2_mul(els[i], els[j])]

    def inv(i):
        # small group: find by scanning powers
        M = els[i]
        P = M
        prev = ident
        while P != ident:
            prev = P
            P = g2_mul(P, M)
        # prev * M = ident when loop closed; handle M == ident
        return idx[prev] if M != ident else e_idx

    def order(i):
        return g2_order(els[i], 3, cap=10)

    # Fano incidence: points = nonzero vectors 1..7 (bitmask),
    # lines = nonzero covectors 1..7 (bitmask); incident iff <l,p> = 0.
    points = list(range(1, 8))
    lines = list(range(1, 8))

    def incident(p, l):
        return bin(p & l).count("1") % 2 == 0

    flags = [(p, l) for p in points for l in lines if incident(p, l)]
    assert len(flags) == 21
    fidx = {f: i for i, f in enumerate(flags)}

    def act_point(i, p):
        return g2_vecmul(els[i], p, 3)

    def act_line(i, l):
        # covector: l -> l . M^{-1}  (row vector times matrix)
        Minv = els[inv(i)]
        out = 0
        for b in range(3):
            if (l >> b) & 1:
                out ^= Minv[b]
        return out

    def act_flag(i, f):
        p, l = f
        return (act_point(i, p), act_line(i, l))

    # Heawood boundary: vertices 0..6 points (p-1), 7..13 lines (7+l-1);
    # edge (p,l) oriented point -> line: boundary = e_line - e_point.
    def vtx_p(p):
        return p - 1

    def vtx_l(l):
        return 7 + l - 1

    boundary = mat_zero(14, 21)
    for k, (p, l) in enumerate(flags):
        boundary[vtx_p(p)][k] = -1
        boundary[vtx_l(l)][k] = 1

    # spanning tree by BFS from vertex 0
    adj = {v: [] for v in range(14)}
    for k, (p, l) in enumerate(flags):
        adj[vtx_p(p)].append((vtx_l(l), k))
        adj[vtx_l(l)].append((vtx_p(p), k))
    parent = {0: (None, None)}
    queue = [0]
    tree_edges = set()
    while queue:
        v = queue.pop(0)
        for (w, k) in adj[v]:
            if w not in parent:
                parent[w] = (v, k)
                tree_edges.add(k)
                queue.append(w)
    assert len(parent) == 14 and len(tree_edges) == 13
    nontree = [k for k in range(21) if k not in tree_edges]
    assert len(nontree) == 8

    def tree_path(u, v):
        """List of (edge index, +1 if traversed point->line) from u to v."""
        anc_u, anc_v = [], []
        uu, vv = u, v
        seen_u = {u: 0}
        chain_u = [u]
        while parent[uu][0] is not None:
            uu = parent[uu][0]
            seen_u[uu] = len(chain_u)
            chain_u.append(uu)
        # climb from v until hitting chain_u
        path_v = []
        vv = v
        while vv not in seen_u:
            pv, ke = parent[vv]
            path_v.append((vv, pv, ke))
            vv = pv
        meet = vv
        # path u -> meet (descending the u chain)
        out = []
        uu = u
        while uu != meet:
            pv, ke = parent[uu]
            # traversal uu -> pv along edge ke; edge oriented point->line
            p, l = flags[ke]
            sign = 1 if (uu == vtx_p(p) and pv == vtx_l(l)) else -1
            out.append((ke, sign))
            uu = pv
        # path meet -> v (reverse of path_v)
        for (child, par, ke) in reversed(path_v):
            # traversal par -> child
            p, l = flags[ke]
            sign = 1 if (par == vtx_p(p) and child == vtx_l(l)) else -1
            out.append((ke, sign))
        return out

    # fundamental cycles: B is 21 x 8 with B[nontree[j]] = e_j
    Bcols = []
    for k in nontree:
        p, l = flags[k]
        c = [0] * 21
        c[k] = 1
        for (ke, sign) in tree_path(vtx_p(p), vtx_l(l)):
            c[ke] -= sign
        Bcols.append(c)
    B = cols_to_mat(Bcols)

    # rho(gamma) = (P_gamma B)[nontree rows]; B[nontree] = I ensures this.
    def flag_perm(i):
        return [fidx[act_flag(i, f)] for f in flags]

    def rho_of(i):
        pm = flag_perm(i)
        PB = [None] * 21
        for e in range(21):
            PB[pm[e]] = B[e]
        R = [PB[k] for k in nontree]
        # verify B * R == PB exactly
        BR = mat_mul(B, R)
        assert mat_eq(BR, PB), "rho verification failed"
        return R

    rho = [rho_of(i) for i in range(168)]

    # ---- registered subgroup choices (deterministic) ----
    orders = [order(i) for i in range(168)]
    s_idx = next(i for i in range(168) if orders[i] == 7)
    C7 = set()
    x = s_idx
    while x not in C7:
        C7.add(x)
        x = mul(x, s_idx)
    assert len(C7) == 7
    N7 = [i for i in range(168) if mul(mul(i, s_idx), inv(i)) in C7]
    g_idx = next(i for i in N7 if orders[i] == 3)
    Cg = {g_idx, mul(g_idx, g_idx), e_idx}
    N3 = [i for i in range(168)
          if mul(mul(i, g_idx), inv(i)) in {g_idx, mul(g_idx, g_idx)}]
    cent_g = [i for i in range(168) if mul(i, g_idx) == mul(g_idx, i)]
    t_idx = next(i for i in N3 if orders[i] == 2)

    return {
        "els": els, "idx": idx, "e_idx": e_idx,
        "mul": mul, "inv": inv, "order": order, "orders": orders,
        "points": points, "lines": lines, "incident": incident,
        "flags": flags, "fidx": fidx,
        "act_point": act_point, "act_line": act_line, "act_flag": act_flag,
        "boundary": boundary, "B": B, "nontree": nontree,
        "flag_perm": flag_perm, "rho": rho,
        "s_idx": s_idx, "C7": C7, "N7": N7,
        "g_idx": g_idx, "Cg": Cg, "N3": N3, "cent_g": cent_g,
        "t_idx": t_idx,
    }


# ----------------------------------------------------------------------
# check reporting
# ----------------------------------------------------------------------

class Checker:
    def __init__(self):
        self.n_pass = 0
        self.n_fail = 0

    def check(self, name, ok):
        ok = bool(ok)
        print("[%s] %s" % ("PASS" if ok else "FAIL", name))
        if ok:
            self.n_pass += 1
        else:
            self.n_fail += 1
        return ok

    def finish(self):
        print("checks: %d passed, %d failed" % (self.n_pass, self.n_fail))
        if self.n_fail == 0:
            print("ALL_CHECKS_PASSED")
        else:
            print("CHECKS_FAILED")
        return self.n_fail == 0
