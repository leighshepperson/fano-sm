"""
lib_gauge_colour_twin.py -- fresh, self-contained exact-arithmetic library for the colour unit
adversarial twin (blind reproduction).  No code or data is taken from the
primary investigation.  All identity-level arithmetic is exact (python ints).

Contents
  * exact integer linear algebra: row HNF with unimodular transform,
    full (saturated) integer kernels, rowspan membership/coordinates,
    Smith normal form with V^{-1} tracking (quotient invariants + explicit
    generators of cyclic factors).
  * GL(3,2) as permutations of the 7 nonzero vectors of F_2^3,
    Fano lines, Heawood incidence boundary (14 x 21),
    Steinberg lattice St = integer kernel (rank 8, saturated) with an
    explicit rho: G -> GL_8(Z) built from a spanning-tree cycle basis.
"""

from itertools import product

# =====================================================================
# exact integer linear algebra
# =====================================================================

def identity(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def transpose(M):
    return [list(col) for col in zip(*M)]


def mat_mul(A, B):
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) for col in Bt] for row in A]


def mat_vec(A, v):
    return [sum(a * b for a, b in zip(row, v)) for row in A]


def vec_sub(u, v):
    return [a - b for a, b in zip(u, v)]


def vec_add(u, v):
    return [a + b for a, b in zip(u, v)]


def vec_scale(c, v):
    return [c * a for a in v]


def is_zero(v):
    return all(x == 0 for x in v)


def row_hnf_transform(M):
    """Row Hermite-style echelon form over Z.

    Returns (H, U, rank, pivots) with U unimodular, U*M == H,
    H in echelon form with positive pivots and entries above each pivot
    reduced into [0, pivot).
    """
    m = [list(r) for r in M]
    nrows = len(m)
    ncols = len(m[0]) if nrows else 0
    U = identity(nrows)
    r = 0
    pivots = []
    for c in range(ncols):
        if r >= nrows:
            break
        while True:
            piv = -1
            best = None
            for i in range(r, nrows):
                v = m[i][c]
                if v != 0 and (best is None or abs(v) < best):
                    best = abs(v)
                    piv = i
            if piv == -1:
                break
            if piv != r:
                m[r], m[piv] = m[piv], m[r]
                U[r], U[piv] = U[piv], U[r]
            p = m[r][c]
            clean = True
            for i in range(r + 1, nrows):
                if m[i][c] != 0:
                    q = m[i][c] // p
                    if q:
                        m[i] = [a - q * b for a, b in zip(m[i], m[r])]
                        U[i] = [a - q * b for a, b in zip(U[i], U[r])]
                    if m[i][c] != 0:
                        clean = False
            if clean:
                break
        if r < nrows and m[r][c] != 0:
            if m[r][c] < 0:
                m[r] = [-a for a in m[r]]
                U[r] = [-a for a in U[r]]
            p = m[r][c]
            for i in range(r):
                q = m[i][c] // p
                if q:
                    m[i] = [a - q * b for a, b in zip(m[i], m[r])]
                    U[i] = [a - q * b for a, b in zip(U[i], U[r])]
            pivots.append(c)
            r += 1
    return m, U, r, pivots


def int_right_kernel(M):
    """Basis (list of row vectors) of the FULL integer kernel {x : M x = 0}.

    Automatically saturated: Z^n / ker embeds in Z^m.
    Method: row-reduce M^T with transform U; rows of U mapping to zero rows
    of the echelon form form a Z-basis of the kernel (U unimodular).
    """
    mrows = len(M)
    ncols = len(M[0])
    MT = [[M[i][j] for i in range(mrows)] for j in range(ncols)]
    H, U, r, _ = row_hnf_transform(MT)
    ker = []
    for i in range(ncols):
        if all(v == 0 for v in H[i]):
            ker.append(U[i])
    assert len(ker) == ncols - r
    return ker


class RowspanReducer:
    """Integer-span membership / coordinates for the rowspan of B."""

    def __init__(self, B):
        self.B = [list(r) for r in B]
        self.H, self.U, self.rank, self.pivots = row_hnf_transform(self.B)

    def coords(self, w):
        """Return c (len = #rows of B) with c*B == w over Z, else None."""
        w = list(w)
        q = [0] * self.rank
        for i in range(self.rank):
            c = self.pivots[i]
            p = self.H[i][c]
            if w[c] % p != 0:
                return None
            f = w[c] // p
            q[i] = f
            if f:
                w = [a - f * b for a, b in zip(w, self.H[i])]
        if not is_zero(w):
            return None
        nrows = len(self.B)
        out = [0] * nrows
        for i in range(self.rank):
            if q[i]:
                for j in range(nrows):
                    out[j] += q[i] * self.U[i][j]
        return out

    def contains(self, w):
        return self.coords(w) is not None


def snf_with_vinv(M):
    """Smith normal form of M (m x n) tracking V^{-1} only.

    Returns (invariants, Vinv, rank):
      there exist unimodular U, V with U*M*V = diag(invariants, 0...),
      invariants positive with d_i | d_{i+1}.
      For the quotient Z^n / rowspan(M):
        Z^n / rowspan(M)  =  (+)_i  Z/d_i  (+)  Z^(n - rank),
      where the class of row i of Vinv generates the Z/d_i factor and the
      classes of rows rank..n-1 of Vinv generate the free part.
    """
    A = [list(r) for r in M]
    m = len(A)
    n = len(A[0]) if m else 0
    Vinv = identity(n)

    def colswap(i, j):
        for r_ in range(m):
            A[r_][i], A[r_][j] = A[r_][j], A[r_][i]
        Vinv[i], Vinv[j] = Vinv[j], Vinv[i]

    def colneg(i):
        for r_ in range(m):
            A[r_][i] = -A[r_][i]
        Vinv[i] = [-x for x in Vinv[i]]

    def coladd(j, q, i):
        # col_j += q * col_i    (V := V*(I + q E_ij), Vinv := (I - q E_ij)*Vinv)
        for r_ in range(m):
            A[r_][j] += q * A[r_][i]
        Vinv[i] = [a - q * b for a, b in zip(Vinv[i], Vinv[j])]

    def diagonalize():
        t = 0
        while t < m and t < n:
            while True:
                piv = None
                best = None
                for i in range(t, m):
                    row = A[i]
                    for j in range(t, n):
                        v = row[j]
                        if v != 0 and (best is None or abs(v) < best):
                            best = abs(v)
                            piv = (i, j)
                if piv is None:
                    return t
                i0, j0 = piv
                if i0 != t:
                    A[t], A[i0] = A[i0], A[t]
                if j0 != t:
                    colswap(t, j0)
                p = A[t][t]
                dirty = False
                for i in range(t + 1, m):
                    if A[i][t]:
                        q = A[i][t] // p
                        if q:
                            A[i] = [a - q * b for a, b in zip(A[i], A[t])]
                        if A[i][t]:
                            dirty = True
                for j in range(t + 1, n):
                    if A[t][j]:
                        q = A[t][j] // p
                        if q:
                            coladd(j, -q, t)
                        if A[t][j]:
                            dirty = True
                if not dirty:
                    break
            if A[t][t] < 0:
                colneg(t)
            t += 1
        return t

    rank = diagonalize()
    # enforce divisibility chain d_i | d_{i+1}
    guard = 0
    while True:
        guard += 1
        assert guard < 10000, "SNF divisibility loop failed to terminate"
        viol = None
        for i in range(rank - 1):
            if A[i + 1][i + 1] % A[i][i] != 0:
                viol = i
                break
        if viol is None:
            break
        A[viol] = [x + y for x, y in zip(A[viol], A[viol + 1])]
        rank = diagonalize()
    invariants = [A[i][i] for i in range(min(m, n)) if i < rank]
    return invariants, Vinv, rank


def quotient_of_lattices(K, image_gens):
    """Quotient (Z-span of rows K) / (Z-span of rows image_gens).

    Requires every image generator to lie in the integer rowspan of K
    (asserted).  Returns (invariants, free_rank, torsion_generators)
    where torsion_generators are ambient vectors (same length as rows of K)
    generating the Z/d_i factors with d_i > 1.
    """
    red = RowspanReducer(K)
    C = []
    for w in image_gens:
        c = red.coords(w)
        assert c is not None, "image generator not in integer span of kernel basis"
        C.append(c)
    k = len(K)
    invariants, Vinv, rank = snf_with_vinv(C)
    free_rank = k - rank
    tors = []
    for i, d in enumerate(invariants):
        if d > 1:
            amb = [0] * len(K[0])
            for j in range(k):
                if Vinv[i][j]:
                    amb = [a + Vinv[i][j] * b for a, b in zip(amb, K[j])]
            tors.append((d, amb))
    return invariants, free_rank, tors


# =====================================================================
# GL(3,2), Fano plane, Heawood boundary, Steinberg lattice, rho
# =====================================================================

def _parity(x):
    return bin(x).count("1") & 1


def build_group():
    """All 168 elements of GL(3,2) as permutation tuples of {1..7}.

    Vectors of F_2^3 encoded 1..7 (bitmask).  perm[v-1] = g(v).
    """
    perms = []
    for r0 in range(1, 8):
        for r1 in range(1, 8):
            for r2 in range(1, 8):
                img = tuple(
                    4 * _parity(r0 & v) + 2 * _parity(r1 & v) + _parity(r2 & v)
                    for v in range(1, 8)
                )
                if 0 not in img:  # 0 not hit  <=>  invertible (see NOTES)
                    perms.append(img)
    assert len(perms) == 168
    return perms


def compose(g, h):
    """(g*h)(v) = g(h(v)) -- left action convention."""
    return tuple(g[h[v] - 1] for v in range(7))


def perm_inverse(g):
    inv = [0] * 7
    for v in range(7):
        inv[g[v] - 1] = v + 1
    return tuple(inv)


def perm_order(g):
    e = tuple(range(1, 8))
    p = g
    n = 1
    while p != e:
        p = compose(p, g)
        n += 1
    return n


def fano_lines():
    lines = set()
    for a in range(1, 8):
        for b in range(a + 1, 8):
            c = a ^ b
            lines.add(frozenset((a, b, c)))
    lines = sorted(lines, key=lambda L: sorted(L))
    assert len(lines) == 7
    return lines


class Steinberg:
    """Heawood boundary, spanning-tree cycle basis, rho: G -> GL_8(Z)."""

    def __init__(self):
        self.G = build_group()
        self.e_idx = self.G.index(tuple(range(1, 8)))
        self.idx = {g: i for i, g in enumerate(self.G)}
        self.lines = fano_lines()
        self.line_idx = {L: i for i, L in enumerate(self.lines)}

        # edges: (point v in 1..7, line index li), ordered
        self.edges = []
        for li, L in enumerate(self.lines):
            for v in sorted(L):
                self.edges.append((v, li))
        assert len(self.edges) == 21
        self.edge_idx = {ed: i for i, ed in enumerate(self.edges)}

        # boundary D: 14 x 21, vertices 0..6 = points v-1, 7..13 = lines
        # edge (v, li) oriented point -> line:  D[point] = -1, D[line] = +1
        self.D = [[0] * 21 for _ in range(14)]
        for ei, (v, li) in enumerate(self.edges):
            self.D[v - 1][ei] = -1
            self.D[7 + li][ei] = 1

        # spanning tree by BFS on the Heawood graph (14 vertices)
        adj = {u: [] for u in range(14)}
        for ei, (v, li) in enumerate(self.edges):
            a, b = v - 1, 7 + li
            adj[a].append((b, ei))
            adj[b].append((a, ei))
        parent = {0: (None, None)}
        order = [0]
        qi = 0
        while qi < len(order):
            u = order[qi]
            qi += 1
            for (w, ei) in adj[u]:
                if w not in parent:
                    parent[w] = (u, ei)
                    order.append(w)
        assert len(parent) == 14, "Heawood graph must be connected"
        tree_edges = set(ei for (_, ei) in parent.values() if ei is not None)
        assert len(tree_edges) == 13
        self.nontree = [ei for ei in range(21) if ei not in tree_edges]
        assert len(self.nontree) == 8

        def path_to_root(u):
            path = [u]
            while parent[u][0] is not None:
                u = parent[u][0]
                path.append(u)
            return path

        # fundamental cycles: coefficient +1 on the non-tree edge
        self.basis = []
        for ei in self.nontree:
            v, li = self.edges[ei]
            a, b = v - 1, 7 + li          # edge oriented a(point) -> b(line)
            c = [0] * 21
            c[ei] = 1                      # traverse a -> b along orientation
            pa, pb = path_to_root(a), path_to_root(b)
            sa, sb = set(pa), set(pb)
            # least common ancestor: first vertex of pb also in pa
            lca = next(u for u in pb if u in sa)
            walk = pb[: pb.index(lca) + 1]                # b .. lca
            walk += list(reversed(pa[: pa.index(lca)]))    # lca(excl) .. a? no:
            # reversed(pa[:idx]) yields path lca_child .. a, giving b..lca..a
            for x, y in zip(walk, walk[1:]):
                fe = None
                for (w, ee) in adj[x]:
                    if w == y and ee in tree_edges:
                        fe = ee
                        break
                assert fe is not None
                pv, pl = self.edges[fe]
                # edge fe oriented (pv-1) -> (7+pl); traversal x -> y
                c[fe] += 1 if (x == pv - 1) else -1
            self.basis.append(c)

        # coordinates of a cycle z: its entries at the non-tree edges
        # rho(g)[j][i] = (g . basis_i)[nontree_j]
        self.rho_cache = {}

    def edge_perm(self, g):
        """pi_g as a list: edge ei -> pi[ei]."""
        pi = [0] * 21
        for ei, (v, li) in enumerate(self.edges):
            gv = g[v - 1]
            gL = frozenset(g[x - 1] for x in self.lines[li])
            pi[ei] = self.edge_idx[(gv, self.line_idx[gL])]
        return pi

    def act_edge_vector(self, g, z):
        """(g.z)[pi(e)] = z[e]."""
        pi = self.edge_perm(g)
        out = [0] * 21
        for ei in range(21):
            out[pi[ei]] = z[ei]
        return out

    def rho(self, g):
        """8x8 integer matrix of g on St in the fundamental-cycle basis
        (column convention: coords(g.z) = rho(g) @ coords(z))."""
        if g in self.rho_cache:
            return self.rho_cache[g]
        cols = []
        for c in self.basis:
            gc = self.act_edge_vector(g, c)
            cols.append([gc[ej] for ej in self.nontree])
        R = [[cols[i][j] for i in range(8)] for j in range(8)]
        self.rho_cache[g] = R
        return R

    def verify_rho_column(self, g):
        """Exact check: for every basis cycle, g.c == sum_j rho[j][i] * c_j."""
        R = self.rho(g)
        for i, c in enumerate(self.basis):
            gc = self.act_edge_vector(g, c)
            rec = [0] * 21
            for j in range(8):
                if R[j][i]:
                    rec = [a + R[j][i] * b for a, b in zip(rec, self.basis[j])]
            if rec != gc:
                return False
        return True


# =====================================================================
# Z[C3] group-ring arithmetic (for the resolution chain map)
# =====================================================================

def c3_mul(u, v):
    """Product in Z[C3], elements as [c0, c1, c2] (coeffs of 1, g, g^2)."""
    out = [0, 0, 0]
    for i in range(3):
        for j in range(3):
            out[(i + j) % 3] += u[i] * v[j]
    return out


def c3_phi(u):
    """Ring automorphism induced by g -> g^2."""
    return [u[0], u[2], u[1]]


def c3_eval(u, A_pows):
    """Evaluate u = c0 + c1 g + c2 g^2 at a matrix: c0 I + c1 A + c2 A^2."""
    n = len(A_pows[0])
    out = [[0] * n for _ in range(n)]
    for k in range(3):
        if u[k]:
            for r in range(n):
                for c in range(n):
                    out[r][c] += u[k] * A_pows[k][r][c]
    return out
