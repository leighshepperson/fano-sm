"""
independent_lattice_parity_common.py -- BLIND ADVERSARIAL TWIN for program item the parity suite (duality grammar signs).

Fresh, self-contained exact-integer machinery. No external certs, no primary code.

Contents:
  * exact integer linear algebra: matmul, extended gcd, saturated integer kernel
    (iterative row-constraint method -- NOT Smith-form-of-the-whole-matrix, so it
    is an independent route), Smith normal form WITH transforms, integer left
    inverses, integer linear solving.
  * Fano plane / Heawood graph construction: 7 points (nonzero vectors of F_2^3),
    7 lines (nonzero functionals), 21 flags, 14x21 signed incidence boundary.
  * G = GL(3,2) as 168 matrices, acting on points (v -> Mv) and lines
    (w -> M^{-T} w), hence on vertices and flags of the Heawood graph.
  * the polarity d : p -> p^perp (standard dot form), a side-swapping graph
    automorphism; chain-level action on the edge lattice is the SIGNED
    permutation (orientation point->line is reversed), which is the unique
    convention making (edge map, vertex permutation) a chain map of the
    incidence complex.  Both signs are exposed so the convention fork can be
    tested downstream.
  * St = saturated integer kernel of the boundary (rank 8) with explicit
    rho: <G, d> -> GL_8(Z) via an integer left inverse of the kernel basis.
  * generic H^1(H; M) machine for a subgroup H given by generators, via
    Cayley-graph consistency: a 1-cocycle is determined by its values on the
    generators; every non-tree Cayley edge contributes 8 linear conditions.
    H^1 = ker(E)/B^1 computed by exact SNF.
"""

from itertools import product

# ----------------------------------------------------------------------
# exact integer linear algebra
# ----------------------------------------------------------------------

def mat_mul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    assert len(A[0]) == k
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) for col in Bt] for row in A]

def mat_vec(A, v):
    return [sum(a * b for a, b in zip(row, v)) for row in A]

def mat_add(A, B):
    return [[a + b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]

def mat_sub(A, B):
    return [[a - b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]

def mat_scal(c, A):
    return [[c * a for a in row] for row in A]

def eye(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]

def zeros(n, m):
    return [[0] * m for _ in range(n)]

def transpose(A):
    return [list(r) for r in zip(*A)]

def mat_eq(A, B):
    return len(A) == len(B) and all(ra == rb for ra, rb in zip(A, B))

def is_zero_mat(A):
    return all(all(x == 0 for x in row) for row in A)

def extgcd(a, b):
    """return (g, x, y) with a*x + b*y = g = gcd(a,b) >= 0."""
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        old_r, old_s, old_t = -old_r, -old_s, -old_t
    return old_r, old_s, old_t


def kernel_int(rows, n):
    """Saturated integer kernel of the linear map Z^n -> Z^r given by `rows`.

    Maintains a unimodular-generated basis of the current solution lattice and
    intersects with each row constraint via extended-gcd column operations.
    Returns list of basis columns (each a list of n ints).  The returned set
    of columns spans {x in Z^n : rows . x = 0} exactly (saturated).
    """
    basis = [[1 if i == j else 0 for i in range(n)] for j in range(n)]  # columns
    for r in rows:
        vals = [sum(ri * ci for ri, ci in zip(r, col)) for col in basis]
        nz = [j for j, v in enumerate(vals) if v != 0]
        if not nz:
            continue
        p = nz[0]
        for j in nz[1:]:
            g, x, y = extgcd(vals[p], vals[j])
            vp, vj = vals[p], vals[j]
            colp, colj = basis[p], basis[j]
            newp = [x * a + y * b for a, b in zip(colp, colj)]
            newj = [(-vj // g) * a + (vp // g) * b for a, b in zip(colp, colj)]
            basis[p], basis[j] = newp, newj
            vals[p], vals[j] = g, 0
        del basis[p]
    return basis


def snf_with_transforms(A):
    """Smith normal form: returns (U, D, V) with U*A*V = D, U,V unimodular,
    D diagonal with nonnegative entries d1 | d2 | ... ."""
    m = len(A)
    n = len(A[0]) if m else 0
    D = [list(r) for r in A]
    U = eye(m)
    V = eye(n)

    def row_op(i, j, g, x, y, a, b):
        # (row_i, row_j) <- (x*row_i + y*row_j, a*row_i + b*row_j)
        for M in (D, U):
            ri, rj = M[i], M[j]
            M[i] = [x * p + y * q for p, q in zip(ri, rj)]
            M[j] = [a * p + b * q for p, q in zip(ri, rj)]

    def col_op(i, j, g, x, y, a, b):
        for M in (D, V):
            for row in M:
                p, q = row[i], row[j]
                row[i] = x * p + y * q
                row[j] = a * p + b * q

    t = 0
    while t < min(m, n):
        # find pivot: nonzero entry of min abs value in submatrix
        piv = None
        best = None
        for i in range(t, m):
            for j in range(t, n):
                v = D[i][j]
                if v != 0 and (best is None or abs(v) < best):
                    best = abs(v)
                    piv = (i, j)
        if piv is None:
            break
        pi, pj = piv
        # move pivot to (t,t)
        if pi != t:
            D[pi], D[t] = D[t], D[pi]
            U[pi], U[t] = U[t], U[pi]
        if pj != t:
            for M in (D, V):
                for row in M:
                    row[pj], row[t] = row[t], row[pj]
        # clear row and column t
        while True:
            done = True
            for i in range(t + 1, m):
                if D[i][t] != 0:
                    done = False
                    a, b = D[t][t], D[i][t]
                    if b % a == 0:
                        q = b // a
                        for M in (D, U):
                            M[i] = [p - q * s for p, s in zip(M[i], M[t])]
                    else:
                        g, x, y = extgcd(a, b)
                        row_op(t, i, g, x, y, -(b // g), a // g)
            for j in range(t + 1, n):
                if D[t][j] != 0:
                    done = False
                    a, b = D[t][t], D[t][j]
                    if b % a == 0:
                        q = b // a
                        for M in (D, V):
                            for row in M:
                                row[j] -= q * row[t]
                    else:
                        g, x, y = extgcd(a, b)
                        col_op(t, j, g, x, y, -(b // g), a // g)
            if done:
                break
        # divisibility condition: D[t][t] must divide everything below-right
        fix = None
        for i in range(t + 1, m):
            for j in range(t + 1, n):
                if D[i][j] % D[t][t] != 0:
                    fix = (i, j)
                    break
            if fix:
                break
        if fix:
            i, j = fix
            # add row i to row t, then loop again
            for M in (D, U):
                M[t] = [p + q for p, q in zip(M[t], M[i])]
            continue
        if D[t][t] < 0:
            for M in (D, U):
                M[t] = [-p for p in M[t]]
        t += 1
    return U, D, V


def bareiss_det(A):
    """Fraction-free determinant of a square integer matrix."""
    M = [list(r) for r in A]
    n = len(M)
    sign = 1
    prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            sw = None
            for i in range(k + 1, n):
                if M[i][k] != 0:
                    sw = i
                    break
            if sw is None:
                return 0
            M[k], M[sw] = M[sw], M[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


def left_inverse_saturated(K):
    """K: n x k integer, columns a basis of a SATURATED sublattice
    (SNF diag all 1).  Returns integer k x n matrix L with L*K = I_k."""
    U, D, V = snf_with_transforms(K)
    k = len(K[0])
    for i in range(k):
        assert D[i][i] == 1, "lattice not saturated / not full column rank"
    # U K V = [I;0]  =>  [I_k | 0] U K V = I_k  => (V [I_k|0] U) K = I
    top = [U[i] for i in range(k)]         # k x n
    L = mat_mul(V, top)
    assert mat_eq(mat_mul(L, K), eye(k))
    return L


def solve_int(A, b):
    """Solve A y = b over Z.  Returns y (list) or None if no integer solution.
    A: m x n, b: length m."""
    U, D, V = snf_with_transforms(A)
    m, n = len(A), len(A[0])
    c = mat_vec(U, b)
    y0 = [0] * n
    r = min(m, n)
    for i in range(m):
        d = D[i][i] if i < r else 0
        if d == 0:
            if c[i] != 0:
                return None
        else:
            if c[i] % d != 0:
                return None
            y0[i] = c[i] // d
    y = mat_vec(V, y0)
    assert mat_vec(A, y) == b
    return y


def mat_inv_unimodular(U):
    """Exact inverse of a unimodular integer matrix (integer output)."""
    n = len(U)
    det = bareiss_det(U)
    assert det in (1, -1), "matrix not unimodular"
    # adjugate via cofactors using Bareiss dets (n is small everywhere we use this)
    inv = zeros(n, n)
    for i in range(n):
        for j in range(n):
            minor = [[U[r][c] for c in range(n) if c != j] for r in range(n) if r != i]
            co = bareiss_det(minor) if n > 1 else 1
            inv[j][i] = ((-1) ** (i + j)) * co * det  # det = 1/det for +-1
    assert mat_eq(mat_mul(inv, U), eye(n))
    return inv


# ----------------------------------------------------------------------
# F_2^3, Fano plane, Heawood graph
# ----------------------------------------------------------------------

def bits(v):
    return ((v >> 0) & 1, (v >> 1) & 1, (v >> 2) & 1)

def unbits(b):
    return b[0] | (b[1] << 1) | (b[2] << 2)

def f2_matvec(M, v):
    b = bits(v)
    nb = tuple(sum(M[i][j] * b[j] for j in range(3)) % 2 for i in range(3))
    return unbits(nb)

def f2_matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) % 2 for j in range(3)] for i in range(3)]

def f2_det(M):
    return (M[0][0]*(M[1][1]*M[2][2]+M[1][2]*M[2][1])
            + M[0][1]*(M[1][0]*M[2][2]+M[1][2]*M[2][0])
            + M[0][2]*(M[1][0]*M[2][1]+M[1][1]*M[2][0])) % 2

def f2_inv(M):
    # brute force inverse over F2 (only 3x3)
    for cand in ALL_GL32:
        if f2_matmul(M, cand) == eye3_f2():
            return cand
    raise ValueError("not invertible")

def eye3_f2():
    return [[1,0,0],[0,1,0],[0,0,1]]

def dot2(v, w):
    bv, bw = bits(v), bits(w)
    return (bv[0]*bw[0] + bv[1]*bw[1] + bv[2]*bw[2]) % 2

POINTS = list(range(1, 8))          # nonzero vectors
LINES = list(range(1, 8))           # nonzero functionals
# vertex indexing: 0..6 = point v (index v-1), 7..13 = line w (index 7 + w-1)
def pt_idx(p): return p - 1
def ln_idx(w): return 7 + (w - 1)

FLAGS = [(p, w) for p in POINTS for w in LINES if dot2(p, w) == 0]
FLAG_INDEX = {f: i for i, f in enumerate(FLAGS)}

def boundary_matrix():
    """14 x 21 signed incidence boundary: edge (p,w) -> [pt p] - [line w]."""
    B = zeros(14, 21)
    for e, (p, w) in enumerate(FLAGS):
        B[pt_idx(p)][e] = 1
        B[ln_idx(w)][e] = -1
    return B

# all of GL(3,2)
ALL_GL32 = []
for entries in product((0, 1), repeat=9):
    M = [list(entries[0:3]), list(entries[3:6]), list(entries[6:9])]
    if f2_det(M) == 1:
        ALL_GL32.append(M)
assert len(ALL_GL32) == 168


# ----------------------------------------------------------------------
# elements of the extended group E = <G, d>  (order 336)
# represented as (flagperm tuple(21), vertexperm tuple(14), sign, tag)
#   sign = +1 for collineations (side-preserving), -1 for correlations
#   (the sign is the chain-level action on the oriented edge lattice)
# ----------------------------------------------------------------------

class Elt:
    __slots__ = ("fp", "vp", "sign")
    def __init__(self, fp, vp, sign):
        self.fp = tuple(fp)
        self.vp = tuple(vp)
        self.sign = sign
    def key(self):
        return (self.fp, self.sign)
    def __eq__(self, other):
        return self.fp == other.fp and self.sign == other.sign
    def __hash__(self):
        return hash((self.fp, self.sign))

def compose(e1, e2):
    """element e1*e2 acting as e1 after e2 (left action composition)."""
    fp = tuple(e1.fp[j] for j in e2.fp)
    vp = tuple(e1.vp[j] for j in e2.vp)
    return Elt(fp, vp, e1.sign * e2.sign)

def inverse(e):
    fp = [0] * 21
    vp = [0] * 14
    for i, j in enumerate(e.fp):
        fp[j] = i
    for i, j in enumerate(e.vp):
        vp[j] = i
    return Elt(fp, vp, e.sign)

def elt_of_matrix(M):
    """collineation from M in GL(3,2): points v->Mv, lines w -> M^{-T} w."""
    Minv = f2_inv(M)
    MinvT = [list(r) for r in zip(*Minv)]
    vp = [0] * 14
    for p in POINTS:
        vp[pt_idx(p)] = pt_idx(f2_matvec(M, p))
    for w in LINES:
        vp[ln_idx(w)] = ln_idx(f2_matvec(MinvT, w))
    fp = [0] * 21
    for e, (p, w) in enumerate(FLAGS):
        img = (f2_matvec(M, p), f2_matvec(MinvT, w))
        fp[e] = FLAG_INDEX[img]
    return Elt(fp, vp, +1)

def polarity_d():
    """p -> line p, line w -> point w (standard dot form).  Sign -1 on edges."""
    vp = [0] * 14
    for p in POINTS:
        vp[pt_idx(p)] = ln_idx(p)
    for w in LINES:
        vp[ln_idx(w)] = pt_idx(w)
    fp = [0] * 21
    for e, (p, w) in enumerate(FLAGS):
        fp[e] = FLAG_INDEX[(w, p)]
    return Elt(fp, vp, -1)

def edge_matrix(e):
    """21x21 signed permutation matrix Q_e on the oriented edge lattice."""
    Q = zeros(21, 21)
    for j in range(21):
        Q[e.fp[j]][j] = e.sign
    return Q

def vertex_matrix(e):
    P = zeros(14, 14)
    for j in range(14):
        P[e.vp[j]][j] = 1
    return P


# ----------------------------------------------------------------------
# Steinberg lattice and rho
# ----------------------------------------------------------------------

class Steinberg:
    def __init__(self):
        B = boundary_matrix()
        cols = kernel_int(B, 21)          # saturated integer kernel of boundary
        assert len(cols) == 8, f"kernel rank {len(cols)} != 8"
        self.K = [[c[i] for c in cols] for i in range(21)]   # 21 x 8
        # saturation check via SNF
        U, D, V = snf_with_transforms(self.K)
        assert all(D[i][i] == 1 for i in range(8)), "kernel basis not saturated"
        self.Linv = left_inverse_saturated(self.K)           # 8 x 21
        self._rho_cache = {}
        self.B = B

    def apply_edge(self, e, K=None):
        """Q_e * K  computed by signed row permutation."""
        K = K if K is not None else self.K
        n = len(K)
        out = [None] * n
        for j in range(n):
            out[e.fp[j]] = [e.sign * x for x in K[j]]
        return out

    def rho(self, e):
        key = e.key()
        if key in self._rho_cache:
            return self._rho_cache[key]
        QK = self.apply_edge(e)          # 21 x 8
        R = mat_mul(self.Linv, QK)       # 8 x 8
        assert mat_eq(mat_mul(self.K, R), QK), "edge action does not preserve kernel"
        self._rho_cache[key] = R
        return R


# ----------------------------------------------------------------------
# the group G as elements, and useful subgroup generators
# ----------------------------------------------------------------------

def build_G():
    """dict key->Elt for all 168 collineations; also return list."""
    elems = [elt_of_matrix(M) for M in ALL_GL32]
    d = {}
    for e, M in zip(elems, ALL_GL32):
        assert e.key() not in d, "action on flags not faithful?"
        d[e.key()] = (e, M)
    return elems, d

# specific matrices
A_MAT = [[1, 1, 0], [0, 1, 0], [0, 0, 1]]                    # transvection, order 2
# F8 = F2[x]/(x^3+x+1), basis {1,x,x^2}:  x.1=x, x.x=x^2, x.x^2=x^3=x+1
S_MAT = [[0, 0, 1], [1, 0, 1], [0, 1, 0]]                    # mult by x, order 7
# Frobenius v->v^2:  1->1, x->x^2, x^2->x^4=x^2+x
PHI_MAT = [[1, 0, 0], [0, 0, 1], [0, 1, 1]]                  # order 3, phi s phi^-1 = s^2


def group_closure(gens):
    """BFS closure of a set of Elt generators; returns list of Elt in BFS order
    and dict key->Elt."""
    ident = None
    # identity element
    fp = tuple(range(21)); vp = tuple(range(14))
    ident = Elt(fp, vp, +1)
    seen = {ident.key(): ident}
    order = [ident]
    frontier = [ident]
    while frontier:
        nxt = []
        for g in frontier:
            for s in gens:
                h = compose(g, s)
                if h.key() not in seen:
                    seen[h.key()] = h
                    order.append(h)
                    nxt.append(h)
        frontier = nxt
    return order, seen


# ----------------------------------------------------------------------
# H^1(H; St) for a subgroup H given by generator Elts, via Cayley consistency
# ----------------------------------------------------------------------

def cohomology_H1(st, gens):
    """Compute H^1(H; St) for H = <gens>.

    Returns dict with:
      elements   : list of Elt (BFS order, identity first)
      L          : dict key -> 8 x (8*len(gens)) integer matrix  (c(g) = L_g u)
      K1         : 16-col? (8*len(gens)) x rank kernel basis (columns list)
      invariants : SNF invariant factors of coordinates of B^1 in Z^1
      class data : (U, denomlist) for computing classes in coker
      X          : coordinate matrix of coboundaries
    """
    ng = len(gens)
    nun = 8 * ng
    ident_fp = tuple(range(21))
    L = {}
    rows_E = []

    # S_s blocks: c(s_i) = block i of u
    def S_block(i):
        S = zeros(8, nun)
        for r in range(8):
            S[r][8 * i + r] = 1
        return S

    Sb = [S_block(i) for i in range(ng)]

    order, seen = group_closure(gens)
    ident = order[0]
    L[ident.key()] = zeros(8, nun)
    # BFS again, assigning L along a tree, collecting non-tree equations
    visited = {ident.key()}
    frontier = [ident]
    while frontier:
        nxt = []
        for g in frontier:
            Lg = L[g.key()]
            Rg = st.rho(g)
            for i, s in enumerate(gens):
                h = compose(g, s)
                RgS = mat_mul(Rg, Sb[i])
                cand = mat_add(Lg, RgS)
                if h.key() not in visited:
                    visited.add(h.key())
                    L[h.key()] = cand
                    nxt.append(h)
                else:
                    diff = mat_sub(cand, L[h.key()])
                    if not is_zero_mat(diff):
                        rows_E.extend(diff)
        frontier = nxt
    assert len(visited) == len(order)

    K1cols = kernel_int(rows_E, nun) if rows_E else [ [1 if i==j else 0 for i in range(nun)] for j in range(nun)]
    K1 = [[c[i] for c in K1cols] for i in range(nun)] if K1cols else zeros(nun, 0)
    rk = len(K1cols)

    # coboundaries: for m = e_j, column ( (rho(s_i)-1) e_j )_i
    Bcols = []
    for j in range(8):
        col = []
        for i, s in enumerate(gens):
            Rs = st.rho(s)
            col.extend(Rs[r][j] - (1 if r == j else 0) for r in range(8))
        Bcols.append(col)
    Bmat = [[Bcols[j][i] for j in range(8)] for i in range(nun)]   # nun x 8

    if rk == 0:
        return dict(elements=order, L=L, K1=None, invariants=[], X=None, U=None, gens=gens)

    LK1 = left_inverse_saturated(K1)
    X = mat_mul(LK1, Bmat)                       # rk x 8 coordinates
    assert mat_eq(mat_mul(K1, X), Bmat), "B^1 not inside Z^1 ?!"
    U, D, V = snf_with_transforms(X)
    inv_factors = [D[i][i] for i in range(min(len(D), len(D[0])))]
    return dict(elements=order, L=L, K1=K1, LK1=LK1, invariants=inv_factors,
                X=X, U=U, D=D, gens=gens)
