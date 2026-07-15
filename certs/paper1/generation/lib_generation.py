"""the generation suite primary shared library — EXACT integer/rational arithmetic only.

Registration: certs/lib/data/registered_targets_1.md (binding, adjudicated final).
Paper spine pinned at the converged-paper repo commit 8fd2042f61c3bc0a95b4db291e84a843b392f97d.

Conventions (binding, twin-proof):
  member of Irr(G) = (a, b, d2, y): (a,b) SU(3) Dynkin labels, d2 = SU(2) dim,
  y = integer hypercharge (SM Y = y/6), congruence y = 2t - 3ptilde (mod 6),
  t = (a-b) mod 3 (triality), ptilde = (d2-1) mod 2 (SU(2) parity).
  In sums: m = multiplicity, d2 = SU(2) dim, dim3 = SU(3) dim.
  conj(a,b,d2,y) = (b,a,d2,-y).  Xi = global conjugation on labels.

Charge functionals (classical closed forms, Step 0):
  dim3(a,b)   = (a+1)(b+1)(a+b+2)/2
  A3(a,b)     = dim3*(a-b)(a+2b+3)(2a+b+3)/60          [A3(1,0)=+1]
  twoT3(a,b)  = dim3*(a^2+b^2+ab+3a+3b)/12             [twoT3(1,0)=1]
  twoT2(d)    = d(d^2-1)/6                             [twoT2(2)=1]
  wittenbit(d)= 1 if d = 2 (mod 4) else 0

Per-multiset totals (member r=(a,b,d2,y), multiplicity-expanded lists):
  su3cube  = sum A3(a,b)*d2            (y-independent)
  su3sqU1  = sum twoT3(a,b)*d2*y
  su2sqU1  = sum dim3(a,b)*twoT2(d2)*y
  U1cube   = sum dim3*d2*y^3
  grav     = sum dim3*d2*y
  witten   = sum dim3*wittenbit(d2)    (mod 2)

Anchor W = [(1,0,1,2),(0,0,2,-3)]; registered vector (1,2,-3,-30,0,1).
Completion targets for X (so that W u X vanishes):
  su3cube=-1, su3sqU1=-2, su2sqU1=+3, U1cube=+30, grav=0, witten=1 (mod 2).
"""

from fractions import Fraction
import itertools

# ---------------------------------------------------------------- functionals

def dim3(a, b):
    num = (a + 1) * (b + 1) * (a + b + 2)
    assert num % 2 == 0, (a, b)
    return num // 2

def A3(a, b):
    num = dim3(a, b) * (a - b) * (a + 2 * b + 3) * (2 * a + b + 3)
    assert num % 60 == 0, (a, b)
    return num // 60

def twoT3(a, b):
    num = dim3(a, b) * (a * a + b * b + a * b + 3 * a + 3 * b)
    assert num % 12 == 0, (a, b)
    return num // 12

def twoT2(d):
    num = d * (d * d - 1)
    assert num % 6 == 0, d
    return num // 6

def wittenbit(d):
    return 1 if d % 4 == 2 else 0

def triality(a, b):
    return (a - b) % 3

def su2parity(d):
    return (d - 1) % 2

def residue(a, b, d):
    """L0 descent congruence class of y mod 6 for shape (a,b,d)."""
    return (2 * triality(a, b) - 3 * su2parity(d)) % 6

def member_dim(r):
    a, b, d, y = r
    return dim3(a, b) * d

def conj(r):
    a, b, d, y = r
    return (b, a, d, -y)

def xi_multiset(ms):
    return tuple(sorted(conj(r) for r in ms))

# anomaly vector: (su3cube, su3sqU1, su2sqU1, U1cube, grav, witten mod 2)
def anomaly_vector(ms):
    v = [0, 0, 0, 0, 0, 0]
    for (a, b, d, y) in ms:
        D3 = dim3(a, b)
        v[0] += A3(a, b) * d
        v[1] += twoT3(a, b) * d * y
        v[2] += D3 * twoT2(d) * y
        v[3] += D3 * d * y ** 3
        v[4] += D3 * d * y
        v[5] += D3 * wittenbit(d)
    v[5] %= 2
    return tuple(v)

W_ANCHOR = ((1, 0, 1, 2), (0, 0, 2, -3))          # W = U + H
WBAR_ANCHOR = xi_multiset(W_ANCHOR)               # ((0,1,1,-2),(0,0,2,3)) sorted
W_VECTOR = (1, 2, -3, -30, 0, 1)

def completion_targets(anchor):
    """Targets for X so that anchor u X has vanishing anomaly vector."""
    v = anomaly_vector(anchor)
    return (-v[0], -v[1], -v[2], -v[3], -v[4], (-v[5]) % 2)

def totally_chiral(ms):
    """No member's conjugate is a member (covers self-conjugate members)."""
    s = set(ms)
    for r in ms:
        if conj(r) in s:
            return False
    return True

# ---------------------------------------------------------------- shapes

def colour_irreps(maxdim):
    """All SU(3) Dynkin labels (a,b) with dim3 <= maxdim, canonical order."""
    out = []
    a = 0
    while dim3(a, 0) <= maxdim:
        b = 0
        while dim3(a, b) <= maxdim:
            out.append((a, b))
            b += 1
        a += 1
    return sorted(out, key=lambda ab: (dim3(*ab), ab))

def shapes_upto(maxdim):
    """All shapes (a,b,d2) with dim3*d2 <= maxdim, canonical order."""
    out = []
    for (a, b) in colour_irreps(maxdim):
        D3 = dim3(a, b)
        for d in range(1, maxdim // D3 + 1):
            out.append((a, b, d))
    return sorted(out, key=lambda s: (dim3(s[0], s[1]) * s[2], s))

def shape_dim(s):
    a, b, d = s
    return dim3(a, b) * d

def enumerate_nodes(maxdim, mindim=1):
    """All nonempty multisets of shapes with mindim <= total dim <= maxdim.

    Complete by construction: any multiset with total dim <= maxdim uses only
    shapes of dim <= maxdim, all of which are in shapes_upto(maxdim); the
    recursion allows every multiplicity that fits.  Returns canonical sorted
    tuples of shapes (with repetition).
    """
    shp = shapes_upto(maxdim)
    nodes = []

    def rec2(j, remaining, acc):
        if j == len(shp):
            if acc:
                tot = sum(shape_dim(s) for s in acc)
                if mindim <= tot <= maxdim:
                    nodes.append(tuple(sorted(acc)))
            return
        d = shape_dim(shp[j])
        maxmult = remaining // d
        for m in range(maxmult + 1):
            rec2(j + 1, remaining - m * d, acc + [shp[j]] * m)

    rec2(0, maxdim, [])
    # canonical order: (total dim, node tuple)
    nodes = sorted(set(nodes), key=lambda nd: (sum(shape_dim(s) for s in nd), nd))
    return nodes

def gf_node_count(maxdim):
    """Independent generating-function count of nonempty shape multisets with
    total dim <= maxdim:  prod_m 1/(1-x^m)^{s_m},  s_m = #shapes of dim m."""
    smult = {}
    for s in shapes_upto(maxdim):
        smult[shape_dim(s)] = smult.get(shape_dim(s), 0) + 1
    coeffs = [0] * (maxdim + 1)
    coeffs[0] = 1
    for m, sm in sorted(smult.items()):
        for _ in range(sm):  # multiply by 1/(1-x^m) sm times
            for k in range(m, maxdim + 1):
                coeffs[k] += coeffs[k - m]
    return sum(coeffs) - 1  # nonempty

# ------------------------------------------------- integer affine lattice solve

def _colstyle_hnf(A):
    """Column-style integer elimination: returns (H, V) with A*V = H, V unimodular.

    H is in column echelon form (pivots move left); pure python, exact ints."""
    m = len(A)
    n = len(A[0]) if m else 0
    H = [row[:] for row in A]
    V = [[1 if i == j else 0 for j in range(n)] for i in range(n)]

    def colop_swap(j, k):
        for r in range(m):
            H[r][j], H[r][k] = H[r][k], H[r][j]
        for r in range(n):
            V[r][j], V[r][k] = V[r][k], V[r][j]

    def colop_addmul(j, k, c):
        # col_j += c * col_k
        for r in range(m):
            H[r][j] += c * H[r][k]
        for r in range(n):
            V[r][j] += c * V[r][k]

    def colop_neg(j):
        for r in range(m):
            H[r][j] = -H[r][j]
        for r in range(n):
            V[r][j] = -V[r][j]

    row = 0
    col = 0
    while row < m and col < n:
        # find pivot: nonzero entry in this row at column >= col
        piv = [j for j in range(col, n) if H[row][j] != 0]
        if not piv:
            row += 1
            continue
        # euclidean reduction across columns >= col on this row
        while True:
            piv = [j for j in range(col, n) if H[row][j] != 0]
            if len(piv) == 1:
                break
            piv.sort(key=lambda j: abs(H[row][j]))
            j0 = piv[0]
            for j in piv[1:]:
                q = H[row][j] // H[row][j0]
                colop_addmul(j, j0, -q)
        j0 = [j for j in range(col, n) if H[row][j] != 0][0]
        if j0 != col:
            colop_swap(col, j0)
        if H[row][col] < 0:
            colop_neg(col)
        row += 1
        col += 1
    return H, V

def solve_affine_lattice(A, c):
    """All integer solutions of A k = c:  returns (None, None) if none, else
    (k0, basis) with solution set k0 + Z-span(basis).  Exact."""
    m = len(A)
    n = len(A[0]) if m else 0
    H, V = _colstyle_hnf(A)
    # H = A V column echelon (pivot columns leftmost, zeros above each pivot,
    # non-pivot columns identically zero); solve H u = c by forward
    # substitution over pivots with integrality forced at each pivot.
    resid = list(c)
    u = [0] * n
    pivots = []
    for j in range(n):
        toprow = None
        for r2 in range(m):
            if H[r2][j] != 0:
                toprow = r2
                break
        if toprow is None:
            continue
        pivots.append((toprow, j))
    # pivots have strictly increasing toprow by echelon structure
    seen_rows = set()
    for (r2, j) in pivots:
        if r2 in seen_rows:
            # not echelon — should not happen
            raise RuntimeError("echelon violation")
        seen_rows.add(r2)
    for (r2, j) in pivots:
        val = resid[r2]
        if val % H[r2][j] != 0:
            return None, None
        t = val // H[r2][j]
        u[j] = t
        for rr in range(m):
            resid[rr] -= t * H[rr][j]
    if any(x != 0 for x in resid):
        return None, None
    # particular solution k0 = V u ; kernel basis = columns of V at zero cols of H
    k0 = [sum(V[i][j] * u[j] for j in range(n)) for i in range(n)]
    zero_cols = [j for j in range(n) if all(H[r2][j] == 0 for r2 in range(m))]
    basis = [[V[i][j] for i in range(n)] for j in zero_cols]
    # sanity: A k0 == c and A v == 0 for basis vectors
    for i in range(m):
        assert sum(A[i][t] * k0[t] for t in range(n)) == c[i]
        for v in basis:
            assert sum(A[i][t] * v[t] for t in range(n)) == 0
    return k0, basis

# ---------------------------------------------------------------- node pipeline

def integer_cubic_roots(poly):
    """Integer roots of a nonzero integer polynomial given as coeff list
    [c0, c1, c2, ...] (c_i coeff of t^i).  Exact: rational root theorem."""
    # strip trailing zeros
    p = list(poly)
    while p and p[-1] == 0:
        p.pop()
    assert p, "zero polynomial has no finite root set"
    if len(p) == 1:
        return []  # nonzero constant
    c0 = p[0]
    if c0 == 0:
        # factor t
        return sorted(set([0] + integer_cubic_roots(p[1:])))
    roots = []
    for r in divisors_signed(abs(c0)):
        val = 0
        for c in reversed(p):
            val = val * r + c
        if val == 0:
            roots.append(r)
    return sorted(set(roots))

def divisors_signed(nabs):
    ds = []
    d = 1
    while d * d <= nabs:
        if nabs % d == 0:
            ds += [d, nabs // d]
        d += 1
    out = []
    for d in sorted(set(ds)):
        out += [d, -d]
    return out

class NodeResult(object):
    __slots__ = ("node", "D", "stage", "detail", "solutions", "rank")

    def __init__(self, node, D, stage, detail="", solutions=(), rank=None):
        self.node = node
        self.D = D
        self.stage = stage        # kill stage or 'SOLVED' or 'UNDECIDED'
        self.detail = detail
        self.solutions = tuple(solutions)
        self.rank = rank

def process_node(node, targets, anchor, use_congruence=True,
                 use_chirality=True):
    """Run the registered per-node pipeline (a),(b),(b'),(c),(d).

    node: tuple of shapes (a,b,d) with repetition (canonical order).
    targets: (su3cube, su3sqU1, su2sqU1, U1cube, grav, witten mod 2) for X.
    anchor: multiset whose union with X must be totally chiral (may be ()).
    Returns NodeResult with stage in:
      'kill-a-su3cube', 'kill-a-witten', 'kill-a-congruence',
      'kill-b-linear', "kill-b'-pinned", 'kill-c-cubic', 'kill-d-chirality',
      'SOLVED', 'UNDECIDED', 'INFINITE-FAMILY'
    """
    tgt_c3, tgt_m31, tgt_m21, tgt_cub, tgt_grav, tgt_wit = targets
    n = len(node)
    D = sum(shape_dim(s) for s in node)

    # ---- (a) shape kills
    su3cube = sum(A3(a, b) * d for (a, b, d) in node)
    if su3cube != tgt_c3:
        return NodeResult(node, D, "kill-a-su3cube", "su3cube=%d" % su3cube)
    wit = sum(dim3(a, b) * wittenbit(d) for (a, b, d) in node) % 2
    if wit != tgt_wit % 2:
        return NodeResult(node, D, "kill-a-witten", "witten=%d" % wit)

    # linear rows (coefficients on member y-variables)
    row_m31 = [twoT3(a, b) * d for (a, b, d) in node]
    row_m21 = [dim3(a, b) * twoT2(d) for (a, b, d) in node]
    row_grav = [dim3(a, b) * d for (a, b, d) in node]
    Amat = [row_m31, row_m21, row_grav]
    cvec = [tgt_m31, tgt_m21, tgt_grav]

    if use_congruence:
        r = [residue(a, b, d) for (a, b, d) in node]
        # congruence feasibility: 6 | (c - A r) componentwise (necessary)
        for i in range(3):
            if (cvec[i] - sum(Amat[i][j] * r[j] for j in range(n))) % 6 != 0:
                return NodeResult(node, D, "kill-a-congruence", "row %d" % i)
        cprime = [
            (cvec[i] - sum(Amat[i][j] * r[j] for j in range(n))) // 6
            for i in range(3)
        ]
        k0, basis = solve_affine_lattice(Amat, cprime)
        if k0 is None:
            return NodeResult(node, D, "kill-b-linear")
        y0 = [r[j] + 6 * k0[j] for j in range(n)]
        dirs = [[6 * v[j] for j in range(n)] for v in basis]
    else:
        k0, basis = solve_affine_lattice(Amat, cvec)
        if k0 is None:
            return NodeResult(node, D, "kill-b-linear")
        y0 = list(k0)
        dirs = [list(v) for v in basis]

    rank = len(dirs)

    # ---- (b') pinned-coordinate chirality kills (before any UNDECIDED)
    if use_chirality:
        pinned = [
            j for j in range(n) if all(v[j] == 0 for v in dirs)
        ]
        pinned_members = [
            (node[j][0], node[j][1], node[j][2], y0[j]) for j in pinned
        ]
        anchor_set = set(anchor)
        pm_set = set(pinned_members)
        for pm in pinned_members:
            if conj(pm) in anchor_set:
                return NodeResult(
                    node, D, "kill-b'-pinned",
                    "pinned %s conj-pairs anchor" % (pm,), rank=rank)
            if conj(pm) in pm_set:
                # covers pinned-vs-pinned pairs and pinned self-conjugate
                return NodeResult(
                    node, D, "kill-b'-pinned",
                    "pinned %s conj/self among pinned" % (pm,), rank=rank)

    # ---- (c) cubic on the residual affine lattice
    coef_cub = [dim3(a, b) * d for (a, b, d) in node]  # weights for y^3 sum

    sols_y = []
    if rank == 0:
        val = sum(coef_cub[j] * y0[j] ** 3 for j in range(n))
        if val != tgt_cub:
            return NodeResult(node, D, "kill-c-cubic",
                              "rank0 cubic=%d" % val, rank=0)
        sols_y = [tuple(y0)]
    elif rank == 1:
        v = dirs[0]
        # P(t) = sum coef*(y0 + v t)^3 - tgt : coefficients exact
        c0 = sum(coef_cub[j] * y0[j] ** 3 for j in range(n)) - tgt_cub
        c1 = sum(3 * coef_cub[j] * y0[j] ** 2 * v[j] for j in range(n))
        c2 = sum(3 * coef_cub[j] * y0[j] * v[j] ** 2 for j in range(n))
        c3 = sum(coef_cub[j] * v[j] ** 3 for j in range(n))
        if c0 == 0 and c1 == 0 and c2 == 0 and c3 == 0:
            return NodeResult(node, D, "INFINITE-FAMILY",
                              "identically-30 cubic on a line", rank=1)
        roots = integer_cubic_roots([c0, c1, c2, c3])
        if not roots:
            return NodeResult(node, D, "kill-c-cubic", "no integer root",
                              rank=1)
        for t in roots:
            sols_y.append(tuple(y0[j] + v[j] * t for j in range(n)))
    else:
        return NodeResult(node, D, "UNDECIDED",
                          "rank %d cubic Diophantine" % rank, rank=rank)

    # ---- (d) full chirality filter on anchor u X (and dedupe multisets)
    final = []
    seen = set()
    for ys in sols_y:
        X = tuple(sorted((node[j][0], node[j][1], node[j][2], ys[j])
                         for j in range(n)))
        if X in seen:
            continue
        seen.add(X)
        if use_congruence:
            assert all(y % 6 == residue(a, b, d) for (a, b, d, y) in X)
        total = tuple(anchor) + X
        if use_chirality and not totally_chiral(total):
            continue
        # verify all six conditions exactly on the candidate
        av = anomaly_vector(X)
        assert av[0] == tgt_c3 and av[1] == tgt_m31 and av[2] == tgt_m21 \
            and av[3] == tgt_cub and av[4] == tgt_grav \
            and av[5] == tgt_wit % 2, (X, av)
        final.append(X)
    if not final:
        return NodeResult(node, D, "kill-d-chirality", rank=rank)
    return NodeResult(node, D, "SOLVED", solutions=final, rank=rank)

def run_band(maxdim, targets, anchor, use_congruence=True, use_chirality=True,
             mindim=1):
    nodes = enumerate_nodes(maxdim, mindim=mindim)
    results = [process_node(nd, targets, anchor,
                            use_congruence=use_congruence,
                            use_chirality=use_chirality) for nd in nodes]
    return nodes, results

# ---------------------------------------------------------------- pretty print

def fmt_member(r):
    a, b, d, y = r
    return "(%d,%d;%d;y=%d)" % (a, b, d, y)

def fmt_shape(s):
    a, b, d = s
    return "(%d,%d;%d)" % (a, b, d)

def fmt_node(nd):
    return "{" + ",".join(fmt_shape(s) for s in nd) + "}"

def fmt_multiset(ms):
    return "{" + ",".join(fmt_member(r) for r in ms) + "}"

CHECKS = {"pass": 0, "fail": 0}

def check(name, ok, detail=""):
    tag = "[PASS]" if ok else "[FAIL]"
    if ok:
        CHECKS["pass"] += 1
    else:
        CHECKS["fail"] += 1
    print("%s %s%s" % (tag, name, (" — " + str(detail)) if detail else ""))
    return ok

def finish():
    print("checks: %d passed, %d failed" % (CHECKS["pass"], CHECKS["fail"]))
    if CHECKS["fail"] == 0:
        print("ALL_CHECKS_PASSED")
    else:
        print("CHECKS_FAILED")
        raise SystemExit(1)
