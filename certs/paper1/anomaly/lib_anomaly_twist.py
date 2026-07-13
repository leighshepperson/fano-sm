"""the twist suite primary shared library — EXACT integer/rational arithmetic only.

Registration: certs/lib/data/registered_targets_2.md section the twist suite (binding, adjudicated).
Paper spine pinned at the converged-paper repo commit 8fd2042f61c3bc0a95b4db291e84a843b392f97d.
Gate: the generation suite CONFIRMED (status board status board; twin 61/61).

FRESH CODE: the charge functionals, congruence, lattice solver and pipeline
below are written fresh for the twist suite (the generation suite's lib_generation is imported ONLY by the C-T0
control script, for the literal kill-list diff demanded by the registration).

Conventions (binding, twin-proof; identical label conventions to the generation suite):
  member of Irr(G) = (a, b, d2, y); q in {1,3} the Z4 twist label per member.
  conj(a,b,d2,y) = (b,a,d2,-y).  Xi = global conjugation, extended by q -> 4-q.
  Anchor W = [(1,0,1,2),(0,0,2,-3)] with CANONICAL twist q_W = (1,1)
  (the L-T1 corollary's canonical charge assignment X = 5(B-L)-4Y mod 4:
  both members of W = (d^c, L)-shaped carry X = -3 = 1 mod 4).

PINNED TWISTED CONDITION LIST (fresh transcription; see w2a_step4 + NOTES):
  source: Wan-Wang arXiv:1910.14668 Sec. 3.4, Tables 15/16 (the /Z6 form):
    TP_5(Spin x_{Z2} Z4 x S(U(3)xU(2))) = Z^5 x Z2^2 x Z4 x Z16
  Z^5   : the five integer (perturbative) conditions — UNCHANGED from the generation suite.
  Z16   : eta(PD(a))       per-irrep  T1(R,q) = eps(q) * dim3*d2      mod 16
          [GEM 1808.00009; Wang 2006.16996 Sec 4.2.6]
  Z2    : a c2(U(3))        per-irrep  T2(R,q) = twoT3(a,b)*d2         mod 2
          [Wang 2006.16996 Sec 4.2.3]
  Z2    : a c2(U(2))        per-irrep  T3(R,q) = dim3*twoT2(d2)        mod 2
          [Wang 2006.16996 Sec 4.2.2; = the twisted fate of the Witten leg,
           1910.14668 Table 9 caption + Appendix C]
  Z4    : c1(U(3))^2 eta'   per-irrep functional NOT published for the /Z6
          form — the lambda3 unit-NAMED MISSING INGREDIENT.  A candidate functional
          (minimal-circle reduction, recorded NOT pinned) is implemented for
          the sensitivity report: T4cand(R,q) = eps(q) * sum_s w_s^2 mod 4,
          w_s = (2p+q_dynkin)/3 + m/2 + y/6 over the weight system.
  eps(q): indicator convention A: eps(1)=+1, eps(3)=-1; convention B is the
          global flip (the dictionary unit: the mod-16 condition is invariant; certified).
"""

from fractions import Fraction
from itertools import combinations, product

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

# anchor
W_ANCHOR = ((1, 0, 1, 2), (0, 0, 2, -3))
W_ANCHOR_Q = (1, 1)                      # canonical twist labels (L-T1 corollary)

def anomaly_vector(ms):
    """(su3cube, su3sqU1, su2sqU1, U1cube, grav, witten mod 2) — the generation suite's L-Z."""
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

def completion_targets(anchor):
    v = anomaly_vector(anchor)
    return (-v[0], -v[1], -v[2], -v[3], -v[4], (-v[5]) % 2)

# --------------------------------------------------- twisted torsion functionals

def eps(q, convention="A"):
    """Z16 eta indicator.  Convention A: eps(1)=+1, eps(3)=-1 (GEM generator
    normalization); convention B is the global flip.  the dictionary unit: the anomaly
    conditions are invariant under the flip (certified in step 4)."""
    assert q in (1, 3)
    s = 1 if q == 1 else -1
    return s if convention == "A" else -s

def t1_member(r, q, convention="A"):
    """Z16 leg eta(PD(a)): eps(q) * (number of Weyl states)."""
    return eps(q, convention) * member_dim(r)

def t2_member(r, q):
    """Z2 leg a c2(U(3)): instanton zero-mode count mod 2 (q odd counts)."""
    a, b, d, y = r
    return (twoT3(a, b) * d) % 2

def t3_member(r, q):
    """Z2 leg a c2(U(2)): SU(2) zero-mode count mod 2 = twisted Witten fate."""
    a, b, d, y = r
    return (dim3(a, b) * twoT2(d)) % 2

# ---- candidate (NOT pinned) Z4-leg functional: minimal-circle reduction

def su3_weights(a, b):
    """Weight multiset of SU(3) irrep (a,b) in Dynkin coordinates (GT patterns)."""
    l1, l2, l3 = a + b, b, 0
    wts = []
    for m1 in range(l2, l1 + 1):
        for m2 in range(l3, l2 + 1):
            for k in range(m2, m1 + 1):
                w = (k, m1 + m2 - k, l1 + l2 + l3 - m1 - m2)
                wts.append((w[0] - w[1], w[1] - w[2]))
    return wts

def w_charges(r):
    """Exact integer charges of all states of (a,b,d2,y) under the minimal
    circle t(z) = (diag(z,1,1), diag(z^-1,1)) in S(U(3)xU(2)):
        w_s = (2p+q_dyn)/3 + m/2 + y/6.
    Integrality of every w_s is equivalent to the L0 descent congruence
    (certified in step 4)."""
    a, b, d, y = r
    out = []
    for (p, qd) in su3_weights(a, b):
        lam6 = 2 * (2 * p + qd)          # 6*lambda
        for m in range(d - 1, -d, -2):   # 2j3 values d-1, d-3, ..., -(d-1)
            num = lam6 + 3 * m + y
            assert num % 6 == 0, (r, p, qd, m)
            out.append(num // 6)
    assert len(out) == member_dim(r)
    return out

def t4cand_member(r, q, convention="A"):
    """CANDIDATE Z4 leg c1(U(3))^2 eta' functional (recorded, NOT pinned):
    eps(q) * sum of squared minimal-circle charges, mod 4."""
    return eps(q, convention) * sum(w * w for w in w_charges(r))

# --------------------------------------------------------- decorated predicates

def chirality_ok(members, qs):
    """Weakened predicate: no (G x Z4)-invariant bilinear.
    members: tuple of (a,b,d2,y); qs: tuple of q in {1,3} (same length).
    A G-invariant bilinear exists between slots i,j (i<=j) iff the labels are
    conjugate; it is a mass term iff q_i + q_j = 0 mod 4.  A single real
    member's Majorana bilinear carries Z4 charge 2q = 2 mod 4: never a mass
    (the disclosed mechanism re-admitting the singlet)."""
    n = len(members)
    for i in range(n):
        for j in range(i, n):
            if i == j:
                continue  # single-copy Majorana: charge 2q = 2 mod 4, safe
            if conj(members[i]) == members[j]:
                if (qs[i] + qs[j]) % 4 == 0:
                    return False
    return True

def t1_total(members, qs, convention="A"):
    return sum(t1_member(r, q, convention) for r, q in zip(members, qs)) % 16

def t23_total_x(node):
    """(T2,T3) totals of a SHAPE multiset (q-independent mod 2)."""
    t2 = sum((twoT3(a, b) * d) % 2 for (a, b, d) in node) % 2
    t3 = sum((dim3(a, b) * twoT2(d)) % 2 for (a, b, d) in node) % 2
    return t2, t3

# ---------------------------------------------------------------- shapes/nodes

def colour_irreps(maxdim):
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
    """All nonempty multisets of shapes with mindim <= total dim <= maxdim
    (complete by construction; canonical sorted tuples)."""
    shp = shapes_upto(maxdim)
    nodes = []

    def rec(j, remaining, acc):
        if j == len(shp):
            if acc:
                tot = sum(shape_dim(s) for s in acc)
                if mindim <= tot <= maxdim:
                    nodes.append(tuple(sorted(acc)))
            return
        d = shape_dim(shp[j])
        for m in range(remaining // d + 1):
            rec(j + 1, remaining - m * d, acc + [shp[j]] * m)

    rec(0, maxdim, [])
    return sorted(set(nodes), key=lambda nd: (sum(shape_dim(s) for s in nd), nd))

def gf_node_count(maxdim):
    smult = {}
    for s in shapes_upto(maxdim):
        smult[shape_dim(s)] = smult.get(shape_dim(s), 0) + 1
    coeffs = [0] * (maxdim + 1)
    coeffs[0] = 1
    for m, sm in sorted(smult.items()):
        for _ in range(sm):
            for k in range(m, maxdim + 1):
                coeffs[k] += coeffs[k - m]
    return sum(coeffs) - 1

def decorated_node_count(maxdim):
    """Registered universe census: Irr(G) x {q} decorated multisets counted as
    per-slot q-assignments: sum over shape nodes of 2^(#member slots)."""
    return sum(2 ** len(nd) for nd in enumerate_nodes(maxdim))

# ------------------------------------------------- integer affine lattice solve
# fresh column-style integer elimination (exact)

def colstyle_echelon(A):
    m = len(A)
    n = len(A[0]) if m else 0
    H = [row[:] for row in A]
    V = [[1 if i == j else 0 for j in range(n)] for i in range(n)]

    def addmul(j, k, c):
        for r in range(m):
            H[r][j] += c * H[r][k]
        for r in range(n):
            V[r][j] += c * V[r][k]

    def swap(j, k):
        for r in range(m):
            H[r][j], H[r][k] = H[r][k], H[r][j]
        for r in range(n):
            V[r][j], V[r][k] = V[r][k], V[r][j]

    def neg(j):
        for r in range(m):
            H[r][j] = -H[r][j]
        for r in range(n):
            V[r][j] = -V[r][j]

    row = col = 0
    while row < m and col < n:
        piv = [j for j in range(col, n) if H[row][j] != 0]
        if not piv:
            row += 1
            continue
        while True:
            piv = [j for j in range(col, n) if H[row][j] != 0]
            if len(piv) == 1:
                break
            piv.sort(key=lambda j: abs(H[row][j]))
            j0 = piv[0]
            for j in piv[1:]:
                addmul(j, j0, -(H[row][j] // H[row][j0]))
        j0 = [j for j in range(col, n) if H[row][j] != 0][0]
        if j0 != col:
            swap(col, j0)
        if H[row][col] < 0:
            neg(col)
        row += 1
        col += 1
    return H, V

def solve_affine_lattice(A, c):
    """All integer solutions of A k = c: (None,None) or (k0, basis)."""
    m = len(A)
    n = len(A[0]) if m else 0
    H, V = colstyle_echelon(A)
    resid = list(c)
    u = [0] * n
    pivots = []
    for j in range(n):
        toprow = None
        for r2 in range(m):
            if H[r2][j] != 0:
                toprow = r2
                break
        if toprow is not None:
            pivots.append((toprow, j))
    for (r2, j) in pivots:
        if resid[r2] % H[r2][j] != 0:
            return None, None
        t = resid[r2] // H[r2][j]
        u[j] = t
        for rr in range(m):
            resid[rr] -= t * H[rr][j]
    if any(x != 0 for x in resid):
        return None, None
    k0 = [sum(V[i][j] * u[j] for j in range(n)) for i in range(n)]
    zero_cols = [j for j in range(n) if all(H[r2][j] == 0 for r2 in range(m))]
    basis = [[V[i][j] for i in range(n)] for j in zero_cols]
    for i in range(m):
        assert sum(A[i][t] * k0[t] for t in range(n)) == c[i]
        for v in basis:
            assert sum(A[i][t] * v[t] for t in range(n)) == 0
    return k0, basis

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

def integer_poly_roots(poly):
    p = list(poly)
    while p and p[-1] == 0:
        p.pop()
    assert p, "zero polynomial has no finite root set"
    if len(p) == 1:
        return []
    if p[0] == 0:
        return sorted(set([0] + integer_poly_roots(p[1:])))
    roots = []
    for r in divisors_signed(abs(p[0])):
        val = 0
        for c in reversed(p):
            val = val * r + c
        if val == 0:
            roots.append(r)
    return sorted(set(roots))

# ------------------------------------------------------- twisted node pipeline

def decorated_decision(anchor, anchor_q, X):
    """EXISTS-q decision for exact solution X: returns the list of passing
    decorations qs (convention A), asserting convention B has the same
    pass set (the single indicator convention bit)."""
    members = tuple(anchor) + tuple(X)
    n = len(X)
    passing = []
    for qs in product((1, 3), repeat=n):
        full_q = tuple(anchor_q) + qs
        if not chirality_ok(members, full_q):
            continue
        nuA = sum(t1_member(r, q, "A") for r, q in zip(members, full_q)) % 16
        nuB = sum(t1_member(r, q, "B") for r, q in zip(members, full_q)) % 16
        assert (nuA == 0) == (nuB == 0), "indicator-flip asymmetry"
        if nuA == 0:
            passing.append(qs)
    return passing


def _witness_box(rank):
    return {1: 40, 2: 24, 3: 12}.get(rank, 5 if rank == 4 else 4)


def twisted_process_node(node, anchor, anchor_q, targets):
    """The twist suite headline pipeline (declared order, see w2a_step6 docstring).
    Returns (stage, payload)."""
    tgt_c3, tgt_m31, tgt_m21, tgt_cub, tgt_grav, tgt_wit = targets
    n = len(node)
    D = sum(shape_dim(s) for s in node)

    if sum(A3(a, b) * d for (a, b, d) in node) != tgt_c3:
        return ("kill-a-su3cube", None)
    if sum(dim3(a, b) * twoT2(d) for (a, b, d) in node) % 2 != tgt_wit % 2:
        return ("kill-a-witten(T3)", None)
    t2_anchor = sum((twoT3(a, b) * d) for (a, b, d, y) in anchor) % 2
    if (sum(twoT3(a, b) * d for (a, b, d) in node) + t2_anchor) % 2 != 0:
        return ("kill-a-T2colour", None)

    row_m31 = [twoT3(a, b) * d for (a, b, d) in node]
    row_m21 = [dim3(a, b) * twoT2(d) for (a, b, d) in node]
    row_grav = [dim3(a, b) * d for (a, b, d) in node]
    Amat = [row_m31, row_m21, row_grav]
    cvec = [tgt_m31, tgt_m21, tgt_grav]
    r = [residue(a, b, d) for (a, b, d) in node]
    for i in range(3):
        if (cvec[i] - sum(Amat[i][j] * r[j] for j in range(n))) % 6 != 0:
            return ("kill-a-congruence", None)

    if D % 2 == 0:
        return ("kill-p-Z16parity", None)

    cprime = [(cvec[i] - sum(Amat[i][j] * r[j] for j in range(n))) // 6
              for i in range(3)]
    k0, basis = solve_affine_lattice(Amat, cprime)
    if k0 is None:
        return ("kill-b-linear", None)
    y0 = [r[j] + 6 * k0[j] for j in range(n)]
    dirs = [[6 * v[j] for j in range(n)] for v in basis]
    rank = len(dirs)
    coef = [dim3(a, b) * d for (a, b, d) in node]

    def solution_from(ys):
        return tuple(sorted((node[j][0], node[j][1], node[j][2], ys[j])
                            for j in range(n)))

    def decide_exact(sols_y):
        final, seen = [], set()
        for ys in sols_y:
            X = solution_from(ys)
            if X in seen:
                continue
            seen.add(X)
            assert all(y % 6 == residue(a, b, d) for (a, b, d, y) in X)
            av = anomaly_vector(X)
            assert av == tuple(targets[:5]) + (targets[5] % 2,), (X, av)
            final.append((X, decorated_decision(anchor, anchor_q, X)))
        alive = [(X, p) for (X, p) in final if p]
        if alive:
            return ("SURVIVES-PINNED", alive)
        any_chir = any(
            chirality_ok(tuple(anchor) + X, tuple(anchor_q) + qs)
            for (X, _) in final for qs in product((1, 3), repeat=n))
        return (("kill-q-Z16", final) if any_chir
                else ("kill-q-chirality", final))

    if rank == 0:
        if sum(coef[j] * y0[j] ** 3 for j in range(n)) != tgt_cub:
            return ("kill-c-cubic", None)
        return decide_exact([tuple(y0)])
    if rank == 1:
        v = dirs[0]
        c0 = sum(coef[j] * y0[j] ** 3 for j in range(n)) - tgt_cub
        c1 = sum(3 * coef[j] * y0[j] ** 2 * v[j] for j in range(n))
        c2 = sum(3 * coef[j] * y0[j] * v[j] ** 2 for j in range(n))
        c3 = sum(coef[j] * v[j] ** 3 for j in range(n))
        if not (c0 == c1 == c2 == c3 == 0):
            roots = integer_poly_roots([c0, c1, c2, c3])
            if not roots:
                return ("kill-c-cubic", None)
            return decide_exact([tuple(y0[j] + v[j] * t for j in range(n))
                                 for t in roots])
        # identically-30 cubic on a line: fall through to FAMILY

    # FAMILY: (f1) uniform T1 kill with pinned-conj-anchor q-forcing
    pinned = [j for j in range(n) if all(v[j] == 0 for v in dirs)]
    anchor_set = set(anchor)
    forced_plus = set()
    for j in pinned:
        m = (node[j][0], node[j][1], node[j][2], y0[j])
        if conj(m) in anchor_set:
            forced_plus.add(j)
    free = [j for j in range(n) if j not in forced_plus]
    base = sum(member_dim(m) for m in anchor) \
        + sum(dim3(node[j][0], node[j][1]) * node[j][2] for j in forced_plus)
    reachable = {base % 16}
    for j in free:
        d = dim3(node[j][0], node[j][1]) * node[j][2]
        reachable = {(x + s * d) % 16 for x in reachable for s in (1, -1)}
    if 0 not in reachable:
        return ("kill-f-Z16uniform", (rank, sorted(forced_plus)))
    # (f2) bounded witness search (box adaptive in rank; y0 size-reduced
    # against the direction lattice first — exact integer steps)
    for _ in range(6):
        moved = False
        for v in dirs:
            vv = sum(x * x for x in v)
            t = round(sum(y0[j] * v[j] for j in range(n)) / vv)
            if t:
                y0 = [y0[j] - t * v[j] for j in range(n)]
                moved = True
        if not moved:
            break
    B = _witness_box(rank)
    wit = []
    for ts in product(range(-B, B + 1), repeat=rank):
        ys = tuple(y0[j] + sum(ts[i] * dirs[i][j] for i in range(rank))
                   for j in range(n))
        if sum(coef[j] * ys[j] ** 3 for j in range(n)) != tgt_cub:
            continue
        X = solution_from(ys)
        passing = decorated_decision(anchor, anchor_q, X)
        if passing:
            wit.append((X, passing))
            if len(wit) >= 8:
                break
    if wit:
        return ("FAMILY-SURVIVES-PINNED", (rank, wit))
    return ("FAMILY-NO-WITNESS", (rank, []))

# ---------------------------------------------------------------- pretty print

def fmt_member(r):
    return "(%d,%d;%d;y=%d)" % r

def fmt_shape(s):
    return "(%d,%d;%d)" % s

def fmt_node(nd):
    return "{" + ",".join(fmt_shape(s) for s in nd) + "}"

def fmt_multiset(ms):
    return "{" + ",".join(fmt_member(r) for r in ms) + "}"

CHECKS = {"pass": 0, "fail": 0}

def check(name, ok, detail=""):
    tag = "[PASS]" if ok else "[FAIL]"
    CHECKS["pass" if ok else "fail"] += 1
    print("%s %s%s" % (tag, name, (" — " + str(detail)) if detail else ""))
    return ok

def record(name, detail=""):
    print("[RECORD] %s%s" % (name, (" — " + str(detail)) if detail else ""))

def finish():
    print("checks: %d passed, %d failed" % (CHECKS["pass"], CHECKS["fail"]))
    print("ALL_CHECKS_PASSED" if CHECKS["fail"] == 0 else "CHECKS_FAILED")
