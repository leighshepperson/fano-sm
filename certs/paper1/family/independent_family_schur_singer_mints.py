#!/usr/bin/env python
"""
the Schur unit twin (blind) — Claim 4: the colour column.  Recompute FROM SCRATCH the
Singer-sector H^1 mints:

    PG(2,2) -> Z/3,    PG(3,2) -> 0,    PG(4,2) -> a SINGLE Z/5
    (for PG(4,2): SNF collapse 1,...,1,5).

Definition (sector convention, CONTEXT.md / investigation 3): for PG(n-1,2),
  * Sigma = Singer cycle C_{2^n-1} < GL(n,2) (multiplication by x on
    F_2[x]/(p(x)), p primitive), Frobenius F (squaring map), F S F^-1 = S^2;
  * M = cycle lattice of the point-hyperplane incidence graph
        (= ker d1 on integer edge chains; for n = 3 this IS the rank-8
        Heawood/Steinberg lattice);
  * M^Sigma = Singer-fixed sublattice (computed as an exact integer kernel
    via unimodular column reduction — saturated by construction);
  * mint = H^1(C_n; M^Sigma) = ker(Norm)/im(F-1), C_n = <F> = Gal(F_2^n/F_2),
    computed by exact integer SNF.

Adversarial convention test: ALSO computes the same mint with M replaced by
the FULL Tits-building Steinberg lattice (top homology of the flag complex,
rank 2^{n(n-1)/2}) — reported, to see whether the answer is convention-robust.

All arithmetic exact (python ints / Fractions).  Fresh code throughout.
"""
import sys
from fractions import Fraction
from itertools import combinations

checks = []
def check(name, ok, extra=""):
    checks.append(ok)
    print(("[PASS] " if ok else "[FAIL] ") + name + (("  " + extra) if extra else ""))

# ===================== exact integer linear algebra ==========================
def int_kernel(A):
    """A: list of m rows, each list of n ints.  Returns a lattice BASIS of
    ker(A) as a list of columns (each list of n ints), via unimodular column
    operations (so the basis spans the full, saturated kernel lattice)."""
    m = len(A)
    n = len(A[0]) if m else 0
    cols = [[A[i][j] for i in range(m)] for j in range(n)]
    V = [[1 if i == j else 0 for i in range(n)] for j in range(n)]
    pc = 0
    for r in range(m):
        while True:
            nzs = [j for j in range(pc, n) if cols[j][r] != 0]
            if not nzs:
                break
            j0 = min(nzs, key=lambda j: abs(cols[j][r]))
            others = [j for j in nzs if j != j0]
            if not others:
                cols[pc], cols[j0] = cols[j0], cols[pc]
                V[pc], V[j0] = V[j0], V[pc]
                pc += 1
                break
            for j in others:
                q = cols[j][r] // cols[j0][r]
                if q:
                    cj, c0 = cols[j], cols[j0]
                    for i in range(r, m): cj[i] -= q * c0[i]
                    vj, v0 = V[j], V[j0]
                    for i in range(n): vj[i] -= q * v0[i]
    ker = [V[j] for j in range(pc, n)]
    # exact sanity: A * v == 0 for each kernel column
    for v in ker:
        for i in range(m):
            assert sum(A[i][j] * v[j] for j in range(n)) == 0
    return ker

def snf_invariants(Ain):
    """Smith normal form invariant factors (exact, own implementation).
    Minimal-|pivot| re-selection INSIDE the elimination loop (remainder-
    shrinking Euclid) keeps coefficients controlled; the diagonal is then
    normalised to a divisibility chain by pairwise gcd/lcm."""
    A = [row[:] for row in Ain]
    m = len(A); n = len(A[0]) if m else 0
    res = []
    t = 0
    while t < min(m, n):
        # find nonzero entry with minimal |value| in the submatrix
        best = None
        for i in range(t, m):
            for j in range(t, n):
                v = A[i][j]
                if v != 0 and (best is None or abs(v) < abs(A[best[0]][best[1]])):
                    best = (i, j)
        if best is None:
            break
        bi, bj = best
        A[t], A[bi] = A[bi], A[t]
        for row in A: row[t], row[bj] = row[bj], row[t]
        p = A[t][t]
        clean = True
        for i in range(t + 1, m):
            if A[i][t]:
                q = A[i][t] // p
                if q:
                    for j in range(t, n): A[i][j] -= q * A[t][j]
                if A[i][t]: clean = False
        for j in range(t + 1, n):
            if A[t][j]:
                q = A[t][j] // p
                if q:
                    for i in range(t, m): A[i][j] -= q * A[i][t]
                if A[t][j]: clean = False
        if not clean:
            continue          # a strictly smaller remainder exists: re-pick pivot
        res.append(abs(p))
        t += 1
    # enforce divisibility d1 | d2 | ...
    import math
    changed = True
    while changed:
        changed = False
        for i in range(len(res) - 1):
            if res[i + 1] % res[i] != 0:
                g = math.gcd(res[i], res[i + 1])
                l = res[i] * res[i + 1] // g
                res[i], res[i + 1] = g, l
                changed = True
    return res

def solve_exact(B, C):
    """Solve B X = C exactly over Q; B: m x r (full column rank), C: m x s.
    Returns X as list of r rows x s cols of Fractions; asserts consistency."""
    m = len(B); r = len(B[0]); s = len(C[0])
    M = [[Fraction(B[i][j]) for j in range(r)] + [Fraction(C[i][j]) for j in range(s)]
         for i in range(m)]
    prow = 0
    pivots = []
    for col in range(r):
        pr = next((i for i in range(prow, m) if M[i][col] != 0), None)
        if pr is None:
            continue
        M[prow], M[pr] = M[pr], M[prow]
        pv = M[prow][col]
        M[prow] = [x / pv for x in M[prow]]
        for i in range(m):
            if i != prow and M[i][col] != 0:
                f = M[i][col]
                M[i] = [a - f * b for a, b in zip(M[i], M[prow])]
        pivots.append(col)
        prow += 1
    assert len(pivots) == r, "B not full column rank"
    # consistency: zero rows must have zero rhs
    for i in range(prow, m):
        assert all(M[i][r + j] == 0 for j in range(s)), "inconsistent system"
    X = [[Fraction(0)] * s for _ in range(r)]
    for k, col in enumerate(pivots):
        for j in range(s):
            X[col][j] = M[k][r + j]
    return X

def mat_int(X):
    out = []
    for row in X:
        r = []
        for x in row:
            assert x.denominator == 1, "non-integer entry"
            r.append(int(x))
        out.append(r)
    return out

def matmul_int(A, B):
    n = len(A); k = len(B); m = len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)]
            for i in range(n)]

def identity(n): return [[1 if i == j else 0 for j in range(n)] for i in range(n)]

def H1_cyclic(X, d):
    """H^1(C_d; Z^r) for the generator acting by integer matrix X (X^d = I).
    Returns (torsion list, free rank)."""
    r = len(X)
    P = identity(r)
    Xd = identity(r)
    for _ in range(d):
        Xd = matmul_int(Xd, X)
    assert Xd == identity(r), "X^d != I"
    Nm = [[0] * r for _ in range(r)]
    P = identity(r)
    for _ in range(d):
        for i in range(r):
            for j in range(r):
                Nm[i][j] += P[i][j]
        P = matmul_int(P, X)
    K = int_kernel(Nm)                      # columns, basis of ker(Norm)
    XmI = [[X[i][j] - (1 if i == j else 0) for j in range(r)] for i in range(r)]
    # check im(X-I) <= ker(Norm):  Norm*(X-I) = X^d - I = 0
    assert matmul_int(Nm, XmI) == [[0] * r for _ in range(r)]
    if not K:
        return [], 0
    Kmat = [[K[j][i] for j in range(len(K))] for i in range(r)]   # r x kappa
    Y = mat_int(solve_exact(Kmat, XmI))     # kappa x r with Kmat*Y = X-I
    inv = snf_invariants(Y)
    nonzero = [x for x in inv if x != 0]
    torsion = [x for x in nonzero if x != 1]
    free = len(K) - len(nonzero)
    return torsion, free

# ===================== GF(2)-linear machinery ================================
def apply_lin(cols, v):
    r = 0
    i = 0
    while v:
        if v & 1: r ^= cols[i]
        v >>= 1; i += 1
    return r

def transpose_lin(cols, n):
    return tuple(sum(((cols[i] >> j) & 1) << i for i in range(n)) for j in range(n))

def invert_lin(cols, n):
    basis = []
    for i in range(n):
        x, tx = cols[i], 1 << i
        for (bv, bt) in basis:
            hb = bv.bit_length() - 1
            if (x >> hb) & 1: x ^= bv; tx ^= bt
        assert x != 0, "singular"
        basis.append((x, tx))
    basis.sort(key=lambda p: -p[0])
    def solve(t):
        x, tx = t, 0
        for (bv, bt) in basis:
            hb = bv.bit_length() - 1
            if (x >> hb) & 1: x ^= bv; tx ^= bt
        assert x == 0
        return tx
    return tuple(solve(1 << i) for i in range(n))

def compose_lin(A, B, n):  # A after B
    return tuple(apply_lin(A, B[i]) for i in range(n))

def lin_order(A, n):
    I = tuple(1 << i for i in range(n))
    P, k = A, 1
    while P != I:
        P = compose_lin(P, A, n); k += 1
        assert k < 5000
    return k

def parity(x): return bin(x).count("1") & 1

# ===================== Singer + Frobenius ====================================
def singer_frobenius(n, poly):
    """Returns (S, F) as column tuples; verifies orders and F S F^-1 = S^2."""
    top = 1 << n
    def red(v):
        while v >> n:
            v ^= poly << (v.bit_length() - 1 - n)
        return v
    # S: multiplication by x
    S = tuple(red(1 << (i + 1)) for i in range(n))
    # F: squaring of basis x^i -> x^{2i} mod p (linear over F_2)
    def xpow(k):
        v = 1
        for _ in range(k):
            v = red(v << 1)
        return v
    F = tuple(xpow(2 * i) for i in range(n))
    return S, F

# ===================== the graph mint ========================================
def graph_mint(n, poly, label):
    print(f"--- {label}: point-hyperplane cycle lattice mint ---")
    S, F = singer_frobenius(n, poly)
    q = (1 << n) - 1
    check(f"{label} Singer order = 2^{n}-1 = {q}", lin_order(S, n) == q)
    check(f"{label} Frobenius order = {n}", lin_order(F, n) == n)
    Finv = invert_lin(F, n)
    check(f"{label} F S F^-1 == S^2",
          compose_lin(compose_lin(F, S, n), Finv, n) == compose_lin(S, S, n))

    points = list(range(1, 1 << n))          # vectors (1-dim subspace reps)
    hypers = list(range(1, 1 << n))          # functionals
    St = transpose_lin(S, n); Sti = invert_lin(St, n)   # w -> S^{-T} w
    Ft = transpose_lin(F, n); Fti = invert_lin(Ft, n)
    check(f"{label} S preserves incidence",
          all(parity(apply_lin(S, v) & apply_lin(Sti, w)) == parity(v & w)
              for v in points[:8] for w in hypers) and
          all(parity(apply_lin(S, v) & apply_lin(Sti, w)) == parity(v & w)
              for v in points for w in hypers[:8]))
    check(f"{label} F preserves incidence",
          all(parity(apply_lin(F, v) & apply_lin(Fti, w)) == parity(v & w)
              for v in points for w in hypers[:8]))

    edges = [(v, w) for v in points for w in hypers if parity(v & w) == 0]
    exp_edges = ((1 << n) - 1) * ((1 << (n - 1)) - 1)
    check(f"{label} #edges == {exp_edges}", len(edges) == exp_edges,
          f"got {len(edges)}")

    def s_edge(ed): return (apply_lin(S, ed[0]), apply_lin(Sti, ed[1]))
    def f_edge(ed): return (apply_lin(F, ed[0]), apply_lin(Fti, ed[1]))

    # Sigma-orbits on edges
    orbit_id = {}
    orbits = []
    for ed in edges:
        if ed in orbit_id: continue
        oid = len(orbits); orb = []
        x = ed
        while x not in orbit_id:
            orbit_id[x] = oid; orb.append(x)
            x = s_edge(x)
        orbits.append(orb)
    k = len(orbits)
    free_ok = all(len(o) == q for o in orbits)
    check(f"{label} Sigma acts freely on edges ({k} orbits of size {q})", free_ok)
    # vertex orbits (points, hypers each transitive)
    def orbit_of(x, act):
        seen = {x}; y = act(x)
        while y not in seen: seen.add(y); y = act(y)
        return seen
    check(f"{label} Sigma transitive on points and on hyperplanes",
          len(orbit_of(points[0], lambda v: apply_lin(S, v))) == q and
          len(orbit_of(hypers[0], lambda w: apply_lin(Sti, w))) == q)

    # boundary on Sigma-fixed chains: rows = 2 vertex orbits, cols = k edge orbits
    D = [[0] * k for _ in range(2)]      # row 0: point orbit, row 1: hyperplane orbit
    for ed in edges:
        oid = orbit_id[ed]
        D[0][oid] -= 1                   # d(v,w) = [w] - [v]
        D[1][oid] += 1
    # column entries counted |orbit| times; the orbit-sum boundary in the
    # orbit-basis of C_0^Sigma needs each orbit-sum ONCE per member edge, and
    # C_0^Sigma has basis (sum of points, sum of hyperplanes); the sum over an
    # edge-orbit hits each point a fixed number of times:
    #   coefficient = (#edges in orbit hitting the point-class) / (points per orbit-sum-entry)
    # Since we accumulated over ALL edges, D currently equals
    # [d(orbit-sum)]-coefficients times 1 (each edge contributes once, and the
    # orbit-sum of points contains each point once).  D[i][oid] is exactly the
    # coefficient of the vertex-orbit-sum in d(edge-orbit-sum).  (Both vertex
    # classes are single orbits; each point appears once in the point-orbit-sum.)
    D = [[D[i][j] // q * 0 + D[i][j] for j in range(k)] for i in range(2)]
    # correct normalisation: d(sum_{e in orbit} e) = sum over edges; the vertex
    # orbit-sum vector "sum of all points" has each point ONCE, so if the edge
    # orbit covers each point exactly once, the coefficient is -1 (resp +1).
    # Accumulating over all edges gave -|orbit| per point-orbit... no: each of
    # the q edges contributed -1 to the same row: total -q, but it is spread
    # over q distinct points each appearing once in the orbit-sum, so the
    # coefficient of the orbit-sum is -q/q = -1... we verify directly instead:
    Dv = [[0] * k for _ in range(2)]
    for orb in orbits:
        oid = orbit_id[orb[0]]
        pts = [ed[0] for ed in orb]; hps = [ed[1] for ed in orb]
        # multiplicity of each point/hyperplane in the boundary of the orbit-sum
        from collections import Counter
        cp, ch = Counter(pts), Counter(hps)
        assert len(set(cp.values())) == 1 and len(set(ch.values())) == 1
        Dv[0][oid] = -next(iter(cp.values()))
        Dv[1][oid] = +next(iter(ch.values()))
    D = Dv
    ker = int_kernel(D)
    r = len(ker)
    print(f"    rank M^Sigma = {r} (edge orbits {k})")
    B = [[ker[j][i] for j in range(r)] for i in range(k)]     # k x r

    # Frobenius permutation on edge orbits
    perm = [orbit_id[f_edge(orbits[j][0])] for j in range(k)]
    PB = [[0] * r for _ in range(k)]
    for j in range(k):
        for c in range(r):
            PB[perm[j]][c] = B[j][c]
    X = mat_int(solve_exact(B, PB))
    torsion, free = H1_cyclic(X, n)
    # also print raw invariant factors for the collapse statement
    rr = len(X)
    Nm = [[0] * rr for _ in range(rr)]
    P = identity(rr)
    for _ in range(n):
        for i in range(rr):
            for j in range(rr):
                Nm[i][j] += P[i][j]
        P = matmul_int(P, X)
    K = int_kernel(Nm)
    if K:
        Kmat = [[K[j][i] for j in range(len(K))] for i in range(rr)]
        XmI = [[X[i][j] - (1 if i == j else 0) for j in range(rr)] for i in range(rr)]
        Y = mat_int(solve_exact(Kmat, XmI))
        inv = [x for x in snf_invariants(Y) if x != 0]
        print(f"    SNF invariant factors of (F-1)|ker(Norm): {inv}")
    return torsion, free, r

def flag_mint(n, poly, label):
    """Adversarial convention: full Tits-building Steinberg lattice."""
    print(f"--- {label}: FULL flag-building Steinberg mint (convention test) ---")
    S, F = singer_frobenius(n, poly)
    q = (1 << n) - 1
    Vall = list(range(1, 1 << n))
    # subspaces by dimension, as frozensets of nonzero vectors
    subs = {1: sorted({frozenset([v]) for v in Vall}, key=sorted)}
    for d in range(1, n - 1):
        nxt = set()
        for W in subs[d]:
            for v in Vall:
                if v in W: continue
                nw = frozenset(set(W) | {v} | {v ^ w for w in W})
                nxt.add(nw)
        subs[d + 1] = sorted(nxt, key=sorted)
    gauss = {d: len(subs[d]) for d in subs}
    print(f"    subspace counts: {gauss}")
    # chambers: full flags
    contain = {}
    for d in range(1, n - 1):
        contain[d] = {W: [U for U in subs[d + 1] if W <= U] for W in subs[d]}
    chambers = []
    def extend(chain):
        d = len(chain)
        if d == n - 1:
            chambers.append(tuple(chain)); return
        for U in contain[d][chain[-1]]:
            extend(chain + [U])
    for P0 in subs[1]:
        extend([P0])
    print(f"    #chambers (full flags) = {len(chambers)}")
    # faces: drop one entry
    def faces(ch):
        return [tuple(ch[:i] + ch[i + 1:]) for i in range(n - 1)]
    face_set = sorted({f for ch in chambers for f in faces(ch)})
    # group action
    def act_sub(g, W): return frozenset(apply_lin(g, v) for v in W)
    def act_ch(g, ch): return tuple(act_sub(g, W) for W in ch)
    # Sigma orbits on chambers and faces
    def orbits_of(items, act):
        oid = {}; reps = []
        for it in items:
            if it in oid: continue
            k_ = len(reps); reps.append(it)
            x = it
            while x not in oid:
                oid[x] = k_
                x = act(x)
        return oid, reps
    ch_oid, ch_reps = orbits_of(chambers, lambda c: act_ch(S, c))
    fc_oid, fc_reps = orbits_of(face_set, lambda c: act_ch(S, c))
    kc, kf = len(ch_reps), len(fc_reps)
    print(f"    Sigma-orbits: {kc} chamber-orbits, {kf} face-orbits")
    # boundary of orbit-sums, accumulated over ALL chambers (freeness-agnostic)
    D = [[0] * kc for _ in range(kf)]
    orbsize_ch = {}; orbsize_fc = {}
    for c in chambers: orbsize_ch[ch_oid[c]] = orbsize_ch.get(ch_oid[c], 0) + 1
    for f in face_set: orbsize_fc[fc_oid[f]] = orbsize_fc.get(fc_oid[f], 0) + 1
    from collections import defaultdict
    acc = defaultdict(int)
    for c in chambers:
        for i, f in enumerate(faces(c)):
            acc[(fc_oid[f], ch_oid[c])] += (-1) ** i
    # coefficient of face-orbit-SUM = accumulated count / (face-orbit size) *
    #   ... accumulate gives: sum over chambers in orbit of [face], and the
    #   face-orbit-sum contains each face once; total hits of the whole face
    #   orbit = acc; every face of the orbit is hit equally often (equivariance),
    #   so coefficient = acc / |face orbit| * ... no — d(orbit-sum) assigns to
    #   EACH individual face its multiplicity; in the basis of face-orbit-sums
    #   the coefficient is (multiplicity per face) = acc / |face-orbit|.
    ok_div = True
    for (fo, co), val in acc.items():
        if val % orbsize_fc[fo] != 0:
            ok_div = False
        D[fo][co] = val // orbsize_fc[fo]
    check(f"{label} flag-building orbit boundary is integral "
          "(equivariant multiplicities divide exactly)", ok_div)
    ker = int_kernel(D)
    r = len(ker)
    print(f"    rank St^Sigma = {r}")
    B = [[ker[j][i] for j in range(r)] for i in range(kc)]
    # Frobenius on chamber orbits
    perm = [ch_oid[act_ch(F, ch_reps[j])] for j in range(kc)]
    PB = [[0] * r for _ in range(kc)]
    for j in range(kc):
        for c in range(r):
            PB[perm[j]][c] = B[j][c]
    X = mat_int(solve_exact(B, PB))
    torsion, free = H1_cyclic(X, n)
    return torsion, free, r

# ============================ run ============================================
# self-test of the SNF routine on a known example (SNF diag(2,6,12), |det|=144)
check("SNF self-test: [[2,4,4],[-6,6,12],[10,-4,-16]] -> [2,6,12]",
      snf_invariants([[2, 4, 4], [-6, 6, 12], [10, -4, -16]]) == [2, 6, 12])
# and kernel self-test: ker of [[1,2,3],[2,4,6]] is rank 2, saturated
_K = int_kernel([[1, 2, 3], [2, 4, 6]])
check("int_kernel self-test: rank-2 saturated kernel of [[1,2,3],[2,4,6]]",
      len(_K) == 2)

# primitive polynomials: x^3+x+1, x^4+x+1, x^5+x^2+1
cases = [(3, 0b1011, "PG(2,2)"), (4, 0b10011, "PG(3,2)"), (5, 0b100101, "PG(4,2)")]
expected = {"PG(2,2)": [3], "PG(3,2)": [], "PG(4,2)": [5]}

results = {}
for n, poly, label in cases:
    torsion, free, r = graph_mint(n, poly, label)
    results[label] = (torsion, free, r)
    tdesc = torsion if torsion else "0 (trivial)"
    print(f"    ==> H^1(C_{n}; M^Sigma) torsion = {tdesc}, free rank = {free}")
    check(f"{label} mint torsion == {expected[label] if expected[label] else '0'}",
          torsion == expected[label], f"got {torsion}")
    check(f"{label} mint has NO free part", free == 0, f"free rank {free}")
    print()

check("PG(4,2) mints a SINGLE Z/5 (exactly one nontrivial invariant factor)",
      results["PG(4,2)"][0] == [5])
check("PG(2,2) fixed lattice has rank 2 (the Z[zeta_3] colour module)",
      results["PG(2,2)"][2] == 2)

print()
print("================ convention test: full flag building ================")
flag_results = {}
for n, poly, label in cases:
    t, fr, r = flag_mint(n, poly, label)
    flag_results[label] = (t, fr, r)
    tdesc = t if t else "0 (trivial)"
    print(f"    ==> FULL-BUILDING H^1(C_{n}; St^Sigma) torsion = {tdesc}, "
          f"free rank = {fr}")
    print()
print("[INFO] graph-cycle convention: "
      + ", ".join(f"{k}: {v[0] if v[0] else 0}" for k, v in results.items()))
print("[INFO] full-building convention: "
      + ", ".join(f"{k}: {v[0] if v[0] else 0}" for k, v in flag_results.items()))

print()
if all(checks):
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED:", checks.count(False))
    sys.exit(1)
