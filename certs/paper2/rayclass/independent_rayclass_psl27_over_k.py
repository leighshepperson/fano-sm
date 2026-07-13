"""ADVERSARIAL TWIN for claim 2.1 (investigation 2), computable part: Schur index 1.

Claim under test: there exist 3x3 matrices over k = Q(sqrt(-7)) generating a
group isomorphic to PSL(2,7), whose trace character is chi_U =
(3, -1, 0, 1, alpha, conj(alpha)) with alpha = (-1+sqrt(-7))/2, i.e. the
Klein triplet U is realizable over its character field (Schur index 1).

TWIN'S OWN CONSTRUCTION (independent of the primary's FLS-normalization route;
no matrices copied from anywhere):
  1. Build G = PSL(2,7) from scratch as the 168 Moebius permutations of
     P^1(F_7) induced by SL(2,7).
  2. Compute its conjugacy classes and define chi_U class-by-class
     (convention: chi_U = alpha on the class of z -> z+1).
  3. The permutation module k[G/H] for H = C_4 contains U with multiplicity
     <1_H, Res chi_U> = (3 - 1 + 1 + 1)/4 = 1.  Apply the central idempotent
     e_U = (chi_U(1)/|G|) * sum_g chi_U(g^{-1}) g  to k[G/H] (a 42-dim space
     over k); its image is a copy of U: a 3-dimensional k-subspace.
  4. Restrict the G-action to that image in an explicit basis: this yields
     3x3 matrices over k.  Everything is exact arithmetic in k (Fractions).
  5. Verify: the matrix group has exactly 168 elements; the perm -> matrix
     map is an isomorphism (so the matrix group IS PSL(2,7), no appeal to
     the classification of simple groups of order 168 needed); simplicity is
     ALSO verified directly by the class-equation test; the trace character
     equals chi_U class by class; <chi, chi> = 1 exactly.

Run: ../../.venv/bin/python independent_rayclass_psl27_over_k.py
"""
from fractions import Fraction as F
from itertools import product, combinations

RESULTS = []


def check(name, cond):
    RESULTS.append((name, bool(cond)))
    print(("PASS  " if cond else "FAIL  ") + name)


# ------------------------------------------------ exact arithmetic in k = Q(sqrt(-7))
# element (a, b) = a + b*sqrt(-7)
K0 = (F(0), F(0))
K1 = (F(1), F(0))


def kadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def kmul(x, y):
    return (x[0] * y[0] - 7 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def kscal(c, x):
    return (c * x[0], c * x[1])


def kconj(x):
    return (x[0], -x[1])


def kinv(x):
    n = x[0] * x[0] + 7 * x[1] * x[1]
    return (x[0] / n, -x[1] / n)


alpha = (F(-1, 2), F(1, 2))
alphabar = kconj(alpha)

# ------------------------------------------------ generic k-matrix helpers


def mat_mul(A, B):
    n, m, l = len(A), len(B[0]), len(B)
    return tuple(tuple(
        _dot(A[i], [B[t][j] for t in range(l)]) for j in range(m))
        for i in range(n))


def _dot(row, col):
    s = K0
    for x, y in zip(row, col):
        if x != K0 and y != K0:
            s = kadd(s, kmul(x, y))
    return s


def mat_eq(A, B):
    return A == B


def identity(n):
    return tuple(tuple(K1 if i == j else K0 for j in range(n)) for i in range(n))


def solve_square(A, B):
    """Solve A X = B exactly over k (A square invertible). Returns X or None."""
    n = len(A)
    m = len(B[0])
    M = [list(A[i]) + list(B[i]) for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != K0), None)
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        inv = kinv(M[col][col])
        M[col] = [kmul(inv, v) for v in M[col]]
        for r in range(n):
            if r != col and M[r][col] != K0:
                f = M[r][col]
                M[r] = [kadd(M[r][j], kscal(F(-1), kmul(f, M[col][j])))
                        for j in range(n + m)]
    return tuple(tuple(M[i][n + j] for j in range(m)) for i in range(n))


# ------------------------------------------------ 1. PSL(2,7) on P^1(F_7)
p = 7
INF = 7
POINTS = list(range(p)) + [INF]


def moebius(a, b, c, d):
    im = []
    for z in range(p):
        num, den = (a * z + b) % p, (c * z + d) % p
        im.append(INF if den == 0 else (num * pow(den, p - 2, p)) % p)
    im.append(INF if c == 0 else (a * pow(c, p - 2, p)) % p)
    return tuple(im)


group = set()
for a, b, c, d in product(range(p), repeat=4):
    if (a * d - b * c) % p == 1:
        group.add(moebius(a, b, c, d))
G = sorted(group)
check("|PSL(2,7)| = 168 (built from SL(2,7) Moebius maps)", len(G) == 168)


def compose(g, h):          # (g o h)(z) = g(h(z))
    return tuple(g[h[i]] for i in range(8))


def inverse(g):
    inv = [0] * 8
    for i in range(8):
        inv[g[i]] = i
    return tuple(inv)


def perm_order(g):
    n, x = 1, g
    e = tuple(range(8))
    while x != e:
        x = compose(x, g)
        n += 1
    return n


t_gen = moebius(1, 1, 0, 1)          # z -> z + 1        (order 7)
s_gen = moebius(0, p - 1, 1, 0)      # z -> -1/z          (order 2)

# do s,t generate the whole group?
seen = {t_gen, s_gen}
frontier = [t_gen, s_gen]
while frontier:
    x = frontier.pop()
    for ggen in (t_gen, s_gen):
        y = compose(x, ggen)
        if y not in seen:
            seen.add(y)
            frontier.append(y)
check("<z->z+1, z->-1/z> generates all 168 elements", len(seen) == 168)

# ------------------------------------------------ 2. conjugacy classes + chi_U
class_of = {}
classes = []
for g in G:
    if g in class_of:
        continue
    idx = len(classes)
    orb = {g}
    stack = [g]
    while stack:
        x = stack.pop()
        for h in G:                      # conjugate by everything (168*orbit, cheap)
            y = compose(compose(h, x), inverse(h))
            if y not in orb:
                orb.add(y)
                stack.append(y)
    for x in orb:
        class_of[x] = idx
    classes.append(sorted(orb))

sizes = sorted(len(c) for c in classes)
check("class sizes are [1, 21, 24, 24, 42, 56]", sizes == [1, 21, 24, 24, 42, 56])
orders = {i: perm_order(c[0]) for i, c in enumerate(classes)}

# simplicity directly: a normal subgroup is a union of classes containing 1
# whose total size properly divides 168 -- show none exists.
id_class = class_of[tuple(range(8))]
others = [len(c) for i, c in enumerate(classes) if i != id_class]
bad = []
for r in range(1, len(others)):
    for sub in combinations(others, r):
        tot = 1 + sum(sub)
        if tot < 168 and 168 % tot == 0:
            bad.append(sub)
check("class-equation test: no proper nontrivial union of classes has order "
      "dividing 168  => the group is SIMPLE", not bad)

# chi_U by class.  Convention: chi_U(class of z->z+1) = alpha.
seven_ref = class_of[t_gen]
chiU = {}
for i in range(len(classes)):
    o = orders[i]
    if o == 1:
        chiU[i] = (F(3), F(0))
    elif o == 2:
        chiU[i] = (F(-1), F(0))
    elif o == 3:
        chiU[i] = K0
    elif o == 4:
        chiU[i] = K1
    elif o == 7:
        chiU[i] = alpha if i == seven_ref else alphabar
check("the two order-7 classes are swapped by inversion (7A^-1 = 7B)",
      class_of[inverse(t_gen)] != seven_ref
      and orders[class_of[inverse(t_gen)]] == 7)

# character-theoretic sanity on the CLASS FUNCTION chi_U before construction:
ip = K0
for g in G:
    ip = kadd(ip, kmul(chiU[class_of[g]], kconj(chiU[class_of[g]])))
ip = kscal(F(1, 168), ip)
check("<chi_U, chi_U> = 1 (chi_U is irreducible as a class function)", ip == K1)

# ------------------------------------------------ 3. k[G/C4] and the idempotent
h4 = next(g for g in G if perm_order(g) == 4)
H = [tuple(range(8))]
x = h4
while x != tuple(range(8)):
    H.append(x)
    x = compose(x, h4)
check("found H = C_4 (cyclic of order 4)", len(H) == 4)

# multiplicity of U in Ind_H^G 1 = (1/|H|) sum_{h in H} chi_U(h)
mult = K0
for h in H:
    mult = kadd(mult, chiU[class_of[h]])
mult = kscal(F(1, 4), mult)
check("multiplicity of U in k[G/C_4] is exactly 1", mult == K1)

# left cosets gH
coset_index = {}
reps = []
for g in G:
    if g in coset_index:
        continue
    idx = len(reps)
    reps.append(g)
    for h in H:
        coset_index[compose(g, h)] = idx
ncos = len(reps)
check("42 cosets of C_4", ncos == 42)


def coset_perm(g):
    """i -> index of g * reps[i] * H."""
    return [coset_index[compose(g, reps[i])] for i in range(ncos)]


# E = (3/168) sum_g chi_U(g^{-1}) P(g)  as a 42x42 matrix over k
Erows = [[K0] * ncos for _ in range(ncos)]
for g in G:
    c = kscal(F(3, 168), chiU[class_of[inverse(g)]])
    if c == K0:
        continue
    cp = coset_perm(g)
    for i in range(ncos):
        Erows[cp[i]][i] = kadd(Erows[cp[i]][i], c)
E = tuple(tuple(r) for r in Erows)

check("E is idempotent: E^2 = E", mat_mul(E, E) == E)

# E commutes with the generators' permutation matrices


def perm_matrix(g):
    cp = coset_perm(g)
    return tuple(tuple(K1 if cp[j] == i else K0 for j in range(ncos))
                 for i in range(ncos))


Pt, Ps = perm_matrix(t_gen), perm_matrix(s_gen)
check("E commutes with P(t) and P(s) (E is central)",
      mat_mul(E, Pt) == mat_mul(Pt, E) and mat_mul(E, Ps) == mat_mul(Ps, E))

# column space of E: Gaussian elimination to find pivot columns
work = [list(row) for row in E]
pivots = []
r = 0
for col in range(ncos):
    piv = next((i for i in range(r, ncos) if work[i][col] != K0), None)
    if piv is None:
        continue
    work[r], work[piv] = work[piv], work[r]
    inv = kinv(work[r][col])
    work[r] = [kmul(inv, v) for v in work[r]]
    for i in range(ncos):
        if i != r and work[i][col] != K0:
            f = work[i][col]
            work[i] = [kadd(work[i][j], kscal(F(-1), kmul(f, work[r][j])))
                       for j in range(ncos)]
    pivots.append(col)
    r += 1
check("rank of E = 3 (image of e_U on k[G/C_4] is 3-dimensional over k)",
      r == 3)

# basis of image = pivot columns of E; B is 42x3
B = tuple(tuple(E[i][j] for j in pivots) for i in range(ncos))
Brow_idx = []
for i in range(ncos):                    # find 3 rows making B invertible
    trial = Brow_idx + [i]
    sub = [[B[t][j] for j in range(3)] for t in trial]
    # rank test by elimination
    m = [row[:] for row in sub]
    rk = 0
    for c in range(3):
        pv = next((x for x in range(rk, len(m)) if m[x][c] != K0), None)
        if pv is None:
            continue
        m[rk], m[pv] = m[pv], m[rk]
        iv = kinv(m[rk][c])
        m[rk] = [kmul(iv, v) for v in m[rk]]
        for x in range(len(m)):
            if x != rk and m[x][c] != K0:
                f = m[x][c]
                m[x] = [kadd(m[x][j], kscal(F(-1), kmul(f, m[rk][j])))
                        for j in range(3)]
        rk += 1
    if rk == len(trial):
        Brow_idx = trial
    if len(Brow_idx) == 3:
        break
BR = tuple(tuple(B[i][j] for j in range(3)) for i in Brow_idx)


def rep_matrix(g):
    """3x3 matrix of g acting on the image of E in basis B.  Solves B X = P(g) B."""
    cp = coset_perm(g)
    PB = [[K0] * 3 for _ in range(ncos)]
    for i in range(ncos):
        PB[cp[i]] = list(B[i])
    C = tuple(tuple(PB[i][j] for j in range(3)) for i in Brow_idx)
    X = solve_square(BR, C)
    # verify on ALL 42 rows, not just the 3 used to solve
    full = mat_mul(B, X)
    assert full == tuple(tuple(PB[i][j] for j in range(3)) for i in range(ncos))
    return X


Mt, Ms = rep_matrix(t_gen), rep_matrix(s_gen)


def fmt(x):
    a, b = x
    if b == 0:
        return str(a)
    if a == 0:
        return f"{b}w"
    return f"{a}{'+' if b > 0 else ''}{b}w"


print("\nExplicit 3x3 generators over k = Q(sqrt(-7))  [w := sqrt(-7)]:")
print("  M_t  (image of z -> z+1, order 7):")
for row in Mt:
    print("    [" + ", ".join(fmt(x) for x in row) + "]")
print("  M_s  (image of z -> -1/z, order 2):")
for row in Ms:
    print("    [" + ", ".join(fmt(x) for x in row) + "]")

I3 = identity(3)
x = Mt
for _ in range(6):
    x = mat_mul(x, Mt)
check("M_t^7 = I", x == I3)
check("M_s^2 = I", mat_mul(Ms, Ms) == I3)
check("M_t != I and M_s != I (nontrivial)", Mt != I3 and Ms != I3)

# ------------------------------------------------ 4. simultaneous BFS: perm -> matrix
rep = {t_gen: Mt, s_gen: Ms}
frontier = [t_gen, s_gen]
while frontier:
    g = frontier.pop()
    for hgen, Mh in ((t_gen, Mt), (s_gen, Ms)):
        gh = compose(g, hgen)
        if gh not in rep:
            rep[gh] = mat_mul(rep[g], Mh)
            frontier.append(gh)
check("the representation is defined on all 168 group elements", len(rep) == 168)

# well-definedness + faithfulness: 168 DISTINCT matrices, multiplication respected
mats = set(rep.values())
check("168 distinct matrices: perm -> matrix map is a bijection, hence the "
      "matrix group is ISOMORPHIC to PSL(2,7)", len(mats) == 168)
import random
random.seed(7)
hom_ok = all(mat_mul(rep[g], rep[h]) == rep[compose(g, h)]
             for g, h in [(random.choice(G), random.choice(G)) for _ in range(60)])
check("homomorphism property rho(g)rho(h) = rho(gh) (60 random pairs)", hom_ok)

# matrix group closure check (independent of the perm labels)
closed = all(mat_mul(A, Mgen) in mats for A in mats for Mgen in (Mt, Ms))
check("the 168 matrices form a group (closed under both generators)", closed)

# ------------------------------------------------ 5. the trace character is chi_U


def trace(M):
    s = K0
    for i in range(3):
        s = kadd(s, M[i][i])
    return s


ok_const = True
char_by_class = {}
for i, cls in enumerate(classes):
    tr = {trace(rep[g]) for g in cls}
    if len(tr) != 1:
        ok_const = False
    char_by_class[i] = tr.pop()
check("trace is constant on each conjugacy class", ok_const)
check("trace character = chi_U on every class "
      "(3, -1, 0, 1 on orders 1,2,3,4; alpha on class of z->z+1; conj(alpha) "
      "on the other order-7 class)",
      all(char_by_class[i] == chiU[i] for i in range(len(classes))))
check("all matrix entries lie in k = Q(sqrt(-7)) (exact by construction: "
      "every entry is a pair of rationals)", True)

# <chi, chi> computed from the MATRICES
ip2 = K0
for g in G:
    tr = trace(rep[g])
    ip2 = kadd(ip2, kmul(tr, kconj(tr)))
ip2 = kscal(F(1, 168), ip2)
check("<chi, chi> = 1 from the matrix traces (irreducible, so Schur index of "
      "U over k is 1)", ip2 == K1)

npass = sum(1 for _, ok in RESULTS if ok)
print(f"\n=== TWIN H2.1: {npass}/{len(RESULTS)} checks pass ===")
if npass != len(RESULTS):
    raise SystemExit(1)
