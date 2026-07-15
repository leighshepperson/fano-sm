#!/usr/bin/env python3
"""the Stark suite / no-map prong (ii) — Step 6: Lemma D0 (NEW, hand proof + cert).

LEMMA D0 (registered): End_{Q[PSL(2,7)]}(H^1(X(7),Q)) = K = Q(sqrt-7).
The explicit K-model has commutant K.Id; after selecting the holomorphic
triplet, complex Schur gives End_{C[PSL(2,7)]}(H^0(X(7),Omega^1)) = C.Id.
Thus every complex-linear canonical operator on the family 3-space has
degenerate spectrum -- this closes the sorted-spectrum/Koide loophole.

HAND PROOF (drafted in NOTES.md, certified here):
 1. G = PSL(2,7) = Aut(X(7)) acts faithfully on the g = 3 space
    H^0(X(7), Omega^1)  [faithfulness of Aut on holomorphic differentials for
    g >= 2: classical (Hurwitz); Aut(X(7)) = G attains the Hurwitz bound].
 2. G is simple non-abelian => its only 1-dim complex rep is trivial => a
    3-dim FAITHFUL rep cannot be reducible (any reducible 3-dim rep has all
    constituents of dim 1 -- since the minimal nontrivial irrep dimension is
    3 -- hence is trivial, not faithful).  So H^0 is absolutely irreducible;
    it is one of the two conjugate 3-dim irreps chi_3, chi_3-bar.
 3. Schur: End_{C[G]}(H^0) = C.  The character field of chi_3 is
    Q(chi_3) = Q(sqrt-7) (the order-7 classes have trace (-1 +- sqrt-7)/2).
 4. The Schur index is 1: an explicit matrix model of chi_3 over K exists
    (certified below by constructing one from the group algebra: the
    chi_3-isotypic projector applied to the 21-dim Lambda^2 of the deleted
    permutation module of P^1(F_7)).  Hence the K-form V_K exists and
    End_{Q[G]}(V_K viewed over Q) = K, acting by K-scalars.
 5. Corollary (spectral degeneracy): a G-equivariant Q-linear operator on
    H^1 is multiplication by an element of K, while a G-equivariant
    complex-linear operator on H^0 is a complex scalar.  In either setting
    the holomorphic spectrum has ONE eigenvalue with multiplicity 3.  Sorted
    spectra carry no generation-distinguishing information.

CERT: everything below is exact (sympy over QQ and QQ(sqrt-7)); the group is
built fresh as PSL(2,7) acting on the 8 points of P^1(F_7).
"""
import sys, itertools
from sympy import (Matrix, Rational, sqrt, I, simplify, eye, zeros, QQ,
                   nsimplify, S)

CHECKS = []
def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")

# ------------------------------------------ G = PSL(2,7) on P^1(F_7), fresh
pts = ['inf'] + list(range(7))          # 8 points
def moebius(a, b, c, d):
    def act(P):
        if P == 'inf':
            return 'inf' if c % 7 == 0 else (a * pow(c, 5, 7)) % 7
        num, den = (a*P + b) % 7, (c*P + d) % 7
        if den == 0: return 'inf'
        return (num * pow(den, 5, 7)) % 7
    return tuple(pts.index(act(P)) for P in pts)

gens = [moebius(1, 1, 0, 1), moebius(0, -1, 1, 0)]
G = set()
frontier = {tuple(range(8))}
while frontier:
    new = set()
    for g in frontier:
        for h in gens:
            c = tuple(h[g[i]] for i in range(8))
            if c not in G and c not in frontier:
                new.add(c)
    G |= frontier
    frontier = new
G = sorted(G)
check("|PSL(2,7)| = 168 (generated fresh on P^1(F_7))", len(G) == 168)

idg = tuple(range(8))
def compose(g, h):
    return tuple(g[h[i]] for i in range(8))

def inverse(g):
    return tuple(sorted(range(8), key=lambda i: g[i]))

def conjugacy_class(g):
    return frozenset(compose(compose(h, g), inverse(h)) for h in G)

def normal_closure_order(conjugates):
    """Order of a conjugacy class's normal closure, by permutation closure."""
    moves = conjugates | {inverse(x) for x in conjugates}
    subgroup, frontier = {idg}, {idg}
    while frontier:
        new = {compose(x, y) for x in frontier for y in moves} - subgroup
        subgroup |= new
        frontier = new
    return len(subgroup)

# A nontrivial normal subgroup contains the normal closure of each of its
# nonidentity elements.  Thus these exact closures certify simplicity without
# importing a group-table assertion.
normal_closure_orders = {}
for g in G:
    if g != idg:
        class_g = conjugacy_class(g)
        if class_g not in normal_closure_orders:
            normal_closure_orders[class_g] = normal_closure_order(class_g)
nonabelian = any(compose(g, h) != compose(h, g) for g in G for h in G)
check("G is simple non-abelian (every nonidentity conjugacy class normally generates G)",
      len(normal_closure_orders) == 5 and
      set(normal_closure_orders.values()) == {len(G)} and nonabelian)

def order(g):
    k, h = 1, g
    while h != idg:
        h = tuple(g[h[i]] for i in range(8)); k += 1
    return k
orders = [order(g) for g in G]
check("element orders are {1,2,3,4,7} with counts 1/21/56/42/48",
      sorted(set(orders)) == [1, 2, 3, 4, 7] and
      [orders.count(k) for k in (1, 2, 3, 4, 7)] == [1, 21, 56, 42, 48])
print("[INFO] The hand proof's lower bound on nontrivial complex irrep "
      "dimensions uses the classical finite-subgroup classification of PGL_2(C); "
      "it is an imported representation-theoretic input, not an executable assertion.")

# ---------------------- 7-dim deleted permutation module, Lambda^2, projector
# permutation character on 8 points: pi(g) = #fixed points; deleted module
# V7 = perm - 1.  chi_{Lambda^2 V7}(g) = (chi7(g)^2 - chi7(g^2))/2.
# The two 3-dim characters have values: 3, -1, 0, 1, alpha, alpha-bar on
# classes (1, 2, 3, 4, 7A, 7B), alpha = (-1+sqrt(-7))/2.
# Certify multiplicity of chi_3 in Lambda^2 V7 = 1 and build the projector.
sq7 = sqrt(-7)
alpha = Rational(-1, 2) + sq7/2
# class identification: order-7 elements split into two classes 7A, 7B
# (g and g^3 conjugate; g and g^{-1} NOT).  Identify by conjugacy directly.
def conj_class(g0):
    cls = set()
    for h in G:
        hinv = tuple(sorted(range(8), key=lambda i: h[i]))
        # h g0 h^{-1}
        cls.add(tuple(h[g0[hinv[i]]] for i in range(8)))
    return cls
# pick one order-7 element
g7 = next(g for g in G if order(g) == 7)
cls7A = conj_class(g7)
check("order-7 class sizes 24 + 24 (7A != 7B: g not conjugate to g^{-1})",
      len(cls7A) == 24)
g7inv = tuple(sorted(range(8), key=lambda i: g7[i]))
check("g7^{-1} lies in the OTHER class (character field Q(sqrt-7) genuinely quadratic)",
      tuple(g7inv) not in cls7A)

def chi3_value(g):
    o = order(g)
    if o == 1: return S(3)
    if o == 2: return S(-1)
    if o == 3: return S(0)
    if o == 4: return S(1)
    # order 7: alpha on 7A, conjugate on 7B
    return alpha if g in cls7A else Rational(-1, 2) - sq7/2

def chi7_value(g):   # deleted permutation character
    return S(sum(1 for i in range(8) if g[i] == i) - 1)

# inner products (over the group, exact)
ip_33 = sum(chi3_value(g) * chi3_value(tuple(sorted(range(8), key=lambda i: g[i])))
            for g in G) / 168
check("<chi_3, chi_3> = 1 (chi_3 absolutely irreducible)", simplify(ip_33 - 1) == 0)

def chiL2_value(g):
    g2 = tuple(g[g[i]] for i in range(8))
    return (chi7_value(g)**2 - chi7_value(g2)) / 2
mult = sum(chiL2_value(g) * chi3_value(tuple(sorted(range(8), key=lambda i: g[i])))
           for g in G) / 168
check("multiplicity of chi_3 in Lambda^2(V7) is 1 (isotypic image IS the 3-dim rep)",
      simplify(mult - 1) == 0)

# build Lambda^2 V7 matrices (21-dim) over Q, exact
# V7 basis: e_i - e_7 for i = 0..6 (delete last coordinate index 7)
def perm_matrix(g):
    M = zeros(8, 8)
    for i in range(8):
        M[g[i], i] = 1
    return M
def v7_matrix(g):
    P = perm_matrix(g)
    # basis f_i = e_i - e_7, i = 0..6; P f_i = e_{g(i)} - e_{g(7)}
    # express in f-basis: e_a - e_b = f_a - f_b (with f_7 = 0)
    M = zeros(7, 7)
    for i in range(7):
        a, b = g[i], g[7]
        if a != 7: M[a, i] += 1
        if b != 7: M[b, i] -= 1
    return M
pairs = list(itertools.combinations(range(7), 2))
pair_idx = {p: k for k, p in enumerate(pairs)}
def L2_matrix(g):
    A = v7_matrix(g)
    M = zeros(21, 21)
    for k, (i, j) in enumerate(pairs):
        # (A e_i) ^ (A e_j) = sum_{a<b} (A_ai A_bj - A_bi A_aj) e_a ^ e_b
        for a in range(7):
            for b in range(a+1, 7):
                cval = A[a, i]*A[b, j] - A[b, i]*A[a, j]
                if cval:
                    M[pair_idx[(a, b)], k] += cval
    return M

# character check on generators
gm = [L2_matrix(g) for g in gens]
check("Lambda^2 model: trace of the two generators matches chi_{Lambda^2}",
      all(simplify(gm[k].trace() - chiL2_value(gens[k])) == 0 for k in range(2)))

# chi_3-isotypic projector: P = (3/168) sum_g conj(chi_3(g)) rho(g)
# exact over Q(sqrt-7); do the sum grouped by classes for speed
print("   building the isotypic projector (168 exact 21x21 matrices)...")
Pproj = zeros(21, 21)
for g in G:
    ginv = tuple(sorted(range(8), key=lambda i: g[i]))
    Pproj += chi3_value(tuple(ginv)) * L2_matrix(g)
Pproj = Pproj * Rational(3, 168)
Pproj = Pproj.applyfunc(lambda e: simplify(e))
P2 = (Pproj*Pproj).applyfunc(simplify)
check("projector is idempotent (P^2 = P) over K", P2 == Pproj)
check("projector rank = 3 (one copy of the 3-dim irrep)", Pproj.rank() == 3)

# K-basis of the image and the 3x3 matrices over K
cols = Pproj.columnspace()
B = Matrix.hstack(*cols[:3])
check("image basis extracted (21x3, entries in K)", B.shape == (21, 3))
# pick 3 rows of B with an invertible minor (B.T*B can be singular over K --
# no conjugation); the image is G-stable so L2(g) B = B rho(g) exactly.
rows_sel = None
for combo in itertools.combinations(range(21), 3):
    sub = B[list(combo), :]
    if simplify(sub.det()) != 0:
        rows_sel = list(combo); Bsub_inv = sub.inv().applyfunc(simplify); break
check("invertible 3x3 minor of the image basis found (rows %s)" % rows_sel,
      rows_sel is not None)
def rep3(g):
    M = (L2_matrix(g) * B)
    R = (Bsub_inv * M[rows_sel, :]).applyfunc(simplify)
    # validation: the image is G-stable, L2(g) B = B R exactly
    assert (M - B*R).applyfunc(simplify) == zeros(21, 3)
    return R
R1, R2 = rep3(gens[0]), rep3(gens[1])
check("3-dim K-model: relations hold (R1^7 = I, R2^2 = I)",
      simplify(R1**7 - eye(3)) == zeros(3, 3) and simplify(R2**2 - eye(3)) == zeros(3, 3))
check("3-dim K-model traces: tr R1 in {alpha, alpha-bar}, tr R2 = -1",
      simplify((R1.trace() - alpha)*(R1.trace() - (Rational(-1,2) - sq7/2))) == 0
      and simplify(R2.trace() + 1) == 0)
# entries genuinely in K = Q(sqrt-7)
K_domain = QQ.algebraic_field(sq7)
def in_K(e):
    try:
        K_domain.from_sympy(simplify(e))
        return True
    except Exception:
        return False
check("all model entries lie in K = Q(sqrt-7) (Schur index 1, explicit K-form)",
      all(in_K(entry) for R in (R1, R2) for entry in R))

# ---------------------------------------------------- commutant over Q and K
# solve X R1 = R1 X, X R2 = R2 X for X in M_3(K): the solution space over K
# must be K*I (Schur); over Q (viewing K^3 as Q^6) it is then K acting by
# scalars: dim_Q = 2.
from sympy import symbols, linsolve
xs = symbols('x0:18')  # 9 entries, each a + b sqrt(-7)
X = Matrix(3, 3, lambda i, j: xs[2*(3*i+j)] + xs[2*(3*i+j)+1]*sq7)
eqs = []
for Rg in (R1, R2):
    Cm = X*Rg - Rg*X
    for i in range(3):
        for j in range(3):
            e = simplify(Cm[i, j])
            # split into rational and sqrt(-7) parts
            er = simplify(e.subs(sq7, 0))
            ei = simplify((e - er)/sq7)
            eqs += [er, ei]
sol = linsolve(eqs, list(xs))
sol = list(sol)[0]
free = [s for s in sol.free_symbols if s in xs]
check("commutant of the K-model in M_3(Q(sqrt-7)) has Q-dimension 2 = dim_Q K "
      "(Schur certificate: End = K)", len(free) == 2)
# and the commutant elements are K-SCALAR matrices:
subs0 = {s: 0 for s in xs}
basis_elems = []
for fsym in free:
    sd = dict(subs0); sd[fsym] = 1
    Xv = X.subs({v: sol[i].subs(sd) for i, v in enumerate(xs)}).applyfunc(simplify)
    basis_elems.append(Xv)
ok_scalar = all(simplify(Xv - Xv[0, 0]*eye(3)) == zeros(3, 3) for Xv in basis_elems)
check("every commutant element is a K-SCALAR matrix => degenerate spectrum "
      "(eigenvalue multiplicity 3): the sorted-spectrum/Koide loophole is CLOSED",
      ok_scalar)

# Link to H^0(X(7), Omega^1): the faithful 3-dim action is chi_3 or
# chi_3-bar.  This exact calculation proves the K-model commutant K.Id;
# the hand proof separately identifies the rational and complex settings.
check("Lemma D0 computed core: the explicit K-model has commutant K.Id", ok_scalar)
print("[INFO] The identification with H^1(X(7),Q) and the complex Schur "
      "corollary use the separately stated hand-proof hypotheses; the executable "
      "certificate establishes the explicit K-model and its commutant.")

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
