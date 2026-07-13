#!/usr/bin/env python3
"""the Stark suite / D1 — Step 7: Salem/Coxeter spectral data, recomputed fresh.

Registered entries (the Stark suite, D1): "Salem/Coxeter spectral data (lambda and
conjugates, Phi_3^2 cofactor, trd(gamma) in mu_3, trd(gamma^2) = zeta_3 - 2)".

Fresh constructions:
 (a) T = E6^(1) + pendant-at-hub (rank 8, simply laced): Gram det -27,
     signature (7,1); Coxeter element charpoly chi_T = f * Phi_3^2
     (one canonical + 60 random orderings; full 8!-sweep was done in the
     investigation round, cited).
 (b) investigation 1 package rebuilt from its definition: C = Gram of the twisted
     trace form Tr_{L/Q}(gamma^* x y-bar) on Z[lambda], gamma^* =
     -1/(sqrt21 * eps) = (13-5z)/21, y-bar = image of y under lambda -> 1/lambda;
     M = multiplication by lambda.  Certs: C symmetric, even, det, SNF
     (1,1,1,3); M in O(C) with charpoly f.
 (c) even Clifford order of (Z^4, C): centre = Z[zeta_3] (maximal); spin lift
     gamma of M (gamma v gamma^{-1} = Mv, gamma gamma^* = 1):
     trd(gamma) in mu_3 and trd(gamma^2) = zeta_3 - 2, of norm 7 = tr(M^2).
     Convention orbit: gamma -> zeta gamma (zeta in mu_6) and zeta_3 -> zeta_3^2
     (chi/chi-bar); the pair {trd(gamma^2), conj} and the norm 7 are invariant.
"""
import sys, random, itertools
from fractions import Fraction
from sympy import (Matrix, Rational, symbols, Poly, QQ, eye, zeros, simplify,
                   sqrt, expand, factor_list, S)
from sympy.matrices.normalforms import smith_normal_form

CHECKS = []
def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")

t = symbols('t')
fexpr = t**4 - t**3 - 3*t**2 - t + 1

# ------------------------------------------------- (a) E6^(1) + pendant-at-hub
# affine E6 = star with three arms of length 2 around the hub; add pendant at hub
# nodes: 0 = hub; arms (1,2), (3,4), (5,6); pendant 7
edges = [(0,1),(1,2),(0,3),(3,4),(0,5),(5,6),(0,7)]
n = 8
A = zeros(n, n)
for i, j in edges:
    A[i, j] = 1; A[j, i] = 1
Gram = 2*eye(n) - A
check("T Gram: det = -27", Gram.det() == -27)
eigs = Gram.eigenvals()
n_pos = sum(m for e, m in eigs.items() if e > 0)
n_neg = sum(m for e, m in eigs.items() if e < 0)
check("T signature (7,1) (Lorentzian)", n_pos == 7 and n_neg == 1)

def reflection(i):
    R = eye(n)
    for j in range(n):
        R[i, j] = R[i, j] - Gram[i, j]   # s_i(e_j) = e_j - B(e_i,e_j) e_i
    return R
refl = [reflection(i) for i in range(n)]
target = expand(fexpr * (t**2 + t + 1)**2)
def cox_charpoly(order):
    W = eye(n)
    for i in order:
        W = refl[i] * W
    return W.charpoly(t).as_expr()
check("Coxeter element (canonical order 0..7): charpoly = f * Phi_3^2",
      expand(cox_charpoly(list(range(8))) - target) == 0)
random.seed(1729)
ok = True
for _ in range(60):
    o = list(range(8)); random.shuffle(o)
    ok &= (expand(cox_charpoly(o) - target) == 0)
check("60 random reflection orderings all give chi_T = f * Phi_3^2 "
      "(full 8! sweep: lab R3 result, cited)", ok)

# --------------------------------------- (b) investigation 1 package (Z^4, C, M) fresh
# trace form: C_ij = Tr_{L/Q}(gamma^* lambda^{i-j}), gamma^* = (13-5z)/21,
# z = lambda + 1/lambda
fpoly = Poly(fexpr, t, domain=QQ)
def mulmat(elem_poly):
    """matrix of multiplication by elem (Poly in t mod f) on basis 1,t,t^2,t^3"""
    cols = []
    for k in range(4):
        p = (elem_poly * Poly(t**k, t, domain=QQ)) % fpoly
        c = [Rational(0)]*4
        for mono, coef in zip(p.monoms(), p.coeffs()):
            c[mono[0]] = coef
        cols.append(c)
    return Matrix(4, 4, lambda i, j: cols[j][i])
lam_p = Poly(t, t, domain=QQ)
lam_inv_p = Poly(-t**3 + t**2 + 3*t + 1, t, domain=QQ)
z_p = (lam_p + lam_inv_p) % fpoly
gamma_star = (Poly(13, t, domain=QQ) - 5*z_p) * Rational(1, 21)
def TrL(p):
    return mulmat(p % fpoly).trace()
Cmat = zeros(4, 4)
for i in range(4):
    for j in range(4):
        k = i - j
        lk = lam_p**k % fpoly if k >= 0 else lam_inv_p**(-k) % fpoly
        Cmat[i, j] = TrL((gamma_star * lk) % fpoly)
print(f"   C = {Cmat.tolist()}")
check("C symmetric, integral", Cmat.T == Cmat and all(c.is_integer for c in Cmat))
check("C even (diagonal all 2)", all(Cmat[i, i] == 2 for i in range(4)))
check("det C = -3, SNF (1,1,1,3)", Cmat.det() == -3 and
      [smith_normal_form(Cmat)[i, i] for i in range(4)] == [1, 1, 1, 3])
Mmat = mulmat(lam_p)
check("M = mult-by-lambda has charpoly f", Mmat.charpoly(t).as_expr() - fexpr == 0)
check("M in O(C): M^T C M = C (lambda bar = 1/lambda twisted-isometry)",
      Mmat.T * Cmat * Mmat == Cmat)
check("tr(M^2) = 7 (the twin identity for N(trd gamma^2))", (Mmat*Mmat).trace() == 7)

# --------------------------------------------- (c) even Clifford order + spin lift
# Clifford basis: subsets of {0,1,2,3}; e_i e_j + e_j e_i = C_ij (i != j),
# e_i^2 = C_ii/2 = 1
Q_diag = [Cmat[i, i]/2 for i in range(4)]
def cliff_mul_words(w1, w2):
    """multiply basis words; returns dict word(tuple)->coeff"""
    out = {}
    def emit(word, coef):
        # straighten word (list of indices) into sorted-no-repeat normal form
        word = list(word)
        i = 0
        while True:
            changed = False
            for k in range(len(word) - 1):
                a, b = word[k], word[k+1]
                if a == b:
                    new = word[:k] + word[k+2:]
                    emit_helper(new, coef * Q_diag[a]); return
                if a > b:
                    # e_a e_b = C_ab - e_b e_a
                    new1 = word[:k] + word[k+2:]
                    emit_helper(new1, coef * Cmat[a, b])
                    word = word[:k] + [b, a] + word[k+2:]
                    coef = -coef
                    changed = True
                    break
            if not changed:
                break
        key = tuple(word)
        out[key] = out.get(key, Rational(0)) + coef
    def emit_helper(word, coef):
        emit(word, coef)
    emit(list(w1) + list(w2), Rational(1))
    return out

even_words = [()] + list(itertools.combinations(range(4), 2)) + [(0, 1, 2, 3)]
W2I = {w: k for k, w in enumerate(even_words)}
def mul_elems(x, y):
    """x, y: dict word->coeff (even part); returns product dict"""
    out = {}
    for w1, c1 in x.items():
        for w2, c2 in y.items():
            for w, c in cliff_mul_words(w1, w2).items():
                out[w] = out.get(w, Rational(0)) + c1*c2*c
    return {w: c for w, c in out.items() if c != 0}
def as_vec(x):
    v = [Rational(0)]*8
    for w, c in x.items():
        v[W2I[w]] = c
    return Matrix(8, 1, v)

# centre of C0: solve [x, e_i e_j] = 0 for generators
gens_even = [{(0, 1): Rational(1)}, {(1, 2): Rational(1)}, {(2, 3): Rational(1)},
             {(0, 2): Rational(1)}]
xs = symbols('c0:8')
Xelem = {w: xs[k] for k, w in enumerate(even_words)}
eqs = []
for gel in gens_even:
    lhs = mul_elems(Xelem, gel); rhs = mul_elems(gel, Xelem)
    allw = set(lhs) | set(rhs)
    for w in allw:
        eqs.append(expand(lhs.get(w, 0) - rhs.get(w, 0)))
from sympy import linsolve
sol = list(linsolve(eqs, list(xs)))[0]
free = sorted([s for s in sol.free_symbols], key=str)
check("centre of C0 has Q-dimension 2", len(free) == 2)
# find omega in centre with omega^2 + omega + 1 = 0 (zeta_3): solve in centre
c1, c2 = free
centre_elem = {w: sol[k] for k, w in enumerate(even_words)}
# basis of centre
def centre_at(a, b):
    return {w: simplify(sol[k].subs({c1: a, c2: b})) for k, w in enumerate(even_words)}
Z1 = centre_at(1, 0); Z2 = centre_at(0, 1)
# identify: one of them is 1; the other is the volume-ish element v
one = {(): Rational(1)}
# solve (x + y*v)^2 = x^2 + 2xy v + y^2 v^2 with v = the non-identity basis elt
v_el = Z2 if Z2.get((), 0) == 0 or Z1 == one else Z1
if v_el == one: v_el = Z2
v2 = mul_elems(v_el, v_el)
# v2 = p + q v (in centre): extract
qv = None
# write v2 in terms of {1, v}: v has some word support; use two coordinates
v_vec, v2_vec = as_vec(v_el), as_vec(v2)
one_vec = as_vec(one)
Msys = Matrix.hstack(one_vec, v_vec)
ab = Msys.solve_least_squares(v2_vec)
p_c, q_c = simplify(ab[0]), simplify(ab[1])
check("centre = Q[v] with v^2 = %s + %s v (a quadratic centre)" % (p_c, q_c),
      (v2_vec - (p_c*one_vec + q_c*v_vec)).applyfunc(simplify) == zeros(8, 1))
# discriminant of Q[v]: q^2 + 4p ; zeta_3 exists iff centre = Q(sqrt-3)
disc_centre = simplify(q_c**2 + 4*p_c)
check("centre is Q(sqrt-3): disc(v-quadratic) = -3 * (rational)^2 (got %s)" % disc_centre,
      simplify(disc_centre) < 0 and simplify(sqrt(-disc_centre/3)).is_rational)
# construct zeta_3 = (-1 + (2v - q)/s)/2 where s^2 = -disc/3 ... solve directly:
# zeta = alpha + beta*v with zeta^2 + zeta + 1 = 0
al, be = symbols('al be')
zeta_sq_vec = (al**2 + be**2*p_c)*one_vec + (2*al*be + be**2*q_c)*v_vec
eqv = zeta_sq_vec + (al*one_vec + be*v_vec) + one_vec
from sympy import solve as ssolve
sols_ab = ssolve([simplify(eqv[i]) for i in range(8) if simplify(eqv[i]) != 0]
                 or [al**2 + al + 1 + be**2*p_c, 2*al*be + be**2*q_c + be], [al, be], dict=True)
zeta_found = None
for sab in sols_ab:
    a_v, b_v = simplify(sab[al]), simplify(sab[be])
    if a_v.is_rational and b_v.is_rational and b_v != 0:
        zeta_found = {w: simplify(a_v*one.get(w, 0) + b_v*v_el.get(w, 0))
                      for w in set(one) | set(v_el)}
        break
check("zeta_3 exists in the centre with RATIONAL coordinates (integral centre "
      "Z[zeta_3], maximal)", zeta_found is not None)
zeta = {w: c for w, c in zeta_found.items() if c != 0}
z2v = mul_elems(zeta, zeta)
zsum = {w: z2v.get(w, 0) + zeta.get(w, 0) + one.get(w, 0) for w in set(z2v)|set(zeta)|set(one)}
check("zeta_3^2 + zeta_3 + 1 = 0 exact", all(simplify(c) == 0 for c in zsum.values()))
# integrality: zeta coordinates in the STANDARD even Clifford order basis
check("zeta_3 lies in the even Clifford ORDER (integer coordinates on the "
      "standard basis)", all(c.is_integer or c == 0 for c in zeta.values()))

# ---- spin lift: gamma e_j gamma^{-1} = M e_j  <=>  gamma e_j = (M e_j) gamma
# odd part basis: singletons + triples
odd_words = [(i,) for i in range(4)] + list(itertools.combinations(range(4), 3))
OW2I = {w: k for k, w in enumerate(odd_words)}
def mul_mixed(x_even, w_odd_gen):
    """(even elt) * e_j  -> odd part dict"""
    out = {}
    for w1, c1 in x_even.items():
        for w, c in cliff_mul_words(w1, w_odd_gen).items():
            out[w] = out.get(w, Rational(0)) + c1*c
    return out
def mul_mixed_left(w_vec_coeffs, x_even):
    """(sum_i a_i e_i) * (even elt) -> odd part"""
    out = {}
    for i, ai in w_vec_coeffs.items():
        for w1, c1 in x_even.items():
            for w, c in cliff_mul_words((i,), w1).items():
                out[w] = out.get(w, Rational(0)) + ai*c1*c
    return out
gam_syms = symbols('g0:8')
Gel = {w: gam_syms[k] for k, w in enumerate(even_words)}
eqs = []
for j in range(4):
    lhs = mul_mixed(Gel, (j,))
    Mj = {i: Mmat[i, j] for i in range(4) if Mmat[i, j] != 0}
    rhs = mul_mixed_left(Mj, Gel)
    for w in set(lhs) | set(rhs):
        eqs.append(expand(lhs.get(w, 0) - rhs.get(w, 0)))
solg = list(linsolve(eqs, list(gam_syms)))[0]
freeg = sorted([s for s in solg.free_symbols], key=str)
# NOTE (recorded finding): the solution space is 1-dimensional over Q, not 2 --
# central elements z of C0 do NOT commute with odd vectors (z u = u z-bar), so
# z*gamma intertwines M only for RATIONAL z.  The spin lift is unique up to Q^x.
check("spin-lift solution space has Q-dimension 1 (lift unique up to rational "
      "scalar; centre twists odd vectors)", len(freeg) == 1)
g0 = {w: simplify(solg[k].subs({freeg[0]: 1}))
      for k, w in enumerate(even_words)}
g0 = {w: c for w, c in g0.items() if c != 0}
print(f"   gamma (integral coordinates): {g0}")
# reversal * on even words: reverse order; for sorted words of length 2: e_i e_j
# -> e_j e_i = C_ij - e_i e_j; length 4: reversal is +(same) after sorting
def rev(x):
    out = {}
    for w, c in x.items():
        for w2, c2 in cliff_mul_words(tuple(reversed(w)), ()).items():
            out[w2] = out.get(w2, Rational(0)) + c*c2
    return {w: cc for w, cc in out.items() if cc != 0}
# canonical-involution certificates: x + x* and x x* central for basis elements
ok_inv = True
for w in even_words:
    x = {w: Rational(1)}
    xs_ = rev(x)
    s_ = {ww: x.get(ww, 0) + xs_.get(ww, 0) for ww in set(x) | set(xs_)}
    p_ = mul_elems(x, xs_)
    for elt in (s_, p_):
        vv = as_vec({k: v for k, v in elt.items() if v != 0})
        # central <=> in span{1, v_el}
        Msys2 = Matrix.hstack(one_vec, v_vec)
        sol2 = Msys2.solve_least_squares(vv)
        ok_inv &= ((vv - Msys2*sol2).applyfunc(simplify) == zeros(8, 1))
check("reversal is the canonical involution: x + x* and x x* central for all "
      "even basis words", ok_inv)

zeta_vec = as_vec(zeta)
gamma = g0
gg = mul_elems(gamma, rev(gamma))
check("gamma gamma^* = 1 exact (the canonical lift is ALREADY spinor-norm 1; "
      "gamma integral)", {w: simplify(c) for w, c in gg.items() if simplify(c) != 0}
      == {(): 1} and all(c.is_integer for c in gamma.values()))
# conjugation action check: gamma e_j = (M e_j) gamma
ok_conj = True
for j in range(4):
    lhs = mul_mixed(gamma, (j,))
    Mj = {i: Mmat[i, j] for i in range(4) if Mmat[i, j] != 0}
    rhs = mul_mixed_left(Mj, gamma)
    for w in set(lhs) | set(rhs):
        ok_conj &= (simplify(lhs.get(w, 0) - rhs.get(w, 0)) == 0)
check("gamma e_j gamma^{-1} = M e_j for all j (gamma IS a spin lift of M)", ok_conj)

# trd(gamma) = gamma + gamma^*; express in centre basis {1, zeta}
trd_g = {w: simplify(gamma.get(w, 0) + rev(gamma).get(w, 0))
         for w in set(gamma) | set(rev(gamma))}
tg_vec = as_vec({w: c for w, c in trd_g.items() if c != 0})
ab_tg = Matrix.hstack(one_vec, zeta_vec).solve_least_squares(tg_vec)
a_tg, b_tg = simplify(ab_tg[0]), simplify(ab_tg[1])
check("trd(gamma) central: = %s + %s zeta_3" % (a_tg, b_tg),
      (tg_vec - (a_tg*one_vec + b_tg*zeta_vec)).applyfunc(simplify) == zeros(8, 1))
# mu_3 membership: (a + b zeta) is one of {1, zeta, zeta^2 = -1-zeta} (up to the
# gamma -> -gamma, zeta -> zeta^2 convention orbit also allow negatives = mu_6)
mu3 = [(1, 0), (0, 1), (-1, -1)]
mu6 = mu3 + [(-a, -b) for a, b in mu3]
check("trd(gamma) in mu_3 up to the gamma -> +-gamma convention (mu_6 orbit); "
      "value (%s, %s) in {1, zeta, zeta^2} orbit" % (a_tg, b_tg),
      (a_tg, b_tg) in mu6)
# trd(gamma^2) = trd(gamma)^2 - 2 gamma gamma^* = trd(gamma)^2 - 2
gamma2 = mul_elems(gamma, gamma)
trd_g2 = {w: simplify(gamma2.get(w, 0) + rev(gamma2).get(w, 0))
          for w in set(gamma2) | set(rev(gamma2))}
tg2_vec = as_vec({w: c for w, c in trd_g2.items() if c != 0})
ab2 = Matrix.hstack(one_vec, zeta_vec).solve_least_squares(tg2_vec)
a2, b2 = simplify(ab2[0]), simplify(ab2[1])
check("trd(gamma^2) = zeta_3 - 2 up to chi/chi-bar (got %s + %s zeta_3)" % (a2, b2),
      (tg2_vec - (a2*one_vec + b2*zeta_vec)).applyfunc(simplify) == zeros(8, 1)
      and ((a2, b2) == (-2, 1) or (a2, b2) == (-3, -1)))   # zeta-2 or zeta^2-2
# norm: N(x + y zeta) = x^2 - xy + y^2
norm_tg2 = simplify(a2**2 - a2*b2 + b2**2)
check("N(trd(gamma^2)) = 7 = tr(M^2) (the twin identity)", norm_tg2 == 7)

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
