#!/usr/bin/env python
"""the Stark suite adversarial twin — script 5: Lemma D0.

Fresh build of PSL(2,7) (permutations of P^1(F_7)); fresh 3-dim representation
over Q(zeta_7) (diagonal 7-element + quadratic-Gauss-sum involution), verified
by closure; homomorphism identified against the permutation model; character
chi_3 computed on the fresh conjugacy classes; then:
  <chi_3, chi_3> = 1 (exact, cyclotomic arithmetic);
  field of character values = K = Q(sqrt(-7));
  Schur index 1 by EXPLICIT K-rational model (cyclic C3 Galois descent from
  Q(zeta_7), cocycle P = cyclic permutation matrix, P^3 = 1);
  commutant of the K-rational image inside M_3(K) = K.I (exact nullspace);
  => every PSL(2,7)-equivariant operator on the 3-space is a scalar: fully
  degenerate spectrum.  FS indicator 0 (chi_3 complex).
"""
import itertools
from sympy import (Rational, Matrix, symbols, Poly, QQ, eye, zeros, simplify,
                   gcd, ZZ)
from sympy.polys.domains import QQ as dQQ

PASS, FAIL = [], []
def check(name, ok, detail=""):
    tag = "[PASS]" if ok else "[FAIL]"
    (PASS if ok else FAIL).append(name)
    print(f"{tag} {name}" + (f"  -- {detail}" if detail else ""))

# ---------------------------------------------------------------- Q(zeta_7) arithmetic
# elements = tuples of 6 rationals: a0 + a1 z + ... + a5 z^5, z^6 = -(1+z+...+z^5)
def red(vec12):
    # reduce degree-<=11 coefficient list mod Phi_7 (z^7 = 1 trick): use z^7=1 then
    # subtract multiples: represent in basis 1..z^5 using z^6 = -(sum_{k<6} z^k)
    v = list(vec12) + [Rational(0)] * (13 - len(vec12))
    # first reduce z^k for k>=7 via z^7 = z^0 shift
    for k in range(12, 6, -1):
        if v[k]:
            v[k - 7] += v[k]; v[k] = Rational(0)
    if v[6]:
        c = v[6]
        for k in range(6):
            v[k] -= c
        v[6] = Rational(0)
    return tuple(v[:6])

def zmul(a, b):
    out = [Rational(0)] * 13
    for i in range(6):
        if a[i] == 0: continue
        for j in range(6):
            if b[j] == 0: continue
            out[i + j] += a[i] * b[j]
    return red(out)

def zadd(a, b): return tuple(x + y for x, y in zip(a, b))
def zscal(c, a): return tuple(c * x for x in a)
ZERO = tuple([Rational(0)] * 6)
ONE = tuple([Rational(1)] + [Rational(0)] * 5)
def zpow_basis(k):  # z^k as element
    return red([Rational(0)] * (k % 7) + [Rational(1)])
def galois(a, s):  # z -> z^s
    out = [Rational(0)] * 13
    for i in range(6):
        if a[i]:
            out[(i * s) % 7] += a[i]
    # note: index (i*s)%7 may be 0..6; pad to 13
    return red(out)
def zbar(a): return galois(a, 6)  # complex conjugation z -> z^-1

# sqrt(-7) as Gauss sum: s7 = sum_{a=1}^{6} (a|7) z^a ; squares mod 7: 1,2,4
s7 = red([Rational(0), 1, 1, -1, 1, -1, -1])
check("gauss_sum_squared_=_-7", zmul(s7, s7) == tuple([Rational(-7)] + [Rational(0)] * 5))

# ---------------------------------------------------------------- matrices over Q(zeta_7)
def mmul(A, B):
    return [[red([x + 0 for x in ()]) if False else
             tuple(map(sum, zip(*[zmul(A[i][k], B[k][j]) for k in range(3)])))
             if False else None for j in range(3)] for i in range(3)]
# simpler explicit:
def mat_mul(A, B):
    C = [[ZERO] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            acc = ZERO
            for k in range(3):
                acc = zadd(acc, zmul(A[i][k], B[k][j]))
            C[i][j] = acc
    return tuple(tuple(r) for r in C)

def mat_eq(A, B): return all(A[i][j] == B[i][j] for i in range(3) for j in range(3))
IDM = tuple(tuple(ONE if i == j else ZERO for j in range(3)) for i in range(3))

# A = diag(z^4, z^2, z), B = (1/s7) * [[z-z^6, z^2-z^5, z^4-z^3], (Hankel circulant)]
Amat = tuple(tuple(zpow_basis(p) if i == j else ZERO for j, p in enumerate((4, 2, 1))) for i in range(3))
inv_s7 = zscal(Rational(-1, 7), s7)  # 1/s7 = s7/(-7)
b1 = zadd(zpow_basis(1), zscal(-1, zpow_basis(6)))
b2 = zadd(zpow_basis(2), zscal(-1, zpow_basis(5)))
b3 = zadd(zpow_basis(4), zscal(-1, zpow_basis(3)))
Bmat = []
rowvals = [(b1, b2, b3), (b2, b3, b1), (b3, b1, b2)]
for r in rowvals:
    Bmat.append(tuple(zmul(inv_s7, x) for x in r))
Bmat = tuple(Bmat)

def mat_pow(Mt, n):
    R = IDM
    for _ in range(n): R = mat_mul(R, Mt)
    return R
check("A_order_7", mat_eq(mat_pow(Amat, 7), IDM) and not mat_eq(Amat, IDM))
check("B_order_2", mat_eq(mat_mul(Bmat, Bmat), IDM) and not mat_eq(Bmat, IDM))
# sign normalization: the PSL(2,7)-model needs (AB)^3 = 1; the other sign of the
# Gauss sum gives (AB)^3 = -1 and closes on PSL x {+-1} (order 336). Fork tested:
if not mat_eq(mat_pow(mat_mul(Amat, Bmat), 3), IDM):
    Bmat = tuple(tuple(zscal(Rational(-1), x) for x in row) for row in Bmat)
    check("B_sign_fork_resolved", mat_eq(mat_pow(mat_mul(Amat, Bmat), 3), IDM),
          "B := -B (Gauss-sum sign); now (AB)^3 = 1")
else:
    check("B_sign_fork_resolved", True, "(AB)^3 = 1 with initial sign")

# ---------------------------------------------------------------- matrix group closure
from collections import deque
Gm = {IDM}
Q = deque([IDM])
while Q:
    Mt = Q.popleft()
    for gmat in (Amat, Bmat):
        nx = mat_mul(gmat, Mt)
        if nx not in Gm:
            Gm.add(nx)
            Q.append(nx)
check("matrix_group_order_168", len(Gm) == 168, f"|<A,B>| = {len(Gm)}")

def trace(Mt): return zadd(zadd(Mt[0][0], Mt[1][1]), Mt[2][2])
def mat_order(Mt):
    o, R = 1, Mt
    while not mat_eq(R, IDM):
        R = mat_mul(R, Mt); o += 1
    return o

# character data straight from the matrix group (no pairing needed):
inner = ZERO
fs = ZERO
census = {}
for Mt in Gm:
    tr = trace(Mt)
    inner = zadd(inner, zmul(tr, zbar(tr)))
    fs = zadd(fs, trace(mat_mul(Mt, Mt)))
    o = mat_order(Mt)
    census[(o, tr)] = census.get((o, tr), 0) + 1
inner = zscal(Rational(1, 168), inner)
fs = zscal(Rational(1, 168), fs)
check("<chi3,chi3>=1_exact", inner == ONE, f"(1/168) sum_g |chi(g)|^2 = {inner}")
check("FS_indicator_0", fs == ZERO, f"(1/168) sum_g chi(g^2) = {fs}: chi_3 complex")
alpha = red([Rational(0), 1, 1, 0, 1, 0])   # z+z^2+z^4 = (-1+sqrt(-7))/2
alphabar = zbar(alpha)
THREE = tuple([Rational(3)] + [Rational(0)] * 5)
MONE = tuple([Rational(-1)] + [Rational(0)] * 5)
expected = {(1, THREE): 1, (2, MONE): 21, (3, ZERO): 56, (4, tuple([Rational(1)] + [Rational(0)]*5)): 42,
            (7, alpha): 24, (7, alphabar): 24}
check("class_census_(order,trace)", census == expected,
      f"census (order, trace, count) = {sorted((o, c) for (o, t), c in census.items())}")

# ---------------------------------------------------------------- permutation model + explicit iso
# P^1(F_7) = {0..6, inf=7}; S: z->z+1; T: z->-1/z
def s_perm():
    p = list(range(8))
    for z in range(7): p[z] = (z + 1) % 7
    p[7] = 7
    return tuple(p)
def t_perm():
    p = [None] * 8
    for z in range(8):
        if z == 7: p[z] = 0
        elif z == 0: p[z] = 7
        else: p[z] = (-pow(z, 5, 7)) % 7
    return tuple(p)
S, T = s_perm(), t_perm()
def pcomp(a, b): return tuple(a[b[i]] for i in range(8))

Gp = {tuple(range(8))}
Q = deque([tuple(range(8))])
while Q:
    p = Q.popleft()
    for gp in (S, T):
        nx = pcomp(gp, p)
        if nx not in Gp:
            Gp.add(nx); Q.append(nx)
check("perm_group_order_168", len(Gp) == 168)

# explicit isomorphism: S -> Amat, T -> V for the right involution V;
# search the 21 involutions, demand consistent simultaneous BFS.
involutions = [Mt for Mt in Gm if mat_order(Mt) == 2]
check("21_involutions", len(involutions) == 21)
iso_found = None
for V in involutions:
    seen = {tuple(range(8)): IDM}
    Q = deque([tuple(range(8))])
    ok = True
    while Q and ok:
        p = Q.popleft()
        Mp = seen[p]
        for gp, gm in ((S, Amat), (T, V)):
            np_ = pcomp(gp, p)
            nm = mat_mul(gm, Mp)
            if np_ in seen:
                if not mat_eq(seen[np_], nm):
                    ok = False; break
            else:
                seen[np_] = nm; Q.append(np_)
    if ok and len(seen) == 168:
        iso_found = (V, seen)
        break
check("explicit_iso_PSL27_to_matrix_group", iso_found is not None,
      "map z->z+1 |-> A, z->-1/z |-> V extends to an isomorphism (V an explicit involution)")
if iso_found:
    V = iso_found[0]
    AV = mat_mul(Amat, V)
    check("(S.T)^3=1_mirrored", mat_eq(mat_pow(AV, 3), IDM), "presentation relation carried over")

# field of values: each chi value is rational or satisfies x^2 + x + 2 = 0
traces = [t for (o, t) in census.keys()]
vals_ok = True
for c in traces:
    is_rat = all(c[k] == 0 for k in range(1, 6))
    x2 = zadd(zadd(zmul(c, c), c), tuple([Rational(2)] + [Rational(0)] * 5))
    if not (is_rat or x2 == ZERO): vals_ok = False
check("field_of_values_K", vals_ok,
      "nonrational values satisfy x^2+x+2=0, i.e. lie in Q(sqrt(-7))")
check("chi_and_chibar_both_occur", alpha in traces and alphabar in traces,
      "the two order-7 classes carry alpha and alphabar")

# ---------------------------------------------------------------- Galois descent to K
# sigma: z -> z^2 generates Gal(Q(zeta_7)/K) (squares mod 7 = {1,2,4}).
# Cocycle: rho^sigma = P rho P^-1 with P = cyclic permutation, P^3 = 1.
Pm = tuple(tuple(ONE if (i - j) % 3 == 1 else ZERO for j in range(3)) for i in range(3))
Pinv = tuple(tuple(ONE if (i - j) % 3 == 2 else ZERO for j in range(3)) for i in range(3))
def mat_gal(Mt, s):
    return tuple(tuple(galois(Mt[i][j], s) for j in range(3)) for i in range(3))
check("cocycle_A", mat_eq(mat_gal(Amat, 2), mat_mul(Pm, mat_mul(Amat, Pinv)))
      or mat_eq(mat_gal(Amat, 2), mat_mul(Pinv, mat_mul(Amat, Pm))), "rho^sigma = P rho P^-1 on A")
# determine correct direction
if mat_eq(mat_gal(Amat, 2), mat_mul(Pm, mat_mul(Amat, Pinv))):
    PP, PPi = Pm, Pinv
else:
    PP, PPi = Pinv, Pm
check("cocycle_B", mat_eq(mat_gal(Bmat, 2), mat_mul(PP, mat_mul(Bmat, PPi))), "rho^sigma = P rho P^-1 on B")
check("cocycle_normalized_P^3=1", mat_eq(mat_mul(PP, mat_mul(PP, PP)), IDM))

# semilinear operator T(v) = P^-1 sigma(v); fixed vectors give K-basis
def vec_gal(v, s): return tuple(galois(x, s) for x in v)
def mat_vec(Mt, v):
    return tuple(tuple(map(sum, zip(*[zmul(Mt[i][k], v[k]) for k in range(3)])))
                 if False else red(sum_help(Mt, v, i)) for i in range(3))
def sum_help(Mt, v, i):
    acc = ZERO
    for k in range(3):
        acc = zadd(acc, zmul(Mt[i][k], v[k]))
    return list(acc) + [Rational(0)] * 7

def Top(v): return mat_vec(PPi, vec_gal(v, 2))

import random
random.seed(11)
Ucols = []
trial = 0
while len(Ucols) < 3 and trial < 50:
    trial += 1
    v = tuple(red([Rational(random.randint(-3, 3)) for _ in range(6)]) for _ in range(3))
    w = v
    fix = v
    w = Top(v); fix = tuple(zadd(fix[i], w[i]) for i in range(3))
    w = Top(w); fix = tuple(zadd(fix[i], w[i]) for i in range(3))
    # fix is T-invariant; check
    if Top(fix) != fix: continue
    cand = Ucols + [fix]
    # test independence over Q(zeta_7): determinant of 3x(len) minor when len=3
    if len(cand) == 3:
        Umat = tuple(tuple(cand[j][i] for j in range(3)) for i in range(3))
        det = ZERO
        for pperm in itertools.permutations(range(3)):
            sgn = Rational(1) if (pperm in [(0,1,2),(1,2,0),(2,0,1)]) else Rational(-1)
            term = ONE
            for r in range(3):
                term = zmul(term, Umat[r][pperm[r]])
            det = zadd(det, zscal(sgn, term))
        if det == ZERO: continue
    Ucols = cand
check("descent_basis_found", len(Ucols) == 3)
Umat = tuple(tuple(Ucols[j][i] for j in range(3)) for i in range(3))

# invert Umat over Q(zeta_7) (adjugate / det)
def mat_inv(Mt):
    det = ZERO
    for pperm in itertools.permutations(range(3)):
        parity = Rational(1) if pperm in [(0,1,2),(1,2,0),(2,0,1)] else Rational(-1)
        term = ONE
        for r in range(3):
            term = zmul(term, Mt[r][pperm[r]])
        det = zadd(det, zscal(parity, term))
    # inverse of det in Q(zeta_7): solve via norm: det^{-1} = conjprod / N
    conjs = [galois(det, s) for s in (2, 3, 4, 5, 6)]
    prodc = ONE
    for c in conjs: prodc = zmul(prodc, c)
    Nval = zmul(det, prodc)
    assert all(Nval[k] == 0 for k in range(1, 6))
    dinv = zscal(1 / Nval[0], prodc)
    cof = [[ZERO]*3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            sub = [[Mt[r][c] for c in range(3) if c != j] for r in range(3) if r != i]
            mdet = zadd(zmul(sub[0][0], sub[1][1]), zscal(-1, zmul(sub[0][1], sub[1][0])))
            cof[j][i] = zscal(Rational(-1) ** (i + j), mdet)
    return tuple(tuple(zmul(dinv, cof[i][j]) for j in range(3)) for i in range(3))

Uinv = mat_inv(Umat)
check("U_invertible", mat_eq(mat_mul(Uinv, Umat), IDM))

def conj_rho(Mt): return mat_mul(Uinv, mat_mul(Mt, Umat))
Ak = conj_rho(Amat)
Bk = conj_rho(Bmat)
# entries fixed by sigma (z->z^2) <=> in K
def in_K(Mt): return all(galois(Mt[i][j], 2) == Mt[i][j] for i in range(3) for j in range(3))
check("K_rational_form_A", in_K(Ak), "U^-1 A U has entries in K = Q(sqrt(-7))")
check("K_rational_form_B", in_K(Bk), "U^-1 B U has entries in K")
check("SCHUR_INDEX_1_explicit_model", in_K(Ak) and in_K(Bk),
      "explicit 3-dim K-rational representation exists => m_K(chi_3) = 1")

# express K-entries as a + b*alpha, alpha = z+z^2+z^4, alpha^2 = -alpha-2
def to_K(c):
    # c = a + b*alpha: coefficients: alpha has 1 at z,z^2,z^4
    b = c[1]
    a = c[0]
    ok = (c[1] == c[2] == c[4] == b) and (c[3] == c[5] == 0)
    return (a, b, ok)
allok = all(to_K(Ak[i][j])[2] and to_K(Bk[i][j])[2] for i in range(3) for j in range(3))
check("entries_in_Z_basis_of_K", allok)

# ---------------------------------------------------------------- commutant over K
# X = X0 + alpha X1 (X0, X1 rational 3x3); A = A0 + alpha A1 etc.
# XA - AX = 0 -> rational system using alpha^2 = -alpha - 2:
# (X0+aX1)(A0+aA1) = X0A0 + a(X0A1+X1A0) + a^2 X1A1
#                  = (X0A0 - 2X1A1) + a(X0A1 + X1A0 - X1A1)
from sympy import Symbol
def split_K(Mt):
    M0 = Matrix(3, 3, lambda i, j: to_K(Mt[i][j])[0])
    M1 = Matrix(3, 3, lambda i, j: to_K(Mt[i][j])[1])
    return M0, M1
A0, A1 = split_K(Ak)
B0, B1 = split_K(Bk)
xs = symbols('x0:18', rational=True)
X0 = Matrix(3, 3, lambda i, j: xs[3 * i + j])
X1 = Matrix(3, 3, lambda i, j: xs[9 + 3 * i + j])
eqs = []
for (G0, G1) in ((A0, A1), (B0, B1)):
    C0 = X0 * G0 - 2 * X1 * G1 - (G0 * X0 - 2 * G1 * X1)
    C1 = X0 * G1 + X1 * G0 - X1 * G1 - (G0 * X1 + G1 * X0 - G1 * X1)
    eqs += list(C0) + list(C1)
Msys = Matrix([[e.coeff(v) for v in xs] for e in eqs])
null = Msys.nullspace()
check("commutant_dim_over_Q_=_2", len(null) == 2,
      f"dim_Q Comm = {len(null)} = dim_Q K => Comm = K.I")
# verify the nullspace is exactly {a I + b alpha I}
basis_ok = True
for nv in null:
    X0v = Matrix(3, 3, lambda i, j: nv[3 * i + j])
    X1v = Matrix(3, 3, lambda i, j: nv[9 + 3 * i + j])
    if not (X0v == X0v[0, 0] * eye(3) and X1v == X1v[0, 0] * eye(3)):
        basis_ok = False
check("commutant_is_scalars", basis_ok,
      "Comm_{M_3(K)}(rho(G)) = K . Id  => every equivariant operator has a single "
      "eigenvalue: fully degenerate spectrum (Koide/sorted-spectrum loophole closed)")

print()
print(f"checks: {len(PASS)} passed, {len(FAIL)} failed")
print("ALL_CHECKS_PASSED" if not FAIL else "FAILURES: " + ", ".join(FAIL))
