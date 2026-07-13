#!/usr/bin/env python3
"""investigation 2, claim 2.1: CM-linearity of the triplet -- computable part.

Pre-registered claim (status_board.md claim 2.1): G = PSL(2,7) acts Q(sqrt-7)-linearly
on H^1(X(7),Q), making H^1 a 3-dimensional k = Q(sqrt-7) vector space
realizing the Klein triplet over its character field.  Success criterion:
literature-verified + character-theoretic proof sketch.

This script supplies the COMPUTED ingredient of the proof sketch: an
explicit, exact realization of the Klein triplet by matrices in GL_3(k)
(k = Q(sqrt-7)), i.e. Schur index 1 over the character field.  Combined
with the paper's certified facts
  - cert_2_3: chi_U = (3,-1,0,1,alpha,abar), alpha = (-1+sqrt-7)/2,
  - cert_2_4: H^0(X,Omega^1) is one of the two conjugate 3-dim
    irreducibles (Chevalley-Weil), hence H^1(X,C) = U + Ubar,
this gives: H^1(X(7),Q) is an irreducible Q[G]-module whose endomorphism
algebra is the FIELD k (Schur index 1, not a quaternion algebra over k),
so H^1 = k^3 with k-linear G-action.  The identification of this k with
the CM field acting through End^0(Jac) = M_3(k) is the literature part
(Elkies; Fite-Lorenzo Garcia-Sutherland); see NOTES.md.

The matrices are the automorphism generators s7, t7, u7 of the FLS Q-model
C^0_7 of the Klein quartic (Fite-Lorenzo Garcia-Sutherland,
arXiv:1712.07105, eq. (3.3); model from Elkies (1.22)), with
a := (-1+sqrt-7)/2 = zeta7 + zeta7^2 + zeta7^4.  We
  (0) verify symbolically that s7, t7, u7 preserve the quartic C^0_7
      (projectively), so the representation is the one on the curve;
  (1) normalize the projective generators to honest finite-order matrices
      in GL_3(k):  t7/7  and  u7/sqrt(-7)  (scalars in k!);
  (2) generate the closure: exactly 168 matrices over k;
  (3) verify the group is simple of order 168 via the class equation
      (hence isomorphic to PSL(2,7), the unique simple group of order 168);
  (4) verify the character is exactly (3,-1,0,1,alpha,abar) with the class
      sizes (1,21,56,42,24,24) and <chi,chi> = 1 (irreducible), values
      generating k.

All arithmetic in k is exact: elements are pairs (u,v) of Fractions
meaning u + v*sqrt(-7).

Run:
  python3 cert_rayclass_k_linearity_check.py    (cwd = this directory)
"""
from __future__ import annotations

from collections import Counter, deque
from fractions import Fraction as Fr

import sympy as sp

CHECKS: dict[str, bool] = {}


def check(name: str, val: bool) -> None:
    CHECKS[name] = bool(val)
    print(f"  [{'PASS' if val else 'FAIL'}] {name}")


# ---------------------------------------------------------------------------
# exact arithmetic in k = Q(sqrt-7):  (u, v)  <->  u + v*sqrt(-7)
# ---------------------------------------------------------------------------
ZERO = (Fr(0), Fr(0))
ONE = (Fr(1), Fr(0))
SQRTM7 = (Fr(0), Fr(1))


def kadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def kmul(a, b):
    return (a[0] * b[0] - 7 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def kconj(a):
    return (a[0], -a[1])


def kinv(a):
    n = a[0] * a[0] + 7 * a[1] * a[1]
    return (a[0] / n, -a[1] / n)


def kint(q):  # rational -> k
    return (Fr(q), Fr(0))


def mat(rows):
    return tuple(tuple(e for e in r) for r in rows)


def mmul(A, B):
    return tuple(
        tuple(
            kadd(kadd(kmul(A[i][0], B[0][j]), kmul(A[i][1], B[1][j])),
                 kmul(A[i][2], B[2][j]))
            for j in range(3))
        for i in range(3))


def mscale(c, A):
    return tuple(tuple(kmul(c, e) for e in r) for r in A)


IDM = mat([[ONE, ZERO, ZERO], [ZERO, ONE, ZERO], [ZERO, ZERO, ONE]])


def trace(A):
    return kadd(kadd(A[0][0], A[1][1]), A[2][2])


# ---------------------------------------------------------------------------
# Part 0: the generators preserve the FLS quartic (symbolic, sympy)
# ---------------------------------------------------------------------------
print("Part 0: s7, t7, u7 are projective automorphisms of C^0_7 (symbolic)")

x, y, z = sp.symbols("x y z")
a_sym = (-1 + sp.sqrt(-7)) / 2
F = (x**4 + y**4 + z**4 + 6 * (x * y**3 + y * z**3 + z * x**3)
     - 3 * (x**2 * y**2 + y**2 * z**2 + z**2 * x**2)
     + 3 * x * y * z * (x + y + z))

subs_maps = {
    "s7": (y, z, x),
    "t7": (-3 * x - 6 * y + 2 * z, -6 * x + 2 * y - 3 * z,
           2 * x - 3 * y - 6 * z),
    "u7": (-2 * x + a_sym * y - z, a_sym * x - y + (1 - a_sym) * z,
           -x + (1 - a_sym) * y - (1 + a_sym) * z),
}
for name, (nx, ny, nz) in subs_maps.items():
    G_ = sp.expand(F.subs({x: nx, y: ny, z: nz}, simultaneous=True))
    q = sp.simplify(G_ / F)
    is_scalar = q.free_symbols == set()
    print(f"    {name}: F o {name} = ({sp.nsimplify(q)}) * F")
    check(f"{name}_preserves_quartic_projectively", is_scalar)

# ---------------------------------------------------------------------------
# Part 1: normalization to honest finite-order matrices over k
# ---------------------------------------------------------------------------
print("Part 1: scalar normalization inside k")

S = mat([[ZERO, ONE, ZERO], [ZERO, ZERO, ONE], [ONE, ZERO, ZERO]])
T_raw = mat([[kint(-3), kint(-6), kint(2)],
             [kint(-6), kint(2), kint(-3)],
             [kint(2), kint(-3), kint(-6)]])
a_k = (Fr(-1, 2), Fr(1, 2))                      # alpha
one_minus_a = (Fr(1) - a_k[0], -a_k[1])
minus_one_minus_a = (Fr(-1) - a_k[0], -a_k[1])
U_raw = mat([[kint(-2), a_k, kint(-1)],
             [a_k, kint(-1), one_minus_a],
             [kint(-1), one_minus_a, minus_one_minus_a]])

# S has order 3 already:
S3 = mmul(S, mmul(S, S))
check("S_order_3", S3 == IDM)

# T_raw^2 = 49 * Id  =>  T := T_raw / 7 is an involution in GL_3(k):
T2 = mmul(T_raw, T_raw)
check("Traw_squared_49I", T2 == mscale(kint(49), IDM))
T = mscale(kint(Fr(1, 7)), T_raw)
check("T_order_2", mmul(T, T) == IDM)

# U_raw^7 is a scalar; the scalar has a 7th root in k, namely +-sqrt(-7)
# (the only elements of norm 7 up to sign).  U := U_raw / lambda.
P = U_raw
for _ in range(6):
    P = mmul(P, U_raw)
off_zero = all(P[i][j] == ZERO for i in range(3) for j in range(3) if i != j)
scal = P[0][0]
check("Uraw_pow7_is_scalar",
      off_zero and P[1][1] == scal and P[2][2] == scal)
print(f"    U_raw^7 = ({scal[0]} + {scal[1]}*sqrt(-7)) * Id")

U = None
for lam in (SQRTM7, (Fr(0), Fr(-1))):
    lam7 = lam
    for _ in range(6):
        lam7 = kmul(lam7, lam)
    if lam7 == scal:
        U = mscale(kinv(lam), U_raw)
        print(f"    normalizer lambda = {lam[1]}*sqrt(-7), lambda^7 = scalar")
        break
check("normalizer_lambda_in_k_found", U is not None)
P = U
for _ in range(6):
    P = mmul(P, U)
check("U_order_7", P == IDM)
tU = trace(U)
alpha_k = (Fr(-1, 2), Fr(1, 2))
abar_k = (Fr(-1, 2), Fr(-1, 2))
print(f"    trace(U) = {tU[0]} + {tU[1]}*sqrt(-7)")
check("trace_U_is_alpha_or_abar", tU in (alpha_k, abar_k))

# ---------------------------------------------------------------------------
# Part 2: closure -- exactly 168 matrices over k
# ---------------------------------------------------------------------------
print("Part 2: the group generated in GL_3(k)")

gens = [S, T, U]
seen = {IDM}
queue = deque([IDM])
while queue:
    g = queue.popleft()
    for h in gens:
        gh = mmul(g, h)
        if gh not in seen:
            seen.add(gh)
            queue.append(gh)
    if len(seen) > 1000:
        break
Gp = list(seen)
print(f"    |<S,T,U>| = {len(Gp)}")
check("closure_order_168", len(Gp) == 168)

# ---------------------------------------------------------------------------
# Part 3: conjugacy classes, class equation, simplicity
# ---------------------------------------------------------------------------
print("Part 3: class equation and simplicity")

inv_cache = {}
def minv(A):
    if A in inv_cache:
        return inv_cache[A]
    # order of any element divides 168; find inverse by powering
    P_ = A
    prev = IDM
    while P_ != IDM:
        prev = P_
        P_ = mmul(P_, A)
    inv_cache[A] = prev if A != IDM else IDM
    return inv_cache[A]

unassigned = set(Gp)
classes = []
while unassigned:
    g = next(iter(unassigned))
    orb = set()
    for h in Gp:
        orb.add(mmul(h, mmul(g, minv(h))))
    classes.append(orb)
    unassigned -= orb
sizes = sorted(len(c) for c in classes)
print(f"    class sizes: {sizes}")
check("class_sizes_1_21_24_24_42_56", sizes == [1, 21, 24, 24, 42, 56])

# simplicity via the class equation: no proper subset of class sizes
# containing 1 sums to a divisor of 168 other than 1 and 168
from itertools import combinations
nontriv = [len(c) for c in classes if len(c) > 1]
bad = []
for r in range(1, len(nontriv) + 1):
    for comb in combinations(nontriv, r):
        s = 1 + sum(comb)
        if s < 168 and 168 % s == 0:
            bad.append(comb)
check("class_equation_forces_simplicity", not bad)
# unique simple group of order 168 is PSL(2,7) (classical); with order and
# simplicity verified, the abstract group is PSL(2,7) = G of the paper.

# ---------------------------------------------------------------------------
# Part 4: the character is the Klein triplet chi_U over k
# ---------------------------------------------------------------------------
print("Part 4: character values")

char_counter = Counter()
for c in classes:
    g = next(iter(c))
    char_counter[(trace(g), len(c))] += 1
expected = {
    ((Fr(3), Fr(0)), 1): 1,     # 1A
    ((Fr(-1), Fr(0)), 21): 1,   # 2A
    ((Fr(0), Fr(0)), 56): 1,    # 3A
    ((Fr(1), Fr(0)), 42): 1,    # 4A
    (alpha_k, 24): 1,           # 7A
    (abar_k, 24): 1,            # 7B
}
for (tr, sz), mult in sorted(char_counter.items(), key=str):
    print(f"    class size {sz:3d}: trace = {tr[0]} + {tr[1]}*sqrt(-7)")
check("character_is_3_m1_0_1_alpha_abar", dict(char_counter) == expected)

# <chi, chi> = (1/168) sum |chi(g)|^2 = 1  (irreducibility), exact:
tot = Fr(0)
for c in classes:
    g = next(iter(c))
    t = trace(g)
    tot += len(c) * (t[0] * t[0] + 7 * t[1] * t[1])
check("chi_chi_inner_product_1", tot == 168)

# character field: values include alpha with alpha not rational
check("character_field_is_k", any(t[1] != 0 for (t, s) in char_counter))

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
print()
nfail = sum(1 for v in CHECKS.values() if not v)
print(f"H2.1 computed-part checks: {len(CHECKS) - nfail}/{len(CHECKS)} passed")
if nfail:
    for kk, v in CHECKS.items():
        if not v:
            print("  FAILED:", kk)
    raise SystemExit(1)
print("Klein triplet realized by explicit matrices in GL_3(Q(sqrt-7)):")
print("Schur index 1 over the character field. See NOTES.md for the full")
print("H2.1 argument and its field-of-definition caveats.")
