#!/usr/bin/env python
"""the dictionary unit step 6 — T5 parity ladder (consistency-only; expected outputs
pre-recorded): H^4(SL(2,7); Z)_(3) = Z/3 and H^6(SL(2,7); Z)_(3) = 0,
by TWO independent routes that must agree on (Z/3, 0).

Route (i) — stable elements over the Sylow-3:
  SL(2,7) built fresh as 336 explicit matrices over F_7; Sylow-3 P = C_3;
  C_G(P) = C_6, N_G(P) of order 12 with an explicit inverting element.
  A semilinear chain self-map tau of the 2-periodic resolution of Z over
  Z[C_3] covering the inversion sigma(t) = t^2 is constructed and its chain
  identities d.tau = tau.sigma(d) are MACHINE-VERIFIED in Z[t]/(t^3-1)
  BEFORE use (a sign error here silently swaps kill/keep).  Induced action
  on H^{2k}(C_3;Z) = Z/3 is multiplication by eps(a_{2k}): (-1, +1, -1) on
  (H^2, H^4, H^6).  Swan's cyclic-Sylow stable-elements theorem (cited:
  Swan 1960, "The p-period of a finite group" / Cartan-Eilenberg XII.10)
  gives H^n(G;Z)_(3) = H^n(P;Z)^{N/C}: degree 4 kept (Z/3), degree 6
  killed (0).

Route (ii) — explicit period-4 Dic_3 = Q12 resolution:
  N = N_G(P) is verified to be dicyclic of order 12 (unique involution;
  generators X, Y with X^6 = 1, Y^2 = X^3, Y X Y^-1 = X^-1).  A free
  ZN-resolution  Lambda <- Lambda^2 <- Lambda^2 <- Lambda <- Lambda <- ...
  (period 4) is built with d_2 from the Fox derivatives of the relators
  x^3 y^-2 and x y x y^-1, d_3 found by exact integer kernel search, and
  d_4 = the norm element.  d^2 = 0 is verified exactly in ZN, and
  EXACTNESS at every spot by rank counts + all-1 SNF invariant factors.
  H^k(N; Z) for k <= 6 from the augmented cochain complex; expected
  (Z, 0, Z/4, 0, Z/12, 0, Z/4); 3-parts in degrees 4, 6: (Z/3, 0).
  Same Swan theorem (index [G:N] = 28 coprime to 3, N controls fusion)
  identifies the 3-parts with those of G.

Exact integer arithmetic only.
"""
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from itertools import product as iproduct

checks = []
def check(name, ok, detail=""):
    checks.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" — {detail}" if detail else ""))

# ---------------------------------------------------------- SL(2,7) fresh
def mmul(A, B):
    return ((A[0][0]*B[0][0] + A[0][1]*B[1][0]) % 7,
            (A[0][0]*B[0][1] + A[0][1]*B[1][1]) % 7,
            (A[1][0]*B[0][0] + A[1][1]*B[1][0]) % 7,
            (A[1][0]*B[0][1] + A[1][1]*B[1][1]) % 7)

def t2m(t):
    return ((t[0], t[1]), (t[2], t[3]))

def mul(a, b):
    return mmul(t2m(a), t2m(b))

G = [ (a, b, c, d) for a in range(7) for b in range(7)
      for c in range(7) for d in range(7) if (a*d - b*c) % 7 == 1 ]
check("T5_SL27_ORDER_336", len(G) == 336, f"|SL(2,7)| = {len(G)}")

I2 = (1, 0, 0, 1)
def order(g):
    n, h = 1, g
    while h != I2:
        h = mul(h, g); n += 1
    return n

# Sylow-3: 336 = 2^4 * 3 * 7, so any order-3 element generates a Sylow-3
a3 = next(g for g in G if order(g) == 3)
P = [I2, a3, mul(a3, a3)]
check("T5_SYLOW3_C3", 336 % 9 != 0 and order(a3) == 3,
      f"3 || 336: P = <{a3}> is a cyclic Sylow-3")

def inv(g):
    # inverse in SL_2: ((d,-b),(-c,a))
    a, b, c, d = g
    return (d % 7, (-b) % 7, (-c) % 7, a % 7)

Cent = [g for g in G if mul(g, a3) == mul(a3, g)]
Norm = [g for g in G if mul(mul(g, a3), inv(g)) in (a3, mul(a3, a3))]
check("T5_CENTRALIZER_C6", len(Cent) == 6, f"|C_G(P)| = {len(Cent)}")
check("T5_NORMALIZER_12", len(Norm) == 12, f"|N_G(P)| = {len(Norm)}")
winv = next(g for g in Norm if mul(mul(g, a3), inv(g)) == mul(a3, a3))
check("T5_INVERTING_ELEMENT", mul(mul(winv, a3), inv(winv)) == mul(a3, a3),
      f"explicit w = {winv} with w a w^-1 = a^-1; N/C = Z/2 by inversion")

invols = [g for g in Norm if order(g) == 2]
check("T5_N_UNIQUE_INVOLUTION", invols == [(6, 0, 0, 6)],
      f"N has a unique involution {invols} = -I (dicyclic signature)")
X = next(g for g in Norm if order(g) == 6)
Y = next(g for g in Norm if order(g) == 4 and
         mul(mul(g, X), inv(g)) == inv(X))
X3 = mul(mul(X, X), X)
check("T5_N_IS_DIC3", mul(Y, Y) == X3 and mul(mul(Y, X), inv(Y)) == inv(X),
      f"X = {X} (order 6), Y = {Y}: Y^2 = X^3, YXY^-1 = X^-1 — Q12 relations")
Ngen = {I2}
frontier = [X, Y]
while frontier:
    g = frontier.pop()
    if g not in Ngen:
        Ngen.add(g)
        frontier += [mul(g, X), mul(g, Y)]
check("T5_N_GENERATED", sorted(Ngen) == sorted(Norm), "<X,Y> = N exactly")

# --------------------------- route (i): C3 chain map over Z[t]/(t^3-1)
def pmul(u, v):
    out = [0, 0, 0]
    for i in range(3):
        for j in range(3):
            out[(i + j) % 3] += u[i] * v[j]
    return out

def sig(u):                       # sigma: t -> t^2
    return [u[0], u[2], u[1]]

def eps(u):
    return sum(u)

one = [1, 0, 0]; t = [0, 1, 0]
tm1 = [-1, 1, 0]; Nel = [1, 1, 1]
# tau_n(1) = a_n:
a = {0: one}
for n in range(1, 8):
    if n % 2 == 1:
        a[n] = pmul([1, 1, 0], a[n - 1])      # a_n = (t+1) a_{n-1}
    else:
        # even step: condition N a_n = sigma(N) a_{n-1} = N a_{n-1}; since
        # N*lambda = eps(lambda)*N any a_n with eps(a_n) = eps(a_{n-1})
        # works; take the scalar eps(a_{n-1}) * 1.
        a[n] = [eps(a[n - 1]), 0, 0]
chain_ok = True
for n in range(1, 8):
    if n % 2 == 1:               # d_n = *(t-1)
        lhs = pmul(a[n], tm1)
        rhs = pmul(sig(tm1), a[n - 1])
    else:                        # d_n = *N
        lhs = pmul(a[n], Nel)
        rhs = pmul(sig(Nel), a[n - 1])
    if lhs != rhs:
        chain_ok = False
check("T5_INV_CHAINMAP_VERIFIED", chain_ok,
      "d.tau = tau.sigma(d) verified in Z[C3] for all degrees 1..7 BEFORE use")
signs = {2: eps(a[2]) % 3, 4: eps(a[4]) % 3, 6: eps(a[6]) % 3}
check("T5_INV_ACTION_SIGNS", signs == {2: 2, 4: 1, 6: 2},
      f"inversion acts on (H^2,H^4,H^6)(C3;Z) by eps(a_2k) mod 3 = {signs} "
      "i.e. (-1, +1, -1) — matches the step-3 bar-model rider")
H4_G_route1 = "Z/3" if signs[4] == 1 else "0"
H6_G_route1 = "Z/3" if signs[6] == 1 else "0"
check("T5_STABLE_ELEMENTS_ROUTE1", (H4_G_route1, H6_G_route1) == ("Z/3", "0"),
      "Swan cyclic-Sylow stable elements (cited): H^4(G)_(3) = Z/3 (kept), "
      "H^6(G)_(3) = 0 (killed by the parity flip)")

# --------------------------- route (ii): explicit period-4 Q12 resolution
GN = sorted(Ngen)
idx = {g: i for i, g in enumerate(GN)}
def lam_zero():
    return {g: 0 for g in GN}
def lam(*pairs):
    v = lam_zero()
    for g, c in pairs:
        v[g] = v.get(g, 0) + c
    return v
def lmul(u, v):
    out = lam_zero()
    for g, cu in u.items():
        if cu:
            for h, cv in v.items():
                if cv:
                    out[mul(g, h)] += cu * cv
    return out
def eps_l(u):
    return sum(u.values())

E = lam((I2, 1))
Xe = lam((X, 1)); Ye = lam((Y, 1))
L3 = lam((I2, 1), (X, 1), (mul(X, X), 1))                    # 1 + x + x^2
d1 = [[lam((X, 1), (I2, -1))], [lam((Y, 1), (I2, -1))]]      # (x-1, y-1) col
d2 = [[L3, lam((Y, -1), (I2, -1))],
      [lam((mul(X, Y), 1), (I2, 1)), lam((X, 1), (I2, -1))]]  # Fox rows
Nfull = lam(*[(g, 1) for g in GN])

def lam_matmul(A, B):
    rows, mid, cols = len(A), len(B), len(B[0])
    out = [[lam_zero() for _ in range(cols)] for _ in range(rows)]
    for i in range(rows):
        for j in range(cols):
            s = lam_zero()
            for k in range(mid):
                prod = lmul(A[i][k], B[k][j])
                for g, c in prod.items():
                    s[g] += c
            out[i][j] = s
    return out

def is_lam_zero_matrix(M):
    return all(all(v == 0 for v in cell.values()) for row in M for cell in row)

check("T5_DIC3_D1D2_ZERO", is_lam_zero_matrix(lam_matmul(d2, d1)),
      "d1 . d2 = 0 exactly in ZQ12 (Fox relator rows)")

# integer matrix of the right-multiplication map v |-> v * M for v in Lambda^r
def zmatrix(M, r_dom, r_cod):
    """Columns indexed by (copy i, group g) of domain; map sends basis
    (i, g) to sum_j g*M[i][j] in copy j."""
    cols = []
    for i in range(r_dom):
        for g in GN:
            col = [0] * (12 * r_cod)
            for j in range(r_cod):
                prod = lmul(lam((g, 1)), M[i][j])
                for h, c in prod.items():
                    col[j * 12 + idx[h]] += c
            cols.append(col)
    return sp.Matrix([[cols[c][r] for c in range(len(cols))]
                      for r in range(12 * r_cod)])

Z1 = zmatrix(d1, 2, 1)          # C1 -> C0
Z2 = zmatrix(d2, 2, 2)          # C2 -> C1
r1, r2 = Z1.rank(), Z2.rank()
check("T5_DIC3_RANKS_12", (r1, r2) == (11, 13), f"rank d1 = {r1} (=11), rank d2 = {r2} (=13)")

# find d3: one Lambda-generator v = (g1, g2) with v . d2 = 0.
# An element w of C2 is a coefficient vector over the domain basis; its
# image is Z2 * w, so ker(d2) = nullspace(Z2):
ns = Z2.nullspace()
check("T5_DIC3_KER_D2_RANK", len(ns) == 24 - r2, f"nullity d2 = {len(ns)} (=11)")

def primitive(v):
    from math import gcd
    from functools import reduce
    den = reduce(lambda acc, x: sp.ilcm(acc, sp.fraction(x)[1]), v, 1)
    w = [int(x * den) for x in v]
    g = reduce(gcd, [abs(x) for x in w if x != 0])
    return [x // g for x in w]

cand_vecs = [primitive(list(v)) for v in ns]
def vec_to_pair(v):
    g1 = lam(*[(GN[k], v[k]) for k in range(12)])
    g2 = lam(*[(GN[k], v[12 + k]) for k in range(12)])
    return [[g1, g2]]

d3 = None
tried = []
for v in cand_vecs + [ [a+b for a,b in zip(u,w)] for u in cand_vecs[:6] for w in cand_vecs[:6] if u != w ]:
    M3 = vec_to_pair(v)
    Z3 = zmatrix(M3, 1, 2)
    if Z3.rank() != 11:
        continue
    S3 = smith_normal_form(Z3)
    invf = [S3[i, i] for i in range(min(S3.shape)) if S3[i, i] != 0]
    if all(abs(x) == 1 for x in invf) and is_lam_zero_matrix(lam_matmul(M3, d2)):
        d3 = M3; Z3keep = Z3
        break
check("T5_DIC3_D3_FOUND", d3 is not None,
      "d3 with d2.d3 = 0, rank 11, all-1 SNF invariants (image = saturated "
      "rank-11 lattice = ker d2)")

d4 = [[Nfull]]
Z4 = zmatrix(d4, 1, 1)
check("T5_DIC3_D3D4_ZERO", is_lam_zero_matrix(lam_matmul(d4, d3)),
      "d3 . d4 = 0 (norm annihilates the augmentation-zero generator)")
check("T5_DIC3_D4D5_ZERO", is_lam_zero_matrix(lam_matmul(d1, d4)),
      "d4 . d5 = 0 with d5 = d1 pattern (periodicity)")

# exactness by rank + saturation (all-1 invariant factors)
def invfacts(Z):
    S = smith_normal_form(Z)
    return [abs(S[i, i]) for i in range(min(S.shape)) if S[i, i] != 0]

exact_ok = True
# at C0: coker d1 = Z (augmentation): rank 11, invariants all 1
exact_ok &= (r1 == 11 and all(x == 1 for x in invfacts(Z1)))
# at C1: ker d1 (rank 13) = im d2: rank 13, invariants all 1
exact_ok &= (r2 == 13 and all(x == 1 for x in invfacts(Z2)))
# at C2: ker d2 (rank 11) = im d3
exact_ok &= (Z3keep.rank() == 11 and all(x == 1 for x in invfacts(Z3keep)))
# at C3: ker d3 (rank 1) = im d4 (norm: rank 1, invariant 1)
exact_ok &= (Z4.rank() == 1 and all(x == 1 for x in invfacts(Z4)))
check("T5_DIC3_EXACTNESS_SNF", exact_ok,
      "rank sums + all-1 SNF invariants at C0..C3: the period-4 complex is a "
      "free resolution (periodic continuation d5=d1, d6=d2, d7=d3)")

# cochain complex Hom_Lambda(C*, Z): d* = eps of the matrices, transposed
def eps_mat(M):
    return sp.Matrix([[eps_l(M[i][j]) for j in range(len(M[0]))]
                      for i in range(len(M))])

E1 = eps_mat(d1)    # 2x1
E2 = eps_mat(d2)    # 2x2
E3 = eps_mat(d3)    # 1x2
E4 = eps_mat(d4)    # 1x1  (= |N| = 12)
check("T5_DIC3_EPS_D3_ZERO", E3 == sp.zeros(1, 2),
      f"eps(d3) = {list(E3)} — augmentation-zero generator")
check("T5_DIC3_EPS_D4_12", E4[0, 0] == 12, "eps(norm) = 12")

# cochain maps: delta^k: Hom(C_k) -> Hom(C_{k+1}) is eps(d_{k+1})
# Hom ranks: 1,2,2,1,1,2,2,1 for k = 0..7
def coker_invs(Mstar):
    S = smith_normal_form(Mstar)
    return [abs(S[i, i]) for i in range(min(S.shape)) if S[i, i] != 0]

# H^k = ker(delta^k) / im(delta^{k-1});   delta: 0, E1(2x1)? orientation:
# delta^0 = E1 as map Z -> Z^2 (values on f_i are eps entries)
delta = {0: E1, 1: E2, 2: E3, 3: E4, 4: E1, 5: E2, 6: E3}
# NOTE orientation: (d*phi)(f_i) = sum_j eps(M[i][j]) phi(e_j): matrix rows
# indexed by domain-of-d generators f_i => as a map on column vectors phi it
# is exactly eps_mat(M) acting: phi |-> M_eps * phi with shape
# (dim C_{k+1} generators) x (dim C_k generators). E1 is 2x1: Z^1 -> Z^2 ok;
# E2 is 2x2: Z^2 -> Z^2; E3 is 1x2: Z^2 -> Z^1; E4 is 1x1.
Hk = {}
for k in range(1, 7):
    Dk = delta[k]           # map out of degree k
    Dkm1 = delta[k - 1]     # map into degree k
    kerDk = Dk.nullspace()
    rank_in = Dkm1.rank()
    free = len(kerDk) - rank_in
    # torsion of coker(Dkm1) restricted to kernel = all torsion (target of
    # Dk is free): invariant factors of Dkm1 > 1
    tors = [x for x in coker_invs(Dkm1) if x != 1]
    Hk[k] = (free, tors)
expected = {1: (0, []), 2: (0, [4]), 3: (0, []), 4: (0, [12]), 5: (0, []), 6: (0, [4])}
check("T5_DIC3_COHOMOLOGY", Hk == expected,
      f"H^k(Q12;Z) k=1..6: {Hk} == expected (Z/4, 0, Z/12, 0, Z/4 pattern)")

route2 = ("Z/3" if any(x % 3 == 0 for x in Hk[4][1]) else "0",
          "Z/3" if any(x % 3 == 0 for x in Hk[6][1]) else "0")
check("T5_DIC3_3PARTS", route2 == ("Z/3", "0"),
      f"3-parts of H^4, H^6 of N = Dic_3: {route2} (Z/12 -> Z/3; Z/4 -> 0)")

check("T5_ROUTES_AGREE", (H4_G_route1, H6_G_route1) == route2 == ("Z/3", "0"),
      "both routes agree: H^4(SL(2,7);Z)_(3) = Z/3, H^6(SL(2,7);Z)_(3) = 0 "
      "(index 28 coprime to 3; same Swan control of fusion)")

print("\nALL_CHECKS_PASSED" if all(checks) else "\nSOME_CHECKS_FAILED")
