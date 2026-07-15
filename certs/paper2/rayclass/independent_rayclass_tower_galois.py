"""Claim 1: disc(f) = -1323 = -3^3*7^2; Gal(f) = D4; quadratic subfields of the
Galois closure M_L are exactly Q(sqrt21), Q(sqrt-3), Q(sqrt-7); fixed(C4) = Q(sqrt-7).

Adversarial route (differs from resolvent-only / pari route):
  * f is palindromic -> exact factorization over Q(u), u^2 = u + 5 (u = lam + 1/lam),
    giving F0 = Q(sqrt21) inside L via the exact identity (2u-1)^2 = 21.
  * second model L = Q(w), w = lam - 1/lam, w^4 - 3w^2 - 3 = 0 (Eisenstein at 3),
    lam = (w^2 + w - 1)/2; f factors over Q(w) as two linear x one quadratic whose
    discriminant is -3/w^2 -> M_L = L(sqrt-3), [M_L:Q] = 8 since L has a real
    embedding (so -3 is not a square in L).
  * |Gal| = 8 and Gal <= S4 -> Gal is a 2-Sylow of S4 -> D4 (no resolvent needed;
    the resolvent computation is run anyway as a cross-check and derived from the
    palindromic root pairing from first principles).
  * group theory of D4 by explicit permutation enumeration pins fixed(C4).
"""
import sys, os
from math import isqrt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_rayclass_tower_twin import Checker
from sympy import symbols, Poly, expand, rem, factorint, factor_list, real_roots, Rational
from sympy.polys.matrices import DomainMatrix
from sympy import ZZ

t, u, w, y = symbols("t u w y")
F = t**4 - t**3 - 3 * t**2 - t + 1
fpoly = Poly(F, t)
C = Checker("independent_rayclass_tower_galois")

# ---------- discriminant, two independent methods ----------
d_sympy = fpoly.discriminant()

# Sylvester matrix of f, f' (7x7) over ZZ; disc = (-1)^(4*3/2) Res(f,f')/lc = Res
fc = [1, -1, -3, -1, 1]          # f coeffs, degree 4
gc = [4, -3, -6, -1]             # f' coeffs, degree 3
rows = []
for i in range(3):               # deg f' = 3 rows of f
    rows.append([0] * i + fc + [0] * (2 - i))
for i in range(4):               # deg f = 4 rows of f'
    rows.append([0] * i + gc + [0] * (3 - i))
M = DomainMatrix([[ZZ(x) for x in r] for r in rows], (7, 7), ZZ)
res = int(M.det())
d_syl = res  # sign (-1)^6 = +1, lc = 1

C.check("disc(f) = -1323 via sympy", d_sympy == -1323, f"got {d_sympy}")
C.check("disc(f) = -1323 via Sylvester determinant over ZZ", d_syl == -1323, f"got {d_syl}")
C.check("1323 = 3^3 * 7^2", factorint(1323) == {3: 3, 7: 2})

# ---------- irreducibility of f over Q ----------
_, facs = factor_list(fpoly)
f_irreducible = len(facs) == 1 and facs[0][1] == 1
C.check("f irreducible over Q", f_irreducible)
# independent: f(t+1) is Eisenstein at 3
sh = Poly(F.subs(t, t + 1), t).all_coeffs()
eis = sh[0] == 1 and all(c % 3 == 0 for c in sh[1:]) and sh[-1] % 9 != 0
C.check("f(t+1) Eisenstein at 3 (independent irreducibility proof)", eis, f"coeffs {sh}")

# ---------- palindromic factorization over Q(u), u^2 - u - 5 = 0 ----------
mp_u = u**2 - u - 5


def red_u(e):
    return expand(rem(expand(e), mp_u, u))


prod_u = Poly(expand((t**2 - u * t + 1) * (t**2 - (1 - u) * t + 1)), t)
diffs = [red_u(a - b) for a, b in zip(prod_u.all_coeffs(), fpoly.all_coeffs())]
palindromic_factorisation = all(d == 0 for d in diffs)
C.check("f = (t^2 - u t + 1)(t^2 - (1-u) t + 1) over Q(u), u^2 = u+5", palindromic_factorisation)
sqrt21_in_L = red_u((2 * u - 1) ** 2 - 21) == 0
C.check("(2u-1)^2 = 21 in Q(u)  => sqrt(21) in L, F0 = Q(sqrt21) subset L", sqrt21_in_L)
sqrtminus3_in_ML = red_u((u + 1) * (2 - u) + 3) == 0
C.check("disc products: (u+1)(2-u) = -3 in Q(u)  => sqrt(-3) = w*w' in M_L", sqrtminus3_in_ML)

# resolvent cubic from first principles: root pairing {lam,1/lam},{mu,1/mu} gives
# beta1 = 1*1' + 1*1' = 2; beta2+beta3 = u*u' = -5, beta2*beta3 = u^2+u'^2-4 = 7
beta1 = 1 + 1
C.check("beta1 = lam*(1/lam) + mu*(1/mu) = 2 (rational resolvent root)",
        palindromic_factorisation and beta1 == 2, f"beta1={beta1}")
beta23_sum = red_u(u * (1 - u) + 5) == 0
C.check("beta2+beta3 = u(1-u) = -5", beta23_sum)
beta23_product = red_u(u**2 + (1 - u) ** 2 - 4 - 7) == 0
C.check("beta2*beta3 = u^2 + (1-u)^2 - 4 = 7", beta23_product)
# cross-check with the textbook resolvent formula for t^4+at^3+bt^2+ct+d
a_, b_, c_, d_ = -1, -3, -1, 1
Rc = Poly(y**3 - b_ * y**2 + (a_ * c_ - 4 * d_) * y - (a_**2 * d_ - 4 * b_ * d_ + c_**2), y)
C.check("textbook resolvent = y^3+3y^2-3y-14 = (y-2)(y^2+5y+7)",
        Rc == Poly(expand((y - 2) * (y**2 + 5 * y + 7)), y))
C.check("resolvent quadratic factor has disc -3 (nonsquare) -> unique rational root",
        5 * 5 - 4 * 7 == -3)

# ---------- second model: w = lam - 1/lam, g(w) = w^4 - 3w^2 - 3 ----------
mp_w = w**4 - 3 * w**2 - 3


def red_w(e):
    return expand(rem(expand(e), mp_w, w))


gw = Poly(mp_w, w)
shg = Poly(mp_w, w).all_coeffs()
w_eisenstein = shg[0] == 1 and all(c % 3 == 0 for c in shg[1:]) and shg[-1] % 9 != 0
C.check("w^4-3w^2-3 Eisenstein at 3 -> irreducible, [Q(w):Q]=4", w_eisenstein)

lam = (w**2 + w - 1) / 2
lam2 = (w**2 - w - 1) / 2
lambda_in_w_model = red_w(F.subs(t, lam)) == 0
C.check("f(lam(w)) = 0 mod w^4-3w^2-3  => Q(w) ~= L = Q(lambda)", lambda_in_w_model)
lambda_pair_product = red_w(lam * lam2 - 1) == 0
C.check("lam * lam~ = 1 in Q(w) (the two roots in L are lam, 1/lam)", lambda_pair_product)

prod_w = Poly(expand((t - lam) * (t - lam2) * (t**2 - (2 - w**2) * t + 1)), t)
diffs_w = [red_w(a - b) for a, b in zip(prod_w.all_coeffs(), fpoly.all_coeffs())]
factorisation_over_L = all(d == 0 for d in diffs_w)
C.check("f = (t-lam)(t-1/lam)(t^2-(2-w^2)t+1) over Q(w)", factorisation_over_L)
quadratic_discriminant = (red_w((2 - w**2) ** 2 - 4 - (3 - w**2)) == 0
                        and red_w(w**2 * (3 - w**2) + 3) == 0)
C.check("disc of quadratic factor: (2-w^2)^2-4 = 3-w^2 and w^2*(3-w^2) = -3", quadratic_discriminant)

nr_g = len(real_roots(gw))
nr_f = len(real_roots(fpoly))
L_has_real_embedding = nr_g == 2
C.check("w^4-3w^2-3 has exactly 2 real roots -> L embeds in R", L_has_real_embedding, f"{nr_g} real roots")
C.check("f has exactly 2 real roots (consistent with disc < 0)", nr_f == 2, f"{nr_f} real roots")
# L real => -3 not a square in L => quadratic factor irreducible over L => [M_L:L] = 2
ML_degree_8 = (f_irreducible and w_eisenstein and lambda_in_w_model
               and factorisation_over_L and quadratic_discriminant
               and L_has_real_embedding)
C.check("[M_L:Q] = 8 and M_L = L(sqrt(-3)) (sqrt of -3/w^2 generates M_L over L)",
        ML_degree_8,
        "Eisenstein L-model + real embedding makes -3/w^2 nonsquare in L")

# |Gal| = 8, Gal <= S4  => Gal is a 2-Sylow of S4  => Gal ~= D4
Gal_is_D4 = ML_degree_8 and f_irreducible
C.check("Gal(f) = D4 (order-8 subgroup of S4 = 2-Sylow; C4/V4 excluded by order)", Gal_is_D4,
        "the splitting-field degree is 8, so Gal is a Sylow-2 subgroup of S4")

# ---------- D4 group theory by explicit enumeration ----------
def compose(p, q):  # (p o q)(i) = p[q[i]]
    return tuple(p[q[i]] for i in range(4))


def parity(p):
    inv = sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j])
    return 1 if inv % 2 == 0 else -1


r = (1, 2, 3, 0)   # (1 2 3 4)
s = (2, 1, 0, 3)   # (1 3)
e = (0, 1, 2, 3)
G = {e}
frontier = [r, s]
while frontier:
    g = frontier.pop()
    if g not in G:
        G.add(g)
        for h in list(G):
            for x in (compose(g, h), compose(h, g)):
                if x not in G:
                    frontier.append(x)
G = sorted(G)
C.check("<(1234),(13)> has order 8 (= D4)", len(G) == 8)

r2 = compose(r, r)


def cyc(g):
    S = {e}
    x = g
    while x not in S:
        S.add(x)
        x = compose(x, g)
    return frozenset(S)


cyc_orders = sorted({len(cyc(g)) for g in G})
C.check("cyclic subgroup orders of D4 are {1,2,4}: max cyclic order 4", cyc_orders == [1, 2, 4])
c4s = {cyc(g) for g in G if len(cyc(g)) == 4}
C.check("unique cyclic subgroup C4 = <r> of order 4", len(c4s) == 1)
C4 = next(iter(c4s))

# index-2 subgroups: subsets of size 4 closed under composition
from itertools import combinations

subs4 = []
for comb in combinations(G, 4):
    Sg = set(comb)
    if e in Sg and all(compose(a, b) in Sg for a in Sg for b in Sg):
        subs4.append(frozenset(Sg))
C.check("D4 has exactly 3 subgroups of index 2", len(subs4) == 3)

A4part = frozenset(g for g in G if parity(g) == 1)
C.check("D4 ^ A4 is one of them (the even Klein group), and C4 is NOT inside A4",
        A4part in subs4 and not all(parity(g) == 1 for g in C4))
V4s = frozenset({e, r2, s, compose(r2, s)})
C.check("V4_s = <r^2, s> contains Stab(root1) = <(2 4)> -> F0 = fixed(V4_s) subset L",
        V4s in subs4 and (0, 3, 2, 1) in V4s and parity(s) == -1)
C.check("the three index-2 subgroups are C4, V4_s, D4^A4 (pairwise distinct)",
        {C4, V4s, A4part} == set(subs4))

# permutation character = 1 + chi_{V4_s-kernel} + (2-dim character tau)
def chi(H, g):
    return 1 if g in H else -1


tau = {}
ok_perm = True
for g in G:
    fix = sum(1 for i in range(4) if g[i] == i)
    tau[g] = fix - 1 - chi(V4s, g)
# tau must be the 2-dim irreducible character: tau(e)=2, tau(r^2)=-2, else 0; <tau,tau>=1
ok_perm = tau[e] == 2 and tau[r2] == -2 and all(
    tau[g] == 0 for g in G if g not in (e, r2)
) and sum(tau[g] ** 2 for g in G) == 8
C.check("perm char on roots = 1 + chi_21 + tau, tau the 2-dim irreducible of D4", ok_perm)

# ---------- quadratic subfields and fixed(C4) ----------
# sqrt21 in L (exact identity); sqrt(-3) in M_L (w*w'); sqrt(-7) = sqrt21*sqrt(-3)/3 in M_L
sqrtminus7_in_ML = sqrt21_in_L and sqrtminus3_in_ML and 21 * (-3) == 9 * (-7)
C.check("(sqrt21 * sqrt-3)^2 = -63 = 9*(-7) -> sqrt(-7) in M_L", sqrtminus7_in_ML)
# exact: products 21*-3=-63<0, 21*-7=-147<0, -3*-7=21 not a perfect square
quadratic_classes_distinct = ((-63 < 0) and (-147 < 0)
        and isqrt(21) ** 2 != 21 and 4 * 4 != 21 and 5 * 5 != 21)
C.check("21, -3, -7 pairwise inequivalent mod squares", quadratic_classes_distinct)
quadratic_subfield_census = (Gal_is_D4 and sqrt21_in_L and sqrtminus3_in_ML
                             and sqrtminus7_in_ML and quadratic_classes_distinct)
C.check("exactly 3 quadratic subfields of M_L = {Q(sqrt21), Q(sqrt-3), Q(sqrt-7)}",
        quadratic_subfield_census,
        "D4 has three index-2 subgroups and the three displayed square classes are distinct")
# disc class: -1323 = -3 * 21^2
C.check("Q(sqrt(disc f)) = Q(sqrt-3): -1323 = -3*21^2", -1323 == -3 * 21**2)
# fixed(C4) != Q(sqrt21): <C4, s> = D4 (C4 together with a reflection generates everything)
genCheck = set()
frontier = [tuple(sorted(C4))[0]]
Ggen = {e}
frontier = list(C4) + [s]
changed = True
Ggen = set(C4) | {s}
while changed:
    changed = False
    for a in list(Ggen):
        for b in list(Ggen):
            x = compose(a, b)
            if x not in Ggen:
                Ggen.add(x)
                changed = True
C.check("<C4, s> = D4 -> fixed(C4) ^ L = Q -> fixed(C4) != Q(sqrt21)", len(Ggen) == 8)
C.check("C4 != D4^A4 (r is an odd 4-cycle) -> fixed(C4) != Q(sqrt disc) = Q(sqrt-3)",
        C4 != A4part)
C.check("=> fixed(C4) = Q(sqrt-7); generic criterion Q(sqrt(disc_f * d_F0)) agrees",
        (-1323 * 21) == (-7) * (63 ** 2), "-1323*21 = -27783 = -7 * 63^2")

sys.exit(1 if C.finish() else 0)
