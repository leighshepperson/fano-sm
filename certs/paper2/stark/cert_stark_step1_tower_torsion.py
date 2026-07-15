#!/usr/bin/env python3
"""the Stark suite / D1 (dictionary core) — Step 1: the corrected tower and the torsion coordinates.

Registered clauses executed here (registered_targets_2.md, the Stark suite, D1):
  * CORRECTED tower:  Q  <  Q(sqrt(21))  <  L = Q(lambda) = Q(x0);
    L < M_L = K_(3) (degree 8, D4 over Q), which contains Q(sqrt(-3)) and
    K = Q(sqrt(-7)); both certified NOT subfields of L (x^2+3, x^2+7
    irreducible over Q(lambda)); K(E[3]) = M_L(sqrt(delta)).
  * exact unit dependence  eps = (5+sqrt(21))/2 = (1+lambda)^2/lambda,
    sqrt(21) = 2*eps - 5; eps fundamental in Q(sqrt(21)).
  * discriminants d_L = -1323 = -3^3*7^2 (disc f; index-freeness is Step 5's
    Dedekind cert), disc(q) = -3^9*7^6.
  * torsion coordinates: psi_3 = 3x^4-3x^3-12x^2-12x-1 REDERIVED from the
    group law of 49a1; x0, delta = psi_2^2(x0) = 4x0^3-3x0^2-8x0-4;
    lambda = (4+12x0+6x0^2-3x0^3)/7 and inverse x0 = (-l^3+3l^2+3l-2)/3;
    N_{L/Q}(delta) = -7^6/3^3 (two independent routes);
    delta NOT a square in M_L  =>  [K(E[3]):Q] = 16.
  * Salem data: f reciprocal, t^2*g(t+1/t) = f(t), g = t^2-t-5; two real
    conjugates lambda, 1/lambda and a unit-circle pair w, w-bar with
    w + w-bar = 1 - z, w*w-bar = 1, |1+w|^2 = 3 - z; Salem embedding
    lambda = 2.369205... (the registered window anchor).

Exact arithmetic only (sympy 1.14). Fresh code (nothing imported from p4/b8).
"""
import sys
from sympy import (Poly, Rational, Integer, symbols, sqrt, QQ, ZZ, factorint,
                   discriminant, rem, factor_list, CRootOf, minimal_polynomial,
                   simplify, expand, together, fraction, nsimplify, Symbol)
from sympy.polys.numberfields.galoisgroups import galois_group

t, x, y, u = symbols('t x y u')

CHECKS = []
def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")

# ---------------------------------------------------------------- the quartic
f = Poly(t**4 - t**3 - 3*t**2 - t + 1, t, domain=QQ)
g = Poly(t**2 - t - 5, t, domain=QQ)

check("f irreducible over Q", f.is_irreducible)
d_f = discriminant(f.as_expr(), t)
check("disc f = -1323", d_f == -1323)
check("-1323 = -3^3 * 7^2", factorint(-1323) == {-1: 1, 3: 3, 7: 2})

# reciprocal + trace polynomial
coeffs = f.all_coeffs()
check("f reciprocal (palindromic)", coeffs == coeffs[::-1])
lhs = expand(t**2 * g.as_expr().subs(t, t + 1/t))
check("t^2 * g(t + 1/t) = f(t)", simplify(lhs - f.as_expr()) == 0)

# roots: CRootOf ordering = real ascending then complex
r0, r1, r2, r3 = [CRootOf(f.as_expr(), i) for i in range(4)]
check("exactly two real roots", r0.is_real and r1.is_real and not r2.is_real)
lam_num = r1  # the Salem root > 1
check("Salem embedding lambda = 2.369205 (6 dp, registered anchor)",
      abs(float(lam_num) - 2.369205) < 5e-7)
check("0 < 1/lambda root < 1", 0 < float(r0) < 1)
# unit-circle pair: |r2| = 1 exactly <=> r2 * conj(r2) = 1; conj(r2) = r3 and
# r2*r3 is the constant term of the quadratic factor over F0 -- prove via
# z-branches: the two roots of g are z = lam+1/lam (>2) and z' = 1-z branch
z_plus = (1 + sqrt(21))/2
z_minus = (1 - sqrt(21))/2
check("g(z+) = 0 and g(z-) = 0 exact",
      simplify(g.as_expr().subs(t, z_plus)) == 0 and
      simplify(g.as_expr().subs(t, z_minus)) == 0)
check("|z-| < 2 (unit-circle branch), z+ > 2 (real branch)",
      abs(float(z_minus)) < 2 and float(z_plus) > 2)
# t^2 - z*t + 1 splits f over F0: verify f = (t^2 - z+ t + 1)(t^2 - z- t + 1)
prod = expand((t**2 - z_plus*t + 1)*(t**2 - z_minus*t + 1))
check("f = (t^2 - z+ t + 1)(t^2 - z- t + 1) over F0", simplify(prod - f.as_expr()) == 0)
# hence w*wbar = 1 and w + wbar = z- = 1 - z+  (z = lam + 1/lam = z+)
unit_circle_factor = Poly(t**2 - z_minus*t + 1, t, extension=sqrt(21))
wc = unit_circle_factor.all_coeffs()
unit_circle_vieta = (
    simplify(wc[2] / wc[0] - 1) == 0 and
    simplify(-wc[1] / wc[0] - (1 - z_plus)) == 0)
check("w*wbar = 1 and w+wbar = 1-z exact (Vieta for the z- factor)",
      unit_circle_vieta)
# |1+w|^2 = (1+w)(1+wbar) = 1 + (1-z) + 1 = 3 - z
val_3mz = 3 - z_plus
check("|1+w|^2 = 3 - z = (5-sqrt(21))/2 > 0",
      simplify(val_3mz - (5 - sqrt(21))/2) == 0 and float(val_3mz) > 0)
check("1+w is a unit: N_{Q(w)/Q}(1+w) = f(-1) = 1", f.as_expr().subs(t, -1) == 1)

# ------------------------------------------------- L = Q(lambda) arithmetic
# polynomial arithmetic mod f: elements as Poly in t of degree <= 3
def red(p):
    return rem(Poly(p, t, domain=QQ), f)

lam = Poly(t, t, domain=QQ)
lam_inv = red(-t**3 + t**2 + 3*t + 1)
check("lambda * lambda^{-1} = 1 with lambda^{-1} = -l^3+l^2+3l+1",
      red(lam * lam_inv).as_expr() == 1)

zL = red(lam.as_expr() + lam_inv.as_expr())        # z = lam + 1/lam in L
sqrt21_L = red(2*zL.as_expr() - 1)                  # sqrt(21) = 2z - 1
check("(2z-1)^2 = 21 in L (so sqrt(21) in L; tower Q < Q(sqrt21) < L)",
      red(sqrt21_L**2).as_expr() == 21)
eps_L = red(zL.as_expr() + 2)                       # eps = z + 2
check("eps^2 - 5 eps + 1 = 0 in L", red(eps_L**2 - 5*eps_L + 1).as_expr() == 0)
check("eps = (1+lambda)^2 / lambda exact",
      red((1 + t)**2 - eps_L.as_expr()*t).as_expr() == 0)
check("sqrt(21) = 2*eps - 5 exact", red(2*eps_L.as_expr() - 5 - sqrt21_L.as_expr()).as_expr() == 0)

# eps fundamental in Q(sqrt 21): minimal y >= 1 with x^2 - 21 y^2 = +-4
fund = None
for yy in range(1, 50):
    for s in (4, -4):
        xx2 = 21*yy*yy + s
        if xx2 > 0 and Integer(xx2).is_square if False else False:
            pass
    # explicit:
    import math
    for s in (4, -4):
        xx2 = 21*yy*yy + s
        if xx2 > 0:
            r = math.isqrt(xx2)
            if r*r == xx2:
                fund = (r, yy, s); break
    if fund: break
check("fundamental unit of Q(sqrt21) is (5+sqrt21)/2 (minimal-y Pell, y=1, x=5, norm +1)",
      fund == (5, 1, 4))

# quadratic subfields of L: x^2+3, x^2+7 irreducible; x^2-21 splits
lam_alg = lam_num  # CRootOf
FL = QQ.algebraic_field(lam_alg)
def irreducible_over_L(poly_expr):
    return len(Poly(poly_expr, x, domain=FL).factor_list()[1]) == 1
check("x^2 + 3 irreducible over L (Q(sqrt-3) NOT a subfield)", irreducible_over_L(x**2 + 3))
check("x^2 + 7 irreducible over L (Q(sqrt-7) NOT a subfield)", irreducible_over_L(x**2 + 7))
check("x^2 - 21 splits over L (control: Q(sqrt21) IS a subfield)",
      not irreducible_over_L(x**2 - 21))
check("x^2 - 2 irreducible over L (D5 preview: sqrt(2) not in L)", irreducible_over_L(x**2 - 2))

# Galois group of f = D4
G, alt = galois_group(f.as_expr(), t, by_name=True)
check("Gal(split(f)/Q) = D4 (order 8)", 'D4' in str(G))

# M_L = L(sqrt(-3)) is the splitting field: f splits linearly there
ML = QQ.algebraic_field(lam_alg, sqrt(-3))
fac_ML = Poly(f.as_expr(), t, domain=ML).factor_list()[1]
check("f splits into 4 linear factors over M_L = L(sqrt(-3)) => M_L = split(f), deg 8",
      len(fac_ML) == 4 and all(p.degree() == 1 for p, m in fac_ML))

# ------------------------------------------- 49a1 division polynomials, fresh
# E: y^2 + a1 x y + a3 y = x^3 + a2 x^2 + a4 x + a6, [a1,a2,a3,a4,a6] = [1,-1,0,-2,-1]
a1, a2, a3, a4, a6 = 1, -1, 0, -2, -1
b2 = a1*a1 + 4*a2; b4 = 2*a4 + a1*a3; b6 = a3*a3 + 4*a6
b8 = a1*a1*a6 + 4*a2*a6 - a1*a3*a4 + a2*a3*a3 - a4*a4
check("b-invariants (b2,b4,b6,b8) = (-3,-4,-4,-1)", (b2, b4, b6, b8) == (-3, -4, -4, -1))
psi2sq = Poly(4*x**3 + b2*x**2 + 2*b4*x + b6, x, domain=QQ)
check("psi_2^2 = 4x^3-3x^2-8x-4 = (2y+x)^2 on E",
      psi2sq.as_expr() == 4*x**3 - 3*x**2 - 8*x - 4)
# group-law derivation of duplication (tangent line), fresh:
curve = y**2 + a1*x*y + a3*y - (x**3 + a2*x**2 + a4*x + a6)
# slope of tangent: m = (3x^2 + 2a2 x + a4 - a1 y) / (2y + a1 x + a3)
m_num = 3*x**2 + 2*a2*x + a4 - a1*y
m_den = 2*y + a1*x + a3
# x(2P) = m^2 + a1 m - a2 - 2x  with m = m_num/m_den
x2P_num = expand(m_num**2 + a1*m_num*m_den - a2*m_den**2 - 2*x*m_den**2)
# reduce modulo the curve: replace y^2 -> x^3 + a2 x^2 + a4 x + a6 - a1 x y
yred = x**3 + a2*x**2 + a4*x + a6 - a1*x*y - a3*y
expr = Poly(x2P_num, y).as_expr()
while Poly(expr, y).degree() >= 2:
    p = Poly(expr, y)
    d = p.degree()
    lead = p.coeff_monomial(y**d)
    expr = expand(expr - lead*y**(d-2)*(y**2 - yred))
# after reduction expr should be independent of y (x(2P)*psi2^2 is a poly in x)
check("x(2P)*psi_2^2 reduces to a polynomial in x alone (group law consistent)",
      Poly(expr, y).degree() <= 0)
x2P_poly = Poly(expr, x, domain=QQ)   # = x(2P) * psi2sq (since m_den^2 = psi2sq on E)
# check m_den^2 == psi2sq mod curve
mden2 = expand(m_den**2)
p = Poly(mden2, y)
while Poly(mden2, y).degree() >= 2:
    pp = Poly(mden2, y); d = pp.degree(); lead = pp.coeff_monomial(y**d)
    mden2 = expand(mden2 - lead*y**(d-2)*(y**2 - yred))
check("(2y + a1 x + a3)^2 = psi_2^2 on E", simplify(mden2 - psi2sq.as_expr()) == 0)
psi3 = Poly(-(x2P_poly - Poly(x*psi2sq.as_expr(), x, domain=QQ)), x, domain=QQ)
check("psi_3 = 3x^4 - 3x^3 - 12x^2 - 12x - 1 (from the group law: (x(2P)-x)psi_2^2 = -psi_3)",
      psi3.as_expr() == 3*x**4 - 3*x**3 - 12*x**2 - 12*x - 1)
# standard b-invariant formula agrees
psi3_std = Poly(3*x**4 + b2*x**3 + 3*b4*x**2 + 3*b6*x + b8, x, domain=QQ)
check("psi_3 agrees with the b-invariant formula", psi3.as_expr() == psi3_std.as_expr())
check("gcd(psi_3, psi_2^2) = 1 (3-torsion x-coords exact)",
      Poly(psi3.as_expr(), x).gcd(psi2sq).degree() == 0)

# monic model q and its discriminant
q = Poly(y**4 - 3*y**3 - 36*y**2 - 108*y - 27, y, domain=QQ)
check("q(y) = 27*psi_3(y/3)", expand(27*psi3.as_expr().subs(x, y/3)) == q.as_expr())
dq = discriminant(q.as_expr(), y)
check("disc q = -3^9 * 7^6", dq == -(3**9)*(7**6))
check("q irreducible over Q", q.is_irreducible)

# torsion coordinates: lambda(x0) and x0(lambda), both directions, exact
Pmap = (4 + 12*x + 6*x**2 - 3*x**3)/Integer(7)     # x0 |-> lambda
Qmap = (-t**3 + 3*t**2 + 3*t - 2)/Integer(3)       # lambda |-> x0
fP = expand(f.as_expr().subs(t, Pmap) * 7**4)      # clear denominators
check("f(lambda(x0)) = 0 mod psi_3  (lambda = (4+12x0+6x0^2-3x0^3)/7)",
      rem(Poly(fP, x, domain=QQ), psi3).is_zero)
psi3Q = expand(psi3.as_expr().subs(x, Qmap) * 3**4)
check("psi_3(x0(lambda)) = 0 mod f  (x0 = (-l^3+3l^2+3l-2)/3)",
      rem(Poly(psi3Q, t, domain=QQ), f).is_zero)
# compositions are the identity (they are mutually inverse, not just root maps)
comp1 = expand(Qmap.subs(t, Pmap))                  # x0 -> lambda -> x0
num1 = Poly(expand((comp1 - x)*3*7**3), x, domain=QQ)
check("x0(lambda(x0)) = x0 mod psi_3 (true inverse pair)", rem(num1, psi3).is_zero)
comp2 = expand(Pmap.subs(x, Qmap))                  # lambda -> x0 -> lambda
num2 = Poly(expand((comp2 - t)*7*3**3), t, domain=QQ)
check("lambda(x0(lambda)) = lambda mod f (true inverse pair)", rem(num2, f).is_zero)

# delta = psi_2^2(x0) as an element of L via x0 = Qmap(lambda)
delta_expr = expand(psi2sq.as_expr().subs(x, Qmap))
delta_L = red(Poly(expand(delta_expr*27), t, domain=QQ)) # 27*delta reduced mod f
# N(delta) route 1: resultant with f (monic): N(27 delta) = Res(f, 27delta)
from sympy import resultant
N27 = resultant(f.as_expr(), delta_L.as_expr(), t)
Ndelta_1 = Rational(N27, 27**4)
check("N_{L/Q}(delta) = -7^6/3^3  (route 1: resultant with f)",
      Ndelta_1 == Rational(-7**6, 3**3))
# route 2: product over roots of psi_3: Res_x(psi_3, psi_2^2)/lc(psi_3)^3
Nd2 = Rational(resultant(psi3.as_expr(), psi2sq.as_expr(), x), 3**3)
check("N_{L/Q}(delta) = -7^6/3^3  (route 2: Res(psi_3, psi_2^2)/3^3)",
      Nd2 == Rational(-7**6, 3**3))

# delta not a square in M_L  =>  K(E[3]) = M_L(sqrt(delta)) has degree 16 over Q
delta_in_ML = delta_L.as_expr().subs(t, lam_alg)/27
fac = Poly(x**2 - delta_in_ML, x, domain=ML).factor_list()[1]
check("x^2 - delta irreducible over M_L (delta not a square) => [K(E[3]):Q] = 16",
      len(fac) == 1 and fac[0][0].degree() == 2)

# Salem check: lambda's three "conjugate types" for the status board:
# real pair (lambda, 1/lambda), unit-circle pair -- certified above via z-branches.
salem_certificate = (
    f.is_irreducible and coeffs == coeffs[::-1] and
    0 < float(r0) < 1 < float(r1) and not r2.is_real and
    unit_circle_vieta and float(z_minus**2 - 4) < 0)
check("Salem certificate: reciprocal quartic, one root >1, one in (0,1), unit-circle pair",
      salem_certificate)

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
if n_pass == len(CHECKS):
    print("ALL_CHECKS_PASSED")
else:
    sys.exit(1)
