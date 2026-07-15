#!/usr/bin/env python
"""the gate suite twin check 2: psi_3 of E and exact splitting-field equality with M_L.

Method (deliberately different from the obvious):
  * psi_3 is DERIVED from the group law: the numerator of x(2P) - x(P),
    computed from the tangent-line duplication formula and reduced modulo
    the curve equation, must be y-free; its quartic content is psi_3.
    (2P = -P <=> 3P = O.)  Cross-checked against 3x^4+b2x^3+3b4x^2+3b6x+b8.
  * Field equality split(psi_3) = split(f) = M_L via an exact root bijection:
      Res_x(psi_3(x), 7t - P(x)) = c * f(t)  with P(x) = 4+12x+6x^2-3x^3
    shows the map x0 |-> P(x0)/7 is a bijection roots(psi_3) -> roots(f);
    the inverse h with x = h(P(x)/7) mod psi_3 is solved by exact linear
    algebra in Q[x]/(psi_3), so Q(x_i) = Q(lambda_i) root-by-root and the
    splitting fields coincide as subfields of Qbar.
  * M_L is rebuilt: f irreducible, and f over Q(lambda) factors as
    1+1+2 (two roots rational in L, remaining quadratic irreducible), so
    [split(f):Q] = 8; the only transitive subgroup of S4 of order 8 is D4.
"""
import sys
import sympy as sp
from sympy import symbols, Poly, Rational, expand, resultant

PASS = True
CHECKS = {}
def check(name, ok, extra=""):
    global PASS
    CHECKS[name] = bool(ok)
    tag = "[PASS]" if ok else "[FAIL]"
    print(f"{tag} {name} {extra}")
    if not ok:
        PASS = False

x, y, t = symbols('x y t')
a1, a2, a3, a4, a6 = 1, -1, 0, -2, -1
b2, b4, b6 = -3, -4, -4
b8 = -1
curve_rel = x**3 + a2*x**2 + a4*x + a6 - a1*x*y - a3*y  # y^2 = curve_rel

def reduce_y(expr):
    p = Poly(expand(expr), y)
    while p.degree(y) >= 2:
        cs = p.all_coeffs()
        d = len(cs) - 1
        lead = cs[0]
        p = Poly(expand(p.as_expr() - lead*y**d + lead*y**(d-2)*curve_rel), y)
    return expand(p.as_expr())

# ---- derive psi_3 from the tangent duplication formula
lam = (3*x**2 + 2*a2*x + a4 - a1*y)/(2*y + a1*x + a3)
x2 = lam**2 + a1*lam - a2 - 2*x
diff = sp.together(x2 - x)
num, den = sp.fraction(sp.cancel(diff))
num_r = reduce_y(num)
den_r = reduce_y(den)
check("duplication_numerator_y_free", Poly(num_r, y).degree(y) <= 0, f"num={num_r}")
check("duplication_denominator_is_psi2sq",
      sp.simplify(den_r - (4*x**3 + b2*x**2 + 2*b4*x + b6)) == 0 or
      sp.simplify(sp.cancel(den_r/(4*x**3 + b2*x**2 + 2*b4*x + b6))).is_Rational,
      f"den={den_r}")
num_poly = Poly(num_r, x)
check("psi3_degree_4", num_poly.degree() == 4)
# normalize so leading coefficient is 3
psi3 = expand(num_r * Rational(3, num_poly.LC()))
psi3_textbook = 3*x**4 + b2*x**3 + 3*b4*x**2 + 3*b6*x + b8
check("psi3_derived_equals_textbook", expand(psi3 - psi3_textbook) == 0,
      f"psi3 = {psi3}")
check("psi3_explicit", expand(psi3 - (3*x**4 - 3*x**3 - 12*x**2 - 12*x - 1)) == 0)

# ---- the two quartics
f = t**4 - t**3 - 3*t**2 - t + 1
check("f_irreducible", Poly(f, t).is_irreducible)
check("psi3_irreducible", Poly(psi3, x).is_irreducible)
check("f_is_reciprocal_salem_shape", expand(t**4 * f.subs(t, 1/t) - f) == 0)

# ---- forward identity: every root of psi3 maps to a root of f under P(x)/7
Pmap = 4 + 12*x + 6*x**2 - 3*x**3
R = resultant(Poly(psi3, x), Poly(7*t - Pmap, x), x)
Rp = Poly(sp.expand(R), t)
c = Rp.LC()
check("resultant_degree_4", Rp.degree() == 4, f"lc={c}")
check("lambda_identity_forward", sp.expand(R - c*f) == 0,
      "Res_x(psi3, 7t - (4+12x+6x^2-3x^3)) = c*f(t): bijection roots(psi3)->roots(f)")

# ---- inverse: x = h(mu) in Q[x]/(psi3) with mu = P(x)/7
psi3m = Poly(psi3, x)
def modred(p):
    return Poly(p, x).rem(psi3m)
mu = modred(Poly(Pmap, x) * Rational(1, 7))
pows = [Poly(1, x)]
for k in range(1, 4):
    pows.append(modred(pows[-1]*mu))
# solve sum c_k mu^k = x  (4 equations in coefficients of 1,x,x^2,x^3)
cs = sp.symbols('c0 c1 c2 c3')
lhs = Poly(0, x)
for ck, pk in zip(cs, pows):
    lhs = lhs + Poly(ck*pk.as_expr(), x)
eqs = []
target = Poly(x, x)
for d in range(4):
    eqs.append(sp.Eq(lhs.as_expr().coeff(x, d), target.as_expr().coeff(x, d)))
sol = sp.solve(eqs, cs, dict=True)
check("inverse_solvable", len(sol) == 1)
if sol:
    s = sol[0]
    h = sum(s[cs[k]]*t**k for k in range(4))
    # verify identity symbolically: h(P(x)/7) - x = 0 mod psi3
    ver = modred(Poly(sp.expand(h.subs(t, mu.as_expr())), x) - Poly(x, x))
    check("lambda_identity_inverse", ver.is_zero, f"x0 = h(lambda), h(t) = {sp.nsimplify(h)}")

# ---- Galois closure of f is degree 8 (=> D4, unique order-8 transitive subgroup of S4)
lam_root = sp.CRootOf(Poly(f, t), 0)
u = symbols('u')
fu = f.subs(t, u)
try:
    fl = sp.factor_list(fu, u, extension=lam_root)
    degs = sorted(Poly(g, u).degree() for g, m in fl[1])
    check("f_factors_1_1_2_over_L", degs == [1, 1, 2], f"degrees over Q(lambda): {degs}")
    quad = [g for g, m in fl[1] if Poly(g, u).degree() == 2]
    check("residual_quadratic_irreducible_over_L", len(quad) == 1)
    print("[INFO] [split(f):Q] = 4*2 = 8; transitive order-8 subgroup of S4 is D4 => Gal(f) = D4, M_L = split(f).")
    check("ML_degree_8_D4", degs == [1, 1, 2])
except Exception as ex:
    check("f_factors_1_1_2_over_L", False, f"extension factoring failed: {ex}")

# discriminants: D4 requires nonsquare discriminant (sanity)
df = sp.discriminant(Poly(f, t))
dp = sp.discriminant(Poly(psi3, x))
check("disc_f_nonsquare", not sp.sqrt(df).is_rational, f"disc f = {df} = {sp.factorint(df)}")
print(f"[INFO] disc psi3 = {dp} = {sp.factorint(dp)}")
# same square class => same quadratic resolvent field (necessary for equality)
check("disc_same_square_class", sp.sqrt(sp.Rational(df, dp)).is_rational or sp.sqrt(df*dp).is_rational,
      f"disc(f)*disc(psi3) square? {sp.sqrt(df*dp).is_rational}")

print("[INFO] split(psi3) = Q(x_1..x_4) = Q(h(l_1)..h(l_4)) = split(f) = M_L (exact, both containments from the two identities).")
check("splitting_fields_equal", all(
    CHECKS.get(name, False) for name in (
        "psi3_irreducible",
        "f_irreducible",
        "resultant_degree_4",
        "lambda_identity_forward",
        "inverse_solvable",
        "lambda_identity_inverse",
        "ML_degree_8_D4",
    )))

print("CHECK2_ALL_PASSED" if PASS else "CHECK2_FAILED")
sys.exit(0 if PASS else 1)
