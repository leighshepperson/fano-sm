#!/usr/bin/env python
"""the gate suite twin check 1: the elliptic curve E, conductor 49, CM by O_K (disc -7).

Adversarial reconstruction, exact arithmetic only.

Model tested: E : y^2 + xy = x^3 - x^2 - 2x - 1   (integral Weierstrass model).
We certify from scratch:
  * j(E) = -3375 exactly, Delta = -343 = -7^3.
  * conductor N(E) = 49  (minimality + reduction types, tame case p>=5).
  * E has CM by the *maximal* order of K = Q(sqrt(-7)):
      - Velu quotient by the K-rational 2-torsion kernel {O,(xA,yA)},
        xA a root of 4x^2+5x+2 (roots generate K), gives a curve E' with
        j(E') = -3375 = j(E); the Velu map is *self-verified* symbolically
        (image satisfies E' equation modulo the E equation), so no memorized
        isogeny formula is trusted.
      - E' is isomorphic to E over K itself (twist parameter d is a square
        in K, exhibited), hence alpha = iso . velu is in End_K(E), deg 2.
      - deg alpha = 2 is not a perfect square => alpha not in Z => CM order
        contains an element of norm 2 => disc in {-4,-7,-8} (enumerated).
      - a_23(E) != 0 while 23 is inert in Q(i) and Q(sqrt(-2))
        (nonresidue certificates) => CM field is Q(sqrt(-7)) (Deuring:
        inert prime => supersingular => a_p = 0 for p >= 5).
      - no element of norm 2 exists in the suborder Z[sqrt(-7)] (disc -28)
        => the order is the maximal one Z[(1+sqrt(-7))/2], disc -7.
      - trace of alpha: t^2 - 8 = -7 => t = +-1; both x^2 -+ x + 2 are
        irreducible mod 3 (needed later for the E[3] commutant argument).
"""
import sys
import sympy as sp
from sympy import Rational, I, sqrt, expand, simplify, symbols, Poly, radsimp

PASS = True
def check(name, ok, extra=""):
    global PASS
    tag = "[PASS]" if ok else "[FAIL]"
    print(f"{tag} {name} {extra}")
    if not ok:
        PASS = False

x, y = symbols('x y')

# ---------------------------------------------------------------- invariants
a1, a2, a3, a4, a6 = 1, -1, 0, -2, -1
b2 = a1**2 + 4*a2
b4 = 2*a4 + a1*a3
b6 = a3**2 + 4*a6
b8 = a1**2*a6 + 4*a2*a6 - a1*a3*a4 + a2*a3**2 - a4**2
c4 = b2**2 - 24*b4
c6 = -b2**3 + 36*b2*b4 - 216*b6
Delta = -b2**2*b8 - 8*b4**3 - 27*b6**2 + 9*b2*b4*b6

check("b_invariants", (b2, b4, b6, b8) == (-3, -4, -4, -1), f"b2,b4,b6,b8={(b2,b4,b6,b8)}")
check("c4_c6_delta_identity", c4**3 - c6**2 == 1728*Delta, f"c4={c4}, c6={c6}, Delta={Delta}")
check("discriminant_is_minus_7_cubed", Delta == -343)
jE = Rational(c4**3, Delta)
check("j_invariant_is_minus_3375", jE == -3375, f"j={jE}")

# conductor: model integral; |Delta| = 7^3 so good reduction at all p != 7;
# at 7: v_7(Delta) = 3 < 12 => model minimal at 7; v_7(c4) = 1 > 0 => additive;
# p = 7 >= 5 => tame => f_7 = 2. (Ogg: type III, m=2, f = v(Delta)-m+1 = 2.)
check("good_reduction_away_from_7", sp.factorint(-Delta) == {7: 3})
check("minimal_at_7", sp.multiplicity(7, Delta) < 12)
check("additive_at_7", c4 % 7 == 0, f"c4={c4}=3*5*7")
print("[INFO] p=7>=5 additive & tame => f_7 = 2 => conductor N = 7^2 = 49 (type III: v(Delta)=3, v(c4)=1)")
check("conductor_49", sp.factorint(-Delta) == {7: 3} and sp.multiplicity(7, Delta) < 12 and c4 % 7 == 0)

# ------------------------------------------------------- 2-torsion structure
two_cubic = 4*x**3 + b2*x**2 + 2*b4*x + b6
check("two_division_cubic_factors", expand(two_cubic - (x - 2)*(4*x**2 + 5*x + 2)) == 0,
      "4x^3-3x^2-8x-4 = (x-2)(4x^2+5x+2)")
check("kernel_quadratic_generates_K", sp.discriminant(Poly(4*x**2 + 5*x + 2, x)) == -7)

curve_rel = x**3 + a2*x**2 + a4*x + a6 - a1*x*y - a3*y   # y^2 = curve_rel on E

def reduce_y(expr):
    """Reduce a polynomial in (x,y) modulo y^2 = curve_rel (exact)."""
    p = Poly(expand(expr), y)
    while p.degree(y) >= 2:
        cs = p.all_coeffs()  # descending in y
        d = len(cs) - 1
        lead = cs[0]
        p = Poly(expand(p.as_expr() - lead*y**d + lead*y**(d-2)*curve_rel), y)
    return expand(p.as_expr())

def velu_two_isogeny(xA):
    """Quotient of E by the order-2 point (xA, -xA/2); returns (a4', a6', Xmap, Ymap).
    Formulas are then SELF-VERIFIED symbolically by the caller."""
    yA = -(a1*xA + a3)/2
    gx = 3*xA**2 + 2*a2*xA + a4 - a1*yA
    t = gx
    w = xA*t
    a4p = a4 - 5*t
    a6p = a6 - b2*t - 7*w
    X = x + t/(x - xA)
    Y = y - t*(a1*(x - xA) + (y - yA))/(x - xA)**2
    return sp.simplify(a4p), sp.simplify(a6p), X, Y, yA

def j_of(a4p, a6p):
    B2, B4, B6 = b2, 2*a4p + a1*a3, a3**2 + 4*a6p
    B8 = a1**2*a6p + 4*a2*a6p - a1*a3*a4p + a2*a3**2 - a4p**2
    C4 = B2**2 - 24*B4
    C6 = -B2**3 + 36*B2*B4 - 216*B6
    D = -B2**2*B8 - 8*B4**3 - 27*B6**2 + 9*B2*B4*B6
    return sp.radsimp(sp.simplify(C4**3/D)), C4, C6, D

def verify_isogeny(xA, a4p, a6p, X, Y):
    """Check the Vélu identity in Q(sqrt(-7))(x)[y]/(E), exactly.

    Represent u+v*y by the pair (u,v).  Pair multiplication reduces y^2
    immediately using E, preventing the radical-expression expansion that
    made the previous generic two-variable calculation impractical.
    """
    cubic = x**3 + a2*x**2 + a4*x + a6
    linear = a1*x + a3

    def rat(expr):
        return sp.cancel(sp.together(expr))

    def add(U, V):
        return rat(U[0] + V[0]), rat(U[1] + V[1])

    def scale(c, U):
        return rat(c*U[0]), rat(c*U[1])

    def mul(U, V):
        # y^2 = cubic - linear*y on E.
        return (rat(U[0]*V[0] + U[1]*V[1]*cubic),
                rat(U[0]*V[1] + U[1]*V[0] - U[1]*V[1]*linear))

    d = x - xA
    t = 3*xA**2 + 2*a2*xA + a4 - a1*(-(a1*xA + a3)/2)
    Xpair = (rat(x + t/d), 0)
    Ypair = (rat(-t*(a1*d + (a1*xA + a3)/2)/d**2),
             rat(1 - t/d**2))
    X2, X3 = mul(Xpair, Xpair), None
    X3 = mul(X2, Xpair)
    Y2 = mul(Ypair, Ypair)

    Fpair = add(Y2, scale(a1*Xpair[0], Ypair))
    Fpair = add(Fpair, scale(a3, Ypair))
    Fpair = add(Fpair, scale(-1, X3))
    Fpair = add(Fpair, scale(-a2, X2))
    Fpair = add(Fpair, scale(-a4p, Xpair))
    Fpair = add(Fpair, (-a6p, 0))
    return Fpair == (0, 0)

# (a) rational kernel x=2 : descending isogeny (informational)
a4r, a6r, Xr, Yr, _ = velu_two_isogeny(sp.Integer(2))
check("velu_valid_rational_kernel", verify_isogeny(sp.Integer(2), a4r, a6r, Xr, Yr))
jr = j_of(a4r, a6r)[0]
check("rational_kernel_quotient_j_16581375", jr == 16581375,
      f"j(E/<(2,-1)>)={jr} = 255^3 (disc -28 class: descending isogeny, consistent)")

# (b) K-rational kernels: xA = (-5 +- sqrt(-7))/8 : horizontal
results = []
for sgn in (+1, -1):
    xA = Rational(-5, 8) + sgn*sqrt(-7)/8
    a4p, a6p, X, Y, yA = velu_two_isogeny(xA)
    ok_torsion = sp.simplify(2*yA + a1*xA + a3) == 0 and sp.simplify(4*xA**2 + 5*xA + 2) == 0
    ok_isog = verify_isogeny(xA, a4p, a6p, X, Y)
    jp, C4p, C6p, Dp = j_of(a4p, a6p)
    results.append((sgn, xA, a4p, a6p, jp, C4p, C6p))
    check(f"velu_valid_K_kernel_sign{sgn:+d}", ok_torsion and ok_isog)
    check(f"horizontal_quotient_j_minus3375_sign{sgn:+d}", sp.simplify(jp + 3375) == 0, f"j'={jp}")

# degree of the x-map is 2 (numerator deg 2 over denominator deg 1): certifies deg alpha-part
num, den = sp.fraction(sp.cancel(sp.together(results[0][3 - 3])))  # placeholder no-op
Xmap = x + (3*results[0][1]**2 + 2*a2*results[0][1] + a4 - a1*(-(a1*results[0][1] + a3)/2))/(x - results[0][1])
nX, dX = sp.fraction(sp.cancel(sp.together(Xmap)))
check("isogeny_degree_2", sp.degree(sp.Poly(sp.expand(nX), x)) == 2 and sp.degree(sp.Poly(sp.expand(dX), x)) == 1)

# ------------------------------------------ E' isomorphic to E over K itself?
# short models: Y^2 = X^3 - 27 c4 X - 54 c6. Same j != 0,1728 => twists;
# iso over K iff d = (A*B')/(A'*B) is a square in K (then u^2=d, u=u^3/u^2 in K).
A0, B0 = -27*c4, -54*c6
sgn, xA, a4p, a6p, jp, C4p, C6p = results[0]
Ap, Bp = sp.radsimp(-27*C4p), sp.radsimp(-54*C6p)
check("nonzero_c4_c6", A0 != 0 and B0 != 0 and sp.simplify(Ap) != 0 and sp.simplify(Bp) != 0)
d = sp.radsimp(sp.cancel((A0*Bp)/(Ap*B0)))
d = sp.expand(sp.radsimp(d))
# write d = e + f*sqrt(-7), solve (r + s*sqrt(-7))^2 = d over Q exactly
s7 = sqrt(-7)
e = sp.Rational(sp.expand(d).coeff(s7, 0))
fco = sp.Rational(sp.expand(d).coeff(s7, 1))
r = symbols('r')
sq_found = None
if fco == 0:
    # d rational: square in K iff d = r^2 or d = -7 s^2
    rr = sp.sqrt(e)
    if rr.is_rational:
        sq_found = rr
    else:
        ss = sp.sqrt(-e/7)
        if ss.is_rational:
            sq_found = ss*s7
else:
    quart = Poly(4*r**4 - 4*e*r**2 - 7*fco**2, r)
    for root in sp.roots(quart, r):
        if root.is_rational and root != 0:
            s_val = fco/(2*root)
            cand = root + s_val*s7
            if sp.simplify(sp.expand(cand**2 - d)) == 0:
                sq_found = cand
                break
check("twist_param_square_in_K", sq_found is not None,
      f"d={d}, sqrt(d)={sq_found} => alpha = iso . velu is defined over K")
if sq_found is not None:
    check("sqrt_check", sp.simplify(sp.expand(sq_found**2 - d)) == 0)

# ------------------------------------------------- norm-2 element => disc set
def form_represents_2(D):
    """Does the principal form of discriminant D (<0) represent 2 by a NON-integer
    element (b != 0)?  D=0,1 mod 4."""
    sols = []
    for b in range(1, 4):
        for a in range(-6, 7):
            if D % 4 == 0:
                n = a*a + (-D//4)*b*b
            else:
                n = a*a + a*b + ((1 - D)//4)*b*b
            if n == 2:
                sols.append((a, b))
    return len(sols) > 0

discs = [D for D in range(-3, -33, -1) if D % 4 in (0, 1) and form_represents_2(D)]
check("norm2_disc_enumeration", discs == [-4, -7, -8], f"discs with a norm-2 non-integer element: {discs}")

# ------------------------------------------------------------- a_p counting
def ap(p):
    """Exact trace of Frobenius via point count on y^2+xy = x^3-x^2-2x-1 (good p != 7)."""
    if p == 2:
        cnt = 0
        for X0 in range(2):
            for Y0 in range(2):
                if (Y0*Y0 + X0*Y0 - (X0**3 - X0**2 - 2*X0 - 1)) % 2 == 0:
                    cnt += 1
        return 2 + 1 - (cnt + 1)
    s = 0
    for X0 in range(p):
        g = (4*X0**3 - 3*X0**2 - 8*X0 - 4) % p
        if g == 0:
            continue
        ls = pow(g, (p - 1)//2, p)
        s += 1 if ls == 1 else -1
    return -s

a23 = ap(23)
check("a23_nonzero", a23 != 0, f"a_23 = {a23}")
check("a23_matches_norm_form", a23*a23 + 7*4 == 4*23 or (4*23 - a23*a23) % 7 == 0 and sp.sqrt((4*23 - a23*a23)//7).is_integer,
      f"4*23 - a23^2 = {4*23 - a23*a23} = 7*b^2")
# nonresidue certificates: 23 inert in Q(i) and Q(sqrt(-2))
check("minus1_nonresidue_mod23", pow(23 - 1, (23 - 1)//2, 23) == 23 - 1)
check("minus2_nonresidue_mod23", pow(23 - 2, (23 - 1)//2, 23) == 23 - 1)
check("minus7_residue_mod23", pow(23 - 7, (23 - 1)//2, 23) == 1)
print("[INFO] CM field cannot be Q(i) or Q(sqrt(-2)) (else 23 inert => supersingular => a_23=0, Deuring); so CM field = Q(sqrt(-7)).")

# maximality: no norm-2 element in Z[sqrt(-7)] (disc -28)
no28 = all(a*a + 7*b*b != 2 for a in range(-3, 4) for b in range(-2, 3))
check("norm2_absent_in_disc_minus28", no28, "=> End(E) = Z[(1+sqrt(-7))/2], the maximal order; disc -7")

# trace of alpha: disc Z[alpha] = t^2-8 = -7 => t = +-1; char poly mod 3 irreducible
F3 = sp.GF(3)
for t in (1, -1):
    pol = Poly(x**2 - t*x + 2, x, modulus=3)
    check(f"alpha_charpoly_mod3_irreducible_t{t:+d}", len(pol.factor_list()[1]) == 1 and pol.factor_list()[1][0][0].degree() == 2)

# supplementary: classical modular polynomial Phi_2 at (j,j) (memorized constants, informational)
J = -3375
phi2 = (J**3 + J**3 - J**2*J**2 + 1488*(J**2*J + J*J**2) - 162000*(J**2 + J**2)
        + 40773375*J*J + 8748000000*(J + J) - 157464000000000)
print(f"[INFO] Phi_2(-3375,-3375) = {phi2} (0 expected; supplementary only)")

print("CHECK1_ALL_PASSED" if PASS else "CHECK1_FAILED")
sys.exit(0 if PASS else 1)
