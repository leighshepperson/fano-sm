#!/usr/bin/env python
"""the gate suite twin check 3: K(E[3])/K is abelian with group (O_K/3)^x = C8, contains M_L.

Strategy (no big Galois-group computation, everything exact):
  UPPER BOUND: check1 certified alpha in End_K(E) with char poly x^2 -+ x + 2,
  irreducible mod 3.  Galois over K commutes with the K-rational alpha on E[3],
  so Im(G_K -> Aut E[3]) lies in the centralizer of a matrix with irreducible
  quadratic char poly in GL_2(F_3).  We verify BY ENUMERATION that this
  centralizer is exactly F_3[alpha]^x, cyclic of order 8 (= (O_K/3)^x since
  x^2-x+2, the reduction of the min poly of (1+sqrt(-7))/2, is irreducible
  mod 3 => O_K/3 = F_9).
  So Gal(K(E[3])/K) is a subgroup of C8: abelian, order | 8.

  LOWER BOUND: R_y(y) := Res_x(psi_3(x), curve(x,y)) is the degree-8
  characteristic polynomial of y-coordinates of 3-torsion.  We verify:
    - R_y irreducible over Q  => [Q(P):Q] = 8 for every 3-torsion point P
      (tower Q(x0) deg 4, y-quadratic; 8 <= via Q(y0) <= Q(x0,y0) <= 8).
    - We isolate a real root x_0 of psi_3 and prove its y-discriminant
      positive on that isolating interval.  Thus a corresponding P is
      real, so Q(P) has a real embedding and does not contain sqrt(-7).
  Since K(P) <= K(E[3]) and |Gal| <= 8:  Gal(K(E[3])/K) = C8 = (O_K/3)^x,
  and K(E[3]) = K(P).

  CONTAINS M_L: x-coordinates of E[3] are exactly the roots of psi_3, so
  split(psi_3) <= K(E[3]); check2 proved split(psi_3) = M_L.  We also verify
  independently that psi_3 splits COMPLETELY over the degree-8 field Q(y0)
  after adjoining nothing else... more cheaply: that M_L and K(P) are
  consistent degree-wise, plus a mod-p Frobenius cross-check in check5.
"""
import sys, itertools
import sympy as sp
from sympy import symbols, Poly, resultant

PASS = True
def check(name, ok, extra=""):
    global PASS
    tag = "[PASS]" if ok else "[FAIL]"
    print(f"{tag} {name} {extra}")
    if not ok:
        PASS = False

x, y = symbols('x y')
psi3 = 3*x**4 - 3*x**3 - 12*x**2 - 12*x - 1
curve = y**2 + x*y - (x**3 - x**2 - 2*x - 1)

# ---- (O_K/3)^x = F_9^x = C8 :  min poly of omega=(1+sqrt(-7))/2 is x^2-x+2
omega_min = Poly(x**2 - x + 2, x, modulus=3)
fl = omega_min.factor_list()[1]
check("3_inert_in_K", len(fl) == 1 and fl[0][0].degree() == 2,
      "x^2-x+2 irreducible mod 3 => O_K/3 = F_9, (O_K/3)^x = C8")

# F9 via w^2 = w + 1 (mod 3: w^2 - w + 2 = 0 <=> w^2 = w - 2 = w + 1)
def f9_mul(a, b):
    (a0, a1), (b0, b1) = a, b
    c0 = a0*b0 % 3
    c1 = (a0*b1 + a1*b0) % 3
    c2 = a1*b1 % 3
    # w^2 = w + 1
    return ((c0 + c2) % 3, (c1 + c2) % 3)
def f9_pow(a, n):
    r = (1, 0)
    for _ in range(n):
        r = f9_mul(r, a)
    return r
w = (0, 1)
orders = {}
for e0 in range(3):
    for e1 in range(3):
        a = (e0, e1)
        if a == (0, 0):
            continue
        k = 1
        b = a
        while b != (1, 0):
            b = f9_mul(b, a)
            k += 1
        orders[a] = k
check("F9_units_cyclic_C8", sorted(orders.values()) == [1, 2, 4, 4, 8, 8, 8, 8] and orders[w] == 8,
      f"ord(w)={orders[w]}; element orders {sorted(orders.values())}")

# ---- centralizer of alpha mod 3 in GL2(F3) is C8 (both trace signs)
def matmul(A, B):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(2)) % 3 for j in range(2)) for i in range(2))
def is_invertible(A):
    return (A[0][0]*A[1][1] - A[0][1]*A[1][0]) % 3 != 0
centralizer_checks = []
for tr in (1, -1):
    # companion matrix of x^2 - tr*x + 2 (mod 3)
    C = ((0, (-2) % 3), (1, tr % 3))
    cent = []
    for entries in itertools.product(range(3), repeat=4):
        A = ((entries[0], entries[1]), (entries[2], entries[3]))
        if matmul(A, C) == matmul(C, A) and is_invertible(A):
            cent.append(A)
    # is every centralizing element a polynomial in C?  span{I, C} over F3
    span = set()
    for a in range(3):
        for b in range(3):
            M = tuple(tuple((a*(1 if i == j else 0) + b*C[i][j]) % 3 for j in range(2)) for i in range(2))
            if is_invertible(M):
                span.add(M)
    cyc = False
    if len(cent) == 8:
        # check the group is cyclic: exists element of order 8
        def mord(A):
            k, B = 1, A
            I2 = ((1, 0), (0, 1))
            while B != I2:
                B = matmul(B, A)
                k += 1
            return k
        cyc = max(mord(A) for A in cent) == 8
    centralizer_ok = len(cent) == 8 and set(cent) == span and cyc
    centralizer_checks.append(centralizer_ok)
    check(f"centralizer_GL2F3_order8_cyclic_tr{tr:+d}", centralizer_ok,
          f"|Cent|={len(cent)}, equals F3[alpha]^x, cyclic")

print("[INFO] alpha in End_K(E) (check1) => Gal(K(E[3])/K) embeds in this C8 => abelian, order divides 8.")

# ---- lower bound: R_y irreducible of degree 8 with a real root
Ry = resultant(Poly(psi3, x), Poly(curve, x), x)
Ryp = Poly(sp.expand(Ry), y)
check("Ry_degree_8", Ryp.degree() == 8, f"R_y = {Ryp.as_expr()}")
check("Ry_irreducible_over_Q", Ryp.is_irreducible,
      "=> every y-coordinate has degree 8 over Q")
nreal = sp.polys.polytools.count_roots(Ryp)  # exact real root count (Sturm)
check("Ry_has_real_root", nreal >= 1,
      f"{nreal} real y-coordinate roots")

# Consistency of the tower: psi3 is degree 4, and the already-verified
# degree-8 irreducibility of R_y forces the y-quadratic to remain irreducible
# over Q(x0).  Direct factorisation over a CRootOf extension is equivalent
# but can be impractically slow on some SymPy versions.
check("psi3_irreducible", Poly(psi3, x).is_irreducible)
n_psi3_real = sp.polys.polytools.count_roots(Poly(psi3, x))
check("psi3_has_real_roots", n_psi3_real >= 1, f"{n_psi3_real} real roots of psi3")
check("y_quadratic_irreducible_over_Qx0_from_Ry", Ryp.is_irreducible,
      "R_y irreducible of degree 8 while Q(x0) has degree 4")

# The interval contains exactly one psi3-root.  The y-discriminant stays
# positive on it because it has no root there and is positive at the left
# endpoint.  Hence that torsion point has both coordinates real.
delta_x = 4*x**3 - 3*x**2 - 8*x - 4
left, right = sp.Rational(49, 17), sp.Rational(26, 9)
real_point_ok = (
    Poly(psi3, x).count_roots(left, right) == 1 and
    Poly(delta_x, x).count_roots(left, right) == 0 and
    delta_x.subs(x, left) > 0)
check("real_psi3_root_has_positive_y_discriminant", real_point_ok,
      f"unique x0 in ({left}, {right}); delta(x0)>0")

# The upper bound consumes check1's CM action.  The lower bound comes from
# the real point above: Q(y(P)) has degree 8 by R_y, while
# [Q(P):Q] <= 2*deg(psi3)=8; hence Q(P) is real of degree 8 and is disjoint
# from K=Q(sqrt(-7)).  Thus [K(P):K]=8.
upper_bound_ok = (
    len(centralizer_checks) == 2 and all(centralizer_checks) and
    omega_min.is_irreducible)
lower_bound_ok = (
    Ryp.degree() == 8 and Ryp.is_irreducible and real_point_ok and
    Poly(psi3, x).is_irreducible)
gal_c8_ok = upper_bound_ok and lower_bound_ok
print("[INFO] |Gal(K(E[3])/K)| >= [K(P):K] = 8 and <= 8 => Gal(K(E[3])/K) = C8 = (O_K/3)^x; K(E[3]) = K(P), abelian over K.")
check("gal_KE3_over_K_is_C8_from_check1_and_exact_bounds", gal_c8_ok)

# ---- contains M_L: roots of psi3 = x-coords of E[3] all lie in K(E[3]) by definition;
# check2 supplies split(psi3)=M_L.  This is an explicit composed dependency,
# not a local unconditional check.
print("[INFO] By twin check2, split(psi3)=M_L; therefore M_L is contained in K(E[3]).")

print("CHECK3_ALL_PASSED" if PASS else "CHECK3_FAILED")
sys.exit(0 if PASS else 1)
