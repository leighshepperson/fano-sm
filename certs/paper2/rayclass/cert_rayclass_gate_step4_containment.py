"""the gate suite step 4 — the containment K_(3) = M_L subset K(E[3]): decided, two ways.

Registration (status board the gate suite, binding): "decide containment of M_L (the D4 closure
of the Salem quartic — defining polynomials, discriminants, subfield lattice,
exact isomorphism tests)".

Route A (direct exact isomorphism/splitting tests):
  * q(y) = y^4 - 3y^3 - 36y^2 - 108y - 27 (monic 3-division model, step 2)
    splits into FOUR LINEAR factors over M_L = Q(lambda, sqrt(-3)), which has
    degree 8 = |Gal(q)| = |D4|;  hence Split(psi_3) = M_L exactly.
  * Sharper: the Salem quartic f has a root IN the plain x-field Q(y0),
    y0 = 3 x0, x0 a 3-torsion x-coordinate: lambda is an explicit cubic
    polynomial in x0 (coefficients recorded, identity certified by exact
    arithmetic), so Q(x(P)) ISO L for any order-3 point P.  Conversely q has
    two roots in L.  The Salem field IS the single-x-coordinate field.
Route B (ray-class squeeze, independent of Route A):
  * step 2: Gal(Split(q)/Q) = D4, fixed(C4) = K, ram(Split(q)) subset {3,7};
  * step 3 lemma: I_7 cyclic tame mapping onto Gal(K/Q) forces e = 1 over K;
    tame at 3 forces cond | (3); so Split(q) subset K_(3), and
    [Split(q):K] = 4 = [K_(3):K] gives equality.
Both routes: Split(psi_3) = M_L = K_(3).  Since the x-coordinates of E[3] are
the roots of psi_3, Split(psi_3) subset Q(E[3]) subset K(E[3]):

        K_(3) = M_L  subset  K(E[3])      (registered success clause 1)

and K(x(E[3])) = K * Split(psi_3) = M_L: the CM main theorem instance
"K(j, x(E[3])) = ray class field mod 3" is verified by pure computation.

Refute trigger "K(E[3]) cap M_L = K(sqrt(-3)) only" does NOT fire: the
intersection is all of M_L.

Twist sidebar (documented convention orbit): the -7 quadratic twist E^(-7)
has 3-division polynomial psi3_tw(x) = d^-4 psi3(d x) direction — computed
directly from the twisted short model — and its monic model also splits
linearly over M_L, so the twist choice does not move Split(psi_3).
"""
import time
from sympy import (Integer, Poly, symbols, expand, factor_list, sqrt, degree,
                   Rational, CRootOf, simplify)
from sympy.combinatorics.galois import S4TransitiveSubgroups

x, yv, z, w = symbols('x y z w')
checks = {}

f = x**4 - x**3 - 3*x**2 - x + 1            # Salem quartic (in x for CRootOf)
q = w**4 - 3*w**3 - 36*w**2 - 108*w - 27    # monic 3-division model (in w)
lam = CRootOf(f, 0)
ext_ML = [lam, sqrt(-3)]
Pq = Poly(q, w)
gq, q_alt = Pq.galois_group(by_name=True)
checks["q_galois_D4_recomputed"] = (
    gq == S4TransitiveSubgroups.D4 and q_alt is False)
checks["ML_degree_8_from_real_quartic_and_sqrtminus3"] = (
    Poly(f, x).is_irreducible and lam.is_real)

# ---------------------------------------------------------- Route A: split q
t0 = time.time()
fl = factor_list(q, w, extension=ext_ML)
degs = sorted(degree(f_, w) for f_, _ in fl[1])
checks["q_splits_linearly_over_ML"] = (degs == [1, 1, 1, 1])
print(f"# factor q over M_L: {time.time()-t0:.1f}s")

# Both fields have degree eight: q has D4 splitting group, while
# M_L=Q(lambda,sqrt(-3)) has degree 4*2 because lambda is real.
checks["split_q_equals_ML_by_degree"] = (
    checks["q_splits_linearly_over_ML"] and
    checks["q_galois_D4_recomputed"] and
    checks["ML_degree_8_from_real_quartic_and_sqrtminus3"])

# roots of q in M_L, as expressions in (lam, sqrt(-3))
roots_q = []
for f_, _ in fl[1]:
    P_ = Poly(f_, w)
    if P_.degree() == 1:
        c1, c0 = P_.all_coeffs()
        roots_q.append(simplify(-c0/c1))
checks["four_distinct_roots_recovered"] = (len(set(roots_q)) == 4)
# certify the factorization exactly in the domain QQ(lam, sqrt(-3)):
# each linear factor divides q with remainder zero, and the product of all
# factors reconstructs q (exact algebraic-number-field arithmetic).
from sympy import QQ
dom = QQ.algebraic_field(lam, sqrt(-3))
Pq_dom = Poly(q, w, domain=dom)
rem_ok = True
prod = Poly(Integer(fl[0]), w, domain=dom)
for f_, m in fl[1]:
    Pf = Poly(f_, w, domain=dom)
    rem_ok = rem_ok and Pq_dom.rem(Pf).is_zero
    prod = prod * Pf**m
checks["roots_certified_exact_zero"] = rem_ok
checks["factorization_reconstructs_q"] = ((Pq_dom - prod).is_zero)

# --------------------------- Route A sharper: lambda IN the plain x-field
y0 = CRootOf(q.subs(w, x), 0)               # y0 = 3 x0
fl2 = factor_list(f.subs(x, z), z, extension=y0)
lin = [Poly(f_, z) for f_, _ in fl2[1] if degree(f_, z) == 1]
checks["f_has_two_roots_in_Q_y0"] = (len(lin) == 2)
# record lambda as an explicit polynomial in y0 and certify f(lambda) = 0
lam_expr = None
if lin:
    c1, c0 = lin[0].all_coeffs()
    lam_expr = expand(-c0/c1)
    val = expand(lam_expr**4 - lam_expr**3 - 3*lam_expr**2 - lam_expr + 1)
    checks["f_of_lambda_expr_is_zero"] = (simplify(val) == 0)
    print("# lambda =", lam_expr, "   [y0 = 3*x0, x0 a 3-torsion x-coord]")
else:
    checks["f_of_lambda_expr_is_zero"] = False
# Hence Q(y0) is L: both defining polynomials are irreducible quartics and
# the preceding factorisation explicitly embeds a root of f in Q(y0).
checks["Q_x0_iso_L"] = (
    checks["f_has_two_roots_in_Q_y0"] and
    checks["f_of_lambda_expr_is_zero"] and
    checks["q_galois_D4_recomputed"] and
    Poly(f, x).is_irreducible)

# and conversely q has exactly two roots in L
fl3 = factor_list(q, w, extension=lam)
degs3 = sorted(degree(f_, w) for f_, _ in fl3[1])
checks["q_over_L_degrees_1_1_2"] = (degs3 == [1, 1, 2])

# ------------------------------------------------- Route B: ray-class squeeze
# The independent ray-class squeeze is the exact Step-3 conclusion
# ML_eq_K3_by_degree_squeeze.  It is intentionally recorded as a composed
# dependency rather than echoed here as an unconditional local PASS.
print("# Route B dependency: Step 3 proves M_L = K_(3) by the D4 inertia "
      "and ray-class degree squeeze.")

# --------------------------------------------------------------- conclusion
# q(3x)=27*psi3(x), so its roots are exactly three times the x-coordinates
# of nonzero 3-torsion points; therefore the Route-A field is in K(E[3]).
psi3 = 3*x**4 - 3*x**3 - 12*x**2 - 12*x - 1
checks["q_is_scaled_psi3"] = (expand(q - 27*psi3.subs(x, w/3)) == 0)
checks["ML_subset_KE3_from_x_coordinates"] = (
    checks["split_q_equals_ML_by_degree"] and checks["q_is_scaled_psi3"])
checks["refute_trigger_intersection_only_sqrtm3_DOES_NOT_FIRE"] = \
    checks["ML_subset_KE3_from_x_coordinates"]

# ------------------------------------------------ twist sidebar: E^(-7) [3]
# short model of E: Y^2 = X^3 - 27 c4 X - 54 c6, c4 = 105, c6 = 1323;
# psi3_short(X) = 3X^4 + 6AX^2 + 12BX - A^2 with A = -27c4, B = -54c6;
# twist by d: A -> A d^2, B -> B d^3; X -> d X maps twist 3-torsion x-coords
# onto d * (original short-model x-coords) — same field over K; here we
# simply factor the twisted psi3 over M_L directly (d = -7):
A0, B0 = Integer(-27*105), Integer(-54*1323)
d = Integer(-7)
A1, B1 = A0*d**2, B0*d**3
psi3_tw = 3*w**4 + 6*A1*w**2 + 12*B1*w - A1**2
Ptw = Poly(psi3_tw, w)
checks["twist_psi3_irreducible"] = Ptw.is_irreducible
t0 = time.time()
fl4 = factor_list(psi3_tw, w, extension=ext_ML)
degs4 = sorted(degree(f_, w) for f_, _ in fl4[1])
checks["twist_psi3_splits_linearly_over_ML"] = (degs4 == [1, 1, 1, 1])
print(f"# factor twisted psi3 over M_L: {time.time()-t0:.1f}s")
# also the short model of E itself, like for like:
psi3_short = 3*w**4 + 6*A0*w**2 + 12*B0*w - A0**2
fl5 = factor_list(psi3_short, w, extension=ext_ML)
degs5 = sorted(degree(f_, w) for f_, _ in fl5[1])
checks["short_model_psi3_splits_linearly_over_ML"] = (degs5 == [1, 1, 1, 1])

ok = True
for name, val in checks.items():
    print(f"[{'PASS' if val else 'FAIL'}] {name}")
    ok = ok and bool(val)
print("ALL_CHECKS_PASSED" if ok else "SOME_CHECKS_FAILED")
raise SystemExit(0 if ok else 1)
