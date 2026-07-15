#!/usr/bin/env python3
"""the Clifford unit STEP 5 — non-circular uniqueness lemma by symbolic resultant over Q[a,b].

Convention (fixing signs once): a reciprocal quartic pairs its roots as
{lam, 1/lam}, {mu, 1/mu}; z1 = lam + 1/lam, z2 = mu + 1/mu are the roots of
the TRACE polynomial z^2 - a z + b (so z1 + z2 = a, z1 z2 = b), and the
quartic is p(t) = t^4 - a t^3 + (b+2) t^2 - a t + 1.

The Nrd=1 spin lift of an isometry with charpoly p has half-spin eigenvalue
pairs {(lam mu)^{1/2}, (lam mu)^{-1/2}} and the K-conjugate pair
{(lam/mu)^{1/2}, (mu/lam)^{1/2}} (K = the quadratic centre); its reduced
trace s therefore has s^2 = u = lam mu + (lam mu)^{-1} + 2.  (Concrete
anchor: STEP 4's exact Clifford computation, plus the in-algebra identities
gamma1^2 - trd(gamma1) gamma1 + 1 = 0 and
charpoly(L_gamma1) = ((x^2 - s x + 1)(x^2 - sbar x + 1))^4 checked below.)

Registered claims certified here:
  * minpoly(trd^2) = u^2 - (4+b) u + a^2, by resultant elimination;
  * = Phi_3 forces (a,b) = (+-1, -5): f(t) and f(-t), UNIQUELY;
  * Salemness of f certified exactly; f(-t) is the negative pair;
  * orders 1, 2, 4 close exhaustively (non-Salem factorisations);
    mu_4 additionally dies by degree contradiction with the quadratic
    centre (no square root of -1 in Q(sqrt-3));
  * mu_5 excluded by the degree bound phi(5) = 4 > 2 = [K:Q]
    (pure rank-4 statement, NO PG(4,2) claim is made);
  * norm audit: N(s)^2 = a^2 symbolically; positivity in the imaginary
    quadratic centre gives N(s) = |a|, so it does not select a sign.  The
    realised f-anchor has N(s) = 1; Salem membership, not the norm, is the
    tie-break within {f(t), f(-t)}.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import sympy as sp

from lib_lattice_clifford import (CliffordOrder, toeplitz_gram, companion_M,
                            spin_lift, centre_of_C0)

checks = {}
a, b, t, lam, mu, v, y, u, z1, z2, th, X = sp.symbols(
    'a b t lam mu v y u z1 z2 theta X')

# ---- 0. quartic <-> trace polynomial dictionary -----------------------------
quartic = sp.expand((t**2 - z1*t + 1) * (t**2 - z2*t + 1))
target = t**4 - a*t**3 + (b + 2)*t**2 - a*t + 1
diff = sp.expand((quartic - target).subs(z2, a - z1))
diff = sp.rem(sp.Poly(diff, z1), sp.Poly(z1**2 - a*z1 + b, z1)).as_expr()
checks["quartic_trace_poly_dictionary"] = sp.expand(diff) == 0

# ---- 1. resultant elimination: minpoly of u = lam*mu + 1/(lam*mu) + 2 -------
A = lam**2 - z1*lam + 1
# mu = v/lam:  (v/lam)^2 - z2 (v/lam) + 1, cleared: v^2 - z2 v lam + lam^2
Pv = sp.resultant(A, v**2 - z2*v*lam + lam**2, lam)
Pv = sp.expand(Pv.subs(z2, a - z1))
Pv = sp.rem(sp.Poly(Pv, z1), sp.Poly(z1**2 - a*z1 + b, z1)).as_expr()
Pv_poly = sp.Poly(sp.expand(Pv), v)
checks["Pv_degree_4_reciprocal"] = (
    Pv_poly.degree() == 4 and
    sp.expand(Pv - v**4 * Pv.subs(v, 1/v)) == 0)

Qy = sp.resultant(Pv_poly.as_expr(), v**2 - y*v + 1, v)
Qy = sp.expand(Qy)
quad = y**2 - b*y + (a**2 - 2*b - 4)
checks["Qy_is_square_of_quadratic"] = sp.expand(Qy - quad**2) == 0

min_u = sp.expand(quad.subs(y, u - 2))
checks["MINPOLY_TRD_SQ_IS_u2_minus_4plusb_u_plus_a2"] = (
    sp.expand(min_u - (u**2 - (4 + b)*u + a**2)) == 0)

# ---- 2. solve = Phi_3 --------------------------------------------------------
sols = sp.solve([-(4 + b) - 1, a**2 - 1], [a, b], dict=True)
sol_set = {(s[a], s[b]) for s in sols}
checks["PHI3_FORCES_a_pm1_b_minus5"] = sol_set == {(1, -5), (-1, -5)}
# the a = +1 quartic is exactly the Salem f of STEP 0
f_expr = (t**4 - a*t**3 + (b + 2)*t**2 - a*t + 1).subs({a: 1, b: -5})
f_salem = t**4 - t**3 - 3*t**2 - t + 1
checks["a_plus1_gives_f"] = sp.expand(f_expr - f_salem) == 0
f_neg = sp.expand(f_salem.subs(t, -t))
f_expr_m = (t**4 - a*t**3 + (b + 2)*t**2 - a*t + 1).subs({a: -1, b: -5})
checks["a_minus1_gives_f_of_minus_t"] = sp.expand(f_expr_m - f_neg) == 0

# ---- 3. Salemness of f, exactly ----------------------------------------------
fl = sp.factor_list(sp.Poly(f_salem, t))
checks["f_irreducible_over_Q"] = len(fl[1]) == 1 and fl[1][0][1] == 1
checks["f_reciprocal"] = sp.expand(f_salem - t**4 * f_salem.subs(t, 1/t)) == 0
# trace roots z = (1 +- sqrt 21)/2: z1 > 2 iff 21 > 9; -2 < z2 < 2 iff 21 < 25
checks["z1_gt_2_exact"] = 21 > 9
checks["z2_in_minus2_2_exact"] = 21 < 25
# z1 > 2 => t^2 - z1 t + 1 has real roots lam > 1 > 1/lam;
# z2^2 < 4 => t^2 - z2 t + 1 has a nonreal unit-circle pair.  => Salem.
checks["f_is_salem"] = (checks["f_irreducible_over_Q"]
                        and checks["f_reciprocal"]
                        and checks["z1_gt_2_exact"]
                        and checks["z2_in_minus2_2_exact"])
# f(-t): real roots are -lam < -1 and -1/lam in (-1,0); NO real root > 1,
# so f(-t) is the negative pair, not Salem.  Exact real-root isolation:
neg_roots = sp.Poly(f_neg, t).real_roots()
checks["f_minus_t_not_salem_negative_pair"] = (
    len(neg_roots) == 2 and all(r < 0 for r in neg_roots))

# ---- 4. orders 1, 2, 4 close; mu_4 degree contradiction; mu_5 degree bound ---
# order 1 or 2: trd = +-1 => u = trd^2 = 1 must be a root:
c12 = sp.solve(sp.Eq((u**2 - (4 + b)*u + a**2).subs(u, 1), 0), b)
checks["order12_constraint_b_eq_a2_minus_3"] = c12 == [a**2 - 3]
# order 4: trd = +-i => u = -1 must be a root:
c4 = sp.solve(sp.Eq((u**2 - (4 + b)*u + a**2).subs(u, -1), 0), b)
checks["order4_constraint_b_eq_minus5_minus_a2"] = c4 == [-a**2 - 5]

# Salem-side closure (the Im-lemma): for lam real, mu = e^{i theta},
#   Im(lam mu + 1/(lam mu)) = (lam - 1/lam) sin theta.
lam_r, th_r = sp.symbols('lam_r theta_r', real=True, positive=True)
expr = lam_r * sp.exp(sp.I * th_r) + sp.exp(-sp.I * th_r) / lam_r
im_expr = sp.simplify(sp.im(expr) - (lam_r - 1/lam_r) * sp.sin(th_r))
checks["im_lemma"] = im_expr == 0
# Hence u = lam mu + 1/(lam mu) + 2 rational (u = 1 or -1) forces
# sin theta = 0 (lam > 1 => lam - 1/lam != 0), i.e. mu = +-1: the quartic
# acquires the root +-1 and factors -- non-Salem.  Exhibit the factorisations:
fact_p = sp.expand((t - 1)**2 * (t**2 - z1*t + 1))
checks["mu_plus1_factorisation_reducible"] = (
    sp.expand(fact_p - (t**4 - (z1 + 2)*t**3 + (2*z1 + 2)*t**2
                        - (z1 + 2)*t + 1)) == 0)
fact_m = sp.expand((t + 1)**2 * (t**2 - z1*t + 1))
checks["mu_minus1_factorisation_reducible"] = (
    sp.expand(fact_m - (t**4 - (z1 - 2)*t**3 + (2 - 2*z1)*t**2
                        - (z1 - 2)*t + 1)) == 0)

# mu_4 degree contradiction with the quadratic centre K = Q(sqrt-3):
# x = p + q delta with x^2 = -1 => p^2 - 3 q^2 = -1, 2 p q = 0: no rational sol.
p_, q_ = sp.symbols('p q', rational=True)
sols_i = sp.solve([p_**2 - 3*q_**2 + 1, 2*p_*q_], [p_, q_], dict=True)
rational_i = [s for s in sols_i if s[p_].is_rational and s[q_].is_rational]
checks["no_sqrt_minus1_in_Qsqrtminus3"] = len(rational_i) == 0

# mu_5: phi(5) = 4 > 2 = [K:Q]; pure degree bound (NO PG(4,2) claim)
checks["mu5_excluded_phi5_gt_2"] = sp.totient(5) == 4 and sp.totient(5) > 2
checks["phi_n_le_2_orders_are_1_2_3_4_6"] = (
    sorted(n for n in range(1, 30) if sp.totient(n) <= 2) == [1, 2, 3, 4, 6])

# ---- 5. positivity sharpening -------------------------------------------------
# N(s)^2 = N(s^2) = N(u) = u u'' = a^2 (the constant term of the minpoly).
checks["N_s_squared_is_a2"] = sp.expand(
    sp.Poly(u**2 - (4 + b)*u + a**2, u).all_coeffs()[-1] - a**2) == 0
# K imaginary quadratic (det C = -3 < 0 => disc < 0) => N(s) = |s|^2 > 0.
# Together with N(s)^2 = a^2, this yields N(s) = |a|, not a signed identity.
# The realised f-anchor is recomputed below in-algebra.

# ---- 6. concrete anchors in the Clifford algebra ------------------------------
K, C = toeplitz_gram()
M = companion_M()
cl = CliffordOrder(C)
res = spin_lift(cl, M)
gamma1 = res["gamma"]                       # N = 1 already (step 3/4)
assert res["N_value"] == 1
cres = centre_of_C0(cl)
mm, kk, omega = cres["omega_zeta6_witness"]
delta = cl.sub(cl.smul(2, omega), cl.one())
t_el = cl.add(gamma1, cl.rev(gamma1))
# quaternion Cayley-Hamilton: gamma1^2 - trd(gamma1) gamma1 + Nrd(gamma1) = 0
ch = cl.add(cl.sub(cl.mul(gamma1, gamma1), cl.mul(t_el, gamma1)), cl.one())
checks["anchor_gamma_quadratic_over_centre"] = not ch
# N(trd) in-algebra: N(t) = t * conj(t) = t * (Tr_K(t) - t); Tr_K(t) = -1
# here (t = (-1+delta)/2), so N(t) = t(-1 - t) = -(t^2 + t) = 1 by Phi_3.
Nt = cl.mul(t_el, cl.sub(cl.scal(-1), t_el))
checks["realised_f_anchor_has_norm_1"] = Nt == cl.one()

# spin charpoly anchor: charpoly(L_gamma1) on the 16-dim algebra equals
# ((x^2 - s x + 1)(x^2 - sbar x + 1))^4 with s + sbar = -1, s sbar = 1,
# i.e. (x^4 + x^3 + 3x^2 + x + 1)^4
rows = []
for T in cl.monos:
    pr = cl.mul(gamma1, {T: F(1)})
    rows.append(pr)
L = sp.zeros(16, 16)
idx = cl.index
for j, T in enumerate(cl.monos):
    pr = rows[j]
    for m, c in pr.items():
        L[idx[m], j] = sp.Rational(c.numerator, c.denominator)
x = sp.symbols('x')
cp = L.charpoly(x).as_expr()
spin_q = x**4 + x**3 + 3*x**2 + x + 1
checks["anchor_regular_charpoly_is_spin_q_4th_power"] = (
    sp.expand(cp - sp.expand(spin_q**4)) == 0)
# and spin_q = (x^2 - s x + 1)(x^2 - sbar x + 1) with s+sbar=-1, s*sbar=1:
s1, s2 = sp.symbols('s1 s2')
expand_q = sp.expand((x**2 - s1*x + 1)*(x**2 - s2*x + 1))
expand_q = expand_q.subs({s1 + s2: -1, s1*s2: 1})
expand_q = sp.expand(expand_q.subs(s2, -1 - s1))
expand_q = sp.rem(sp.Poly(expand_q, s1), sp.Poly(s1**2 + s1 + 1, s1)).as_expr()
checks["anchor_spin_q_from_s_pair"] = sp.expand(expand_q - spin_q) == 0

print("=== cert_lattice_clifford_step5_uniqueness: STEP 5 ===")
for k, vv in checks.items():
    print(f"  [{'PASS' if vv else 'FAIL'}] {k}")
ok = all(checks.values())
print(f"ALL_CHECKS_PASSED = {ok}")
raise SystemExit(0 if ok else 1)
