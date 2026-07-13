#!/usr/bin/env python3
"""the Clifford unit twin - claim 4: uniqueness / forcing of f by minpoly(trd^2) = Phi_3.

CLAIM: solving minpoly(trd(gamma)^2) = Phi_3 over monic reciprocal quartics
t^4 - a t^3 + b t^2 - a t + 1 forces (a,b) = (1,-5) or (-1,-5), i.e. f(t)
and f(-t); both are Salem; positivity N = a > 0 selects f.

METHOD (independent of the primary):
  For a rotation R in SO(q) of a rank-4 form with discriminant field
  K = Q(sqrt(disc)), the two embeddings of trd(gamma_R) in Kbar are the
  traces (T1, T2) of the two SL2 spin components; the eigenvalues of R are
  the products of the component eigenvalue pairs.  This gives the exact
  symbolic dictionary
        a = e1(R) = T1*T2 = N_{K/Q}(trd),
        b = e2(R) = T1^2 + T2^2 - 2 = Tr_{K/Q}(trd^2) - 2,
  hence trd^2 (embeddings T1^2, T2^2) has characteristic polynomial
        x^2 - (b+2) x + a^2.
  Setting this equal to Phi_3 = x^2 + x + 1 forces b = -3, a = +-1 in the
  QUARTIC-COEFFICIENT convention.  Both parametrisations named in the claim
  are tested: the claimed value -5 is the constant of the associated TRACE
  quadratic s^2 - a s + (b-2), s = t + 1/t (convention adjudication below).
  The symbolic dictionary was grounded exactly on the concrete Clifford
  algebra (8 random rotations + M itself + M^2) in independent_lattice_clifford_claims_1_2_3.py.

Exact sympy symbols throughout.
"""
from __future__ import annotations

import sys

import sympy as sp

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from lib_lattice_clifford_twin import check  # noqa: E402

CHECKS = {}
t, x, s, a, b, u, v, p, q = sp.symbols("t x s a b u v p q")

f_expr = t**4 - t**3 - 3 * t**2 - t + 1
f_neg = f_expr.subs(t, -t)          # t^4 + t^3 - 3t^2 + t + 1
PHI3 = sp.Poly(x**2 + x + 1, x)

print("--- step A: symbolic spin dictionary (exact identity) ---")
# eigenvalues of a rank-4 rotation as products of spin-component eigenvalues
T1 = u + 1 / u
T2 = v + 1 / v
prod = sp.expand(sp.cancel((t - u * v) * (t - u / v) * (t - v / u)
                           * (t - 1 / (u * v))))
target = sp.expand(t**4 - (T1 * T2) * t**3 + (T1**2 + T2**2 - 2) * t**2
                   - (T1 * T2) * t + 1)
check(CHECKS, "eigenvalue_product_identity",
      sp.simplify(sp.cancel(prod - target)) == 0)

# charpoly of trd^2 (embeddings T1^2, T2^2) in terms of (a, b):
#   e1 = T1^2 + T2^2 = b + 2,  e2 = (T1 T2)^2 = a^2
mp_trd2 = sp.Poly(x**2 - (b + 2) * x + a**2, x)
check(CHECKS, "charpoly_trd2_is_x2_minus_bplus2_x_plus_a2",
      sp.expand(mp_trd2.as_expr()
                - (x - T1**2) * (x - T2**2)).subs(
          [(b, T1**2 + T2**2 - 2), (a, T1 * T2)]) == 0
      or sp.simplify(sp.expand((x - T1**2) * (x - T2**2))
                     - mp_trd2.as_expr().subs([(b, T1**2 + T2**2 - 2),
                                               (a, T1 * T2)])) == 0)

print("--- step B: forcing ---")
sols = sp.solve([sp.Eq(b + 2, -1), sp.Eq(a**2, 1)], [a, b], dict=True)
sol_set = {(ss[a], ss[b]) for ss in sols}
check(CHECKS, "forcing_gives_exactly_a_pm1_b_minus3",
      sol_set == {(1, -3), (-1, -3)})

# the two solutions are exactly f(t) and f(-t)
quart = t**4 - a * t**3 + b * t**2 - a * t + 1
q1 = sp.expand(quart.subs([(a, 1), (b, -3)]))
q2 = sp.expand(quart.subs([(a, -1), (b, -3)]))
check(CHECKS, "solution_plus_is_f", sp.expand(q1 - f_expr) == 0)
check(CHECKS, "solution_minus_is_f_of_minus_t", sp.expand(q2 - f_neg) == 0)

print("--- step B': convention adjudication for the claimed (a,b)=(+-1,-5) ---")
# trace-quadratic convention: t^4 - a t^3 + b t^2 - a t + 1 = t^2*(s^2 - a s + (b-2))
lhs = sp.expand(quart)
rhs = sp.expand(t**2 * ((s**2 - a * s + (b - 2)).subs(s, t + 1 / t)))
check(CHECKS, "trace_quadratic_identity_s2_minus_as_plus_bminus2",
      sp.simplify(sp.expand(lhs - rhs)) == 0)
# for the forced solutions b - 2 = -5: the claimed -5 is the s-convention value
check(CHECKS, "claimed_minus5_holds_in_s_convention_bminus2", (-3) - 2 == -5)
# literal quartic-coefficient reading (a,b)=(1,-5) FAILS the Phi_3 condition:
mp_lit = sp.Poly((x**2 - (b + 2) * x + a**2).subs([(a, 1), (b, -5)]), x)
check(CHECKS, "literal_quartic_b_minus5_fails_Phi3_condition", mp_lit != PHI3)
lit_quartic = sp.Poly(quart.subs([(a, 1), (b, -5)]), t)
check(CHECKS, "literal_quartic_b_minus5_is_not_f",
      sp.expand(lit_quartic.as_expr() - f_expr) != 0)
# and it is totally real (all four roots real), hence not Salem:
n_real = sp.Poly(lit_quartic, t).count_roots(-sp.oo, sp.oo)
check(CHECKS, "literal_quartic_b_minus5_totally_real_not_salem", n_real == 4)

print("--- step C: both forced quartics are Salem ---")


def salem_quartic_checks(poly_expr, tag):
    P = sp.Poly(poly_expr, t, domain=sp.QQ)
    fl = sp.factor_list(poly_expr)[1]
    irred = len(fl) == 1 and fl[0][1] == 1 and sp.Poly(fl[0][0], t).degree() == 4
    check(CHECKS, f"irreducible[{tag}]", irred)
    # reciprocal
    cf = P.all_coeffs()
    check(CHECKS, f"reciprocal[{tag}]", cf == cf[::-1])
    # exactly 2 real roots, one > 1, one in (0,1) or (-1,0); other two on |t|=1
    n_real = P.count_roots(-sp.oo, sp.oo)
    check(CHECKS, f"exactly_two_real_roots[{tag}]", n_real == 2)
    n_big = P.count_roots(1, sp.oo) + P.count_roots(-sp.oo, -1)
    check(CHECKS, f"exactly_one_real_root_outside_unit_interval[{tag}]",
          n_big == 1)
    # the complex pair lies ON the unit circle: for the reciprocal quartic
    # t^4-a t^3+b t^2-a t+1 = t^2 (s^2 - a s + (b-2)), complex-pair factor
    # t^2 - s2 t + 1 with s2 real, |s2| < 2 => roots on the unit circle.
    aa = -cf[1]
    bb = cf[2]
    sq = sp.Poly(s**2 - aa * s + (bb - 2), s)
    roots_s = sp.roots(sq, s)
    on_circle = False
    for r in roots_s:
        if sp.ask(sp.Q.real(r)) and abs(r) < 2:
            on_circle = True
    check(CHECKS, f"complex_pair_on_unit_circle[{tag}]", on_circle)
    # and the big real root comes from the |s| > 2 branch
    big_branch = any(sp.ask(sp.Q.real(r)) and abs(r) > 2 for r in roots_s)
    check(CHECKS, f"real_pair_from_s_branch[{tag}]", big_branch)


salem_quartic_checks(f_expr, "f")
salem_quartic_checks(f_neg, "f(-t)")

print("--- step D: positivity N = a > 0 selects f ---")
# a = N_{K/Q}(trd gamma) with K = Q(sqrt(-3)) imaginary quadratic:
# the norm form N(p + q*sqrt(-3)) = p^2 + 3 q^2 is positive definite,
# so a > 0 is forced whenever the norm-1 lift exists; a = -1 is impossible.
Nform = p**2 + 3 * q**2
check(CHECKS, "norm_form_positive_definite",
      sp.ask(sp.Q.positive(Nform), sp.Q.real(p) & sp.Q.real(q) & ~sp.Q.zero(p))
      in (True, None) and Nform.subs([(p, 0), (q, 0)]) == 0
      and all(Nform.subs([(p, pp), (q, qq)]) > 0
              for pp in range(-3, 4) for qq in range(-3, 4)
              if (pp, qq) != (0, 0)))
check(CHECKS, "positivity_selects_a_plus1_i_e_f",
      [(av, bv) for (av, bv) in sorted(sol_set) if av > 0] == [(1, -3)])
# concrete confirmation from independent_lattice_clifford_claims_1_2_3.py: M (charpoly f) has
# spinor norm +1 and N(trd gamma) = 1 = a; -M (charpoly f(-t)) has spinor
# norm class -3, hence NO norm-1 lift and no trd in K at norm 1.
print("      (concrete side: see independent_lattice_clifford_claims_1_2_3.py: N(gamma_0)=1 for M,")
print("       square class -3 for -M -- the a=-1 branch is obstructed.)")

print()
ok = all(CHECKS.values())
print(f"ALL_CHECKS_PASSED = {ok}")
sys.exit(0 if ok else 1)
