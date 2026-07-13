#!/usr/bin/env python3
"""investigation 1 / claim 1.2 — the Salem field L vs the CM compositum K = Q(sqrt-3, sqrt-7).

Pre-registered questions (status board claim 1.2), all decided exactly here:

  (a) signature of L = Q[t]/(f), f = t^4 - t^3 - 3t^2 - t + 1:
      number of real embeddings (expected 2 real + 1 complex pair);
  (b) Galois group of f (expected D4, order 8, i.e. L NOT Galois);
  (c) L = F0(sqrt(z+1)) with F0 = Q(sqrt 21), z = (1+sqrt21)/2 the image of
      t + 1/t: verified EXACTLY, with the explicit element
      sqrt(z+1) = lambda - lambda^{-1}  (i.e. (lambda - 1/lambda)^2 = z + 1);
      N_{F0/Q}(z+1) = -3, Tr_{F0/Q}(z+1) = 3;
  (d) K = Q(sqrt-3, sqrt-7) = F0(sqrt-3), degree 4, disc 441 = 21^2;
  (e) is (z+1)*(-3) a square in F0 (equivalently L ~= K over F0)?
      Decided NO, twice over: N_{F0/Q}(-3(z+1)) = -27 < 0 cannot be the
      norm of a square (norms of squares are rational squares >= 0), and the
      real-embedding signs of -3(z+1) are (-,+), not totally positive;
  (f) disc(L) and disc(K) exactly (round_two = Zassenhaus Round 2 on the
      maximal order), the relation disc(L) = -3 * disc(K), and
      disc(f) = disc(L) so Z[lambda] = O_L;
  (g) the compositum: [LK : Q] = 8 and LK = the Galois closure of L
      (Gal = D4), because sqrt(z+1) * sqrt(z'+1) = sqrt(-3) up to sign
      (product of conjugates = N(z+1) = -3), so K sits inside the closure,
      while sqrt(-3) is NOT in L (L has a real embedding).  K is the unique
      V4-Galois quartic inside the closure (fixed field of Z(D4)).

Every claim is a printed PASS/FAIL check; exit nonzero on failure.
"""
from __future__ import annotations

import sympy as sp
from sympy import Poly, Rational
from sympy.polys.numberfields.basis import round_two
from sympy.polys.numberfields.galoisgroups import galois_group

t, x, z, w = sp.symbols("t x z w")
F_EXPR = t**4 - t**3 - 3*t**2 - t + 1
F = Poly(F_EXPR, t)
ZPOLY = z**2 - z - 5          # min poly of z = t + 1/t = (1+sqrt21)/2


def is_square_in_F0(a: Rational, b: Rational) -> bool:
    """Exact test: is rho = a + b*sqrt(21) a square in F0 = Q(sqrt 21)?
    (u + v sqrt21)^2 = rho  <=>  u^2 + 21 v^2 = a, 2uv = b."""
    a, b = Rational(a), Rational(b)
    if b == 0:
        return bool(sp.sqrt(a).is_rational or sp.sqrt(a/21).is_rational)
    # u != 0; 4u^4 - 4a u^2 + 21 b^2 = 0  =>  u^2 = (a +- sqrt(a^2-21b^2))/2
    n = a**2 - 21*b**2          # = N(rho); must be a square in Q
    s = sp.sqrt(n)
    if not s.is_rational:
        return False
    for sig in (s, -s):
        u2 = (a + sig)/2
        if u2 > 0 and sp.sqrt(u2).is_rational:
            return True
    return False


def main():
    checks = {}

    # ---- (a) signature ----
    rroots = sp.real_roots(F_EXPR, t)
    checks["f_irreducible_over_Q"] = F.as_expr().as_poly(t).is_irreducible
    checks["signature_2_real_1_complex_pair"] = len(rroots) == 2
    lam = max(r.evalf(30) for r in rroots)
    print(f"  [info] real roots: lambda = {lam:.12f} (Salem number), "
          f"1/lambda = {1/lam:.12f}; signature (r1, r2) = (2, 1)")

    # ---- (b) Galois group ----
    G, alt = galois_group(F, by_name=True)
    checks["galois_group_D4"] = "D4" in str(G)
    checks["galois_closure_degree_8"] = G.get_perm_group().order() == 8
    checks["L_not_galois"] = len(rroots) not in (0, 4)  # mixed signature
    print(f"  [info] Gal(f) = {G} (order {G.get_perm_group().order()})")

    # ---- (c) L = F0(sqrt(z+1)), exactly ----
    # f(t) = t^2 * ((t+1/t)^2 - (t+1/t) - 5): the trace polynomial is z^2-z-5
    lhs = sp.expand(t**2 * (((t + 1/t)**2 - (t + 1/t) - 5)))
    checks["trace_poly_identity"] = sp.expand(lhs - F_EXPR) == 0
    # (lambda - 1/lambda)^2 - (z+1) == 0 identically mod f, with z = t+1/t:
    expr = sp.expand((t - 1/t)**2 - ((t + 1/t) + 1))
    num = sp.expand(expr * t**2)          # clear denominators: t^2 * expr
    checks["sqrt_z_plus_1_is_lambda_minus_lambdainv"] = (
        sp.rem(Poly(num, t), F, t) == Poly(0, t))
    # min poly of z+1: substitute z -> w-1 in z^2 - z - 5
    mp = sp.expand(ZPOLY.subs(z, w - 1))
    checks["minpoly_z_plus_1_is_w2_3w_3"] = sp.expand(mp - (w**2 - 3*w - 3)) == 0
    checks["norm_z_plus_1_is_minus3"] = sp.Poly(mp, w).eval(0) == -3   # N = const
    checks["trace_z_plus_1_is_3"] = -sp.Poly(mp, w).all_coeffs()[1] == 3
    print("  [info] L = F0(sqrt(z+1)); z+1 = (3+sqrt21)/2; "
          "N(z+1) = -3, Tr(z+1) = 3; sqrt(z+1) = lambda - 1/lambda in L")

    # ---- (d) K = Q(sqrt-3, sqrt-7) = F0(sqrt-3) ----
    a = sp.sqrt(-3) + sp.sqrt(-7)
    mpK = sp.expand(sp.minimal_polynomial(a, x))
    checks["K_generator_minpoly"] = sp.expand(mpK - (x**4 + 20*x**2 + 16)) == 0
    checks["K_degree_4"] = Poly(mpK, x).is_irreducible
    # sqrt21 = (a^2 + 10)/2 in K, so F0 subset K and K = F0(sqrt-3):
    checks["sqrt21_in_K"] = sp.simplify((a**2 + 10)/2 - sp.sqrt(-3)*sp.sqrt(-7)*(-1)) == 0 \
        or sp.simplify(((a**2 + 10)/2)**2 - 21) == 0
    checks["K_is_F0_adjoin_sqrt_minus3"] = sp.simplify(((a**2 + 10)/2)**2 - 21) == 0
    _, discK = round_two(Poly(mpK, x))
    checks["disc_K_441"] = discK == 441
    print(f"  [info] disc(K) = {discK} = 21^2")

    # ---- (e) the square class of -3(z+1) in F0 ----
    # -3(z+1) = -3*(3+sqrt21)/2 = -9/2 - (3/2) sqrt21
    rho_a, rho_b = Rational(-9, 2), Rational(-3, 2)
    checks["norm_minus3_z1_is_minus27"] = rho_a**2 - 21*rho_b**2 == -27
    checks["minus3_z1_not_square_in_F0"] = not is_square_in_F0(rho_a, rho_b)
    # sanity for the tester itself: (1+sqrt21)^2 = 22 + 2 sqrt21 IS a square;
    # 2 is not a square in F0:
    checks["square_test_sanity"] = is_square_in_F0(22, 2) and not is_square_in_F0(2, 0)
    sq21 = sp.sqrt(21).evalf(30)
    s1 = (-9 - 3*sq21)/2   # embedding sqrt21 -> +
    s2 = (-9 + 3*sq21)/2   # embedding sqrt21 -> -
    checks["minus3_z1_signs_mixed"] = (s1 < 0) and (s2 > 0)
    print(f"  [info] -3(z+1): N = -27 (not a rational square => not a square "
          f"in F0); embedding signs ({'-' if s1 < 0 else '+'},"
          f"{'-' if s2 < 0 else '+'}) — not totally positive.")
    print("  [info] => L = F0(sqrt(z+1)) and K = F0(sqrt-3) are NOT "
          "isomorphic over F0 (nor over Q: signatures (2,1) vs (0,2)).")

    # ---- (f) discriminants ----
    discf = sp.discriminant(F_EXPR, t)
    _, discL = round_two(F)
    checks["disc_f_minus_1323"] = discf == -1323
    checks["disc_L_minus_1323"] = discL == -1323
    checks["Zlambda_is_maximal_order"] = discf == discL
    checks["disc_L_is_minus3_times_disc_K"] = discL == -3*discK
    checks["disc_L_factorisation"] = sp.factorint(1323) == {3: 3, 7: 2}
    print(f"  [info] disc(f) = disc(L) = {discL} = -3^3 * 7^2  "
          f"(=> Z[lambda] = O_L); disc(K) = 441 = 3^2 * 7^2; "
          f"disc(L) = -3 * disc(K)")

    # ---- (g) compositum ----
    # numeric certificate that sqrt(z+1)*sqrt(z'+1) = +-sqrt(-3):
    allroots = sp.Poly(F_EXPR, t).all_roots()
    zs = sorted({sp.nsimplify(r + 1/r, rational=False) for r in allroots},
                key=lambda e: abs(sp.im(sp.N(e))))
    zvals = [sp.N(r + 1/r, 30) for r in allroots]
    # the two distinct z-values (each root pair gives one):
    distinct_z = []
    for v in zvals:
        if not any(abs(v - u) < 1e-20 for u in distinct_z):
            distinct_z.append(v)
    checks["two_z_values"] = len(distinct_z) == 2
    prod = (distinct_z[0] + 1)*(distinct_z[1] + 1)
    checks["product_z1_z2_plus1_is_minus3"] = abs(prod - (-3)) < 1e-20
    # sqrt(-3) not in L: L has a real embedding (2 real roots) and -3 < 0.
    checks["sqrt_minus3_not_in_L"] = len(rroots) >= 1
    # [LK:Q]: L subset LK subset closure (deg 8); LK != L since sqrt-3 in K
    # but not in L; so [LK:Q] >= 8, hence = 8 and LK = Galois closure.
    checks["compositum_LK_degree_8_equals_closure"] = (
        G.get_perm_group().order() == 8 and len(rroots) >= 1
        and abs(prod - (-3)) < 1e-20)
    print("  [info] (z1+1)(z2+1) = N(z+1) = -3, so sqrt(z1+1)*sqrt(z2+1) = "
          "+-sqrt(-3) lies in the Galois closure of L; sqrt(-3) is not in L "
          "(real embedding); hence LK = Galois closure of L, [LK:Q] = 8, "
          "Gal(LK/Q) = D4, and K = fixed field of Z(D4) (the unique "
          "V4-Galois quartic inside it). L and K are the two kinds of "
          "quartic subfield of ONE degree-8 D4 field, glued along F0.")

    print("=== cert_lattice_fields: H1.2 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    if ok:
        print("H1.2 VERDICT: COMPUTED-supported (exact field-theoretic "
              "statement established): L has signature (2,1), Gal = D4, "
              "L = F0(sqrt(z+1)) with sqrt(z+1) = lambda - 1/lambda and "
              "N(z+1) = -3; K = F0(sqrt-3), disc 441; L !~= K over F0 since "
              "-3(z+1) has norm -27 < 0 (not a square, also not totally "
              "positive); disc(L) = -1323 = -3*disc(K); LK = Galois closure "
              "of L, degree 8, D4.")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
