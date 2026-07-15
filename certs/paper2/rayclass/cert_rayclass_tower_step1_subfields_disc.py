"""the tower unit step 1 (T1): disc f, minpoly(z), and the quadratic-subfield triple
{21, -3, -7} of the D4 closure M_L, by squarefree-kernel DERIVATION.

f = t^4 - t^3 - 3 t^2 - t + 1  (Sector II Salem charpoly, CONFIRMED input).

Derivation being certified (details in NOTES.md):
  * f is reciprocal, so f(t) = t^2 * g(t + 1/t) with g the minpoly of
    z = lambda + 1/lambda; g = t^2 - t - 5, disc(g) = 21, so the quadratic
    subfield of L is F0 = Q(sqrt(21)).
  * For a D4 quartic the Galois closure M_L has EXACTLY three quadratic
    subfields (three index-2 subgroups of D4): Q(sqrt(disc f)), F0, and the
    fixed field of C4 = Q(sqrt(disc f * d_F0)) (the three quadratic
    characters of D4/[D4,D4] multiply to the trivial character).
    [Group-theoretic part certified in step 2; here we compute the three
    squarefree kernels exactly.]
All arithmetic exact (sympy Rational / Integer).
"""
import sympy as sp
from sympy import Poly, Symbol, factorint, Integer

t = Symbol('t')
u = Symbol('u')  # placeholder for 1/t manipulations

checks = {}

f = Poly(t**4 - t**3 - 3*t**2 - t + 1, t)

# ---- disc f = -1323 = -3 * 21^2 -------------------------------------------
D = f.discriminant()
checks["disc_f_is_minus_1323"] = (D == -1323)
checks["disc_f_eq_minus_3_times_21sq"] = (Integer(-1323) == Integer(-3) * 21**2)
checks["disc_f_factorization_3cubed_7sq"] = (factorint(-1323) == {-1: 1, 3: 3, 7: 2})

# ---- f reciprocal; z = lambda + 1/lambda has minpoly t^2 - t - 5 ----------
coeffs = f.all_coeffs()
checks["f_is_reciprocal"] = (coeffs == coeffs[::-1])
g = Poly(t**2 - t - 5, t)
# exact identity: t^2 * g(t + 1/t) == f(t)  as polynomials
lhs = sp.expand(t**2 * g.as_expr().subs(t, t + 1/t))
checks["t2_g_of_t_plus_1_over_t_equals_f"] = (sp.simplify(lhs - f.as_expr()) == 0)
checks["g_irreducible_over_Q"] = g.as_expr().is_irreducible if hasattr(g.as_expr(), 'is_irreducible') else sp.Poly(g).is_irreducible
checks["g_irreducible_over_Q"] = Poly(g, t, domain='QQ').is_irreducible
dg = g.discriminant()
checks["disc_g_is_21"] = (dg == 21)
checks["f_irreducible_over_Q"] = Poly(f, t, domain='QQ').is_irreducible

# ---- squarefree kernels: the three quadratic subfields --------------------
def squarefree_kernel(n):
    n = Integer(n)
    assert n != 0
    k = Integer(1) if n > 0 else Integer(-1)
    for p, e in factorint(abs(n)).items():
        if e % 2 == 1:
            k *= p
    return k

k_disc = squarefree_kernel(D)          # field Q(sqrt(disc f))
k_F0 = squarefree_kernel(dg)           # field F0 = Q(sqrt(21))
k_third = squarefree_kernel(D * dg)    # fixed field of C4 (lemma in step 2)

checks["kernel_disc_f_is_minus3"] = (k_disc == -3)
checks["kernel_dF0_is_21"] = (k_F0 == 21)
checks["kernel_product_is_minus7"] = (k_third == -7)
checks["triple_exactly_21_m3_m7"] = (sorted([k_disc, k_F0, k_third]) == [-7, -3, 21])
# distinctness => the three quadratic fields are genuinely distinct
checks["three_kernels_distinct"] = len({k_disc, k_F0, k_third}) == 3

# fundamental discriminants for later conductor use (exact):
# Q(sqrt(21)): 21 = 1 mod 4 -> d = 21; Q(sqrt(-3)): d = -3; Q(sqrt(-7)): d = -7
def fund_disc(m):
    m = squarefree_kernel(m)
    return m if (m - 1) % 4 == 0 else 4*m
checks["fund_disc_21"] = (fund_disc(21) == 21)
checks["fund_disc_m3"] = (fund_disc(-3) == -3)
checks["fund_disc_m7"] = (fund_disc(-7) == -7)

ok = True
for name, val in checks.items():
    print(f"[{'PASS' if val else 'FAIL'}] {name}")
    ok = ok and bool(val)
print("ALL_CHECKS_PASSED" if ok else "SOME_CHECKS_FAILED")
raise SystemExit(0 if ok else 1)
