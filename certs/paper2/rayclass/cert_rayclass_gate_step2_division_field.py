"""the gate suite step 2 — the 3-division polynomial of E and its field, exactly.

Registration (status board the gate suite, binding): "compute the 3-division polynomial and the
field K(E[3]) exactly (abelian over K by CM)".

This step: psi_3 derived from first principles (group law), certified as the
exact order-3 x-condition; the quartic x-field analysed: irreducible, Galois
group D4, disc support {3,7}, unique quadratic subfield Q(sqrt(21)),
fixed(C4) = Q(sqrt(-7)) = K via the (recertified) D4 index-2 lemma.  The full
degree-16 field K(E[3]) itself is assembled in steps 4-5.

Derivation, no formula imported: for P = (x,y) on E with 2P != O,
  lambda = (3x^2 + 2 a2 x + a4 - a1 y)/(2y + a1 x + a3),
  x(2P)  = lambda^2 + a1 lambda - a2 - 2x,
reduced in Q(x)[y]/(curve).  Certified identities:
  (i)  x(2P) - x(P) = -psi3(x)/psi2sq(x) with
       psi3 = 3x^4 + b2 x^3 + 3 b4 x^2 + 3 b6 x + b8,
       psi2sq = 4x^3 + b2 x^2 + 2 b4 x + b6 = (2y + a1 x + a3)^2 on E;
  (ii) gcd(psi3, psi2sq) = 1 (resultant != 0).
Hence x is a root of psi3 with psi2sq(x) != 0  <=>  x(2P) = x(P), P not
2-torsion  <=>  2P = -P (2P = P forces P = O)  <=>  P has exact order 3.
The 8 order-3 points give 4 x-coordinates: deg psi3 = 4 exactly.

Monic model: q(y) = y^4 - 3y^3 - 36y^2 - 108y - 27 with q(3x) = 27 psi3(x).
"""
from sympy import (Integer, Poly, symbols, expand, factorint, factor_list,
                   resultant, discriminant, real_roots, Rational, degree)
from sympy.combinatorics.galois import S4TransitiveSubgroups
from sympy.combinatorics import Permutation, PermutationGroup

x, y, z = symbols('x y z')
checks = {}

a1, a2, a3, a4, a6 = Integer(1), Integer(-1), Integer(0), Integer(-2), Integer(-1)
b2, b4, b6 = a1**2 + 4*a2, 2*a4 + a1*a3, a3**2 + 4*a6
b8 = a1**2*a6 + 4*a2*a6 - a1*a3*a4 + a2*a3**2 - a4**2

# ------------------------------------------------ duplication, from group law
curve = y**2 + a1*x*y + a3*y - (x**3 + a2*x**2 + a4*x + a6)

def reduce_y(e):
    """reduce a polynomial in x, y modulo the curve relation to y-degree <= 1"""
    p = Poly(expand(e), y)
    while p.degree(y) >= 2:
        cs = p.all_coeffs()
        d = len(cs) - 1
        lead = cs[0]
        p = Poly(expand(p.as_expr() - lead*y**(d - 2)*curve), y)
    return expand(p.as_expr())

num_l = 3*x**2 + 2*a2*x + a4 - a1*y          # d/dx side
den_l = 2*y + a1*x + a3                      # d/dy side
# x(2P) = lambda^2 + a1 lambda - a2 - 2x  with lambda = num_l/den_l:
# multiply through by den_l^2:
x2P_num = reduce_y(num_l**2 + a1*num_l*den_l + (-a2 - 2*x)*den_l**2)
den2 = reduce_y(den_l**2)

psi3 = 3*x**4 + b2*x**3 + 3*b4*x**2 + 3*b6*x + b8
psi2sq = 4*x**3 + b2*x**2 + 2*b4*x + b6

# den_l^2 = psi2sq on the curve
checks["den_lambda_sq_equals_psi2sq_on_curve"] = (expand(den2 - psi2sq) == 0)
# (x(2P) - x) * psi2sq = -psi3 on the curve
checks["duplication_identity_x2P_minus_x"] = (
    expand(reduce_y(x2P_num - x*den_l**2) + psi3) == 0)
checks["psi3_explicit"] = (expand(psi3 - (3*x**4 - 3*x**3 - 12*x**2 - 12*x - 1)) == 0)
checks["gcd_psi3_psi2sq_trivial"] = (resultant(psi3, psi2sq, x) != 0)

# ------------------------------------------------------------- monic model q
q = y**4 - 3*y**3 - 36*y**2 - 108*y - 27
checks["q_is_27_psi3_of_y_over_3"] = (expand(q.subs(y, 3*x) - 27*psi3) == 0)

Pq = Poly(q, y)
checks["psi3_irreducible_over_Q"] = Poly(psi3, x).is_irreducible
checks["q_irreducible_over_Q"] = Pq.is_irreducible
gg, alt = Pq.galois_group(by_name=True)
checks["galois_q_is_D4"] = (gg == S4TransitiveSubgroups.D4 and alt is False)

dq = discriminant(q, y)
checks["disc_q_is_minus_3e9_7e6"] = (dq == -3**9*7**6 and
                                     factorint(dq) == {-1: 1, 3: 9, 7: 6})
checks["disc_psi3_is_minus_3e3_7e6"] = (
    discriminant(psi3, x) == -3**3*7**6)
# square class of disc: -3^9 7^6 ~ -3  =>  Q(sqrt(disc)) = Q(sqrt(-3))
checks["disc_square_class_minus3"] = (
    Rational(dq, (-3)*(3**4*7**3)**2) == 1)
# ramified primes of the splitting field of q lie in {3, 7}
checks["ram_primes_subset_3_7"] = set(factorint(abs(dq))) <= {3, 7}

# ------------------------------- quadratic subfields of Q(y0): exactly sqrt21
from sympy import CRootOf
r0 = CRootOf(q, 0)
found = []
for m in [-1, 2, -2, 3, -3, 6, -6, 7, -7, 14, -14, 21, -21, 42, -42]:
    fl = factor_list(z**2 - m, z, extension=r0)
    if any(degree(f_, z) == 1 for f_, _ in fl[1]):
        found.append(m)
checks["unique_quadratic_subfield_is_sqrt21"] = (found == [21])

# ------------------------------------------- D4 index-2 lemma, fresh recompute
# model D4 = <(0123),(02)> inside S4
r = Permutation([1, 2, 3, 0])
s = Permutation([2, 1, 0, 3])
D4 = PermutationGroup([r, s])
els = list(D4.elements)
checks["D4_order_8"] = (D4.order() == 8 and len(els) == 8)

subs2 = []          # all index-2 subgroups, by exhaustive 2-generator closure
seen = set()
for g1 in els:
    for g2 in els:
        H = PermutationGroup([g1, g2])
        if H.order() == 4:
            key = frozenset(tuple(h.array_form) for h in H.elements)
            if key not in seen:
                seen.add(key)
                subs2.append(H)
C4 = PermutationGroup([r])
V_even = PermutationGroup([r**2, Permutation([1, 0, 3, 2])])       # (01)(23)
V_trans = PermutationGroup([r**2, Permutation([2, 1, 0, 3])])      # (02)
keyset = {frozenset(tuple(h.array_form) for h in H.elements) for H in subs2}
expect = {frozenset(tuple(h.array_form) for h in H.elements)
          for H in (C4, V_even, V_trans)}
checks["exactly_three_index2_subgroups"] = (len(subs2) == 3 and keyset == expect)

# stab(0) = {e, (13)} is contained in exactly one index-2 subgroup: V_trans
stab0 = [g for g in els if g(0) == 0]
checks["stab0_order2_gen_by_transposition"] = (
    len(stab0) == 2 and sorted(g.order() for g in stab0) == [1, 2])
containers = [H for H in subs2
              if all(any(g == h for h in H.elements) for g in stab0)]
checks["stab0_in_exactly_one_index2_V_trans"] = (
    len(containers) == 1 and
    frozenset(tuple(h.array_form) for h in containers[0].elements)
    == frozenset(tuple(h.array_form) for h in V_trans.elements))

# character identity chi_C4 = sgn * chi_Vtrans pointwise on D4
def chiH(H):
    Hset = {tuple(h.array_form) for h in H.elements}
    return lambda g: 1 if tuple(g.array_form) in Hset else -1
cC4, cVt = chiH(C4), chiH(V_trans)
checks["character_identity_C4_eq_sgn_times_Vtrans"] = all(
    cC4(g) == (1 if g.is_even else -1)*cVt(g) for g in els)
checks["kernel_sgn_is_even_V4"] = all(
    (g.is_even) == (tuple(g.array_form) in
                    {tuple(h.array_form) for h in V_even.elements}) for g in els)

# Kummer instantiation: fixed(C4) = Q(sqrt(disc * d_F0)) = Q(sqrt(-3*21)) = K
prod = dq*21
checks["fixed_C4_is_Q_sqrt_minus7_eq_K"] = (
    Rational(prod, (-7)*(3**5*7**3)**2) == 1)   # -3^9*7^6*21 = -7*(3^5*7^3)^2
# hence Gal(Split(q)/K) = C4: cyclic, abelian — "abelian over K" instantiated

# ---------------------------------------- E(R)[3] and rational-torsion checks
rr = real_roots(q)
checks["q_has_exactly_2_real_roots"] = (len(rr) == 2)
# exact signs of D(x) = psi2sq at the two real roots via rational isolation:
# D3(t) := psi2sq(t/3) * 27 = (4 t^3 - 9 t^2 - 72 t - 108)/... keep exact:
D3 = Poly(4*(z/3)**3 - 3*(z/3)**2 - 8*(z/3) - 4, z)
signs = []
for root in rr:
    val = D3.as_expr().subs(z, root)   # algebraic number
    # decide sign exactly: minimal poly free; use interval refinement
    lo = root.eval_rational(Rational(1, 10**30))
    # rigorous: |D3(root) - D3(lo)| <= max|D3'| * 10^-30 on unit interval
    approx = D3.eval(lo)
    bound = sum(abs(c) for c in Poly(D3.diff(z), z).all_coeffs()) * \
        (abs(lo) + 1)**2 * Rational(1, 10**30) * 2
    assert abs(approx) > bound, "sign not certified"
    signs.append(1 if approx > 0 else -1)
checks["exactly_one_real_x_with_real_y_ER3_is_Z3"] = (sorted(signs) == [-1, 1])
checks["no_rational_3torsion"] = Poly(psi3, x).is_irreducible  # already known

ok = True
for name, val in checks.items():
    print(f"[{'PASS' if val else 'FAIL'}] {name}")
    ok = ok and bool(val)
print("ALL_CHECKS_PASSED" if ok else "SOME_CHECKS_FAILED")
raise SystemExit(0 if ok else 1)
