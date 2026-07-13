#!/usr/bin/env python
"""
the flavour-shadow suite V1: EXACT VERIFICATION of the old-draft determinant-word derivation.

Source: fano_heawood_finite_shape_theorem.tex lines ~1758-2003
  - Lemma determinant-character-normal-form
  - Lemma residual-determinant-obstruction
  - Corollary charged-readouts
  - Corollary determinant-v-polynomials

Fresh code, exact arithmetic (sympy 1.14). Named [PASS]/[FAIL] checks.
"""

import sys
from sympy import (Symbol, Rational, exp, pi, I, simplify, expand, sqrt,
                   Poly, real_roots, minimal_polynomial, Matrix, together,
                   cancel, nsimplify, im, re, Abs)
from sympy.combinatorics import Permutation, PermutationGroup
from sympy.combinatorics.named_groups import SymmetricGroup, AlternatingGroup

RESULTS = []
def check(name, ok, detail=""):
    tag = "PASS" if ok else "FAIL"
    print(f"[{tag}] {name}" + (f" :: {detail}" if detail else ""))
    RESULTS.append((name, bool(ok)))

q = Symbol('q')
t = Symbol('t')
w = Rational(-1, 2) + sqrt(3)*I/2   # primitive cube root of unity, exact
assert simplify(w**3) == 1 and simplify(w**2 + w + 1) == 0

# ---------------------------------------------------------------------------
# Groups (fresh construction)
# ---------------------------------------------------------------------------
S4 = SymmetricGroup(4)
A4 = AlternatingGroup(4)
c  = Permutation(0, 1, 2, size=4)      # a 3-cycle; generates C3 <= A4 <= S4
C3_elems = [Permutation(3), c, c*c]    # e, c, c^2  (size-4 identity)
assert c.order() == 3

def restrict_mults(char_vals):
    """Multiplicity of each C3-irrep chi_j (chi_j(c^k)=w^{jk}) in a C3-char
    given by values [chi(e), chi(c), chi(c^2)]. Exact."""
    ms = []
    for j in range(3):
        s = sum(char_vals[k] * w**((-j*k) % 3) for k in range(3)) / 3
        ms.append(simplify(s))
    return ms

# ---------------------------------------------------------------------------
# (a) Regular-copy counts: C[A4]|C3 = 4 regular copies; C[S4]|C3 = 8
# ---------------------------------------------------------------------------
# Method 1: left multiplication by c on G is fixed-point-free of order 3,
# so C[G]|C3 is a permutation module on |G|/3 free C3-orbits.
for G, nexp, name in [(A4, 4, "A4"), (S4, 8, "S4")]:
    elems = list(G.elements)
    img = [c * g for g in elems]                       # left multiplication
    fixed = sum(1 for g, h in zip(elems, img) if g == h)
    # orbit count under <c>
    seen, orbits, all_len3 = set(), 0, True
    for g in elems:
        if g in seen:
            continue
        orb = {g, c*g, c*c*g}
        all_len3 = all_len3 and (len(orb) == 3)
        seen |= orb
        orbits += 1
    check(f"a_{name}_free_action", fixed == 0 and all_len3,
          f"left mult by c on {name}: 0 fixed points, all orbits length 3")
    check(f"a_{name}_orbit_count", orbits == nexp,
          f"|{name}|/3 = {orbits} free C3-orbits = {nexp} regular copies")
    # Method 2: character multiplicities of chi_reg^G | C3 = (|G|,0,0)
    ms = restrict_mults([G.order(), 0, 0])
    check(f"a_{name}_char_mults", ms == [nexp]*3,
          f"C3-irrep multiplicities {ms} (regular iff all equal)")

# ---------------------------------------------------------------------------
# (b) Std_{S4}|C3 = regular C3-module; Std appears exactly 3x in C[S4]
# ---------------------------------------------------------------------------
def fix4(g):
    return sum(1 for i in range(4) if g(i) == i)

std_on_C3 = [fix4(g) - 1 for g in C3_elems]
check("b_Std_restriction_values", std_on_C3 == [3, 0, 0],
      f"chi_Std on (e,c,c^2) = {std_on_C3}")
ms = restrict_mults(std_on_C3)
check("b_Std_is_regular_C3", ms == [1, 1, 1],
      f"Std|C3 multiplicities {ms} -> one copy of C[C3]")

# Std irreducible over S4: <chi,chi> = 1 (exact sum over all 24 elements)
ip = Rational(sum((fix4(g) - 1)**2 for g in S4.elements), S4.order())
check("b_Std_irreducible", ip == 1, f"<chi_Std,chi_Std> = {ip}")

# multiplicity of Std in C[S4] = <chi_reg, chi_Std> = chi_Std(e) = dim = 3
mult_std = Rational(S4.order() * (fix4(Permutation(3)) - 1), S4.order())
check("b_Std_multiplicity_in_CS4", mult_std == 3,
      f"Std-isotypic part of C[S4] = {mult_std} copies of Std")

# ---------------------------------------------------------------------------
# (c) Orientation channel: [A4,A4] = V4, A4/V4 = C3; the three 1-dim
#     A4-characters restrict to the three distinct C3-characters
# ---------------------------------------------------------------------------
D = A4.derived_subgroup()
V4 = PermutationGroup([Permutation(0,1)(2,3), Permutation(0,2)(1,3)])
check("c_commutator_is_V4",
      D.order() == 4 and all(V4.contains(g) for g in D.elements),
      f"[A4,A4] has order {D.order()} and equals the Klein V4")
check("c_quotient_C3",
      V4.is_normal(A4) and Rational(A4.order(), V4.order()) == 3
      and not V4.contains(c),
      "V4 normal in A4, |A4/V4|=3 (cyclic), image of c generates")
# 1-dim characters of A4 = characters of A4/V4 = C3: pull back chi_j via the
# coset of g in A4/V4 identified with c^k. Verify each is a homomorphism.
def coset_power(g):
    for k in range(3):
        if V4.contains((c**k)**-1 * g):
            return k
    raise ValueError
hom_ok = True
elemsA4 = list(A4.elements)
for g in elemsA4:
    for h in elemsA4:
        if (coset_power(g) + coset_power(h)) % 3 != coset_power(g*h):
            hom_ok = False
check("c_det_characters_factor", hom_ok,
      "g -> c-power of gV4 is a homomorphism A4 -> C3: every 1-dim "
      "(determinant) character factors through A4/V4")
restr = sorted([coset_power(g) for g in C3_elems])
check("c_three_1dim_chars_restrict_regular", restr == [0, 1, 2],
      "the 3 one-dim A4-chars restrict to the 3 distinct C3-chars "
      "-> orientation channel = exactly ONE regular C3-copy")

# ---------------------------------------------------------------------------
# (d) sign|C3 trivial; sgn(x)Std|C3 = Std|C3; 2-dim S3-rep eigenvalues w,w^2
# ---------------------------------------------------------------------------
sgn_vals = [(-1)**g.parity() for g in C3_elems]  # parity 0 = even
sgn_vals = [1 if g.is_even else -1 for g in C3_elems]
check("d_sign_trivial_on_C3", sgn_vals == [1, 1, 1],
      f"sgn on (e,c,c^2) = {sgn_vals}")
twist = [s*v for s, v in zip(sgn_vals, std_on_C3)]
check("d_sgn_tensor_Std_same", twist == std_on_C3,
      f"chi_(sgn x Std)|C3 = {twist} = chi_Std|C3")

# S4 -> S3 via action on the 3 pair-partitions of {0,1,2,3}; kernel = V4
pairparts = [((0,1),(2,3)), ((0,2),(1,3)), ((0,3),(1,2))]
def part_image(g, pp):
    a = frozenset([frozenset(g(i) for i in pp[0]), frozenset(g(i) for i in pp[1])])
    return a
canon = [frozenset([frozenset(p[0]), frozenset(p[1])]) for p in pairparts]
def s3_image(g):
    return tuple(canon.index(part_image(g, pp)) for pp in pairparts)
ker = [g for g in S4.elements if s3_image(g) == (0, 1, 2)]
check("d_quotient_map_kernel_V4",
      len(ker) == 4 and all(V4.contains(g) for g in ker),
      "kernel of S4 -> Sym(pair-partitions) is V4, so the 2-dim irrep "
      "factors through S4/V4 = S3")
img_c = s3_image(c)
check("d_c_maps_to_3cycle", sorted(img_c) == [0, 1, 2] and img_c != (0, 1, 2)
      and img_c[0] != 0 and img_c[1] != 1 and img_c[2] != 2,
      f"image of c in S3 is the 3-cycle {img_c}")
# Std of S3 on basis u=e_i-e_j: 3-cycle matrix [[0,-1],[1,-1]]
M3 = Matrix([[0, -1], [1, -1]])
eigs = M3.eigenvals()
eigset = {simplify(e - w) == 0 or simplify(e - w**2) == 0 for e in eigs}
check("d_2dim_eigenvalues", M3**3 == Matrix.eye(2) and eigset == {True}
      and M3.trace() == -1,
      "order-3 element in 2-dim S3-rep: trace -1, eigenvalues {w, w^2}")
detfac = expand((1 - q*w) * (1 - q*w**2))
detfac = simplify(detfac)
check("d_det_factor_1qq2", simplify(detfac - (1 + q + q**2)) == 0,
      "(1-qw)(1-qw^2) = 1+q+q^2 exactly")
check("d_r_factorisation",
      simplify((1 - q)*(1 + q + q**2) - (1 - q**3)) == 0,
      "1+q+q^2 = (1-q^3)/(1-q): the residual is a regular fibre norm with "
      "the invariant (1-q)-branch deleted")

# ---------------------------------------------------------------------------
# (e) THE OBSTRUCTION: 1+q+q^2 = q^a (1-q^3)^b has NO integer solution
# ---------------------------------------------------------------------------
L = Poly(1 + q + q**2, q)
# multiplicity of LHS at q=0, q=1, q=w (exact)
m0 = 0 if L.eval(0) != 0 else None
check("e_mult_at_0", L.eval(0) == 1,
      "LHS(0)=1 => ord_{q=0} LHS = 0 => a = 0 forced")
check("e_mult_at_1", L.eval(1) == 3,
      "LHS(1)=3 != 0 => ord_{q=1} LHS = 0; RHS has ord_{q=1} = b => b = 0")
Lw = simplify(L.as_expr().subs(q, w))
Ldw = simplify(L.diff(q).as_expr().subs(q, w))
check("e_mult_at_omega", Lw == 0 and simplify(Ldw) != 0,
      f"LHS(w)=0, LHS'(w)={simplify(Ldw)} != 0 => ord_{{q=w}} LHS = 1; "
      "RHS has ord = b => b = 1. Contradiction with b=0: NO solution")
# brute-force confirmation on a window of exponents, as rational functions
bad = []
for a in range(-8, 9):
    for b in range(-8, 9):
        d = cancel(q**a * (1 - q**3)**b - (1 + q + q**2))
        if d == 0:
            bad.append((a, b))
check("e_bruteforce_window", bad == [],
      "no (a,b) in [-8,8]^2 gives q^a(1-q^3)^b = 1+q+q^2 as rational fn")

# ---------------------------------------------------------------------------
# (f) Typing arithmetic (counting exactly as the lemma states it)
# ---------------------------------------------------------------------------
r_expr = 1 - q**3
regdet = expand((1 - q) * (1 - q*w) * (1 - q*w**2))
check("f_regular_fibre_det", simplify(regdet - r_expr) == 0,
      "det(1 - q g_C) on a regular C3-fibre = (1-q)(1-qw)(1-qw^2) = 1-q^3 = r")

# FORCED ARITHMETIC (character counts):
#   C[A4]|C3 = 4 regular copies (check a); orientation channel accounts for
#   exactly 1 of them (check c: the three 1-dim chars = one regular copy);
#   remaining = 3.
n_A4_total, n_A4_orient = 4, 1
n_A4_rest = n_A4_total - n_A4_orient
check("f_A4_counting", n_A4_rest == 3, "4 regular copies - 1 orientation = 3")
# remaining part of C[A4] = 3 copies of Std_{A4}; verify it is 3 regular copies
# chi of remaining = chi_reg(A4) - (three 1-dim chars) on C3: (12,0,0)-(3,0,0)
ms_rest = restrict_mults([9, 0, 0])
check("f_A4_remaining_regular", ms_rest == [3, 3, 3],
      f"remaining C[A4] part restricts with multiplicities {ms_rest} "
      "= 3 regular copies")
# TYPING RULE (CONVENTION -- flagged for V2, not audited here):
#   accounted copy |-> product of the 3 quotient-line q-weights = q^3;
#   each remaining regular copy |-> ordinary deck norm r = det(1-q g_C).
V_A_claim = q**(3*n_A4_orient) * r_expr**n_A4_rest
check("f_A4_pair", simplify(V_A_claim - q**3 * (1-q**3)**3) == 0,
      "orientation channel: q^3 r^3, exponent pair (3,3)  "
      "[q^3 step = TYPING RULE; copy counts = forced arithmetic]")

#   C[S4]|C3 = 8 regular copies (check a); Std-isotypic part = 3 copies of
#   Std (check b), each restricting to one regular copy (check b); rest = 5.
n_S4_total, n_S4_std = 8, 3
n_S4_rest = n_S4_total - n_S4_std
check("f_S4_counting", n_S4_rest == 5, "8 regular copies - 3 Std = 5")
# remaining part of C[S4]: chi_reg - 3*chi_Std on C3 = (24,0,0)-3*(3,0,0)
ms_rest_s4 = restrict_mults([24 - 9, 0, 0])
check("f_S4_remaining_regular", ms_rest_s4 == [5, 5, 5],
      f"remaining C[S4] part restricts with multiplicities {ms_rest_s4} "
      "= 5 regular copies")
V_S_claim = q**(3*n_S4_std) * r_expr**n_S4_rest
check("f_S4_pair", simplify(V_S_claim - q**9 * (1-q**3)**5) == 0,
      "Std channel: q^9 r^5, exponent pair (9,5)  "
      "[q^3-per-Std-copy = TYPING RULE; copy counts = forced arithmetic]")

# ---------------------------------------------------------------------------
# (g) Numerics with q = 1/lambda, lambda the Salem root of f
# ---------------------------------------------------------------------------
f = t**4 - t**3 - 3*t**2 - t + 1
check("g_reciprocal", expand(t**4 * f.subs(t, 1/t) - f) == 0,
      "f is reciprocal: t^4 f(1/t) = f(t)")
# s-substitution: f/t^2 = s^2 - s - 5 with s = t + 1/t
s = Symbol('s')
check("g_s_substitution",
      expand((f / t**2 - ((t + 1/t)**2 - (t + 1/t) - 5)) * t**2) == 0,
      "f(t)/t^2 = s^2 - s - 5, s = t + 1/t (cor:charged-readouts)")
rr = real_roots(f)
check("g_two_real_roots", len(rr) == 2, f"f has {len(rr)} real roots")
lam = max(rr, key=lambda x: x.evalf(30))
qmin = min(rr, key=lambda x: x.evalf(30))
check("g_salem_pair", simplify(lam * qmin - 1) == 0 and lam.evalf(30) > 1,
      "the two real roots are lambda > 1 and 1/lambda (product exactly 1)")
# complex pair on the unit circle: from s_- = (1-sqrt(21))/2 in (-2,2),
# t^2 - s_- t + 1 = 0 has product of roots 1 and negative discriminant
s_minus = (1 - sqrt(21)) / 2
disc = simplify(s_minus**2 - 4)
check("g_unit_circle_pair", disc.evalf(30) < 0,
      f"s_-^2 - 4 = {disc} < 0: complex pair xi, xi-bar with xi*xi-bar = 1 "
      "(|xi| = 1 exactly) => f is Salem")
check("g_re_xi", simplify(s_minus/2 - (1 - sqrt(21))/4) == 0,
      "Re(xi) = s_-/2 = (1-sqrt(21))/4 (cor:charged-readouts)")
# closed form for q
q_cf = (Rational(1,2)*(1 + sqrt(21)) - sqrt((3 + sqrt(21))/2)) / 2
mp = minimal_polynomial(q_cf, t)
check("g_closed_form_root", expand(mp - f) == 0,
      "min poly of the closed-form q equals f exactly")
check("g_closed_form_is_1_over_lambda",
      abs(q_cf.evalf(60) - (1/lam).evalf(60)) < Rational(1, 10**50),
      "closed-form q agrees with 1/lambda to 50+ digits, q in (0,1)")

qv = (1 / lam)                      # exact algebraic number (CRootOf)
rv = 1 - qv**3
V_A = qv**3 * rv**3
V_S = qv**9 * rv**5
ratio_taumu = (1 / V_A).evalf(50)
ratio_mue   = (V_A / V_S).evalf(50)      # (V_S/V_A)^{-1} = q^{-6} r^{-2}
ratio_taue  = (1 / V_S).evalf(50)
print(f"    1/V_A        = {ratio_taumu}")
print(f"    (V_S/V_A)^-1 = {ratio_mue}")
print(f"    1/V_S        = {ratio_taue}")
check("g_VS_over_VA", simplify(V_S / V_A - qv**6 * rv**2) == 0,
      "V_S/V_A = q^6 r^2 exactly")
check("g_ratio_16_8135", str(ratio_taumu).startswith("16.8135"),
      f"1/V_A = {str(ratio_taumu)[:12]}... matches 16.8135...")
check("g_ratio_206_7837", str(ratio_mue).startswith("206.7837"),
      f"(V_S/V_A)^-1 = {str(ratio_mue)[:13]}... matches 206.7837...")
check("g_ratio_3476_760", str(ratio_taue).startswith("3476.760"),
      f"1/V_S = {str(ratio_taue)[:13]}... matches 3476.760...")
# consistency with the flavour-shadow suite registration words
check("g_word_R1", simplify(qv**(-6) * (1 - qv**3)**(-2) - V_A/V_S) == 0,
      "R1 = q^-6 (1-q^3)^-2 = (V_S/V_A)^{-1} (the mu/e word)")
check("g_word_R2", simplify(qv**(-3) * (1 - qv**3)**(-3) - 1/V_A) == 0,
      "R2 = q^-3 (1-q^3)^-3 = 1/V_A (the tau/mu word)")

# ---------------------------------------------------------------------------
n_pass = sum(1 for _, ok in RESULTS if ok)
n_fail = sum(1 for _, ok in RESULTS if not ok)
print(f"\n{n_pass} passed, {n_fail} failed of {len(RESULTS)} checks")
if n_fail == 0:
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED")
    sys.exit(1)
