#!/usr/bin/env python3
"""investigation 2, claim 2.2: the alpha = pi identity (pure arithmetic).

Pre-registered claim (status_board.md claim 2.2): the character value
alpha = (-1 + i sqrt7)/2 of chi_U on the 7A class satisfies: -conj(alpha)
is (up to the stated unit/conjugation) a prime element pi of O_{Q(sqrt-7)}
above 2, N(pi) = 2.  Success criteria: verify N(alpha) = 2, alpha*abar = 2,
and relate the Frobenius trace a_2(E) for E = X_0(49) (the conductor-49 CM
curve) to alpha + abar = -1, with sign conventions explicit.

Everything below is elementary exact arithmetic (sympy / Fraction); the
elliptic-curve traces a_p are obtained by BRUTE-FORCE POINT COUNTING on the
stated Weierstrass models, not copied from tables (LMFDB values are then
quoted in NOTES.md as an independent cross-check).

Run:
  python3 cert_rayclass_alpha_prime_arithmetic.py    (cwd = this directory)
"""
from __future__ import annotations

import sympy as sp
from fractions import Fraction

CHECKS: dict[str, bool] = {}


def check(name: str, val: bool) -> None:
    CHECKS[name] = bool(val)
    print(f"  [{'PASS' if val else 'FAIL'}] {name}")


# ---------------------------------------------------------------------------
# Part 1: alpha and the ring O = Z[(1+sqrt-7)/2]
# ---------------------------------------------------------------------------
print("Part 1: alpha, the ring of integers, and the primes above 2")

s7 = sp.sqrt(-7)                      # i*sqrt(7)
alpha = (-1 + s7) / 2                 # chi_U(7A), = zeta7+zeta7^2+zeta7^4
abar = (-1 - s7) / 2                  # chi_U(7B)
omega = (1 + s7) / 2                  # standard generator of O
obar = (1 - s7) / 2

check("alpha_times_abar_equals_2", sp.simplify(alpha * abar - 2) == 0)
check("alpha_plus_abar_equals_minus_1", sp.simplify(alpha + abar + 1) == 0)
x = sp.symbols("x")
check("alpha_minpoly_x2+x+2",
      sp.expand((x - alpha) * (x - abar)) == x**2 + x + 2)
check("omega_minpoly_x2-x+2",
      sp.expand((x - omega) * (x - obar)) == x**2 - x + 2)

# Field discriminant: -7 = 1 mod 4, so disc(Q(sqrt-7)) = -7 and
# O = Z[(1+sqrt-7)/2].  (Standard; recorded, not re-proved.)
check("disc_is_minus7_case", (-7) % 4 == 1)

# 2 splits: -7 = 1 (mod 8), so the Kronecker symbol (-7/2) = +1.
check("minus7_is_1_mod_8", (-7) % 8 == 1)
# Direct verification: the minimal polynomial of omega factors mod 2 into
# DISTINCT linear factors  x^2 - x + 2 = x(x+1) (mod 2)  => 2 splits
# (distinct roots => unramified; two factors => split, O/2O = F2 x F2).
f_mod2 = sp.Poly(x**2 - x + 2, x, modulus=2)
factors = sp.factor_list(f_mod2)
lin = factors[1]
check("minpoly_splits_mod_2_two_distinct_linear_factors",
      len(lin) == 2 and all(mult == 1 and sp.degree(p) == 1
                            for p, mult in lin))

# 2 = omega * obar with N(omega) = N(obar) = 2  => (omega),(obar) are the
# two primes above 2 (norm-2 elements generate prime ideals).
check("2_equals_omega_times_obar", sp.simplify(omega * obar - 2) == 0)
check("N_omega_is_2", sp.simplify(omega * obar) == 2)

# The two primes are distinct: omega/obar is not an algebraic integer
# (its minimal polynomial over Q is not monic-integral).
ratio = sp.simplify(omega / obar)
mp = sp.minimal_polynomial(ratio, x)
check("omega_over_obar_not_integral",
      sp.Poly(mp, x).LC() != 1 or any(not c.is_integer
                                      for c in sp.Poly(mp, x).all_coeffs()))

# Class number h(-7) = 1 via the Minkowski bound:
# MB = (2/pi) * sqrt(7) < 2, so every class contains an ideal of norm 1.
mb = sp.Rational(2, 1) / sp.pi * sp.sqrt(7)
check("minkowski_bound_below_2", sp.N(mb) < 2)
# Units: imaginary quadratic with disc not in {-3,-4}  =>  O^x = {+-1}.
check("units_pm1_disc_not_m3_m4", -7 not in (-3, -4))

# The exact expression of alpha in terms of the primes above 2:
#   alpha  = omega - 1 = -obar     (so (alpha) = (obar) = pbar)
#   abar   = obar  - 1 = -omega    (so (abar)  = (omega) = p)
# i.e.  -abar = omega = pi  is EXACTLY the status board's prime pi above 2.
check("alpha_equals_omega_minus_1", sp.simplify(alpha - (omega - 1)) == 0)
check("alpha_equals_minus_obar", sp.simplify(alpha + obar) == 0)
check("abar_equals_minus_omega", sp.simplify(abar + omega) == 0)
check("minus_abar_is_pi_with_norm_2",
      sp.simplify(-abar - omega) == 0 and sp.simplify(omega * obar) == 2)

# ---------------------------------------------------------------------------
# Part 2: a_2 of the conductor-49 CM curve by direct point counting
# ---------------------------------------------------------------------------
print("Part 2: Frobenius traces of E = X_0(49) by brute-force point counting")

# Cremona 49a1 = LMFDB 49.a4 = X_0(49):  y^2 + xy = x^3 - x^2 - 2x - 1
#   (Elkies, Eightfold Way pp. 68-69: E_k of conductor 49, tables 49A/49-A1,
#    and E_k isomorphic with X_0(49).)
A1, A2, A3, A4, A6 = 1, -1, 0, -2, -1

# discriminant of a general Weierstrass model (exact, standard formulas)
def wei_disc(a1, a2, a3, a4, a6):
    b2 = a1 * a1 + 4 * a2
    b4 = 2 * a4 + a1 * a3
    b6 = a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    return -b2 * b2 * b8 - 8 * b4**3 - 27 * b6 * b6 + 9 * b2 * b4 * b6


disc = wei_disc(A1, A2, A3, A4, A6)
print(f"  disc(49a1 model) = {disc} = -(7^3)? {disc == -7**3}")
check("model_disc_is_minus_343_good_reduction_away_from_7", disc == -7**3)


def count_affine_Fp(p, a1, a2, a3, a4, a6):
    n = 0
    for X in range(p):
        for Y in range(p):
            if (Y * Y + a1 * X * Y + a3 * Y
                    - (X**3 + a2 * X * X + a4 * X + a6)) % p == 0:
                n += 1
    return n


def a_p(p, coeffs):
    return p + 1 - (count_affine_Fp(p, *coeffs) + 1)  # +1 = point at infinity


coeffs = (A1, A2, A3, A4, A6)
a2E = a_p(2, coeffs)
print(f"  a_2(49a1) = {a2E}   (counted: #E(F_2) = {count_affine_Fp(2, *coeffs) + 1})")
check("a2_equals_plus_1", a2E == 1)
check("a2_equals_omega_plus_obar", sp.simplify(omega + obar - a2E) == 0)
check("a2_equals_MINUS_alpha_plus_abar",
      sp.simplify(a2E + (alpha + abar)) == 0)

# a_p for more small primes, split (p = 1,2,4 mod 7) vs inert (3,5,6 mod 7):
print("  p | a_p (counted) | split/inert in Q(sqrt-7) | pi with N(pi)=p")
for p in [3, 5, 11, 13, 17, 19, 23, 29]:
    ap = a_p(p, coeffs)
    split = pow(-7 % p, (p - 1) // 2, p) == 1  # Legendre(-7, p), p odd, p!=7
    tag = "split" if split else "inert"
    if split:
        # find u,v with u^2 + 7 v^2 = 4p and u = +-a_p (Deuring)
        sols = [(u, v) for u in range(-2 * p, 2 * p + 1)
                for v in range(-2 * p, 2 * p + 1) if u * u + 7 * v * v == 4 * p]
        ok = any(u == ap for u, v in sols)
        pi_str = f"pi=({ap}+v*sqrt-7)/2, 4p-a_p^2=7v^2 ok={ok}"
        check(f"split_p{p}_ap_is_trace_of_norm_p_element", ok and ap != 0)
    else:
        pi_str = "-"
        check(f"inert_p{p}_ap_zero", ap == 0)
    print(f"  {p:2d} | {ap:3d} | {tag} | {pi_str}")

# supersingular/ramified prime 7: additive reduction (conductor 49), skip.

# ---------------------------------------------------------------------------
# Part 3: the FLS model of E and isogeny-class invariance of a_p
# ---------------------------------------------------------------------------
print("Part 3: FLS curve E^0_7 : y^2 = x^3 - 1715x + 33614  vs Cremona 49a3")

# c4/c6 comparison: [1,-1,0,-107,552] (Cremona 49a3 = LMFDB 49.a2) should be
# the same curve as y^2 = x^3 - 1715x + 33614 up to u=2 rescaling.
def c4c6(a1, a2, a3, a4, a6):
    b2 = a1 * a1 + 4 * a2
    b4 = 2 * a4 + a1 * a3
    b6 = a3 * a3 + 4 * a6
    return (b2 * b2 - 24 * b4, -b2**3 + 36 * b2 * b4 - 216 * b6)


c4a, c6a = c4c6(1, -1, 0, -107, 552)
c4b, c6b = c4c6(0, 0, 0, -1715, 33614)
check("fls_curve_is_49a3_up_to_u2",
      c4b == c4a * 2**4 and c6b == c6a * 2**6)

# same a_p on both models for odd good p (isogeny-class invariance, checked
# empirically -- 49a3 has bad reduction only at 7; the short model is
# non-minimal at 2 so compare only at odd primes there):
for p in [3, 5, 11, 13]:
    check(f"a{p}_same_49a1_49a3",
          a_p(p, coeffs) == a_p(p, (1, -1, 0, -107, 552)))
check("a2_same_49a1_49a3", a_p(2, coeffs) == a_p(2, (1, -1, 0, -107, 552)))

# j-invariant -3375 = -15^3 (Elkies (2.10) ff.; CM by O_k):
c4m, c6m = c4c6(*coeffs)
jnum = sp.Integer(c4m) ** 3
jden = sp.Integer(c4m) ** 3 - sp.Integer(c6m) ** 2  # 1728*disc
j = sp.Rational(1728) * jnum / jden
check("j_invariant_minus_3375", j == -3375)

# ---------------------------------------------------------------------------
# Part 4: Klein-quartic point counts vs Frobenius eigenvalues {-alpha,-abar}
# ---------------------------------------------------------------------------
print("Part 4: #C(F_2^n) for the FLS Q-model of the Klein quartic")

# FLS (arXiv:1712.07105, sec.3): C^0_7 :
#   x^4+y^4+z^4 + 6(xy^3+yz^3+zx^3) - 3(x^2y^2+y^2z^2+z^2x^2)
#   + 3xyz(x+y+z) = 0,
# taken from Elkies (1.22); Jac(C^0_7) ~_Q (E^0_7)^3  (FLS Prop 3.1).
# Consequence (Weil): #C(F_{2^n}) = 2^n + 1 - 3*(omega^n + obar^n),
# i.e. the Frobenius eigenvalues at 2 on H^1 are {omega, obar} =
# {-abar, -alpha}, each with multiplicity 3: MINUS the chi_U values at 7A/7B.

def gf2n_elements(modpoly_bits, n):
    """Elements of F_{2^n} as ints (bit i = coeff of t^i)."""
    return list(range(1 << n))


def gf_mul(a, b, modbits, n):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a >> n & 1:
            a ^= modbits
        a &= (1 << (n + 1)) - 1
        if a >> n:
            a ^= modbits
    return r


def make_field(n):
    # irreducible polynomials over F_2: t (n=... unused), t^2+t+1, t^3+t+1,
    # t^4+t+1
    mods = {1: 0b10, 2: 0b111, 3: 0b1011, 4: 0b10011}
    modbits = mods[n]
    els = list(range(1 << n))

    def mul(a, b):
        return gf_mul(a, b, modbits, n)

    return els, mul


def quartic_fls(xx, yy, zz, mul):
    def m(*args):
        r = args[0]
        for a in args[1:]:
            r = mul(r, a)
        return r
    # char 2: -1 = 1, 6 = 0, 3 = 1  => the FLS quartic reduces mod 2 to
    # x^4+y^4+z^4 + (x^2y^2+y^2z^2+z^2x^2) + xyz(x+y+z)
    t = 0
    t ^= m(xx, xx, xx, xx) ^ m(yy, yy, yy, yy) ^ m(zz, zz, zz, zz)
    t ^= m(xx, xx, yy, yy) ^ m(yy, yy, zz, zz) ^ m(zz, zz, xx, xx)
    t ^= m(xx, yy, zz, xx) ^ m(xx, yy, zz, yy) ^ m(xx, yy, zz, zz)
    return t


def quartic_klein(xx, yy, zz, mul):
    def m(*args):
        r = args[0]
        for a in args[1:]:
            r = mul(r, a)
        return r
    return m(xx, xx, xx, yy) ^ m(yy, yy, yy, zz) ^ m(zz, zz, zz, xx)


def count_projective(n, quartic):
    els, mul = make_field(n)
    pts = 0
    # projective representatives: (1:y:z), (0:1:z), (0:0:1)
    for yy in els:
        for zz in els:
            if quartic(1, yy, zz, mul) == 0:
                pts += 1
    for zz in els:
        if quartic(0, 1, zz, mul) == 0:
            pts += 1
    if quartic(0, 0, 1, mul) == 0:
        pts += 1
    return pts


def power_sum(n):
    """omega^n + obar^n, exact."""
    return int(sp.simplify(omega**n + obar**n))


for n in (1, 2, 3):
    cnt = count_projective(n, quartic_fls)
    pred = 2**n + 1 - 3 * power_sum(n)
    print(f"  FLS model  #C(F_{2**n}) = {cnt}, "
          f"predicted 2^{n}+1-3(omega^{n}+obar^{n}) = {pred}")
    check(f"fls_klein_count_F{2**n}_matches_cube_of_E", cnt == pred)

print("  (contrast) standard model x^3 y + y^3 z + z^3 x over F_2^n:")
for n in (1, 2, 3):
    cnt = count_projective(n, quartic_klein)
    pred = 2**n + 1 - 3 * power_sum(n)
    print(f"    standard model #C(F_{2**n}) = {cnt}  "
          f"(cube-of-E prediction would be {pred}; "
          f"match={cnt == pred})  [twist-sensitivity data point]")

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
print()
nfail = sum(1 for v in CHECKS.values() if not v)
print(f"H2.2 checks: {len(CHECKS) - nfail}/{len(CHECKS)} passed")
if nfail:
    for k, v in CHECKS.items():
        if not v:
            print("  FAILED:", k)
    raise SystemExit(1)
print("H2.2 VERIFIED at the arithmetic level. Interpretation: see NOTES.md")
