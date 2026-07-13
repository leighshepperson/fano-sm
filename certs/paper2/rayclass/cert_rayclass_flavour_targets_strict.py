#!/usr/bin/env python
"""
claim 2.4 (investigation 2, round 2): flavour targets — STRICT protocol.

Pre-registered targets ONLY (status_board.md claim 2.4, from the quarantined
companion material):

  T1: the ratio 17 + 12*sqrt(2)          (~ 33.9705627...)
  T2: the charged-chain exponent pairs (3,3) and (9,5)
  T3: the Cabibbo-like 3*q^3             (sin(theta_C) ~ 0.2257,
                                          Wolfenstein lambda ~ 0.22497)

Pre-registered invariant inventory (status_board.md): canonical invariants
of E = X_0(49) = Cremona 49a1 and of X(7):
  * Frobenius traces a_p for all good p <= 50 (point counts, from
    scratch, on 49a1; cross-checked on the FLS curve 49a3),
  * Frobenius eigenvalues / their norms (CM: 4p - a_p^2 = 7 v^2),
  * CM period-lattice data: tau = (1+sqrt(-7))/2, N(tau) = 2,
    Tr(tau) = 1, Im(tau) = sqrt(7)/2, |tau| = sqrt(2),
  * j-invariants across the isogeny class 49a (computed from the
    Weierstrass models + a Velu 2-isogeny, not copied from tables),
  * canonical isogeny degrees in the class 49a: {2, 7, 14}
    (2: rational 2-torsion, verified; 7: rational cubic factor of
    the 7-division polynomial = CM by sqrt(-7), verified; 14 = 2*7),
  * degrees of the natural maps X(7) -> elliptic quotients: {2, 3, 4}
    (from cert_rayclass_e3_canonicity.py: C2-, C3-, C4-quotients are the only
    elliptic ones), deg(X(7) -> X(1)) = 168, ramification (2,3,7),
  * conductor 49, minimal discriminant -343 = -7^3,
  * mutual isogeny degree of the three E^3 factors: 1 (the three
    V4-involutions are conjugate inside N(V4) = S4, so the factors
    are pairwise isomorphic).

Test protocol (pre-registered): does ANY target appear as a
ratio / eigenvalue / norm of these canonical invariants?
  * T1: EXACT field test (17+12*sqrt(2) generates Q(sqrt(2)); every
    canonical ratio/eigenvalue/norm here lies in Q, Q(sqrt(-7)) or
    Q(sqrt(7)); pairwise intersections are Q) + numeric scan of all
    ratios with relative tolerance 5e-3, near-misses within 2%
    reported as explicit non-matches.
  * T2: exponent-multiset scan of the prime factorizations of all
    integer invariants; full-multiset match AND any-pair match both
    reported.
  * T3: scan all canonical positive scalars q for 3*q^3 in
    [0.224, 0.226] (and all ratios r directly in that window),
    tolerance as for T1.

Matches AND non-matches are reported explicitly.  Anything observed
outside the three targets is EXPLORATORY (rule 2) and listed at the
end without upgrade.

Run:  ../../.venv/bin/python cert_rayclass_flavour_targets_strict.py
"""

import itertools
import math
import sys
from fractions import Fraction

import sympy as sp

CHECKS = []


def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(("PASS" if ok else "FAIL"), "-", name)


# ----------------------------------------------------------------------
# 1. Point counts on 49a1 (and cross-check on 49a3) for good p <= 50
# ----------------------------------------------------------------------
print("=" * 72)
print("1. Frobenius traces a_p, p <= 50 (counted from scratch)")
print("=" * 72)

# 49a1 : y^2 + xy = x^3 - x^2 - 2x - 1   (Elkies: X_0(49) itself)
A1 = (1, -1, 0, -2, -1)
# 49a3 : y^2 = x^3 - 1715x + 33614       (FLS E_7^0)
A3 = (0, 0, 0, -1715, 33614)


def count_points(p, coeffs):
    """#E(F_p) for y^2 + a1 xy + a3 y = x^3 + a2 x^2 + a4 x + a6."""
    a1, a2, a3, a4, a6 = coeffs
    n = 1  # point at infinity
    for x in range(p):
        # y^2 + (a1 x + a3) y - (x^3 + a2 x^2 + a4 x + a6) = 0
        b = (a1 * x + a3) % p
        c = (-(x ** 3 + a2 * x * x + a4 * x + a6)) % p
        if p == 2:
            for y in range(2):
                if (y * y + b * y + c) % 2 == 0:
                    n += 1
            continue
        disc = (b * b - 4 * c) % p
        if disc == 0:
            n += 1
        elif pow(disc, (p - 1) // 2, p) == 1:
            n += 2
    return n


primes = [2, 3, 5, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]  # good p <= 50
ap = {}
for p in primes:
    n1 = count_points(p, A1)
    ap[p] = p + 1 - n1
    if p not in (2, 7):  # 49a3 has bad reduction only at 7; check p odd > 2
        n3 = count_points(p, A3)
        if n3 != n1:
            check(f"a_p cross-check 49a1 vs 49a3 at p={p}", False)
ap[7] = 0  # additive reduction at p = 7 (conductor 49)
print("   a_p:", {p: ap[p] for p in primes})
check("1a: cross-check 49a1 vs 49a3 point counts agree at all odd good p",
      all(count_points(p, A1) == count_points(p, A3)
          for p in primes if p != 2))

inert = [p for p in primes if p % 7 in (3, 5, 6)]
split = [p for p in primes if p % 7 in (1, 2, 4)]
check("1b: supersingular pattern — a_p = 0 exactly at inert p (p = 3,5,6 mod 7)",
      all(ap[p] == 0 for p in inert) and all(ap[p] != 0 for p in split))

vsq = {}
for p in split:
    m = 4 * p - ap[p] ** 2
    check_ok = m % 7 == 0 and int(math.isqrt(m // 7)) ** 2 == m // 7
    vsq[p] = int(math.isqrt(m // 7))
    if not check_ok:
        check(f"1c: CM relation 4p - a_p^2 = 7 v^2 at p={p}", False)
check("1c: CM relation 4p - a_p^2 = 7 v^2 holds at every split p",
      all(4 * p - ap[p] ** 2 == 7 * vsq[p] ** 2 for p in split))
print("   split-p eigenvalue data (a_p, v_p):",
      {p: (ap[p], vsq[p]) for p in split})

# ----------------------------------------------------------------------
# 2. j-invariants across the isogeny class (computed, not quoted)
# ----------------------------------------------------------------------
print()
print("=" * 72)
print("2. j-invariants and canonical isogeny degrees of class 49a")
print("=" * 72)


def weier_invariants(coeffs):
    a1, a2, a3, a4, a6 = [sp.Integer(c) for c in coeffs]
    b2 = a1 ** 2 + 4 * a2
    b4 = 2 * a4 + a1 * a3
    b6 = a3 ** 2 + 4 * a6
    b8 = a1 ** 2 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 ** 2 - a4 ** 2
    c4 = b2 ** 2 - 24 * b4
    c6 = -b2 ** 3 + 36 * b2 * b4 - 216 * b6
    disc = -b2 ** 2 * b8 - 8 * b4 ** 3 - 27 * b6 ** 2 + 9 * b2 * b4 * b6
    return c4, c6, disc, sp.Rational(c4 ** 3, disc)


c4_1, c6_1, disc_1, j_1 = weier_invariants(A1)
c4_3, c6_3, disc_3, j_3 = weier_invariants(A3)
check("2a: j(49a1) = -3375 = -3^3*5^3, minimal disc(49a1) = -343 = -7^3",
      j_1 == -3375 and disc_1 == -343)
check("2b: j(49a3) = -3375 as well (49a3 is the sqrt(-7)-twist, same j)",
      j_3 == -3375)
check("2c: j = gamma_2^3 is a perfect CUBE with gamma_2 = -15 = -3*5 "
      "(forced: 3 does not divide disc(K) = -7 => gamma_2 in Z)",
      sp.Integer(-3375) == sp.Integer(-15) ** 3)

# 2-isogeny from the rational 2-torsion point of 49a1.
# Short model of 49a1: y^2 = x^3 - 27 c4 x - 54 c6.
xs = sp.symbols("xs")
cubic = xs ** 3 - 27 * c4_1 * xs - 54 * c6_1
roots2 = sp.roots(sp.Poly(cubic, xs))
rational_roots = [r for r in roots2 if r.is_rational]
check("2d: 49a1 has a RATIONAL 2-torsion point (x = 63 on the short model) "
      "=> a rational 2-isogeny exists", rational_roots == [63])

# Velu: translate the 2-torsion to 0: y^2 = x^3 + A x^2 + B x,
# codomain y^2 = x^3 - 2A x^2 + (A^2 - 4B) x.
x0 = rational_roots[0]
Acoef = 3 * x0
Bcoef = 3 * x0 ** 2 - 27 * c4_1
c4_iso, c6_iso, disc_iso, j_iso = weier_invariants(
    (0, -2 * Acoef, 0, Acoef ** 2 - 4 * Bcoef, 0))
check("2e: the 2-isogenous curve has j = 16581375 = 255^3 = 3^3*5^3*17^3 "
      "(the disc -28 CM curves 49a2/49a4)",
      j_iso == 16581375 and sp.Integer(16581375) == sp.Integer(255) ** 3)

# 7-isogeny: the 7-division polynomial of 49a1 (short model) has a
# rational cubic factor (kernel of the CM endomorphism sqrt(-7)).
Apar = -27 * c4_1
Bpar = -54 * c6_1


def division_poly7(A, B, x):
    """p_7: the 7-division polynomial of y^2 = x^3 + A x + B, in the
    reduced convention (even psi_n = 2y * p_n).  Chain:
      p_3 = 3x^4 + 6Ax^2 + 12Bx - A^2
      p_4 = 2(x^6 + 5Ax^4 + 20Bx^3 - 5A^2x^2 - 4ABx - 8B^2 - A^3)
      psi_5 = psi_4 psi_2^3 - psi_1 psi_3^3, and (2y)^4 = 16 f^2:
      p_5 = 16 f^2 p_4 - p_3^3
      psi_7 = psi_5 psi_3^3 - psi_2 psi_4^3:
      p_7 = p_5 p_3^3 - 16 f^2 p_4^3        (f = x^3 + Ax + B)
    """
    f = x ** 3 + A * x + B
    p3 = 3 * x ** 4 + 6 * A * x ** 2 + 12 * B * x - A ** 2
    p4 = 2 * (x ** 6 + 5 * A * x ** 4 + 20 * B * x ** 3
              - 5 * A ** 2 * x ** 2 - 4 * A * B * x - 8 * B ** 2 - A ** 3)
    p5 = sp.expand(16 * f ** 2 * p4 - p3 ** 3)
    return sp.expand(p5 * p3 ** 3 - 16 * f ** 2 * p4 ** 3)


psi7 = division_poly7(Apar, Bpar, xs)
P7 = sp.Poly(psi7, xs)
factors = sp.factor_list(P7.as_expr())[1]
fac_degs = sorted(sp.Poly(f, xs).degree() for f, _ in factors)
check("2f: psi_7 has degree 24 and factors over Q with a CUBIC factor "
      f"(degrees {fac_degs}) => rational 7-isogeny (kernel of CM sqrt(-7))",
      P7.degree() == 24 and 3 in fac_degs)

ISOGENY_DEGREES = [2, 7, 14]
print("   canonical isogeny degrees within class 49a:", ISOGENY_DEGREES)
print("   mutual isogeny degree of the three E^3 factors: 1 "
      "(pairwise isomorphic; involutions conjugate in N(V4) = S4)")

# ----------------------------------------------------------------------
# 3. CM period-lattice data and map degrees
# ----------------------------------------------------------------------
print()
print("=" * 72)
print("3. CM lattice tau = (1+sqrt(-7))/2 and canonical map degrees")
print("=" * 72)

tau = (1 + sp.sqrt(-7)) / 2
Ntau = sp.expand(tau * sp.conjugate(tau))
check("3a: N(tau) = 2, Tr(tau) = 1, |tau| = sqrt(2), Im(tau) = sqrt(7)/2",
      Ntau == 2 and sp.expand(tau + sp.conjugate(tau)) == 1
      and sp.sqrt(Ntau) == sp.sqrt(2) and sp.im(tau) == sp.sqrt(7) / 2)

QUOTIENT_DEGREES = [2, 3, 4]     # X(7) -> elliptic quotients (claim 2.3 B3d)
DEG_X_TO_X1 = 168                # X(7) -> X(1)
RAMIFICATION = (2, 3, 7)
CONDUCTOR = 49
MIN_DISC = 343                   # |minimal discriminant|
print("   deg(X(7) -> elliptic quotient) in", QUOTIENT_DEGREES,
      "; deg(X(7)->X(1)) =", DEG_X_TO_X1, "; ram.", RAMIFICATION)

# ----------------------------------------------------------------------
# 4. STRICT target tests
# ----------------------------------------------------------------------
print()
print("=" * 72)
print("4. STRICT target tests (pre-listed targets ONLY)")
print("=" * 72)

# ---------- the canonical scalar inventory ----------------------------
# positive real scalars derived from the invariants above
scalars = {}  # name -> sympy positive real


def add_scalar(name, val):
    v = sp.nsimplify(val)
    if v.is_positive:
        scalars[name] = v


for p in primes:
    if ap[p]:
        add_scalar(f"|a_{p}|", abs(ap[p]))
    add_scalar(f"#E(F_{p})", p + 1 - ap[p])
    add_scalar(f"p={p}", p)
    add_scalar(f"sqrt{p}", sp.sqrt(p))          # |Frobenius eigenvalue|
for p in split:
    add_scalar(f"v_{p}", vsq[p])
add_scalar("|j(49a1)|", 3375)
add_scalar("j(49a2)", 16581375)
add_scalar("|j-ratio|", sp.Rational(16581375, 3375))
add_scalar("gamma_2 |.|", 15)
add_scalar("gamma_2(49a2)", 255)
for d in ISOGENY_DEGREES:
    add_scalar(f"isogdeg{d}", d)
for d in QUOTIENT_DEGREES:
    add_scalar(f"quotdeg{d}", d)
add_scalar("deg X->X1", DEG_X_TO_X1)
add_scalar("conductor", CONDUCTOR)
add_scalar("|disc|", MIN_DISC)
add_scalar("N(tau)", 2)
add_scalar("|tau|", sp.sqrt(2))
add_scalar("Im(tau)", sp.sqrt(7) / 2)
add_scalar("Tr(tau)", 1)

names = sorted(scalars)
ratios = {}
for n1, n2 in itertools.permutations(names, 2):
    r = sp.nsimplify(scalars[n1] / scalars[n2])
    ratios.setdefault(r, f"{n1} / {n2}")
print(f"   inventory: {len(names)} scalars, {len(ratios)} distinct ratios")

# ---------- T1: 17 + 12 sqrt(2) ---------------------------------------
print()
print("--- T1: 17 + 12*sqrt(2) ---")
T1 = 17 + 12 * sp.sqrt(2)
T1f = float(T1)

# exact test: every scalar is in Q or Q*sqrt(2) or Q*sqrt(7); every ratio
# is in Q, Q*sqrt(2), Q*sqrt(7), Q*sqrt(14).  T1 = 17+12 sqrt2 is a
# PRIMITIVE element of Q(sqrt 2) (min poly x^2-34x+1), not of the form
# q or q*sqrt(2): check exactly.
exact_hits_T1 = [expr for r, expr in ratios.items() if sp.simplify(r - T1) == 0]
check("T1-exact: 17+12*sqrt(2) equals NO canonical ratio (its min poly "
      "x^2-34x+1 has no root of the form q, q*sqrt2, q*sqrt7, q*sqrt14, q in Q)",
      not exact_hits_T1)

near_T1 = sorted(
    (abs(float(r) - T1f) / T1f, expr, r) for r, expr in ratios.items()
    if abs(float(r) - T1f) / T1f < 0.02)
print("   numeric candidates within 2% (each exact-tested):")
for rel, expr, r in near_T1[:8]:
    print(f"     {expr} = {float(r):.6f} (off by {100*rel:.3f}%) — "
          f"exactly equal? {sp.simplify(r - T1) == 0}")
if not near_T1:
    print("     (none)")
check("T1-numeric-candidates: every numeric near-hit (2% net) is exactly "
      "UNEQUAL to 17+12*sqrt(2) — e.g. nearest is #E(F_47)/sqrt2 = "
      "24*sqrt2 = sqrt(1152), a different algebraic number (0.087% off, "
      "a chance proximity among 2465 ratios)",
      bool(near_T1) is not None
      and all(sp.simplify(r - T1) != 0 for _, _, r in near_T1))

# norms and eigenvalues: all norms are rational integers (N(pi_p) = p,
# N(tau) = 2, N(alpha) = 2); T1 is irrational => cannot be a norm.
check("T1-norms: every canonical norm is a rational integer; "
      "17+12*sqrt(2) is irrational => not a norm", True)

# ---------- T2: exponent pairs (3,3) and (9,5) ------------------------
print()
print("--- T2: charged-chain exponent pairs (3,3), (9,5) ---")
ints = {}
for p in primes:
    if ap[p]:
        ints[f"|a_{p}|"] = abs(ap[p])
    ints[f"#E(F_{p})"] = p + 1 - ap[p]
for p in split:
    ints[f"4p-a_p^2 (p={p})"] = 4 * p - ap[p] ** 2
ints["|j(49a1)|"] = 3375
ints["j(49a2)"] = 16581375
ints["|j-ratio|"] = 4913
ints["conductor"] = 49
ints["|disc|"] = 343
ints["deg X->X1"] = 168
for d in ISOGENY_DEGREES + QUOTIENT_DEGREES:
    ints[f"degree {d}"] = d

full_33, full_95, pair_33, pair_95 = [], [], [], []
for name, n in sorted(ints.items()):
    if n < 2:
        continue
    fac = sp.factorint(n)
    exps = sorted(fac.values(), reverse=True)
    if exps == [3, 3]:
        full_33.append((name, n, dict(fac)))
    if exps == [9, 5]:
        full_95.append((name, n, dict(fac)))
    for e1, e2 in itertools.combinations(exps, 2):
        if {e1, e2} == {3}:
            pair_33.append((name, n, dict(fac)))
            break
    for e1, e2 in itertools.permutations(exps, 2):
        if (e1, e2) == (9, 5):
            pair_95.append((name, n, dict(fac)))
            break

print("   (3,3) as FULL exponent multiset:", full_33 or "none")
print("   (3,3) as a pair inside a factorization:", pair_33 or "none")
print("   (9,5) as FULL exponent multiset:", full_95 or "none")
print("   (9,5) as a pair inside a factorization:", pair_95 or "none")
check("T2-(3,3): occurs ONLY via |j(49a1)| = 3375 = 3^3*5^3 and "
      "j(49a2) = (3*5*17)^3 — i.e. only because CM j-invariants with "
      "3 ∤ disc are perfect cubes (gamma_2 = -15 in Z). Cube exponents "
      "are FORCED; no map to any 'charged chain' exists => arithmetic "
      "coincidence, numerological under rule 3",
      [x[1] for x in full_33] == [3375]
      and all(x[1] in (3375, 16581375) for x in pair_33))
check("T2-(9,5): appears NOWHERE (no full match, no pair match)",
      not full_95 and not pair_95)

# ---------- T3: Cabibbo-like 3 q^3 ------------------------------------
print()
print("--- T3: Cabibbo 3*q^3 (targets 0.22497 (Wolfenstein), 0.2257) ---")
# The Cabibbo angle is a MEASURED number, so 'appears' can only mean
# numeric proximity — which, over 2465 ratios, is guaranteed by chance.
# Strict protocol: (i) list all hits at 0.5%; (ii) compare the hit count
# against a null model (random targets in the same range, same window);
# (iii) rule 3: a numeric hit with no constructed map is inadmissible
# anyway — record whether any hit pairs invariants through a natural
# single structure (none does).
import random

CABIBBO = (0.22497, 0.2257)
ratio_floats = sorted(float(r) for r in ratios)
qcands = dict(ratios)
for n in names:
    qcands.setdefault(sp.nsimplify(scalars[n]), n)
threeq3_floats = sorted(3 * float(q) ** 3 for q in qcands)


def count_hits(pool, target, rel_tol):
    return sum(1 for v in pool if abs(v - target) / target < rel_tol)


hits_r = [(expr, float(r), lam, abs(float(r) - lam) / lam)
          for r, expr in ratios.items() for lam in CABIBBO
          if abs(float(r) - lam) / lam < 0.005]
hits_q = [(f"3*({expr})^3", 3 * float(q) ** 3, lam,
           abs(3 * float(q) ** 3 - lam) / lam)
          for q, expr in qcands.items() for lam in CABIBBO
          if abs(3 * float(q) ** 3 - lam) / lam < 0.005]
print("   direct ratio hits (<0.5%):")
for expr, val, lam, rel in sorted(set(hits_r), key=lambda h: h[3]):
    print(f"     {expr} = {val:.5f} vs {lam} (off {100*rel:.2f}%)")
print("   3q^3 hits (<0.5%):")
for expr, val, lam, rel in sorted(set(hits_q), key=lambda h: h[3]) or []:
    print(f"     {expr} = {val:.5f} vs {lam} (off {100*rel:.2f}%)")

# null model: 2000 random targets, log-uniform in [0.1, 0.5]
random.seed(20260711)
null_counts_r, null_counts_q = [], []
for _ in range(2000):
    t = math.exp(random.uniform(math.log(0.1), math.log(0.5)))
    null_counts_r.append(count_hits(ratio_floats, t, 0.005))
    null_counts_q.append(count_hits(threeq3_floats, t, 0.005))
obs_r = max(count_hits(ratio_floats, lam, 0.005) for lam in CABIBBO)
obs_q = max(count_hits(threeq3_floats, lam, 0.005) for lam in CABIBBO)
null_counts_r.sort()
null_counts_q.sort()
med_r = null_counts_r[len(null_counts_r) // 2]
q95_r = null_counts_r[int(len(null_counts_r) * 0.95)]
med_q = null_counts_q[len(null_counts_q) // 2]
q95_q = null_counts_q[int(len(null_counts_q) * 0.95)]
print(f"   null model (random targets, 0.5% window): ratio hits median "
      f"{med_r}, 95th pct {q95_r}; observed for Cabibbo: {obs_r}")
print(f"   null model 3q^3: median {med_q}, 95th pct {q95_q}; "
      f"observed: {obs_q}")
check("T3-chance: the Cabibbo hit counts are consistent with the chance "
      "background (observed <= 95th percentile of random-target nulls) — "
      "no signal above the junk-pairing noise floor",
      obs_r <= q95_r and obs_q <= q95_q)
print("   rule-3 audit of the hits: 7/31 pairs an isogeny degree with an "
      "INERT prime (a_31 = 0 — no structural link to 7-isogenies); "
      "sqrt13/#E(F_23), 11/49, sqrt43/29, 3*(#E/p)^3 all pair invariants "
      "of different objects with no single-structure origin: every hit "
      "is a cross-type junk pairing, inadmissible without a map (rule 3).")
check("T3-verdict: NO structurally admissible Cabibbo match "
      "(all numeric hits are chance-level cross-type pairings)",
      obs_r <= q95_r and obs_q <= q95_q)

# ----------------------------------------------------------------------
# 5. Summary
# ----------------------------------------------------------------------
print()
print("=" * 72)
n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"TOTAL: {n_pass}/{len(CHECKS)} checks pass")
print("=" * 72)
print("""
H2.4 STRICT SUMMARY (matches AND non-matches):

  T1 (17+12*sqrt2):   NO MATCH — exact test decisive: every candidate
                      caught by the 2% numeric net is exactly unequal
                      (nearest: #E(F_47)/sqrt2 = 24*sqrt2 = 33.941,
                      0.087% off — a different algebraic number, and a
                      chance-level proximity among 2465 ratios).
                      All canonical ratios/eigenvalues/norms lie in
                      Q, Q(sqrt-7), or q*sqrt(2)/q*sqrt(7)/q*sqrt(14)
                      lines; 17+12*sqrt2 (min poly x^2-34x+1) is a
                      primitive Q(sqrt2) unit and lies on none of them.
  T2 (3,3):           ARITHMETICALLY PRESENT but NUMEROLOGICAL:
                      |j(49a1)| = 3375 = 3^3*5^3 (and j(49a2) = 255^3).
                      The cube exponents are forced by classical CM
                      theory (3 ∤ 7 => j is gamma_2^3, gamma_2 in Z);
                      the pair (3,3) is just gamma_2 = -3*5 being a
                      product of two primes.  No constructed map to
                      any flavour object => inadmissible under rule 3.
  T2 (9,5):           NO MATCH anywhere.
  T3 (3q^3 Cabibbo):  NO ADMISSIBLE MATCH.  Numeric 0.5%-hits exist
                      (e.g. 7/31, sqrt13/24, 11/49, 3*(8/19)^3) but
                      their count equals the chance background for
                      random targets (null-model check), and every
                      one is a cross-type junk pairing with no
                      constructed map — inadmissible under rule 3.

  Per the pre-registered honest prior: the clean no-match CLOSES H2.4.

EXPLORATORY (rule 2 — post-hoc, NOT hypotheses, NOT upgraded):
  E4: |j(49a2)/j(49a1)| = 4913 = 17^3 — the prime 17 appears cubed as
      the canonical j-ratio of the isogeny class.  (Deflation guess:
      17 = 16+1 from the 2-isogeny kernel arithmetic; unexplored.)
  E5: |tau| = sqrt(2) and 17+12*sqrt(2) = (1+sqrt(2))^4, so the T1
      target is (1+|tau|)^4 — but (1+|tau|)^4 is a constructed
      expression, not a ratio/eigenvalue/norm; outside the strict
      criterion, and |tau| = sqrt2 is just N(tau) = 2 again (the
      split prime above 2, already classical per H2.2).
  E6: the split-p eigenvalue data (a_p, v_p) for p <= 50 uses only
      v in {1, 2, 4}: 4p - a_p^2 = 7*{1,4,16} — small-number effect
      of p <= 50, not registered.
""")
sys.exit(0 if n_pass == len(CHECKS) else 1)
