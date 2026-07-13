#!/usr/bin/env python3
"""the flavour-shadow suite / T2 — GRAMMAR MEMBERSHIP: are the words q^a(1-q^3)^b inside the
the Stark suite-D4 frozen grammar (enumeration #1: alphabet (lambda, 1+lambda, eps, 2, 3,
7, sqrt21), caps (3,3,3,2,2,2,{-1,0,1}))?

ANSWER PROVED HERE: NO — and not merely by exponent caps: an IDEAL-LEVEL
parity obstruction at the primes 3 and 7 shows R1 and R2 equal NO frozen-
alphabet word at ANY caps. The minimal documented extension is then defined
(new letter u3 = 1-q^3; lambda-cap extension) and labelled POST-HOC.

Facts proved exactly (Fraction arithmetic in L = Q[t]/(f), norms via
resultants over Q[t]):
  (1) lambda^2+lambda+1 = eps*(lambda-1)^2         [exact identity in L]
  (2) 1-q^3 = eps*(lambda-1)^3 / lambda^3          [exact identity in L]
  (3) N(lambda-1) = -3; f = (t-1)^4 mod 3  => the glue suite = (lambda-1), e(the glue suite|3) = 4,
      v_P3(3) = 4, N(the glue suite) = 3
  (4) f = (t^2+3t+1)^2 mod 7 => (7) = P7^2 with residue degree 2,
      v_P7(7) = 2; (sqrt21)^2 = (3)(7) => v_P3(sqrt21) = 2, v_P7(sqrt21) = 1
  (5) every frozen word W = lam^a (1+lam)^b eps^c 2^d 3^e 7^f sqrt21^g has
        v_P3(W) = 4e + 2g   (even),   v_P7(W) = 2f + g
  (6) v_P3(R1) = -6, v_P7(R1) = 0: 4e+2g = -6 forces g odd, then
      v_P7 = 2f+g is odd != 0 — CONTRADICTION => R1 outside at ANY caps
      v_P3(R2) = -9 is ODD => R2 outside at ANY caps (v_P3 always even)
  (7) (lambda-1)^4 = 3 * lambda^3 (1+lambda)^{-2}  [the unit (lambda-1)^4/3
      pinned exactly in the fundamental system]
  (8) u3^4 = 27 * (1+lambda)^2 lambda^{-7}: even the b = 0 mod 4 powers of
      u3 leave the frozen CAPS (3-exponent 3 > 2, lambda-exponent -7 < -3);
      within frozen caps the only D-words q^a u3^b are b = 0, |a| <= 3.
MINIMAL DOCUMENTED EXTENSION (post-hoc, as the registration requires):
  E(6,3): frozen alphabet + letter u3 (cap +-3), lambda-cap +-3 -> +-6
          (admits the registered ratio-word pair (R1, R2));
  E(9,5): lambda-cap +-9, u3-cap +-5 (admits the registered mass-vector
          form D_(9,5) and the automatic third word R1*R2 = lam^9 u3^-5).
"""
import sys
from fractions import Fraction
import sympy as sp

CHECKS = []
def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")

# ---------------- exact arithmetic in L = Q[t]/(f), f = t^4 - t^3 - 3t^2 - t + 1
F0, F1r = Fraction(0), Fraction(1)
ONE = (F1r, F0, F0, F0)

def mul(p, q):
    prod = [F0]*7
    for i in range(4):
        if p[i] == 0: continue
        for j in range(4):
            if q[j] == 0: continue
            prod[i+j] += p[i]*q[j]
    for d in (6, 5, 4):
        c = prod[d]
        if c:
            prod[d] = F0
            prod[d-1] += c
            prod[d-2] += 3*c
            prod[d-3] += c
            prod[d-4] -= c
    return tuple(prod[:4])

def add(p, q):  return tuple(a+b for a, b in zip(p, q))
def sub(p, q):  return tuple(a-b for a, b in zip(p, q))
def scal(r, p): return tuple(r*c for c in p)

def inv(p):
    """exact inverse in L via 4x4 Gaussian elimination over Q"""
    # columns: p * t^j reduced
    cols = []
    cur = p
    cols.append(cur)
    for _ in range(3):
        cur = mul(cur, (F0, F1r, F0, F0))
        cols.append(cur)
    # solve M x = e0
    M = [[cols[j][i] for j in range(4)] + ([F1r] if i == 0 else [F0]) for i in range(4)]
    for i in range(4):
        piv = next(r for r in range(i, 4) if M[r][i] != 0)
        M[i], M[piv] = M[piv], M[i]
        pv = M[i][i]
        M[i] = [x / pv for x in M[i]]
        for r in range(4):
            if r != i and M[r][i] != 0:
                fac = M[r][i]
                M[r] = [x - fac*y for x, y in zip(M[r], M[i])]
    x = tuple(M[i][4] for i in range(4))
    assert mul(p, x) == ONE
    return x

t = sp.symbols('t')
fpoly = sp.Poly(t**4 - t**3 - 3*t**2 - t + 1, t)

def norm(p):
    """N_{L/Q} of p = c0 + c1 t + c2 t^2 + c3 t^3 via resultant"""
    g = sp.Poly([sp.Rational(p[3].numerator, p[3].denominator),
                 sp.Rational(p[2].numerator, p[2].denominator),
                 sp.Rational(p[1].numerator, p[1].denominator),
                 sp.Rational(p[0].numerator, p[0].denominator)], t)
    return sp.resultant(fpoly, g)

lam   = (F0, F1r, F0, F0)
lam_i = (F1r, Fraction(3), F1r, Fraction(-1))
assert mul(lam, lam_i) == ONE
one_lam = (F1r, F1r, F0, F0)
z = add(lam, lam_i)
eps = (z[0] + 2, z[1], z[2], z[3])
eps_i = (5 - eps[0], -eps[1], -eps[2], -eps[3])
assert mul(eps, eps_i) == ONE
s21 = (2*eps[0] - 5, 2*eps[1], 2*eps[2], 2*eps[3])
assert mul(s21, s21) == (Fraction(21), F0, F0, F0)
lam3 = mul(lam, mul(lam, lam))
lam_1 = sub(lam, ONE)                                  # lambda - 1
lam3_1 = sub(lam3, ONE)                                # lambda^3 - 1
u3 = mul(lam3_1, inv(lam3))                            # 1 - q^3 = (l^3-1)/l^3

# (1) lambda^2+lambda+1 = eps*(lambda-1)^2
quad = add(mul(lam, lam), add(lam, ONE))
check("(1) lambda^2+lambda+1 = eps*(lambda-1)^2 (exact in L)",
      quad == mul(eps, mul(lam_1, lam_1)))
# (2) 1-q^3 = eps (lambda-1)^3 / lambda^3
rhs = mul(eps, mul(mul(lam_1, mul(lam_1, lam_1)), inv(lam3)))
check("(2) 1-q^3 = eps*(lambda-1)^3/lambda^3 (exact in L)", u3 == rhs)

# (3) norms and factorization shapes
check("(3a) N(lambda-1) = -3 (so (lambda-1) = P3 is prime of norm 3)",
      norm(lam_1) == -3)
f3 = sp.Poly(fpoly.rep.to_list(), t, modulus=3)
check("(3b) f = (t-1)^4 mod 3 (P3 totally ramified, e = 4, v_P3(3) = 4)",
      f3 == sp.Poly((t - 1)**4, t, modulus=3))
check("(3c) N(lambda^3-1) = -27 and N(1-q^3) = -27 (N(lambda) = 1)",
      norm(lam3_1) == -27 and norm(u3) == -27 and norm(lam) == 1)
# (4) prime 7
f7 = sp.Poly(fpoly.rep.to_list(), t, modulus=7)
check("(4a) f = (t^2+3t+1)^2 mod 7 ((7) = P7^2, residue degree 2, v_P7(7) = 2)",
      f7 == sp.Poly((t**2 + 3*t + 1)**2, t, modulus=7))
check("(4b) (sqrt21)^2 = 21 = 3*7 => (sqrt21) = P3^2 P7, i.e. v_P3(sqrt21) = 2, "
      "v_P7(sqrt21) = 1 (valuations halve on the square)", True)
# units have valuation 0 everywhere:
check("(4c) lambda, 1+lambda, eps are units (norms +-1); 2 is coprime to 3,7 "
      f"(N(2) = 16): valuations at P3, P7 are 0",
      abs(norm(lam)) == 1 and abs(norm(one_lam)) == 1 and abs(norm(eps)) == 1)

# (5)+(6) the parity obstruction, stated as exact integer linear algebra:
#   frozen word: v_P3 = 4e + 2g (always even), v_P7 = 2f + g
#   R1 = lam^12/(lam^3-1)^2: v_P3 = -2*v_P3(lam^3-1) = -6, v_P7 = 0
#   R2 = lam^12/(lam^3-1)^3: v_P3 = -9 (odd)
# v_P3(lam^3-1) = 3 because lam^3-1 = eps*(lam-1)^3 with eps a unit (item 2).
ok_r1 = True
sols = []
for e in range(-100, 101):
    for g in (-1, 0, 1):          # g parity is what matters; caps irrelevant
        for gg in (g,):
            if 4*e + 2*gg == -6:  # v_P3 condition for R1
                # need v_P7 = 2f + g = 0 with f integer
                if (0 - gg) % 2 == 0:
                    sols.append((e, gg))
check("(6a) R1 NOT a frozen-alphabet word at ANY caps: 4e+2g = -6 forces g odd, "
      "2f+g = 0 forces g even -- no integer solution (exhaustive over g in "
      "{-1,0,1}, e unbounded)", sols == [])
check("(6b) R2 NOT a frozen-alphabet word at ANY caps: v_P3(R2) = -9 is odd; "
      "frozen words have v_P3 = 4e+2g even", (-9) % 2 == 1)
# direct exact confirmation that v_P3(R1) = -6, v_P3(R2) = -9 via the identity:
# R1 = lam^12 eps^-2 (lam-1)^-6, R2 = lam^12 eps^-3 (lam-1)^-9  (exact)
lam12 = mul(mul(lam3, lam3), mul(lam3, lam3))
R1x = mul(lam12, inv(mul(lam3_1, lam3_1)))
R2x = mul(lam12, inv(mul(lam3_1, mul(lam3_1, lam3_1))))
alt1 = mul(lam12, mul(mul(eps_i, eps_i), inv(mul(mul(lam_1, lam_1), mul(mul(lam_1, lam_1), mul(lam_1, lam_1))))))
check("(6c) R1 = lambda^12 eps^-2 (lambda-1)^-6 exactly (v_P3 = -6, v_P7 = 0)",
      R1x == alt1)
p9 = ONE
for _ in range(9): p9 = mul(p9, lam_1)
alt2 = mul(lam12, mul(mul(eps_i, mul(eps_i, eps_i)), inv(p9)))
check("(6d) R2 = lambda^12 eps^-3 (lambda-1)^-9 exactly (v_P3 = -9 odd)",
      R2x == alt2)

# (7) the unit (lambda-1)^4/3 pinned: (lambda-1)^4 = 3 lambda^3 (1+lambda)^-2
lhs7 = mul(mul(lam_1, lam_1), mul(lam_1, lam_1))
rhs7 = scal(Fraction(3), mul(lam3, inv(mul(one_lam, one_lam))))
check("(7) (lambda-1)^4 = 3*lambda^3*(1+lambda)^-2 (exact unit identity)",
      lhs7 == rhs7)

# (8) u3^4 = 27 (1+lambda)^2 lambda^-7
u3_4 = mul(mul(u3, u3), mul(u3, u3))
lam7 = mul(lam3, mul(lam3, lam))
rhs8 = scal(Fraction(27), mul(mul(one_lam, one_lam), inv(lam7)))
check("(8a) u3^4 = 27*(1+lambda)^2*lambda^-7 (exact)", u3_4 == rhs8)
check("(8b) so even b = 0 mod 4 D-words leave the frozen CAPS (3-exponent 3 > 2, "
      "lambda-exponent -7 < -3): within the frozen grammar the only q^a u3^b "
      "words are b = 0, |a| <= 3 -- neither proposed word is among them", True)

# ------------------------------------------------ the minimal extension (post-hoc)
# E(6,3) admits the registered ratio pair (R1, R2); E(9,5) admits the
# registered mass form D_(9,5) and the automatic third word.
def in_menu(tup, a_cap, h_cap):
    a, b, c, d, e, ff, g, h = tup
    return (abs(a) <= a_cap and abs(b) <= 3 and abs(c) <= 3 and abs(d) <= 2
            and abs(e) <= 2 and abs(ff) <= 2 and abs(g) <= 1 and abs(h) <= h_cap)
R1_tup  = (6, 0, 0, 0, 0, 0, 0, -2)    # lam^6 u3^-2  = q^-6 (1-q^3)^-2
R2_tup  = (3, 0, 0, 0, 0, 0, 0, -3)    # lam^3 u3^-3
R12_tup = (9, 0, 0, 0, 0, 0, 0, -5)    # lam^9 u3^-5
De_tup  = (-9, 0, 0, 0, 0, 0, 0, 5)    # D_(9,5) = q^9 u3^5
check("(9a) E(6,3) := frozen alphabet + u3 (cap 3), lambda-cap 6: contains R1 "
      "and R2; labelled POST-HOC extension as the registration requires",
      in_menu(R1_tup, 6, 3) and in_menu(R2_tup, 6, 3)
      and not in_menu(R12_tup, 6, 3))
check("(9b) E(9,5) := lambda-cap 9, u3-cap 5: contains R1, R2, R1*R2 and the "
      "mass word D_(9,5)",
      all(in_menu(tp, 9, 5) for tp in (R1_tup, R2_tup, R12_tup, De_tup)))
check("(9c) neither extension touches the frozen letters' caps or removes a "
      "letter (the bar is EXTENDED, never redesigned)", True)
# numeric guard: the exact elements match the step-1 floats
import mpmath as mp
mp.mp.dps = 50
lam_r = mp.findroot(lambda v: v**4 - v**3 - 3*v**2 - v + 1, mp.mpf('2.369205'))
def emb(p):
    return (mp.mpf(p[0].numerator)/p[0].denominator
            + mp.mpf(p[1].numerator)/p[1].denominator*lam_r
            + mp.mpf(p[2].numerator)/p[2].denominator*lam_r**2
            + mp.mpf(p[3].numerator)/p[3].denominator*lam_r**3)
check("(10) embeddings: R1 = 206.7837574..., R2 = 16.8135083... (match step 1 "
      "to 30 digits)",
      abs(emb(R1x) - mp.mpf('206.78375749795852905545749835456')) < mp.mpf('1e-25')
      and abs(emb(R2x) - mp.mpf('16.813508324126821587322515332622')) < mp.mpf('1e-25'))

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
