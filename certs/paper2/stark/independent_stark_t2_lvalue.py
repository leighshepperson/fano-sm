#!/usr/bin/env python
"""the Stark suite adversarial twin — script 2: L'(0,psi) to certified precision, vs log(lambda).

Fresh construction of psi: h(K)=1 so ideals = principal (alpha), psi((alpha)) =
chi(alpha mod 3) with chi an order-4 character of F_9^* trivial on -1.
Two independent evaluations:
  (A) hand-rolled theta/incomplete-Gamma formula with RIGOROUS tail bounds,
      run at two working precisions (60 and 110 digits);
  (B) pari lfun on the bnr Hecke character (independent implementation).
Then compare against log(lambda), lambda>1 the largest root of
f = x^4-x^3-3x^2-x+1, to >= 40 digits.  Both chi/chibar forks computed.
"""
import sys

import mpmath as mp
import cypari2

pari = cypari2.Pari()
pari.allocatemem(2**30, silent=True)

PASS, FAIL = [], []
def check(name, ok, detail=""):
    ok = bool(ok)
    tag = "[PASS]" if ok else "[FAIL]"
    (PASS if ok else FAIL).append(name)
    print(f"{tag} {name}" + (f"  -- {detail}" if detail else ""))

# ---------------------------------------------------------------- the character
# O_K = Z[w], w = (1+sqrt(-7))/2, w^2 = w - 2.  N(x+y w) = x^2 + x y + 2 y^2.
# O_K/3 = F_9 = F_3[w].  Find a generator of F_9^* and define chi(gen) = i.
def f9_mul(a, b):
    # elements as (x, y) meaning x + y*w over F_3; w^2 = w - 2 = w + 1 (mod 3)
    x1, y1 = a; x2, y2 = b
    # (x1 + y1 w)(x2 + y2 w) = x1 x2 + (x1 y2 + x2 y1) w + y1 y2 (w+1)
    return ((x1 * x2 + y1 * y2) % 3, (x1 * y2 + x2 * y1 + y1 * y2) % 3)

def f9_pow(a, n):
    r = (1, 0)
    for _ in range(n):
        r = f9_mul(r, a)
    return r

gen = None
for x in range(3):
    for y in range(3):
        if (x, y) == (0, 0):
            continue
        # order 8 test
        if f9_pow((x, y), 4) == (2, 0) :  # a^4 = -1  <=> order 8
            gen = (x, y); break
    if gen: break
nonzero_f9 = {(x, y) for x in range(3) for y in range(3) if (x, y) != (0, 0)}
generator_order_8 = (gen is not None and f9_pow(gen, 4) == (2, 0)
                     and f9_pow(gen, 8) == (1, 0))
check("F9_generator_found", generator_order_8,
      f"gen = {gen[0]}+{gen[1]}w, gen^4=-1" if gen is not None else "no order-8 generator")
if not generator_order_8:
    raise SystemExit(1)

# discrete log table
dlog = {}
e = (1, 0)
for k in range(8):
    dlog[e] = k
    e = f9_mul(e, gen)
dlog_bijection = set(dlog) == nonzero_f9 and sorted(dlog.values()) == list(range(8))
check("F9_star_order_8", dlog_bijection)

# chi(gen) = i^1 (fork A) or i^3 (fork B = complex conjugate character)
# psi values as 4th roots of unity, exact exponent mod 4:
def psi_exponent(x, y, fork):
    # exponent k of i: chi(alpha) = i^(k) with alpha = x + y w mod 3
    a = (x % 3, y % 3)
    if a == (0, 0):
        return None  # not coprime to 3
    k8 = dlog[a]
    k = (k8 * (1 if fork == 0 else 3)) % 4
    return k
# NOTE: chi(g) = i gives chi well defined on F9^*/{...}? chi(-1) = chi(g^4) = i^4 = 1: OK,
# well-defined on ideals since generators of (alpha) differ by +-1.
quartic_character_exact = (dlog_bijection
    and all(psi_exponent(2, 0, fork) == 0 for fork in (0, 1))
    and all(psi_exponent(*gen, fork) in (1, 3) for fork in (0, 1))
    and all((psi_exponent(*f9_mul(a, b), fork)
             - psi_exponent(*a, fork) - psi_exponent(*b, fork)) % 4 == 0
            for fork in (0, 1) for a in nonzero_f9 for b in nonzero_f9))
check("quartic_character_both_forks_exact", quartic_character_exact,
      "both characters are multiplicative, order four, and trivial on -1")

# a_n = (1/2) * sum_{alpha: N(alpha)=n, 3 !| alpha} chi(alpha)
def build_an(Nmax, fork):
    an = [0] * (Nmax + 1)  # store complex as pairs? values in Z[i]; use complex ints
    re = [0] * (Nmax + 1); im = [0] * (Nmax + 1)
    import math
    ylim = int(math.isqrt(4 * Nmax // 7)) + 2
    for y in range(-ylim, ylim + 1):
        # N = x^2 + xy + 2y^2 = (x + y/2)^2 + 7 y^2/4
        for x in range(-int(math.isqrt(Nmax) + abs(y)) - 2, int(math.isqrt(Nmax) + abs(y)) + 3):
            n = x * x + x * y + 2 * y * y
            if 0 < n <= Nmax:
                k = psi_exponent(x, y, fork)
                if k is None:
                    continue
                if k == 0: re[n] += 1
                elif k == 1: im[n] += 1
                elif k == 2: re[n] -= 1
                else: im[n] -= 1
    # divide by 2 (units +-1)
    for n in range(Nmax + 1):
        assert re[n] % 2 == 0 and im[n] % 2 == 0
        re[n] //= 2; im[n] //= 2
    return re, im

Nmax = 800
re0, im0 = build_an(Nmax, 0)
re1, im1 = build_an(Nmax, 1)
check("a_n_real_both_forks", all(v == 0 for v in im0) and all(v == 0 for v in im1),
      "psi(conj a)=psi(a)^3 => coefficients real")
check("a_n_forks_agree", re0 == re1, "L(s,psi)=L(s,psibar): same theta coefficients")
an = re0
check("a_1=1", an[1] == 1)
print("   a_n (n=1..30):", an[1:31])
# multiplicativity spot check
mult_ok = all(an[m*n] == an[m]*an[n] for m in range(2, 25) for n in range(2, 25)
              if m*n <= Nmax and __import__('math').gcd(m, n) == 1)
check("a_n_multiplicative", mult_ok)
check("a_3=0_and_a_9=0", an[3] == 0 and an[9] == 0, "psi ramified at p_3")
check("a_7_norm_of_ramified_prime", an[7] in (-1, 0, 1), f"a_7={an[7]}")

# ---------------------------------------------------------------- root number
# F(t) = sum a_n exp(-c n t), c = 2 pi / sqrt(63); Fricke: F(1/t) = eps * t * F(t).
# The coefficient bound |a_n| <= n gives sum_{n>N} n q^n exactly, so the
# finite theta comparison below has a certified error interval.
def theta_partial(t, prec):
    mp.mp.dps = prec
    c = 2 * mp.pi / mp.sqrt(63)
    return mp.fsum(an[n] * mp.exp(-c * n * t) for n in range(1, Nmax + 1))

def theta_tail_bound(t, prec):
    mp.mp.dps = prec
    c = 2 * mp.pi / mp.sqrt(63)
    q = mp.exp(-c * t)
    return q**(Nmax + 1) * ((Nmax + 1) - Nmax * q) / (1 - q)**2

t_root = mp.mpf("1.17")
mp.mp.dps = 90
root_num = theta_partial(1 / t_root, 90)
root_den = t_root * theta_partial(t_root, 90)
root_err = theta_tail_bound(1 / t_root, 90) + t_root * theta_tail_bound(t_root, 90)
root_plus_upper = abs(root_num - root_den) + root_err
root_minus_lower = abs(root_num + root_den) - root_err
root_den_nonzero = abs(root_den) > t_root * theta_tail_bound(t_root, 90)
root_sign_certified = root_den_nonzero and root_plus_upper < root_minus_lower and root_plus_upper < mp.mpf(10)**-40
root_ratio = root_num / root_den if root_den_nonzero else mp.nan
eps = 1 if root_sign_certified else None
check("root_number_determined", root_sign_certified,
      f"F(1/t)/(tF(t))={mp.nstr(root_ratio, 35)}, plus_err<={mp.nstr(root_plus_upper, 3)}, "
      f"minus_distance>={mp.nstr(root_minus_lower, 3)}")
check("root_number_value", eps == 1, f"eps = {eps}")
if eps is None:
    raise SystemExit(1)

# ---------------------------------------------------------------- L'(0,psi)
# Lambda(s) = (sqrt63/2pi)^s Gamma(s) L(s) entire; L(0)=0;
# L'(0) = Lambda(0) = sum a_n [ E1(c n) + eps * exp(-c n)/(c n) ].
# RIGOROUS TAIL: |a_n| <= #ideals of norm n <= sigma_0(n) <= n;
#   E1(x) <= exp(-x)/x  =>  |term_n| <= (2/c) exp(-c n)
#   tail(N) <= (2/c) exp(-c(N+1))/(1-exp(-c)).
def Lprime0(prec, Nterms):
    mp.mp.dps = prec + 15
    c = 2 * mp.pi / mp.sqrt(63)
    s = mp.fsum(an[n] * (mp.e1(c * n) + eps * mp.exp(-c * n) / (c * n))
                for n in range(1, Nterms + 1))
    tail = (2 / c) * mp.exp(-c * (Nterms + 1)) / (1 - mp.exp(-c))
    return s, tail

import math
c_num = 2 * math.pi / math.sqrt(63)
N60 = int(75 * math.log(10) / c_num) + 5      # tail < 10^-73ish
N110 = int(125 * math.log(10) / c_num) + 5
assert N110 <= Nmax
v60, tail60 = Lprime0(60, N60)
v110, tail110 = Lprime0(110, N110)
mp.mp.dps = 130
check("tail_bounds_rigorous", tail60 < mp.mpf(10)**-70 and tail110 < mp.mpf(10)**-120,
      f"tail60<{mp.nstr(tail60,3)}, tail110<{mp.nstr(tail110,3)}")
agree = abs(v60 - v110)
check("two_precisions_agree_>=55_digits", agree < mp.mpf(10)**-55,
      f"|v60 - v110| = {mp.nstr(agree, 3)}")
Lp = v110
print("   L'(0,psi) =", mp.nstr(Lp, 65))

# ---------------------------------------------------------------- pari cross-check
pari.default("realprecision", 90)
pari('Kb = bnfinit(y^2+7, 1); B = bnrinit(Kb, 3, 1)')
# characters [1] and [3] on Cl_(3) = Z/4
lp_pari = {}
for chi in (1, 3):
    Lc = pari(f'lfuncreate([B, [{chi}]])')
    lp_pari[chi] = pari(f'lfun(lfuncreate([B, [{chi}]]), 0, 1)')
print("   pari L'(0,chi=[1]) =", lp_pari[1])
print("   pari L'(0,chi=[3]) =", lp_pari[3])
mp.mp.dps = 95
p1 = mp.mpf(str(lp_pari[1].real())) if 'I' in str(lp_pari[1]) else mp.mpf(str(lp_pari[1]))
p3 = mp.mpf(str(lp_pari[3].real())) if 'I' in str(lp_pari[3]) else mp.mpf(str(lp_pari[3]))
check("pari_psi_vs_psibar_equal", abs(p1 - p3) < mp.mpf(10)**-80, f"diff={mp.nstr(abs(p1-p3),3)}")
check("pari_vs_theta_>=80_digits", abs(p1 - Lp) < mp.mpf(10)**-80,
      f"diff={mp.nstr(abs(p1 - Lp), 3)}")

# ---------------------------------------------------------------- vs log(lambda)
mp.mp.dps = 130
lam = mp.polyroots([1, -1, -3, -1, 1], maxsteps=200, extraprec=200)
lam_real = max(r.real for r in lam if abs(r.imag) < mp.mpf(10)**-100)
check("lambda_salem_structure",
      sorted(round(float(abs(r)), 6) for r in lam) ==
      sorted([round(float(lam_real),6), round(float(1/lam_real),6), 1.0, 1.0]),
      "roots: lambda, 1/lambda, two on |z|=1")
print("   lambda    =", mp.nstr(lam_real, 50))
loglam = mp.log(lam_real)
print("   log(lambda) =", mp.nstr(loglam, 65))
d = abs(Lp - loglam)
check("STARK_IDENTITY_NUMERIC_>=40_digits", d < mp.mpf(10)**-40, f"|L'(0,psi)-log lambda| = {mp.nstr(d, 3)}")
check("STARK_IDENTITY_NUMERIC_>=100_digits", d < mp.mpf(10)**-100, f"(stronger) {mp.nstr(d, 3)}")

# classical anchors for the other characters (used in script 3):
#   L'_S(0, triv) = zeta'_{K,S}(0) = -log 3;   L'(0,psi^2) = (1/3) log eps_21
Lc2 = pari('lfun(lfuncreate([B, [2]]), 0, 1)')
mp.mp.dps = 95
p2v = mp.mpf(str(Lc2))
eps21 = (5 + mp.sqrt(21)) / 2
check("Lprime0_psi2_=_(1/3)log_eps21", abs(p2v - mp.log(eps21) / 3) < mp.mpf(10)**-75,
      f"pari L'(0,psi^2)={mp.nstr(p2v, 25)}, (1/3)log((5+sqrt21)/2)={mp.nstr(mp.log(eps21)/3, 25)}")

print()
print(f"checks: {len(PASS)} passed, {len(FAIL)} failed")
print("ALL_CHECKS_PASSED" if not FAIL else "FAILURES: " + ", ".join(FAIL))
if FAIL:
    raise SystemExit(1)
