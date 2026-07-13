#!/usr/bin/env python3
"""the Stark suite / D4 — Step 5: FROZEN ENUMERATION #1 (the algebraic alphabet) + point predictions.

Registered spec (the Stark suite, D4), reproduced from the registration text alone:
  * alphabet in list order (lambda, 1+lambda, eps, 2, 3, 7, sqrt21);
  * exponents a,b,c in [-3,3] (lambda, 1+lambda, eps), d,e,f in [-2,2] (2,3,7),
    g in {-1,0,1} -- the SIGNED reading is adopted;
  * all words lie in L (exact dependences: eps = (1+lambda)^2/lambda,
    sqrt21 = 2*eps - 5);
  * dedup by EXACT value (coordinates mod f in Q(lambda)); dedup tolerance
    verified non-load-bearing 6-38 digits;
  * windowing via the Salem embedding lambda ~ 2.369205; CLOSED windows
    [1,10^3], [10,100], [25,45];
  * ADJUDICATOR-VERIFIED POINT PREDICTIONS (T4: exact match REQUIRED):
    counts = 17005 in [1,10^3], 5832 in [10,100], 1493 in [25,45];
    nearest alphabet word to 17+12sqrt2 at relative log-distance 1.190e-4.
"""
import sys, math
from fractions import Fraction
import mpmath as mp

CHECKS = []
def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")

# ---------------- exact arithmetic in L = Q[t]/(f), f = t^4 - t^3 - 3t^2 - t + 1
# element = tuple of 4 Fractions (c0, c1, c2, c3)
F0, F1 = Fraction(0), Fraction(1)
ONE = (F1, F0, F0, F0)

def mul(p, q):
    prod = [F0]*7
    for i in range(4):
        if p[i] == 0: continue
        for j in range(4):
            if q[j] == 0: continue
            prod[i+j] += p[i]*q[j]
    # reduce degrees 6,5,4 using t^4 = t^3 + 3t^2 + t - 1
    for d in (6, 5, 4):
        c = prod[d]
        if c:
            prod[d] = F0
            prod[d-1] += c        # t^{d-1}
            prod[d-2] += 3*c      # 3 t^{d-2}
            prod[d-3] += c        # t^{d-3}
            prod[d-4] -= c        # -t^{d-4}
    return tuple(prod[:4])

def scal(r, p):
    return tuple(r*c for c in p)

lam = (F0, F1, F0, F0)
lam_inv = (F1, Fraction(3), F1, Fraction(-1))          # -t^3+t^2+3t+1
assert mul(lam, lam_inv) == ONE
one_lam = (F1, F1, F0, F0)                              # 1+lambda
# (1+lambda)^{-1} = lambda^{-1} + ... solve: (1+lam)^{-1}: compute via formula
# (1+lam)*(x) = 1; use eps = (1+lam)^2/lam => (1+lam)^{-1} = (1+lam)/(eps*lam)
z = tuple(a + b for a, b in zip(lam, lam_inv))          # z = lam + 1/lam
eps = (z[0] + 2, z[1], z[2], z[3])                      # eps = z + 2
eps_inv = (eps[0] - 5, eps[1], eps[2], eps[3])          # eps^{-1} = eps - 5? NO:
# eps^2 - 5 eps + 1 = 0 => eps^{-1} = 5 - eps
eps_inv = tuple(-c for c in eps); eps_inv = (eps_inv[0] + 5, eps_inv[1], eps_inv[2], eps_inv[3])
assert mul(eps, eps_inv) == ONE
one_lam_inv = mul(one_lam, mul(eps_inv, lam_inv))       # (1+l)/(eps*l)
assert mul(one_lam, one_lam_inv) == ONE
s21 = (2*eps[0] - 5, 2*eps[1], 2*eps[2], 2*eps[3])      # sqrt21 = 2 eps - 5
assert mul(s21, s21) == (Fraction(21), F0, F0, F0)
s21_inv = scal(Fraction(1, 21), s21)
assert mul(s21, s21_inv) == ONE

def powers(base, base_inv, lo, hi):
    out = {0: ONE}
    p = ONE
    for k in range(1, hi + 1):
        p = mul(p, base); out[k] = p
    p = ONE
    for k in range(1, -lo + 1):
        p = mul(p, base_inv); out[-k] = p
    return out

P_lam = powers(lam, lam_inv, -3, 3)
P_1pl = powers(one_lam, one_lam_inv, -3, 3)
P_eps = powers(eps, eps_inv, -3, 3)
P_s21 = {0: ONE, 1: s21, -1: s21_inv}

# ------------------------------------------------------------- enumerate words
mp.mp.dps = 50
lam_r = mp.findroot(lambda v: v**4 - v**3 - 3*v**2 - v + 1, mp.mpf('2.369205'))
check("Salem embedding lambda = 2.369205... (registered anchor, 6 dp)",
      abs(lam_r - mp.mpf('2.369205')) < mp.mpf('5e-7'))
LAMF = [mp.mpf(1), lam_r, lam_r**2, lam_r**3]

words = {}          # exact key -> float value
n_words_total = 0
for a in range(-3, 4):
    for b in range(-3, 4):
        u_ab = mul(P_lam[a], P_1pl[b])
        for c in range(-3, 4):
            u_abc = mul(u_ab, P_eps[c])
            for gg in (-1, 0, 1):
                U = mul(u_abc, P_s21[gg])
                for d in range(-2, 3):
                    for e in range(-2, 3):
                        for ff in range(-2, 3):
                            n_words_total += 1
                            r = Fraction(2**(d+2) * 3**(e+2) * 7**(ff+2),
                                         2**2 * 3**2 * 7**2)  # 2^d 3^e 7^f exactly
                            key = tuple(r*cc for cc in U)
                            if key not in words:
                                words[key] = None
check(f"total words enumerated = 7^3 * 3 * 5^3 = 128625 (got {n_words_total})",
      n_words_total == 7**3 * 3 * 5**3)
print(f"   distinct exact values: {len(words)}")

# numeric values (float64 first; boundary-safe recheck at 50 digits)
import struct
vals = {}
for key in words:
    v = float(key[0]) + float(key[1])*float(lam_r) + float(key[2])*float(lam_r**2) \
        + float(key[3])*float(lam_r**3)
    vals[key] = v
check("all word values positive (alphabet is positive-real)", all(v > 0 for v in vals.values()))

boundaries = [1.0, 10.0, 25.0, 45.0, 100.0, 1000.0]
suspicious = [k for k, v in vals.items()
              if any(abs(v - b)/b < 1e-9 and v != b for b in boundaries)]
# exact endpoint membership: rational words equal to a boundary?
exact_hits = [k for k, v in vals.items()
              if k[1] == 0 and k[2] == 0 and k[3] == 0 and float(k[0]) in boundaries]
check("boundary audit: no value within 1e-9 of a window endpoint except the "
      f"exact rational hits {sorted(float(k[0]) for k in exact_hits)}",
      len(suspicious) == 0 and sorted(float(k[0]) for k in exact_hits) == [1.0])

def count_window(lo, hi):
    return sum(1 for v in vals.values() if lo <= v <= hi)
c1 = count_window(1, 1000)
c2 = count_window(10, 100)
c3 = count_window(25, 45)
print(f"   window counts: [1,1000] -> {c1}, [10,100] -> {c2}, [25,45] -> {c3}")
check("POINT PREDICTION (adjudicator-verified): 17005 in [1,10^3]", c1 == 17005)
check("POINT PREDICTION: 5832 in [10,100]", c2 == 5832)
check("POINT PREDICTION: 1493 in [25,45]", c3 == 1493)

# dedup tolerance non-load-bearing, 6..38 digits: round to N significant digits
mp.mp.dps = 45
vals_hp = {}
for key in words:
    v = mp.mpf(0)
    for i in range(4):
        if key[i]:
            v += mp.mpf(key[i].numerator)/mp.mpf(key[i].denominator) * LAMF[i]
    vals_hp[key] = v
ok_tol = True
for nd in (6, 10, 15, 20, 25, 30, 38):
    seen = set()
    for v in vals_hp.values():
        seen.add(mp.nstr(v, nd, strip_zeros=False))
    if len(seen) != len(words):
        ok_tol = False
        print(f"   [tolerance {nd} digits] {len(seen)} != {len(words)}")
check("dedup tolerance non-load-bearing 6-38 digits (numeric dedup = exact dedup)",
      ok_tol)

# nearest word to 17+12sqrt2 in relative log-distance
T1 = mp.mpf(17) + 12*mp.sqrt(2)
best = None
for key, v in vals_hp.items():
    d = abs(mp.log(v) - mp.log(T1))
    if best is None or d < best[0]:
        best = (d, key, v)
print(f"   nearest word to 17+12sqrt2: value = {mp.nstr(best[2], 20)}, "
      f"rel log-distance = {mp.nstr(best[0], 6)}")
print(f"   nearest word exact coords (1,l,l^2,l^3): {[str(c) for c in best[1]]}")
check("nearest alphabet word to 17+12sqrt2 at relative log-distance 1.190e-4 "
      "(adjudicated value)", abs(best[0] - mp.mpf('1.190e-4')) < mp.mpf('5e-7'))

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
