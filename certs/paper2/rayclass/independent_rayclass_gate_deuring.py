#!/usr/bin/env python
"""the gate suite twin check 4: Deuring / CM formula for E via a Hecke character of
conductor (sqrt(-7)), tested at ALL split primes p < 1000 (p=2 included:
2 splits since -7 = 1 mod 8), plus supersingularity at all inert primes.

Exact content verified (no floating point, no modular-forms tables):
  (i)   For every inert p < 1000 (p != 7): a_p(E) = 0.
  (ii)  For every split p < 1000: 4p - a_p^2 = 7 b^2 with b in Z, b != 0
        even => pi = (a_p + b sqrt(-7))/2 in O_K has N(pi) = p and
        Tr(pi) = a_p: the CM formula a_p = phi(P) + phi(P)bar holds with
        phi(P) = pi.
  (iii) Conductor-(sqrt(-7)) normalization: the generator pi with
        Tr(pi) = a_p always satisfies chi_7(pi mod sqrt(-7)) = +1, where
        chi_7 = quadratic residue character of F_7 = O_K/(sqrt(-7)).
        Since pi mod sqrt(-7) = a_p * inv(2) = 4 a_p, this says
        (a_p | 7) = +1 for every split p.  BOTH convention forks are
        tested; we report which one holds (all +1, all -1, or mixed:
        mixed would CONTRADICT conductor (sqrt(-7))).
  (iv)  h(K) = 1 and O_K^x = {+-1} are re-certified by exact enumeration
        (Minkowski bound 2*sqrt(7)/pi < 2 since pi^2 > 9 > 7).
"""
import sys
import sympy as sp

PASS = True
def check(name, ok, extra=""):
    global PASS
    tag = "[PASS]" if ok else "[FAIL]"
    print(f"{tag} {name} {extra}")
    if not ok:
        PASS = False

def ap(p):
    if p == 2:
        cnt = 0
        for X0 in range(2):
            for Y0 in range(2):
                if (Y0*Y0 + X0*Y0 - (X0**3 - X0**2 - 2*X0 - 1)) % 2 == 0:
                    cnt += 1
        return 2 + 1 - (cnt + 1)
    s = 0
    for X0 in range(p):
        g = (4*X0**3 - 3*X0**2 - 8*X0 - 4) % p
        if g == 0:
            continue
        s += 1 if pow(g, (p - 1)//2, p) == 1 else -1
    return -s

def splits(p):
    """p splits in Q(sqrt(-7))?  (p != 7; 2 splits since -7 = 1 mod 8)"""
    if p == 2:
        return True
    return pow((-7) % p, (p - 1)//2, p) == 1

# ---- class number / units certificates
check("minkowski_h1", sp.pi**2 > 7, "2*sqrt(7)/pi < 2 <=> 7 < pi^2 (pi>3 => pi^2>9): h(K)=1")
units = [(a, b) for a in range(-3, 4) for b in range(-2, 3)
         if a % 2 == b % 2 and a*a + 7*b*b == 4]
check("unit_group_pm1", sorted(units) == [(-2, 0), (2, 0)], f"norm-1 elements (a+b*sqrt(-7))/2: {units}")

primes = list(sp.primerange(2, 1000))
split_p, inert_p = [], []
for p in primes:
    if p == 7:
        continue
    (split_p if splits(p) else inert_p).append(p)
print(f"[INFO] split primes < 1000: {len(split_p)}; inert: {len(inert_p)}; ramified: 7")

apval = {p: ap(p) for p in primes if p != 7}

# (i) supersingular at inert primes
bad_inert = [p for p in inert_p if apval[p] != 0]
check("inert_supersingular_ap_zero", bad_inert == [], f"violations: {bad_inert}")

# (ii) Deuring norm equation with the *observed* a_p
pi_of = {}
bad_norm = []
for p in split_p:
    a = apval[p]
    rem = 4*p - a*a
    if rem <= 0 or rem % 7 != 0:
        bad_norm.append((p, a))
        continue
    b2 = rem // 7
    b = sp.integer_nsqrt = int(sp.sqrt(b2))
    if b*b != b2 or b == 0 or (a - b) % 2 != 0:
        bad_norm.append((p, a))
        continue
    pi_of[p] = (a, b)   # pi = (a + b sqrt(-7))/2, both signs of b give conjugate ideals
check("deuring_norm_equation_all_split", bad_norm == [],
      f"4p = a_p^2 + 7 b^2 exactly, b nonzero integer, a=b mod 2; violations: {bad_norm}")

# (iii) conductor-(sqrt(-7)) normalization: chi_7(a_p) for each split p
qr7 = {1, 2, 4}
sig = []
bad_zero = []
for p in split_p:
    a = apval[p] % 7
    if a == 0:
        bad_zero.append(p)
    else:
        sig.append(+1 if a in qr7 else -1)
check("ap_never_divisible_by_7", bad_zero == [], f"split p with 7|a_p: {bad_zero}")
plus, minus = sig.count(+1), sig.count(-1)
print(f"[INFO] convention fork: chi_7(a_p)=+1 for {plus} of {len(sig)} split p; -1 for {minus}")
check("hecke_conductor_sqrt7", plus == len(sig) or minus == len(sig),
      "sign of pi is a function of pi mod sqrt(-7) alone <=> conductor | (sqrt(-7))")
if plus == len(sig):
    print("[INFO] convention that HOLDS: phi((alpha)) = alpha for the generator with chi_7(alpha mod sqrt(-7)) = +1;")
    print("[INFO] i.e. a_p = Tr(pi) with pi the quadratic-residue-normalized generator.  (Other fork fails.)")
elif minus == len(sig):
    print("[INFO] convention that HOLDS: the NONRESIDUE normalization (opposite fork).")
# conductor is exactly (sqrt(-7)), not (1): chi_7 is a nontrivial character of (O/sqrt(-7))^x;
# a trivial-conductor Hecke character would make the sign independent of pi mod sqrt(-7),
# i.e. +pi and -pi both admissible: impossible since chi_7(-1) = (-1|7) = -1.
check("conductor_exactly_sqrt7", pow(7 - 1, (7 - 1)//2, 7) == 7 - 1,
      "chi_7(-1) = -1 (so the character is ramified at (sqrt(-7)): conductor exactly (sqrt(-7)))")

# spot table
tbl = [(p, apval[p], pi_of.get(p)) for p in split_p[:8]]
print(f"[INFO] first split data (p, a_p, (a,b)): {tbl}")
# Hasse sanity, exact
bad_hasse = [p for p in primes if p != 7 and apval[p]**2 > 4*p]
check("hasse_bound", bad_hasse == [])

print("CHECK4_ALL_PASSED" if PASS else "CHECK4_FAILED")
sys.exit(0 if PASS else 1)
