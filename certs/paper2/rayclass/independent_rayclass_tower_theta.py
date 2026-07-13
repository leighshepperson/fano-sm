"""Claim 7: theta_psi = sum_{ideals a} psi(a) q^{N(a)} has integer coefficients for
n <= 200 matching the a_p array, is multiplicative on coprime indices, and satisfies
the Euler recursion at prime powers with nebentypus chi_{-63}(p) = kronecker(-63, p).

Method: ideals of O_K (h = 1, units {+-1}) are enumerated as elements x + y*om up to
sign; psi(a) = i^dlog_om(alpha mod 3) as an exact Gaussian integer (re, im) pair,
zero when p_3 | a. No modular forms package involved.

Convention test (adversarial): the recursion is run BOTH with chi_{-63} (a character
mod 63: chi(3) = chi(7) = 0) and with the primitive chi_{-7} (chi_-7(3) = -1). The
two differ only at p = 3, where chi_{-7} predicts c_9 = c_3^2 + 1 = 1 while the true
ideal count gives c_9 = 0: the mod-63 convention of the claim is the correct one.
"""
import sys, os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_rayclass_tower_twin import Checker, sieve_primes, kron_prime, psi_dlog, norm_form, a_p
from math import gcd, isqrt

C = Checker("independent_rayclass_tower_theta")
NMAX = 200

# --- enumerate ideals (elements up to sign), accumulate exact Gaussian sums ---
I_POW = {0: (1, 0), 1: (0, 1), 2: (-1, 0), 3: (0, -1)}
coef = {n: [0, 0] for n in range(1, NMAX + 1)}
seen = set()
ymax = isqrt(4 * NMAX // 7) + 1
xmax = isqrt(NMAX) + ymax + 2
nideals = 0
for y in range(-ymax, ymax + 1):
    for x in range(-xmax, xmax + 1):
        if (x, y) == (0, 0):
            continue
        n = norm_form(x, y)
        if n > NMAX:
            continue
        rep = (x, y) if (y > 0 or (y == 0 and x > 0)) else (-x, -y)
        if rep in seen:
            continue
        seen.add(rep)
        nideals += 1
        k = psi_dlog(*rep)
        if k is None:
            continue  # p_3 divides the ideal -> psi = 0
        re, im = I_POW[k % 4]
        coef[n][0] += re
        coef[n][1] += im

# integrality
nonint = [n for n in range(1, NMAX + 1) if coef[n][1] != 0]
C.check("theta coefficients are rational integers for all n <= 200 (imag parts vanish)",
        nonint == [], f"bad n: {nonint[:6]}")
c = {n: coef[n][0] for n in range(1, NMAX + 1)}
C.check("c_1 = 1", c[1] == 1)

# match the a_p array from claim 6 (independent construction path: split_pi + dlog)
PR = [p for p in sieve_primes(NMAX + 1)]
bad_ap = [p for p in PR if p not in (3, 7) and c[p] != a_p(p)]
C.check("c_p = a_p for every prime p <= 200, p !| 21", bad_ap == [], f"{bad_ap[:6]}")
C.check("ramified/conductor primes: c_3 = 0 and c_7 = -1", c[3] == 0 and c[7] == -1,
        f"c_3={c[3]}, c_7={c[7]}")

# multiplicativity on coprime indices
mult_bad = [(m, n) for m in range(2, NMAX + 1) for n in range(2, NMAX // m + 1)
            if gcd(m, n) == 1 and c[m * n] != c[m] * c[n]]
C.check("multiplicativity: c_{mn} = c_m c_n for all coprime m, n with mn <= 200",
        mult_bad == [], f"{mult_bad[:6]}")


def chi63(p):
    return kron_prime(-63, p)


def chi7(p):
    return kron_prime(-7, p)


# Euler recursion at prime powers with nebentypus chi_{-63}
eul_bad = []
eul7_bad = []
for p in PR:
    k = 2
    while p**k <= NMAX:
        pred63 = c[p] * c[p ** (k - 1)] - chi63(p) * c[p ** (k - 2)]
        pred7 = c[p] * c[p ** (k - 1)] - chi7(p) * c[p ** (k - 2)]
        if c[p**k] != pred63:
            eul_bad.append((p, k, c[p**k], pred63))
        if c[p**k] != pred7:
            eul7_bad.append((p, k, c[p**k], pred7))
        k += 1
C.check("Euler recursion c_{p^k} = c_p c_{p^{k-1}} - chi_{-63}(p) c_{p^{k-2}} for all p^k <= 200",
        eul_bad == [], f"{eul_bad[:6]}")
C.check("convention test: with primitive chi_{-7} the recursion FAILS exactly at p = 3 "
        "(c_9 = 0, but chi_-7 predicts 1) -> chi_{-63} (mod-63) is the right nebentypus",
        eul7_bad == [(3, 2, 0, 1)], f"{eul7_bad}")
C.check("chi_{-63}(p) = chi_{-7}(p) for every prime p !| 63 (they only differ at 3)",
        all(chi63(p) == chi7(p) for p in PR if p not in (3, 7)))

# ramified prime powers: c_{p^k} = c_p^k for p | 63
C.check("c_{3^k} = c_3^k = 0 and c_{7^k} = c_7^k = (-1)^k for p^k <= 200",
        c[9] == 0 and c[27] == 0 and c[81] == 0 and c[49] == 1)

# spot cross-checks derived by hand:
C.check("hand values: c_2 = 0, c_4 = -1, c_8 = 0, c_11 = 0, c_121 = -1, c_25 = 1",
        (c[2], c[4], c[8], c[11], c[121], c[25]) == (0, -1, 0, 0, -1, 1) and c[29] == a_p(29),
        f"also c_29 = {c[29]} = a_29")

# print first 30 coefficients as data
print("[INFO] c_n, n=1..30:", [c[n] for n in range(1, 31)])
print(f"[INFO] ideals of norm <= {NMAX}: {nideals}")

sys.exit(1 if C.finish() else 0)
