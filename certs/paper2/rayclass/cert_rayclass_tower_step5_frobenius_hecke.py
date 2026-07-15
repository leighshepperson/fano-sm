"""the tower unit step 5 (T5): Frobenius-Hecke identity

    #roots(f mod p) = 1 + kronecker(21, p) + a_p

for ALL primes p < 10^4 coprime to 21 (registered count: 1227), with a_p
built from the explicit conductor-(3) quartic ray class character psi of
K = Q(sqrt(-7)):

  * p inert in K  (no representation 4p = s^2 + 7 y^2)      -> a_p = 0;
  * p split, p = pi pibar, pi = x + y*omega found via math.isqrt (never
    float sqrt): a_p = psi(pi) + psi(pibar), psi = i^dlog_g on
    F_9^x = (O_K/3)^x, g = omega, psi(g) = i.

Convention orbit (pre-registered): generator choice of F_9^x and chi vs
chi-bar; the trace a_p is asserted invariant under psi -> psi-bar for every
prime. Unit-independence chi(-1) = 1 asserted. a_p asserted to be a rational
integer. Roots counted by exhaustive evaluation (p < 10^4; p never divides
disc f = -3^3 7^2 since p coprime to 21, so f mod p is squarefree).

Logical status (registered): step 4 + Artin formalism PROVES the identity for
all p; this sweep is the independent certificate (PROVEN-grade outcome).

Writes ap_table.json (p -> a_p) for step 6.
"""
import math, json, os
from sympy import primerange, I as ii, simplify, Integer

checks = {}

F = (1, -1, -3, -1, 1)  # f = t^4 - t^3 - 3t^2 - t + 1

def nroots_mod_p(p):
    c4, c3, c2, c1, c0 = [c % p for c in F]
    cnt = 0
    for x in range(p):
        v = ((((c4 * x + c3) * x + c2) * x + c1) * x + c0) % p
        if v == 0:
            cnt += 1
    return cnt

def kronecker21(p):
    if p == 2:
        m = 21 % 8
        return 0 if m % 2 == 0 else (1 if m in (1, 7) else -1)
    # p odd prime, p not dividing 21: Euler criterion
    e = pow(21 % p, (p - 1) // 2, p)
    return 1 if e == 1 else -1

def kronecker_m7(p):
    if p == 2:
        m = (-7) % 8
        return 0 if m % 2 == 0 else (1 if m in (1, 7) else -1)
    e = pow((-7) % p, (p - 1) // 2, p)
    return 1 if e == 1 else -1

# ---- F_9 = F_3[w]/(w^2 - w - 1), i.e. omega^2 = omega + 1 mod 3 ------------
def mul(u, v):
    a, b = u; c, d = v
    return ((a * c + b * d) % 3, (a * d + b * c + b * d) % 3)

g = (0, 1)
powers = [(1, 0)]
for _ in range(7):
    powers.append(mul(powers[-1], g))
DLOG = {powers[k]: k for k in range(8)}
checks["dlog_table_complete"] = (len(DLOG) == 8)

I4 = [Integer(1), ii, Integer(-1), -ii]              # i^k exactly

def psi_pair(x, y):
    """psi and psi-bar of x + y*omega reduced mod 3 (must be a unit)."""
    key = (x % 3, y % 3)
    k = DLOG[key]                                    # KeyError if not unit
    return I4[k % 4], I4[(-k) % 4]

# psi(g) = i; psi-bar(g) = -i.  Since -1 = g^4, both characters
# descend through the unit sign exactly when their value at -1 is 1.
checks["psi_of_minus1_is_1"] = (
    DLOG[(2, 0)] == 4 and psi_pair(-1, 0) == (Integer(1), Integer(1)))

def split_pi(p):
    """Return (x, y) with x^2 + xy + 2y^2 = p, or None if p inert.
    4p = (2x+y)^2 + 7 y^2, solved with math.isqrt only."""
    fourp = 4 * p
    ymax = math.isqrt(fourp // 7)
    for y in range(-ymax, ymax + 1):
        rem = fourp - 7 * y * y
        if rem < 0:
            continue
        s = math.isqrt(rem)
        if s * s != rem:
            continue
        for sgn in (s, -s):
            if (sgn - y) % 2 == 0:
                x = (sgn - y) // 2
                if x * x + x * y + 2 * y * y == p:
                    return (x, y)
    return None

primes = [p for p in primerange(2, 10**4) if p % 3 != 0 and p % 7 != 0]
checks["prime_count_is_1227"] = (len(primes) == 1227)

ap_table = {}
n_pass = 0
failures = []
split_count = inert_count = 0
trace_invariant = True
integrality = True
inert_consistent = True
unit_independence = True

for p in primes:
    pi = split_pi(p)
    if pi is None:
        a_p = Integer(0)
        inert_count += 1
        # consistency: p inert in K iff kronecker(-7,p) = -1
        if kronecker_m7(p) != -1:
            inert_consistent = False
    else:
        split_count += 1
        if kronecker_m7(p) != 1:
            inert_consistent = False
        x, y = pi
        # pibar = (x+y) - y*omega  (omega-bar = 1 - omega)
        v1, v1c = psi_pair(x, y)
        v2, v2c = psi_pair(x + y, -y)
        # Replacing the principal generator pi by -pi replaces both pi and
        # pibar by their negatives.  Verify the two ray-class characters are
        # genuinely invariant under this unit ambiguity at every split prime.
        if psi_pair(-x, -y) != (v1, v1c) or psi_pair(-(x + y), y) != (v2, v2c):
            unit_independence = False
        a_p = simplify(v1 + v2)
        a_p_bar = simplify(v1c + v2c)                # psi-bar choice
        if simplify(a_p - a_p_bar) != 0:
            trace_invariant = False
        re_, im_ = a_p.as_real_imag()
        if im_ != 0 or not re_.is_Integer:
            integrality = False
        a_p = re_
    ap_table[p] = int(a_p)
    lhs = nroots_mod_p(p)
    rhs = 1 + kronecker21(p) + int(a_p)
    if lhs == rhs:
        n_pass += 1
    else:
        failures.append((p, lhs, rhs))

checks["unit_independence_all_split"] = unit_independence
checks["trace_invariant_chi_vs_chibar"] = trace_invariant
checks["a_p_always_rational_integer"] = integrality
checks["split_inert_matches_kronecker_m7"] = inert_consistent
checks["identity_holds_all_1227_primes"] = (n_pass == 1227 and not failures)
checks["a_p_zero_for_all_inert"] = all(ap_table[p] == 0 for p in primes if kronecker_m7(p) == -1)

# spot displays (display only)
print(f"# split: {split_count}, inert: {inert_count}, identity passes: {n_pass}/1227")
if failures[:5]:
    print("# FIRST FAILURES:", failures[:5])
print("# sample a_p:", {p: ap_table[p] for p in [2, 5, 11, 13, 23, 29, 37, 43]})

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ap_table.json")
with open(out, "w") as fh:
    json.dump(ap_table, fh)
print(f"# wrote {out}")

ok = True
for name, val in checks.items():
    print(f"[{'PASS' if val else 'FAIL'}] {name}")
    ok = ok and bool(val)
print("ALL_CHECKS_PASSED" if ok else "SOME_CHECKS_FAILED")
raise SystemExit(0 if ok else 1)
