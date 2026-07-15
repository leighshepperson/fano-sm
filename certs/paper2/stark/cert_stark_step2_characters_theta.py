#!/usr/bin/env python3
"""the Stark suite / D1 — Step 2: character entries and theta_psi, recomputed fresh.

Registered clauses (the Stark suite, D1):
  * characters chi_3, psi = iota o chi_3^2, chi_-7, chi_21, chi_-3; character
    VALUES are coefficient-ring data (mu_4 in Q(i), generic for order-4
    characters), represented in the fence by RATIONAL TRACES, not tower
    scalars (the pre-adjudicated closure of the spurious-R1 defect).
  * theta_psi (level 63, weight 1) RECOMPUTED and MATCHED to
    certs/paper2/rayclass/ap_table.json (named allowed input).
  * registered assert L(s,psi) = L(s,psi^3) at coefficient level
    (psi o sigma = psi^3 reindexes ideals -- one computation, not two).
  * chi/chi-bar asserts on every table.

Fresh code; exact integer/rational arithmetic; the only import is the
ap_table.json comparison target.
"""
import os
import json, math, sys
from sympy import Integer, Rational, isprime, primerange, factorint, divisors
from sympy import GF, Poly, symbols

CHECKS = []
def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")

AP = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "data", "ap_table.json")))
AP = {int(k): v for k, v in AP.items()}

def kron(a, n):
    from sympy import jacobi_symbol
    # Kronecker symbol for our needs (n odd positive or handled cases)
    a = int(a); n = int(n)
    if n == 0: return 1 if a in (1, -1) else 0
    sign = 1
    if n < 0:
        n = -n
        if a < 0: sign = -1
    # extract 2s from n
    e2 = 0
    while n % 2 == 0:
        n //= 2; e2 += 1
    def kron2(a):
        if a % 2 == 0: return 0
        return 1 if a % 8 in (1, 7) else -1
    val = sign * (kron2(a) ** e2 if e2 else 1)
    if val == 0: return 0
    if n == 1: return val
    return val * jacobi_symbol(a % n, n)

# ---------------------------------------------------------------- F9 = O_K/3
# O_K = Z[w], w = (1+sqrt(-7))/2, w^2 = w - 2; mod 3: w^2 = w + 1.
# elements (a, b) = a + b*w, a, b in {0,1,2}
def mul9(p, q):
    a, b = p; c, d = q
    # (a+bw)(c+dw) = ac + (ad+bc)w + bd w^2 ; w^2 = w+1 mod 3
    return ((a*c + b*d) % 3, (a*d + b*c + b*d) % 3)

g = (0, 1)  # omega
powers = [(1, 0)]
for _ in range(8):
    powers.append(mul9(powers[-1], g))
check("omega generates F9^x with order 8", powers[8] == (1, 0)
      and len(set(powers[:8])) == 8 and powers[4] == (2, 0))
DLOG = {powers[k]: k for k in range(8)}
check("dlog table complete (8 units)", len(DLOG) == 8)
check("-1 = g^4  =>  psi(-1) = i^4 = 1 (psi well-defined on ideals)", DLOG[(2, 0)] == 4)

I = complex(0, 1)
def psi_exact(k):  # returns exact value as pair (re, im) in {(1,0),(0,1),(-1,0),(0,-1)}
    return [(1, 0), (0, 1), (-1, 0), (0, -1)][k % 4]
def psi_of(p):     # p = (a,b) unit in F9
    return psi_exact(DLOG[p])

# chi_3 = the mod-3 CM character (Frob -> pi mod 3 in F9^x, i.e. dlog data);
# psi = iota o chi_3^2 with iota: g^2 -> i.  Verify on all 8 units:
ok = True
for k in range(8):
    xk = powers[k]
    x2 = mul9(xk, xk)               # chi_3(x)^2
    # iota(g^{2k}) = i^k ; and psi(x) = i^dlog(x) = i^k
    ok &= (DLOG[x2] == (2*k) % 8) and (psi_of(xk) == psi_exact(k))
check("psi = iota o chi_3^2 on all 8 unit classes (iota: g^2 -> i)", ok)

# conjugation sigma: x -> x^3 (Frobenius); psi o sigma = psi^3 = psi-bar
ok = True
for k in range(8):
    xk = powers[k]
    x3 = mul9(mul9(xk, xk), xk)
    ok &= (psi_of(x3) == psi_exact(3*k))
check("psi o sigma = psi^3 = psi-bar on all units (the single chi/chi-bar bit)", ok)

# trace table: tr psi(g^k) = psi(g^k) + psi-bar(g^k) is RATIONAL for all k
traces = []
ok = True
for k in range(8):
    v = psi_exact(k); vb = psi_exact(3*k)
    tr = (v[0] + vb[0], v[1] + vb[1])
    ok &= (tr[1] == 0)
    traces.append(tr[0])
check("trace table rational: tr psi over the 8 classes = " + str(traces),
      ok and traces == [2, 0, -2, 0, 2, 0, -2, 0])
check("trace table chi/chi-bar invariant (k -> 3k permutation fixes traces)",
      all(traces[(3*k) % 8] == traces[k] for k in range(8)))

# Dirichlet characters chi_-7, chi_21, chi_-3 (rational-valued): tables + facts
chi_m7 = {a: kron(-7, a) for a in range(1, 8)}
chi_m3 = {a: kron(-3, a) for a in range(1, 4)}
chi_21 = {a: kron(21, a) for a in range(1, 22)}
check("chi_-7 odd, conductor 7: chi(6 mod 7) = -chi(1)",
      kron(-7, 6) == -kron(-7, 1) and kron(-7, 6) == -1)
check("chi_-7(-1) = -1 (odd)", kron(-7, 7 - 1) == -1)
check("chi_-3(-1) = -1 (odd)", kron(-3, 2) == -1)
check("chi_21(-1) = +1 (even)", kron(21, 20) == 1)
ok = all(kron(-3, a) * kron(-7, a) == kron(21, a) for a in range(1, 22) if math.gcd(a, 21) == 1)
check("chi_-3 * chi_-7 = chi_21 on (Z/21)^x", ok)
check("all Dirichlet character values rational (+-1 or 0) -- coefficient-ring data",
      all(v in (-1, 0, 1) for table in (chi_m7, chi_m3, chi_21) for v in table.values()))

# ------------------------------------------------ a_p sweep, fresh, p < 10^4
def ap_form(p):
    """a_p of theta_psi via 4p = A^2 + 7B^2 (isqrt only) and psi(pi)+psi(pibar)."""
    if kron(-7, p % 7 if p % 7 else p) == -1 or p % 7 == 0:
        pass
    # decide split/inert by kronecker(-7, p)
    if kron(-7, p) == -1:
        return 0, None
    # split: solve 4p = A^2 + 7B^2
    for B in range(1, math.isqrt(4*p//7) + 1):
        A2 = 4*p - 7*B*B
        if A2 <= 0: break
        A = math.isqrt(A2)
        if A*A == A2:
            # pi = (A + B sqrt(-7))/2 = (A - B)/2 + B w   (sqrt(-7) = 2w - 1)
            if (A - B) % 2 != 0:
                continue
            m = (A - B)//2; n = B
            u = (m % 3, n % 3)
            # pibar = (A - B sqrt(-7))/2 = (A + B)/2 - B w
            mb = (A + B)//2; nb = -B
            ub = (mb % 3, nb % 3)
            v, vb = psi_of(u), psi_of(ub)
            apv = v[0] + vb[0]
            assert v[1] + vb[1] == 0
            return apv, (A, B)
    raise RuntimeError(f"no representation for p={p}")

t = symbols('t')
fpoly = t**4 - t**3 - 3*t**2 - t + 1

n_match = 0; n_primes = 0; n_split = 0; n_inert = 0
ok_table = True; ok_artin = True; ok_conjbit = True
for p in primerange(2, 10000):
    if p % 3 == 0 or p % 7 == 0:
        continue
    n_primes += 1
    apv, rep = ap_form(p)
    if rep is None: n_inert += 1
    else: n_split += 1
    if AP.get(p) != apv:
        ok_table = False
    else:
        n_match += 1
    # Artin identity: #roots(f mod p) = 1 + kron(21,p) + a_p
    nroots = len(Poly(fpoly, t, domain=GF(p)).ground_roots())
    if nroots != 1 + kron(21, p) + apv:
        ok_artin = False
check(f"prime count p<10^4 coprime to 21 is 1227 (got {n_primes})", n_primes == 1227)
check(f"a_p matches ap_table.json at ALL {n_primes} primes (matched {n_match})",
      ok_table and n_match == n_primes)
check(f"Artin identity #roots(f mod p) = 1 + chi21(p) + a_p at all primes", ok_artin)
check(f"split/inert counts vs kronecker(-7,.): {n_split}/{n_inert}",
      n_split + n_inert == n_primes)

# ------------------------------------------------ theta_psi by ideal count
# ideals of norm <= 200: alpha = m + n w, N = m^2 + m n + 2 n^2, dedup by +-1
NMAX = 200
ideal_psi = {}   # norm -> sum of psi over ideals of that norm (exact pair)
ideal_cnt = {}
seen = set()
R = int(math.isqrt(NMAX)) + 2
for m in range(-3*R, 3*R + 1):
    for n in range(-3*R, 3*R + 1):
        if (m, n) == (0, 0): continue
        N = m*m + m*n + 2*n*n
        if N > NMAX: continue
        key = (m, n) if (m, n) > (-m, -n) else (-m, -n)   # mod units {+-1}
        if key in seen: continue
        seen.add(key)
        ideal_cnt[N] = ideal_cnt.get(N, 0) + 1
        if N % 3 != 0:
            u = (m % 3, n % 3)
            v = psi_of(u)
            re, im = ideal_psi.get(N, (0, 0))
            ideal_psi[N] = (re + v[0], im + v[1])
# ideal count certificate: #ideals(n) = sum_{d|n} chi_-7(d)
ok = all(ideal_cnt.get(n, 0) == sum(kron(-7, d) for d in divisors(n))
         for n in range(1, NMAX + 1))
check("ideal enumeration certified: #ideals(n) = sum_{d|n} chi_-7(d), n <= 200", ok)

a = {n: ideal_psi.get(n, (0, 0)) for n in range(1, NMAX + 1)}
check("every a_n rational (imaginary part 0)", all(v[1] == 0 for v in a.values()))
an = {n: v[0] for n, v in a.items()}
check("a_1 = 1, a_3 = 0, a_9 = 0, a_7 = -1 (conductor + ramified prime values)",
      an[1] == 1 and an[3] == 0 and an[9] == 0 and an[7] == -1)
# q-expansion spot check vs the tower unit's recorded nonzero list
nonzero = {n: v for n, v in an.items() if v != 0}
expected = {1:1, 4:-1, 7:-1, 16:1, 25:1, 28:1, 37:-2, 43:-2, 49:1, 64:-1, 67:2,
            79:2, 100:-1, 109:-2, 112:-1, 121:-1, 127:2, 148:2, 151:-2, 163:2,
            169:1, 172:2, 175:-1, 193:-2, 196:-1}
check("nonzero q-expansion n <= 200 matches the recorded theta_psi exactly",
      nonzero == expected)
# multiplicativity on coprime pairs
ok = True
for m in range(2, NMAX):
    for n in range(2, NMAX//m + 1):
        if math.gcd(m, n) == 1:
            ok &= (an[m*n] == an[m]*an[n])
check("coprime multiplicativity a_{mn} = a_m a_n for all mn <= 200", ok)
# Euler recursion with nebentypus chi_-7 at modulus 63 (eps(3)=eps(7)=0)
def eps63(p):
    return 0 if p % 3 == 0 or p % 7 == 0 else kron(-7, p)
ok = True
for p in primerange(2, 15):
    pk = p*p
    while pk <= NMAX:
        prev, prev2 = an[pk//p], (an[pk//p//p] if pk//p//p >= 1 else 0)
        ok &= (an[pk] == an[p]*prev - eps63(p)*prev2)
        pk *= p
check("Hecke recursion a_{p^k} = a_p a_{p^{k-1}} - chi_-63(p) a_{p^{k-2}}", ok)
# primes <= 200 match the sweep table
ok = all(an[p] == AP[p] for p in primerange(2, NMAX + 1) if p % 3 and p % 7)
check("theta_psi prime coefficients match the a_p sweep (independent routes)", ok)

# L(s, psi) = L(s, psi^3): coefficient identity via ideal reindexing.
# psi^3 = psi o sigma; conjugation is a norm-preserving ideal bijection.
ideal_psi3 = {}
for (m, n) in seen:
    N = m*m + m*n + 2*n*n
    if N <= NMAX and N % 3 != 0:
        u = (m % 3, n % 3)
        k = DLOG[u]
        v = psi_exact(3*k)          # psi^3
        re, im = ideal_psi3.get(N, (0, 0))
        ideal_psi3[N] = (re + v[0], im + v[1])
ok = all(ideal_psi3.get(n, (0, 0)) == a[n] for n in range(1, NMAX + 1))
check("registered assert: a_n(psi) = a_n(psi^3) for all n <= 200 "
      "(L(s,psi) = L(s,psi^3), one computation)", ok)

# cuspidality: psi o sigma != psi  (psi has exact order 4)
check("psi o sigma = psi^3 != psi (theta_psi cuspidal; psi exact order 4)",
      any(psi_exact(3*k) != psi_exact(k) for k in range(8)))

# psi^2 = chi_-3 o Norm at the Frobenius level, all split p < 10^4
ok = True
for p in primerange(2, 10000):
    if p % 3 == 0 or p % 7 == 0: continue
    if kron(-7, p) == 1:
        apv, rep = ap_form(p)
        A, B = rep
        m = (A - B)//2; n = B
        k = DLOG[(m % 3, n % 3)]
        ok &= ((-1)**k == kron(-3, p))   # psi^2(pi) = (-1)^dlog = chi_-3(p)
check("psi^2 = chi_-3 (via Norm) at every split p < 10^4", ok)

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
if n_pass == len(CHECKS):
    print("ALL_CHECKS_PASSED")
else:
    sys.exit(1)
