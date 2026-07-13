#!/usr/bin/env python
"""the gate suite twin check 5: quartic ray class character psi mod (3), its weight-1
theta coefficients, the congruence a_p^{theta_psi} = a_p(E)^2 + p (mod 3)
at ALL split p < 1000, and Frobenius coverage of all 8 unit classes.

Rebuilt from scratch, unit-choice-invariantly:
  * h(K)=1 (check4) => Cl_(3)(K) = (O_K/3)^x / im(O_K^x) = F_9^x/{+-1} = C4
    (3 inert, check3).  psi = a faithful (quartic) character of this C4,
    i.e. psi((alpha)) = i^m where alpha = g^m in F_9^x = <g>; well defined
    because -1 = g^4 |-> i^4 = 1.  The two faithful choices psi, psi^3 give
    the SAME theta coefficients (they are a conjugate pair), so
    a_p^theta = sum_{N(ideal a)=p} psi(a) = psi(P) + psi(Pbar) is canonical.
  * theta coefficients computed DIRECTLY: enumerate the (two) ideals of
    norm p (split p, coprime to 3) via the norm form, reduce generators
    into F_9, discrete-log, sum i^m.  Independently verify
    psi(Pbar) = psi(P)^3 (Frobenius/conjugation compatibility).
  * congruence tested for all split p < 1000 (incl. p=2), and the
    "wrong forks" (psi^2-theta, sign-flip) are tested and reported.
  * coverage: Frobenius of P at split p acts on E[3] as phi(P) mod 3
    (phi = the Hecke character verified in check4).  We collect
    {pi mod 3, pibar mod 3} over all split p < 1000 and check all 8
    classes of (O_K/3)^x occur.
  * cross-check tying claims (3)+(4) together with NO ray-class theory:
    for every split p < 1000, the common degree of the irreducible factors
    of psi_3(x) mod p must equal ord(pi mod 3) in F_9^x/{+-1}
    (Frobenius acting on x-coordinates = points mod +-1).  Verified.
"""
import sys
import sympy as sp
from sympy import symbols, Poly

PASS = True
def check(name, ok, extra=""):
    global PASS
    tag = "[PASS]" if ok else "[FAIL]"
    print(f"{tag} {name} {extra}")
    if not ok:
        PASS = False

x = symbols('x')
psi3_poly = 3*x**4 - 3*x**3 - 12*x**2 - 12*x - 1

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
    if p == 2:
        return True
    return pow((-7) % p, (p - 1)//2, p) == 1

# ---------------- F9 = F3[w], w = omega mod 3, w^2 = w + 1  (omega^2 = omega - 2)
def f9_mul(a, b):
    (a0, a1), (b0, b1) = a, b
    c0, c1, c2 = a0*b0 % 3, (a0*b1 + a1*b0) % 3, a1*b1 % 3
    return ((c0 + c2) % 3, (c1 + c2) % 3)
ONE, W = (1, 0), (0, 1)
# powers of the generator w (order 8, verified in check3)
gpow = [ONE]
for _ in range(8):
    gpow.append(f9_mul(gpow[-1], W))
check("w_order_8", gpow[8] == ONE and len(set(gpow[:8])) == 8)
dlog = {gpow[m]: m for m in range(8)}
check("minus_one_is_g4", gpow[4] == (2, 0), "-1 = w^4 in F_9^x")

def to_f9(a, b):
    """(a + b*sqrt(-7))/2 = (a-b)/2 + b*omega  ->  F_9 element (needs a=b mod 2)."""
    assert (a - b) % 2 == 0
    return (((a - b)//2) % 3, b % 3)

# Cl_(3) = F9^x / {+-1} is C4: class of w has order 4 in the quotient
qorder = 1
cls = dlog[W] % 4
m = dlog[W]
qq = m % 4
check("ray_class_group_C4", sorted({dlog[g] % 4 for g in dlog}) == [0, 1, 2, 3] and (gpow[4] == (2, 0)),
      "Cl_(3)(K) = F_9^x/{+-1} = C4 (h=1, units +-1: check4)")

# psi on ideals: psi((alpha)) = i^dlog(alpha mod 3); invariance under alpha -> -alpha
inv_ok = all((dlog[g] % 4) == (dlog[f9_mul(g, gpow[4])] % 4) for g in dlog)
check("psi_unit_choice_invariant", inv_ok, "psi(alpha) = psi(-alpha) for all alpha")

I4 = [1, 1j, -1, -1j]  # i^m via exact integer pairs: use (re,im) ints instead
def ipow(m):
    return [(1, 0), (0, 1), (-1, 0), (0, -1)][m % 4]
def cadd(u, v):
    return (u[0] + v[0], u[1] + v[1])

primes = [p for p in sp.primerange(2, 1000) if p != 7]
split_p = [p for p in primes if splits(p)]

bad_conj, bad_theta_int, bad_cong = [], [], []
alt2_holds, altsign_holds = 0, 0
coverage = set()
bad_frob = []
theta_table = []
for p in split_p:
    a = ap(p)
    rem = 4*p - a*a
    b = int(sp.sqrt(rem//7))
    assert rem == 7*b*b and b > 0
    # normalized pi = (a + b')/2 sqrt-part: BOTH conjugates as the two prime ideals
    pi1 = to_f9(a, b)
    pi2 = to_f9(a, -b)
    m1, m2 = dlog[pi1], dlog[pi2]
    # conjugation = Frobenius on F9: pibar = pi^3
    if f9_mul(f9_mul(pi1, pi1), pi1) != pi2:
        bad_conj.append(p)
    v = cadd(ipow(m1), ipow(m2))
    if v[1] != 0:
        bad_theta_int.append(p)
    ath = v[0]           # a_p^{theta_psi} in {2,0,-2}
    theta_table.append((p, ath))
    # the congruence
    if (ath - (a*a + p)) % 3 != 0:
        bad_cong.append((p, ath, a))
    # forks
    v2 = cadd(ipow(2*m1), ipow(2*m2))   # psi^2 (order-2 character) theta
    if (v2[0] - (a*a + p)) % 3 == 0:
        alt2_holds += 1
    if (-ath - (a*a + p)) % 3 == 0:
        altsign_holds += 1
    # coverage: Frobenius classes of both primes above p
    coverage.add(pi1)
    coverage.add(pi2)
    # Frobenius vs psi_3 mod p factorization: ord(pi mod 3) in F9^x/{+-1}
    ordq = 1
    g = pi1
    while (dlog[g] % 4) != 0:
        g = f9_mul(g, pi1)
        ordq += 1
    fl = Poly(psi3_poly, x, modulus=p).factor_list()[1]
    degs = sorted(f[0].degree() for f in fl)
    if not all(d == ordq for d in degs) or sum(degs) != 4:
        bad_frob.append((p, ordq, degs))

check("conjugate_is_cube", bad_conj == [], f"psi(Pbar)=psi(P)^3 fails at: {bad_conj}")
check("theta_coeffs_rational", bad_theta_int == [], "a_p^theta in {2,0,-2} (imaginary parts cancel)")
check("congruence_theta_vs_ap2_plus_p", bad_cong == [],
      f"a_p^theta = a_p^2 + p (mod 3) at ALL {len(split_p)} split p < 1000; violations: {bad_cong}")
print(f"[INFO] fork report: psi^2-theta congruence holds at {alt2_holds}/{len(split_p)}; "
      f"sign-flipped congruence holds at {altsign_holds}/{len(split_p)} (claimed fork holds at all).")
check("quartic_not_quadratic_fork", alt2_holds < len(split_p),
      "the order-2 character does NOT satisfy the congruence everywhere (so 'quartic' is essential)")
check("coverage_all_8_unit_classes", len(coverage) == 8,
      f"Frobenius classes hit: {sorted(dlog[g] for g in coverage)} (dlogs 0..7)")
check("frobenius_matches_psi3_factorization", bad_frob == [],
      f"deg of irreducible factors of psi_3 mod p = ord(pi mod 3) in F9^x/±1 for all split p; violations: {bad_frob}")

print(f"[INFO] first theta coefficients (p, a_p^theta): {theta_table[:10]}")
# distribution of dlog classes for the record
from collections import Counter
cnt = Counter(dlog[g] % 8 for g in coverage)
print(f"[INFO] coverage classes (dlog mod 8): {sorted(cnt)}")

print("CHECK5_ALL_PASSED" if PASS else "CHECK5_FAILED")
sys.exit(0 if PASS else 1)
