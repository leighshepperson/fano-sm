"""the dictionary unit adversarial twin — Claim 3 (the p > 3 vanishing pattern), exact.

(3a) For every prime p > 3: C(p,3) == 0 mod p.  Verified for all primes
     3 < p < 10000, PLUS the structural proof skeleton verified exactly:
     6*C(p,3) = p(p-1)(p-2) and 6 | (p-1)(p-2) whenever gcd(p,6)=1,
     so C(p,3) = p * ((p-1)(p-2)/6) with integer cofactor => p | C(p,3).
(3b) Explicit weight systems: fundamental of SU(5) and SU(7), built from
     scratch (standard weights e_i - (1/N) sum e), U(1) generator
     H_N = diag(N-1, -1, ..., -1).  The degree-3 coefficient
     A = (1/6) sum charges^3 equals e_3(charges) / ... -- both A and e_3 are
     computed and A == C(N,3), which is divisible by 5 resp. 7.
     Boundary case: SU(3) fundamental gives C(3,3) = 1 NOT divisible by 3 —
     that is the point of the pattern (p = 3 is the exception).
"""
from fractions import Fraction
from math import comb

failures = []


def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  {detail}" if detail and not ok else ""))
    if not ok:
        failures.append((name, detail))


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:: i] = bytearray(len(sieve[i * i:: i]))
    return [i for i in range(n + 1) if sieve[i]]


def fundamental_charges(N):
    """Charges of the SU(N) fundamental under H_N = diag(N-1, -1, ..., -1).

    Built from the actual weight system: weight of basis vector e_i of the
    standard rep is the linear functional 'i-th diagonal entry'; its value on
    the traceless H_N is (N-1) for i=0 and -1 otherwise."""
    H = [N - 1] + [-1] * (N - 1)
    assert sum(H) == 0  # traceless: genuinely in su(N)
    return [H[i] for i in range(N)]  # weight i evaluates H at slot i


def e3_of(charges):
    p1 = sum(charges)
    p2 = sum(c * c for c in charges)
    p3 = sum(c ** 3 for c in charges)
    e1 = Fraction(p1)
    e2 = (e1 * p1 - p2) / 2
    e3 = (e2 * p1 - e1 * p2 + p3) / 3
    # cross-check by direct triple sum (N is tiny here)
    n = len(charges)
    direct = sum(charges[i] * charges[j] * charges[k]
                 for i in range(n) for j in range(i + 1, n) for k in range(j + 1, n))
    assert e3 == direct
    return direct


def main():
    P = [p for p in primes_upto(10000) if p > 3]
    check("prime list sane (first/last)", P[0] == 5 and P[-1] == 9973 and len(P) == 1227,
          f"{P[0]},{P[-1]},{len(P)}")

    ok_a = all(comb(p, 3) % p == 0 for p in P)
    check("Claim 3a: C(p,3) == 0 mod p for ALL primes 3 < p < 10000 (1227 primes)", ok_a)

    ok_skel = all(6 * comb(p, 3) == p * (p - 1) * (p - 2)
                  and (p - 1) * (p - 2) % 6 == 0
                  and comb(p, 3) == p * ((p - 1) * (p - 2) // 6)
                  for p in P)
    check("proof skeleton: 6C(p,3)=p(p-1)(p-2), 6|(p-1)(p-2) for gcd(p,6)=1, so p|C(p,3)", ok_skel)

    # gcd hypothesis is what makes it work: p=2,3 are genuine exceptions/boundary
    check("boundary: C(3,3)=1 !== 0 mod 3 and C(2,3)=0 (p<=3 outside the pattern)",
          comb(3, 3) % 3 == 1 and comb(2, 3) == 0)

    for N, p in [(5, 5), (7, 7)]:
        ch = fundamental_charges(N)
        dim = len(ch)
        cube = sum(c ** 3 for c in ch)
        check(f"SU({N}) fund: explicit weight system has dim {N} and sum of charges 0",
              dim == N and sum(ch) == 0)
        check(f"SU({N}) fund: cube sum divisible by 6, A = {cube // 6 if cube % 6 == 0 else '?'}",
              cube % 6 == 0)
        A = cube // 6
        e3 = e3_of(ch)
        check(f"SU({N}) fund: degree-3 coefficient A == C(dim,3) == C({N},3) = {comb(N,3)}",
              A == comb(N, 3))
        check(f"SU({N}) fund: e3 == 2A (degree-6 dictionary consistency)", e3 == 2 * A)
        check(f"SU({N}) fund: C(dim,3) = {comb(N,3)} divisible by {p}", comb(N, 3) % p == 0)

    # contrast: SU(3) fundamental under the same construction
    ch3 = fundamental_charges(3)
    A3 = sum(c ** 3 for c in ch3) // 6
    check("contrast SU(3) fund: A = C(3,3) = 1, NOT divisible by 3 (why 3 is special)",
          A3 == 1 and comb(3, 3) % 3 != 0)

    ok = not failures
    print("ALL_CHECKS_PASSED" if ok else f"CHECKS_FAILED: {len(failures)}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
