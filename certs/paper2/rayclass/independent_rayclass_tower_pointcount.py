"""Claim 6: for ALL primes p < 10^4 with p !| 21:
    #roots(f mod p) = 1 + kronecker(21, p) + a_p,
where a_p = 0 if kronecker(-7,p) = -1, and otherwise a_p = 2*Re(psi(pi)) with
p = x^2 + xy + 2y^2, pi = x + y*om, and psi the explicit conductor-(3) quartic ray
class character of K = Q(sqrt-7): psi((alpha)) = i^dlog_om(alpha mod 3) (well defined
on ideals because -1 = om^4 mod 3 maps to i^4 = 1).

Also verified here:
  * psi is independent of the generator chosen for F_9^x (all four generators give
    the same a_p) and of the sign/conjugate choice of (x, y);
  * psi^2 cuts out K(sqrt-3): psi(pi)^2 = (-1)^dlog = kronecker(-3, p) for split p;
  * character coherence chi_21 * chi_-7 = chi_-3 on primes p !| 21;
  * root counts are brute force (Horner over all residues) -- no factorization
    shortcuts, fully independent of any modular-forms code.
"""
import sys, os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_rayclass_tower_twin import Checker, sieve_primes, kron_prime, split_pi, psi_dlog, a_p, f9_mul, norm_form

C = Checker("independent_rayclass_tower_pointcount")

PRIMES = sieve_primes(10**4)
C.check("1229 primes below 10^4", len(PRIMES) == 1229)


def nroots(p):
    cnt = 0
    for x in range(p):
        if ((((x - 1) * x - 3) * x - 1) * x + 1) % p == 0:
            cnt += 1
    return cnt


bad = []
dist = {}
split_no_rep = []
psi2_bad = []
coh_bad = []
for p in PRIMES:
    if p == 3 or p == 7:
        continue
    k21 = kron_prime(21, p)
    k7 = kron_prime(-7, p)
    if k7 == -1:
        ap = 0
    else:
        xy = split_pi(p)
        if xy is None:
            split_no_rep.append(p)
            continue
        k = psi_dlog(*xy)
        ap = [2, 0, -2, 0][k % 4]
        # psi^2 = chi_-3 on Frobenii of split primes
        if (-1) ** k != kron_prime(-3, p):
            psi2_bad.append(p)
    n = nroots(p)
    rhs = 1 + k21 + ap
    dist[(n, k21, ap)] = dist.get((n, k21, ap), 0) + 1
    if n != rhs:
        bad.append((p, n, rhs, k21, ap))
    # coherence of quadratic characters
    if kron_prime(21, p) * kron_prime(-7, p) != kron_prime(-3, p):
        coh_bad.append(p)

C.check("every split/ramified-free p < 10^4 with (-7/p) != -1 has p = x^2+xy+2y^2",
        split_no_rep == [], f"missing: {split_no_rep[:5]}")
C.check("point-count identity #roots(f mod p) = 1 + (21/p) + a_p for ALL p < 10^4, p !| 21",
        bad == [], f"first failures: {bad[:5]}")
C.check("psi^2 = chi_-3 (quadratic character cutting out K(sqrt-3)) on all split p",
        psi2_bad == [], f"failures: {psi2_bad[:5]}")
C.check("character coherence chi_21 * chi_-7 = chi_-3 on all p !| 21", coh_bad == [])

# distribution sanity: root counts only take values 0, 1, 2, 4? (D4 classes: 4,0,0,2,0)
vals = sorted({n for (n, _, _) in dist})
C.check("observed root counts lie in {0, 2, 4} (D4 permutation character values)",
        vals == [0, 2, 4], f"observed {vals}")
# Chebotarev-style tally (informational, not a check): classes e:1/8, r2:1/8, r:2/8, s:2/8, rs:2/8
tot = sum(dist.values())
n4 = sum(v for (n, _, _), v in dist.items() if n == 4)
n2 = sum(v for (n, _, _), v in dist.items() if n == 2)
n0 = tot - n4 - n2
print(f"[INFO] of {tot} primes: {n4} with 4 roots (~1/8), {n2} with 2 roots (~1/4), {n0} with 0 roots (~5/8)")

# a_p = +-2 exactly when f splits completely or ... check: a_p = 2 <-> 4 roots requires (21/p)=1
ap2 = [(n, k) for (n, k, a) in dist if a == 2]
C.check("a_p = 2 occurs only with (21/p) = 1 and 4 roots", all(n == 4 and k == 1 for n, k in ap2),
        f"{ap2}")
apm2 = [(n, k) for (n, k, a) in dist if a == -2]
C.check("a_p = -2 occurs only with (21/p) = 1 and 0 roots", all(n == 0 and k == 1 for n, k in apm2),
        f"{apm2}")

# generator-independence of a_p: recompute with each of the four generators of F_9^x
def dlog_table(gen):
    tbl, e = {}, (1, 0)
    for k in range(8):
        tbl[e] = k
        e = f9_mul(e, gen)
    return tbl


gens = []
for x in range(3):
    for y in range(3):
        if (x, y) == (0, 0):
            continue
        tbl = dlog_table((x, y))
        if len(tbl) == 8:
            gens.append((x, y))
C.check("F_9^x has exactly 4 generators", len(gens) == 4, f"{gens}")

gen_dep = []
for p in [q for q in PRIMES if q < 500 and q not in (3, 7)]:
    if kron_prime(-7, p) == -1:
        continue
    x, y = split_pi(p)
    vals = set()
    for g in gens:
        tbl = dlog_table(g)
        k = tbl[(x % 3, y % 3)]
        vals.add([2, 0, -2, 0][k % 4])
    # also sign and conjugate of pi: (x,y) -> (-x,-y), and pi-bar = (x+y, -y)
    for xx, yy in [(-x, -y), (x + y, -y), (-x - y, y)]:
        assert norm_form(xx, yy) == p
        k = psi_dlog(xx, yy)
        vals.add([2, 0, -2, 0][k % 4])
    if len(vals) != 1:
        gen_dep.append((p, vals))
C.check("a_p independent of generator of F_9^x AND of sign/conjugate of pi (p < 500)",
        gen_dep == [], f"{gen_dep[:3]}")

sys.exit(1 if C.finish() else 0)
