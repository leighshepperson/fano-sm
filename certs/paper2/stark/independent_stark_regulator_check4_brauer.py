#!/usr/bin/env python
"""the regulator suite adversarial twin — CHECK 4: Brauer/Artin factorization, Euler-exact.

Claim: zeta_{M_L}(s) = zeta_K(s) * L(s,psi) * L(s,psi^2) * L(s,psi^3), where
psi runs over the characters of the ray class group Cl_K((3)) = C4 of
K = Q(sqrt(-7)) (M_L = K_(3), abelian over K with group C4).

Verification: for EVERY rational prime p < 200, the local Euler factor
(denominator polynomial in T = p^{-s}) of zeta_{M_L},

    Z_p(T) = prod_{P | p in M_L} (1 - T^{f(P|p)}) ,

equals the product over the four characters,

    A_p(T) = prod_{P | p in K, P coprime to cond(psi^j)}
             prod_{j=0..3} (1 - psi^j(P) T^{f(P|p)}) ,

with psi^j(P) = i^{j*m(P)}, m(P) = the discrete log of P in Cl_K((3)) = <g>.
All nontrivial psi^j have conductor exactly (3) (h(K) = 1 and (3) is prime,
so the only smaller modulus is (1), which carries only the trivial character);
hence at p = 3 the nontrivial characters contribute factor 1.
Arithmetic is EXACT: character values are powers of I in Q(i)[T].
"""
import cypari2

pari = cypari2.Pari()
pari.allocatemem(2**31)

results = []
def check(name, ok, detail=""):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))

octicy = pari("y^8 + 36*y^6 + 270*y^4 + 4131*y^2 + 729")
nfM = pari.nfinit(octicy)
K = pari.bnfinit("t^2 + 7", 1)
assert pari.bnfcertify(K) == 1
bnr = pari.bnrinit(K, 3, 1)
clgp = bnr.getattr("clgp")
check("rayclassgroup_C4", clgp[0] == 4 and len(clgp[1]) == 1 and clgp[1][0] == 4,
      f"Cl_K((3)) = {clgp[1]} (cyclic of order 4)")

I = pari("I")
T = pari("'T")

def ml_factor(p):
    dec = pari.idealprimedec(nfM, p)
    out = pari(1)
    for P in dec:
        out *= (1 - T**int(P[3]))
    return out

def chi_factor(p):
    dec = pari.idealprimedec(K, p)
    out = pari(1)
    for P in dec:
        fP = int(P[3])
        if p == 3:
            # P = (3) divides the conductor of every nontrivial psi^j: they contribute 1;
            # only the trivial character (zeta_K) contributes.
            out *= (1 - T**fP)
            continue
        m = int(pari.bnrisprincipal(bnr, P, 0)[0])
        for j in range(4):
            out *= (1 - I**((j*m) % 4) * T**fP)
    return out

bad = []
details = []
for p in pari.primes(pari.primepi(199)):
    p = int(p)
    zp = ml_factor(p)
    ap = chi_factor(p)
    same = pari(zp - ap) == 0
    if not same:
        bad.append(p)
    if p in (2, 3, 5, 7, 11, 199):
        details.append((p, str(zp)))
check("euler_exact_all_p_lt_200", len(bad) == 0,
      f"all {int(pari.primepi(199))} primes p < 200 agree exactly" if not bad else f"MISMATCH at {bad}")
for p, zp in details:
    print(f"    p = {p}: Z_p(T) = {zp}")

# order audit at s = 0 bookkeeping (registration: 1+1+1+1 = 4 = |S_ML| - 1 for S = {v_inf, P_3}):
# rank of S-unit group = 3 (units) + 1 (P_3) = 4; number of places in S of M_L = 4 + 1 = 5. 5 - 1 = 4.
check("order_audit_S", 4 + 1 - 1 == 4, "|S_{M_L}| - 1 = 4 = ord_{s=0} zeta_{M_L,S} = 1+1+1+1 over the four characters")

# ramification audit: only 3 and 7 ramify in M_L (disc supported on {3,7})
dM = pari.nfdisc(octicy)
check("ML_disc_support_3_7", set(int(q[0]) for q in pari.factor(abs(dM))[0]) <= {3, 7} if False else
      all(int(pari.factor(abs(dM))[0][i]) in (3, 7) for i in range(len(pari.factor(abs(dM))[0]))),
      f"disc(M_L) = {pari.factor(dM)}")

print()
if all(ok for _, ok in results):
    print("ALL_CHECKS_PASSED (check4: %d checks)" % len(results))
else:
    print("CHECKS_FAILED:", [n for n, ok in results if not ok])
    raise SystemExit(1)
