"""Claim 2: O_L = Z[lambda], i.e. the index [O_L : Z[lambda]] = 1 (Dedekind at 3 and 7).

Only p with p^2 | disc(f) = -3^3*7^2 can divide the index, so p in {3, 7}.
Adversarial redundancy:
  * at 3: Dedekind criterion AND the Eisenstein-shift proof (f(t+1) Eisenstein at 3
    -> 3 totally ramified and 3 does not divide the index) - two independent proofs.
  * at 7: Dedekind criterion for f AND Dedekind criterion at 7 for the second model
    g = w^4 - 3w^2 - 3 of the SAME field (index of Z[w] is a power of 2: disc(g) =
    -2^4*3^3*7^2 = 16 * disc(f)), so 7 | [O_L:Z[lambda]] would need 7 | [O_L:Z[w]] too.
"""
import sys, os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_rayclass_tower_twin import Checker
from sympy import symbols, Poly, GF, factorint

t = symbols("t")
C = Checker("independent_rayclass_tower_maximal_order")

F = Poly(t**4 - t**3 - 3 * t**2 - t + 1, t)
Gw = Poly(t**4 - 3 * t**2 - 3, t)
disc_f = F.discriminant()
index_prime_data = F.is_irreducible and disc_f == -1323 and factorint(abs(disc_f)) == {3: 3, 7: 2}


def dedekind_ok(fZ, p):
    """True iff p does not divide [O_L : Z[theta]] (Dedekind's criterion)."""
    dom = GF(p, symmetric=False)
    fp = fZ.set_domain(dom)
    _, facs = fp.factor_list()
    gbar = Poly(1, t, domain=dom)
    hbar = Poly(1, t, domain=dom)
    for q, e in facs:
        gbar *= q
        hbar *= q ** (e - 1)
    # lifts with coefficients in [0, p)
    glift = Poly([int(c) % p for c in gbar.all_coeffs()], t, domain="ZZ")
    hlift = Poly([int(c) % p for c in hbar.all_coeffs()], t, domain="ZZ")
    Fdiff = glift * hlift - fZ
    coeffs = Fdiff.all_coeffs()
    assert all(c % p == 0 for c in coeffs), "g*h != f mod p -- lifting bug"
    Fbar = Poly([c // p for c in coeffs], t, domain="ZZ").set_domain(dom) if any(coeffs) else Poly(0, t, domain=dom)
    g1 = gbar.gcd(hbar)
    g2 = g1.gcd(Fbar) if not Fbar.is_zero else g1
    return g2.degree() == 0 if not g2.is_zero else False


C.check("disc(f) = -3^3*7^2, so only 3 and 7 can divide the index",
        index_prime_data)

dedekind_3_index_free = dedekind_ok(F, 3)
dedekind_7_index_free = dedekind_ok(F, 7)
C.check("Dedekind at 3 for f: 3 does not divide [O_L : Z[lambda]]", dedekind_3_index_free)
C.check("Dedekind at 7 for f: 7 does not divide [O_L : Z[lambda]]", dedekind_7_index_free)

# independent proof at 3: Eisenstein shift
sh = Poly(F.as_expr().subs(t, t + 1), t).all_coeffs()
C.check("f(t+1) = t^4+3t^3-6t-3 Eisenstein at 3 (independent: 3 tot. ramified, 3 !| index)",
        sh[0] == 1 and all(c % 3 == 0 for c in sh[1:]) and sh[-1] % 9 != 0, f"{sh}")

# independent probe at 7 via the second model w^4-3w^2-3 of the same field L
dg = Gw.discriminant()
C.check("disc(w^4-3w^2-3) = -21168 = 16 * (-1323): index of Z[w] is 4 (a 2-power) if d_L=-1323",
        dg == -21168 and dg == 16 * (-1323))
C.check("Dedekind at 7 for w-model: 7 does not divide [O_L : Z[w]] either", dedekind_ok(Gw, 7))
C.check("Dedekind at 3 for w-model: 3 does not divide [O_L : Z[w]] either", dedekind_ok(Gw, 3))
# sanity: 2 SHOULD divide the index of Z[w] (disc ratio 16) -- Dedekind must fail at 2
C.check("(sanity) Dedekind at 2 for w-model fails, consistent with index 4 = 2^2",
        not dedekind_ok(Gw, 2))

maximal_order = index_prime_data and dedekind_3_index_free and dedekind_7_index_free
C.check("conclusion: O_L = Z[lambda] and d_L = disc(f) = -1323", maximal_order,
        "the index can have only the primes 3,7, both excluded by Dedekind")

# coherence with tame ramification (given the now-valid factorization of f mod p):
# at 3: e=4,f=1,g=1 tame -> v_3(d_L) = (4-1)*1 = 3 = v_3(1323); at 7: e=2,f=2 tame ->
# v_7(d_L) = (2-1)*2 = 2 = v_7(1323)
F3 = GF(3, symmetric=False)
F7 = GF(7, symmetric=False)
f_mod_3 = F.set_domain(F3)
f_mod_7 = F.set_domain(F7)
expected_3 = Poly((t - 1) ** 4, t, domain=F3)
base_7 = Poly(t**2 + 3 * t + 1, t, domain=F7)
factor_3_data = (f_mod_3 - expected_3).is_zero
factor_7_data = ((f_mod_7 - base_7**2).is_zero and
                 all(base_7.eval(a) % 7 != 0 for a in range(7)))
ramification_data = (maximal_order and factor_3_data and factor_7_data and
                      4 % 3 != 0 and 2 % 7 != 0)
C.check("Dedekind factorisations give 3 O_L=P^4 (tame) and 7 O_L=P'^2 with residue degree 2",
        ramification_data,
        "(t-1)^4 mod 3 and an irreducible quadratic squared mod 7")

sys.exit(1 if C.finish() else 0)
