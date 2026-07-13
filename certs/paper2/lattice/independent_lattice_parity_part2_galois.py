"""
the parity suite twin -- Part 2: the realized duality fixes Gal(F8/F2) pointwise.

Setup (fresh): F8 = F2[x]/(x^3+x+1) identified with F2^3 via basis {1,x,x^2}.
  s   = multiplication by x        (Singer generator, order 7)
  phi = Frobenius v -> v^2         (order 3),  phi s phi^{-1} = s^2
  N_G(<s>) = <s,phi> = F21,  Gal(F8/F2) = <phi> = N/<s> as the Galois component.

"Transports of duality to the Singer/Galois component" = elements of the
correlation coset E \\ G (E = <G, d>, |E| = 336) that normalize <s>; each such c
induces an automorphism of Gal = N/<s>:  c phi c^{-1} in phi<s>  (Frobenius-
FIXING) or in phi^2<s> (Frobenius-INVERTING).

Claim: the natural parametrization has 21 realizations, ALL fixing, NONE
inverting (21 vs 0).
"""

import sys
from independent_lattice_parity_common import *

PASS, FAIL = [], []
def check(name, ok, detail=""):
    tag = "[PASS]" if ok else "[FAIL]"
    print(f"{tag} {name}" + (f"  -- {detail}" if detail else ""))
    (PASS if ok else FAIL).append(name)

G_list, G_dict = build_G()
d = polarity_d()
ident = Elt(tuple(range(21)), tuple(range(14)), +1)

s = elt_of_matrix(S_MAT)
phi = elt_of_matrix(PHI_MAT)

# sanity on the arithmetic of F8
def pw(e, n):
    x = ident
    for _ in range(n):
        x = compose(x, e)
    return x

check("singer_order7", pw(s, 7) == ident and all(pw(s, k) != ident for k in range(1, 7)))
check("frobenius_order3", pw(phi, 3) == ident and phi != ident)
check("frobenius_twists_singer", compose(compose(phi, s), inverse(phi)) == pw(s, 2),
      "phi s phi^{-1} = s^2 (Frobenius acts as squaring on the Singer torus)")

C7 = {pw(s, k).key() for k in range(7)}
N_G = {compose(pw(s, i), pw(phi, j)).key() for i in range(7) for j in range(3)}
check("normalizer_F21", len(N_G) == 21)
F21_elts = [compose(pw(s, i), pw(phi, j)) for i in range(7) for j in range(3)]
ok = all(compose(compose(g, s), inverse(g)).key() in C7 for g in F21_elts)
check("F21_normalizes_C7", ok)

# verify N_G is exactly the G-normalizer of <s>
def normalizes(c):
    return compose(compose(c, s), inverse(c)).key() in C7

norm_in_G = [g for g in G_list if normalizes(g)]
check("N_G_of_C7_has_order_21", len(norm_in_G) == 21 and
      {g.key() for g in norm_in_G} == N_G)

# the 336-element extended group: correlations = { g*d : g in G }
correlations = [compose(g, d) for g in G_list]
check("336_elements", len({c.key() for c in correlations} | set(G_dict.keys())) == 336)

# transports: correlations normalizing <s>
transports = [c for c in correlations if normalizes(c)]
check("transport_count_21", len(transports) == 21,
      f"{len(transports)} correlations normalize the Singer torus")

phi_coset = {compose(phi, pw(s, k)).key() for k in range(7)}
phi2_coset = {compose(pw(phi, 2), pw(s, k)).key() for k in range(7)}

fixing = inverting = weird = 0
exact_fixers = 0
for c in transports:
    img = compose(compose(c, phi), inverse(c))
    if img.key() in phi_coset:
        fixing += 1
        if img == phi:
            exact_fixers += 1
    elif img.key() in phi2_coset:
        inverting += 1
    else:
        weird += 1

print(f"        Frobenius-fixing (c phi c^-1 in phi<s>):    {fixing}")
print(f"        Frobenius-inverting (in phi^2<s>):          {inverting}")
print(f"        outside N (should be 0):                    {weird}")
print(f"        exact elementwise fixers (c phi c^-1 = phi): {exact_fixers}")

check("all_transports_fix_Frobenius_21_vs_0", fixing == 21 and inverting == 0 and weird == 0,
      "duality fixes Gal(F8/F2) POINTWISE on every Singer-normalizing realization")

# structural reason, verified: N_E(<s>)/<s> is abelian (cyclic of order 6),
# so conjugation in it fixes the Galois quotient elementwise.
NE = norm_in_G + transports
ok = True
for c in NE:
    for c2 in NE:
        comm = compose(compose(c, c2), compose(inverse(c), inverse(c2)))
        if comm.key() not in C7:
            ok = False
check("N_E_mod_C7_abelian", ok,
      "N_E(C7)/C7 abelian => Galois quotient is fixed pointwise by ALL of N_E(C7)")

# the polarity d itself: report whether it normalizes <s> (context info)
print(f"        the dot-form polarity d itself normalizes <s>: {normalizes(d)}")

print()
print(f"checks passed: {len(PASS)}, failed: {len(FAIL)}")
if not FAIL:
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED:", FAIL)
    sys.exit(1)
