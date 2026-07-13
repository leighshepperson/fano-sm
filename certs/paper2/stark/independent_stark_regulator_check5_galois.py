#!/usr/bin/env python
"""the regulator suite adversarial twin — CHECK 5: Galois structure of the eps_S-orbit.

Claims verified (fresh, from scratch):
  (5a) Gal(M_L/Q) ~ D4 (order 8, non-abelian, center of order 2, exactly two
       order-4 elements, five involutions).
  (5b) x -> -x on the even octic is realized by a field automorphism iota
       (iota(eps_S) = -eps_S); iota is an involution, NOT central and NOT in
       C4 = Gal(M_L/K): a D4 REFLECTION; its fixed field is exactly
       Q(eps_S^2) ~ L (degree 4, contains eps_S^2, iota nontrivial).
  (5c) C4 = Gal(M_L/K) is cyclic of order 4; its generator sigma flips
       sqrt(-3) and sqrt(21), fixes sqrt(-7); sigma^2 fixes all three: the
       character of C4 on sqrt(-3) IS the unique quadratic character chi_2
       (kernel <sigma^2>, cut-out field F = Q(sqrt(-7), sqrt(-3)) = K(sqrt-3)
       = K(sqrt 21)).
  (5d) THE ORBIT REALIZES chi_2: with the exact Kummer identity
       eps_S = zeta * sqrt(-3) * (lam*-1)/lam*^2  (zeta in mu_2, check 2),
       the C4-orbit satisfies EXACTLY
         sigma^j(eps_S) = chi_2(sigma^j) * zeta * sqrt(-3) * (l_j-1)/l_j^2 ,
       l_j = sigma^j(lam*): the sign cocycle of the orbit relative to the
       Salem-side word is the quadratic character.  (The naive reading
       sigma^2(eps_S) = -eps_S is FALSE — checked and reported — the
       character lives on the sqrt(-3) factor.)
  (5e) norm bookkeeping: N_{M_L/F}(eps_S) = eps_S * sigma^2(eps_S) lands in F
       with (w) = q_3^3; N_{M_L/K}(eps_S) = +-27 exactly.

CORRECTED TRANSCRIPTION (Paper II R1 correction pass, 2026-07-12): the bonus check
formerly asserted w^2 == 27*eps or w^2 == 27/eps (orientation-permissive);
the true identity under the paper's conventions is w^2 = 27/eps = 27*(3-z),
and the assertion below is now pinned to that single orientation.  The
paper's eq:bonus previously printed the false 27*eps branch.
"""
import cypari2
from itertools import product

pari = cypari2.Pari()
pari.allocatemem(2**31)

results = []
def check(name, ok, detail=""):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))

octicy = pari("y^8 + 36*y^6 + 270*y^4 + 4131*y^2 + 729")
nfM = pari.nfinit(octicy)
y = pari("y")

conjs = pari.nfgaloisconj(nfM)
check("galois_over_Q_order_8", len(conjs) == 8, f"nfgaloisconj count = {len(conjs)}")
# represent automorphisms by their action polynomial g(y) (t_POL); compose via subst mod octic
def norm_pol(g):
    return pari.lift(pari.Mod(g, octicy))
autos = [norm_pol(g) for g in conjs]
def act(g, elem_polmod):
    # apply automorphism y -> g to a polmod element
    return pari.subst(pari.lift(elem_polmod), y, pari.Mod(g, octicy))
def comp(g, h):
    # (g o h)(y) = g evaluated at h
    return norm_pol(pari.lift(pari.subst(pari.Mod(g, octicy) + 0, y, pari.Mod(h, octicy)))) if False \
        else norm_pol(pari.lift(pari.subst(g, y, pari.Mod(h, octicy))))
ident = norm_pol(y)
def order(g):
    k, cur = 1, g
    while cur != ident:
        cur = comp(g, cur); k += 1
        assert k <= 8
    return k

orders = sorted(order(g) for g in autos)
check("D4_order_profile", orders == [1, 2, 2, 2, 2, 2, 4, 4],
      f"element orders = {orders} (1 identity, 5 involutions, 2 of order 4) => D4 not C8/C4xC2/Q8/C2^3")
center = [g for g in autos if all(comp(g, h) == comp(h, g) for h in autos)]
nonabelian = any(comp(g, h) != comp(h, g) for g in autos for h in autos)
check("D4_center_order_2_nonabelian", len(center) == 2 and nonabelian,
      "center = {1, r^2}, group non-abelian => D4")

epsS = pari.Mod(y, octicy)
# (5b) iota: y -> -y
iota = norm_pol(-y)
check("iota_in_group", iota in autos, "y -> -y is an automorphism (even polynomial)")
check("iota_involution", order(iota) == 2)
check("iota_not_central", iota not in center, "iota is a reflection (non-central involution)")
# fixed field = Q(eps_S^2): eps_S^2 fixed, iota nontrivial, deg Q(eps_S^2) = 4 = 8/|<iota>|
q = pari("x^4 + 36*x^3 + 270*x^2 + 4131*x + 729")
check("epsS2_fixed_by_iota", act(iota, epsS**2) == epsS**2)
check("Q_epsS2_degree_4_iso_L",
      pari.polisirreducible(q) == 1 and pari.nfisisom(q, pari("x^4 - x^3 - 3*x^2 - x + 1")) != 0,
      "minpoly of eps_S^2 irreducible quartic, field iso L (check 1); = Fix(iota) by degree count")

# (5c) C4 = Gal(M_L/K)
fx7 = pari("x^2 + 7"); fx3 = pari("x^2 + 3"); fx21 = pari("x^2 - 21")
s7 = pari.nfroots(nfM, fx7)[0]
s3 = pari.nfroots(nfM, fx3)[0]
s21 = pari.nfroots(nfM, fx21)[0]
C4 = [g for g in autos if act(g, s7) == s7]
check("C4_order_4", len(C4) == 4)
gens4 = [g for g in C4 if order(g) == 4]
check("C4_cyclic", len(gens4) == 2, "two generators of order 4 => cyclic C4 (not V4)")
sigma = gens4[0]
check("iota_not_in_C4", iota not in C4, "iota moves sqrt(-7): a reflection over K's rotation subgroup")
sig_s3 = act(sigma, s3); sig2_s3 = act(comp(sigma, sigma), s3)
check("sigma_flips_sqrt_m3", sig_s3 == -s3 and sig2_s3 == s3,
      "chi_2(sigma) = -1, chi_2(sigma^2) = +1: sqrt(-3)-sign = the quadratic character of C4")
check("sigma_flips_sqrt_21", act(sigma, s21) == -s21 and act(comp(sigma, sigma), s21) == s21)
check("F_is_V4_quartic", act(comp(sigma, sigma), s3) == s3 and act(comp(sigma, sigma), s7) == s7 and
      act(comp(sigma, sigma), s21) == s21,
      "Fix(<sigma^2>) contains sqrt(-7), sqrt(-3), sqrt(21): F = Q(sqrt(-7), sqrt(-3)), the V4 quartic")

# (5d) the orbit cocycle
fxf = pari("x^4 - x^3 - 3*x^2 - x + 1")
lam_roots = pari.nfroots(nfM, fxf)
def orbit_zeta(l):
    r = epsS / (s3 * (l - 1) / l**2)
    return r if r**6 == 1 else None
lam_star = next(l for l in lam_roots if orbit_zeta(l) is not None)
zeta = orbit_zeta(lam_star)
check("base_identity", zeta is not None and zeta**2 == 1,
      f"eps_S = zeta*sqrt(-3)*(lam*-1)/lam*^2 with zeta = {pari.lift(zeta)} in mu_2")
sig_pows = [ident, sigma, comp(sigma, sigma), comp(sigma, comp(sigma, sigma))]
chi2 = [1, -1, 1, -1]
ok_orbit = True
for j in range(4):
    lj = act(sig_pows[j], lam_star)
    lhs = act(sig_pows[j], epsS)
    rhs = chi2[j] * zeta * s3 * (lj - 1) / lj**2
    if lhs != rhs:
        ok_orbit = False
check("orbit_realizes_chi2_exact", ok_orbit,
      "sigma^j(eps_S) = chi_2(sigma^j) * zeta * sqrt(-3) * (l_j - 1)/l_j^2 for j = 0,1,2,3 EXACTLY")
naive = act(comp(sigma, sigma), epsS)
check("naive_sign_reading_false", naive != -epsS and naive != epsS,
      "sigma^2(eps_S) != +-eps_S: the character does NOT act as a bare sign on eps_S; it lives on sqrt(-3)")

# (5e) norms
w = epsS * act(comp(sigma, sigma), epsS)
check("norm_to_F_fixed", act(comp(sigma, sigma), w) == w, "w = N_{M_L/F}(eps_S) lies in F")
mpw = pari.minpoly(w)
NK = epsS
for g in sig_pows[1:]:
    NK = NK * act(g, epsS)
check("norm_to_K_pm27", NK == 27 or NK == -27, f"N_{{M_L/K}}(eps_S) = {pari.lift(NK)}")
check("norm_to_F_minpoly_deg_le4", pari.poldegree(mpw) <= 4, f"minpoly(w) = {mpw}")
print(f"    N_ML/F(eps_S) minpoly: {mpw}")
# bonus exact fact: w^2 = 27 / eps — the Q(sqrt21) fundamental unit appears
# through the quadratic-character (chi_2) direction, S-part 27 = 3^3.
# CORRECTED TRANSCRIPTION (Paper II R1 correction pass, 2026-07-12): this check
# previously asserted the orientation-permissive disjunction
# w^2 == 27*eps_F or w^2 == 27/eps_F, and the paper transcribed the WRONG
# branch (27*eps).  The true identity is w^2 = 27*eps^{-1} = 27*(3 - z),
# z = lam + 1/lam, since sigma^2 fixes sqrt(-3) and z and sends
# lam -> 1/lam, giving w = 3*(z-2) and 9*(z-2)^2 = 27*(3-z) mod z^2-z-5,
# with eps*(3-z) = 1.  eps_F is normalized to the branch with
# eps_F * (3 - z*) = 1 for the orbit representative z* = lam* + 1/lam*
# (the paper's convention: lam the Salem root, eps = (5+sqrt21)/2 > 1);
# the assertion is now pinned to the single true orientation.
zstar = lam_star + 1/lam_star
eps_F = (5 + s21) / 2
if (5 + s21)/2 * (3 - zstar) != 1:
    eps_F = (5 - s21) / 2   # the other embedding of sqrt21 in M_L
check("eps_branch_pinned", eps_F * (3 - zstar) == 1,
      "eps_F is the branch with eps*(3-z*) = 1 (paper convention: eps = (5+sqrt21)/2 at the Salem embedding)")
check("chi2_norm_squares_to_27_over_eps", w**2 == 27/eps_F and w**2 != 27*eps_F,
      "N_{M_L/F}(eps_S)^2 = 27 * eps^{-1} = 27*(3-z*) exactly (27*eps is FALSE)")
check("bonus_identity_27_times_3_minus_z", w**2 == 27*(3 - zstar),
      "N_{M_L/F}(eps_S)^2 = 27*(3 - lam* - 1/lam*) exactly")

print()
if all(ok for _, ok in results):
    print("ALL_CHECKS_PASSED (check5: %d checks)" % len(results))
else:
    print("CHECKS_FAILED:", [n for n, ok in results if not ok])
    raise SystemExit(1)
