#!/usr/bin/env python
"""the regulator suite adversarial twin — CHECK 2: the exact Kummer/descent identity.

Claims verified (fresh, from scratch):
  (2a) L = Q(lambda) certified: bnfcertify = 1, h(L) = 1, units <-1, lambda, 1+lambda>
       are FUNDAMENTAL (exponent-matrix det +-1 against pari's certified basis).
  (2b) beta = (lambda-1)/lambda^2 has N_{L/Q}(beta) = -3 exactly; (beta) is the
       unique degree-1 prime of L over 3 ((3) = q3^4 totally ramified in L).
  (2c) descent: the roots of q in L (both nfisisom embeddings Y) satisfy
       Y = -3 * beta_Y^2 for an EXPLICIT S-unit beta_Y; report the unit word
       linking beta_Y to beta on each embedding (the "orbit").
  (2d) M_L := Q[x]/(octic) is isomorphic to the ray class field K_(3) of
       K = Q(sqrt(-7)) with conductor (3)  [rebuilt via bnrinit+bnrclassfield].
  (2e) in M_L: mu(M_L) = mu_6; (3) = P_3^4 with f(P_3|3) = 2; (eps_S) = P_3^3;
       and the EXACT identity  eps_S = zeta * sqrt(-3) * (lambda_i - 1)/lambda_i^2
       holds for explicit torsion zeta and explicit root(s) lambda_i of f in M_L.
       Full orbit (which of the 4 roots x sign x mu_6 combinations match) reported.
"""
import cypari2

pari = cypari2.Pari()
pari.allocatemem(2**31)
pari.set_real_precision(100)

results = []
def check(name, ok, detail=""):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))

f = pari("t^4 - t^3 - 3*t^2 - t + 1")
q = pari("y^4 + 36*y^3 + 270*y^2 + 4131*y + 729")
octic = pari("x^8 + 36*x^6 + 270*x^4 + 4131*x^2 + 729")

# ---------- (2a) certified L ----------
bnfL = pari.bnfinit(f, 1)
check("L_bnfcertify", pari.bnfcertify(bnfL) == 1)
check("L_class_number_1", bnfL[7][0][0] == 1, f"h(L) = {bnfL[7][0][0]}")
lam = pari.Mod(pari("t"), f)
u1 = lam
u2 = pari.Mod(pari("t + 1"), f)
# unit rank of L: signature (2,1) -> rank 2
sig = pari.nfinit(f).nf_get_sign()
check("L_signature_2_1", sig[0] == 2 and sig[1] == 1, f"signature = {sig}")
e1 = pari.bnfisunit(bnfL, u1)
e2 = pari.bnfisunit(bnfL, u2)
check("lambda_is_unit", len(e1) > 0, f"bnfisunit(lambda) = {e1}")
check("one_plus_lambda_is_unit", len(e2) > 0, f"bnfisunit(1+lambda) = {e2}")
# free parts: first r=2 coords; torsion exponent last
M = pari.matrix(2, 2, [e1[0], e1[1], e2[0], e2[1]])
det = pari.matdet(M)
check("units_lambda_1plambda_fundamental", abs(det) == 1,
      f"exponent matrix {M}, det = {det}: <-1,lambda,1+lambda> IS the full unit group")

# ---------- (2b) beta ----------
beta = (lam - 1) / lam**2
Nbeta = pari.norm(beta)
check("N_beta_eq_minus3", Nbeta == -3, f"N(beta) = {Nbeta}")
dec3L = pari.idealprimedec(bnfL, 3)
check("L_3_totally_ramified", len(dec3L) == 1 and dec3L[0][2] == 4 and dec3L[0][3] == 1,
      f"(3)_L = q3^{dec3L[0][2]}, f = {dec3L[0][3]}")
q3 = dec3L[0]
check("beta_generates_q3", pari.idealval(bnfL, beta, q3) == 1 and
      pari.idealnorm(bnfL, beta) == 3, "v_q3(beta) = 1, N((beta)) = 3")

# ---------- (2c) descent in L ----------
isos = pari.nfisisom(q, f)
check("two_embeddings_reported", len(isos) >= 1, f"nfisisom count = {len(isos)}")
for k, im in enumerate(isos):
    Y = pari.Mod(im, f)                      # a root of q inside L
    check(f"emb{k}_root_of_q", pari.subst(q, pari("y"), Y) == 0)
    r = Y / (-3 * beta**2)
    # r must be a unit for the descent shape  Y = -3 * (unit * beta)^2-ish; test both:
    w = pari.bnfisunit(bnfL, r)
    is_unit = len(w) > 0
    check(f"emb{k}_Y_eq_m3_beta2_times_unit", is_unit,
          f"Y/(-3 beta^2) unit word (lambda, 1+lambda, torsion exps) = {w}")
    if is_unit:
        # is the unit a perfect square times torsion? then Y = -3*(beta*u)^2 * (torsion)
        a, b = int(w[0]), int(w[1])
        tor = w[2]
        check(f"emb{k}_unit_word_even", a % 2 == 0 and b % 2 == 0,
              f"word = lambda^{a} (1+lambda)^{b} * (-1)^({tor}); even => absorbable into beta")

# ---------- (2d) M_L = K_(3) ----------
# variable discipline: nf polynomials must sit in a LOWER-priority variable (y)
# than the query polynomials (x).
octicy = pari("y^8 + 36*y^6 + 270*y^4 + 4131*y^2 + 729")
nfM = pari.nfinit(octicy)
bnfM = pari.bnfinit(octicy, 1)
check("M_bnfcertify", pari.bnfcertify(bnfM) == 1)
check("M_class_number_1", bnfM[7][0][0] == 1, f"h(M_L) = {bnfM[7][0][0]}")
K = pari.bnfinit("t^2 + 7", 1)
check("K_bnfcertify", pari.bnfcertify(K) == 1)
bnr = pari.bnrinit(K, 3)
cyc = pari.bnrclassno(K, 3)
check("rayclassno_4", cyc == 4, f"h_K((3)) = {cyc}")
relpol = pari.bnrclassfield(bnr, 0)   # full ray class field, relative polynomial(s)
rel = relpol[0]
abspol = pari.rnfequation(K, rel)
check("rayfield_degree_8", pari.poldegree(abspol) == 8, f"abs deg = {pari.poldegree(abspol)}")
isoM = pari.nfisisom(abspol, octic)
check("octic_iso_rayclassfield_K3", isoM != 0, "Q[x]/(octic) ~ K_(3)")

# ---------- (2e) exact identity in M_L ----------
tor = pari.nfrootsof1(nfM)
check("mu_ML_is_mu6", tor[0] == 6, f"|mu(M_L)| = {tor[0]}, zeta6 = {tor[1]}")
zeta6 = pari.nfbasistoalg(nfM, tor[1])   # t_POLMOD mod octicy
check("zeta6_order_6", zeta6**6 == 1 and zeta6**3 != 1 and zeta6**2 != 1)
dec3M = pari.idealprimedec(nfM, 3)
check("P3_unique_e4_f2", len(dec3M) == 1 and dec3M[0][2] == 4 and dec3M[0][3] == 2,
      f"g = {len(dec3M)}, e = {dec3M[0][2]}, f = {dec3M[0][3]}")
P3 = dec3M[0]
epsS = pari.Mod(pari("y"), octicy)
check("epsS_ideal_P3_cubed", pari.idealval(nfM, epsS, P3) == 3 and
      pari.idealnorm(nfM, epsS) == 729, "v_P3(eps_S) = 3, N(eps_S) = 729 = 9^3")

fx = pari("x^4 - x^3 - 3*x^2 - x + 1")
lam_roots = pari.nfroots(nfM, fx)
check("f_splits_in_ML", len(lam_roots) == 4, f"f has {len(lam_roots)} roots in M_L (Galois closure)")
s3_roots = pari.nfroots(nfM, pari("x^2 + 3"))
check("sqrt_m3_in_ML", len(s3_roots) == 2)
s3 = s3_roots[0]

orbit_hits = []
for i, lr in enumerate(lam_roots):
    lmi = lr
    cand = s3 * (lmi - 1) / lmi**2
    ratio = epsS / cand
    # is ratio a 6th root of unity?
    if ratio**6 == 1:
        # which one
        for j in range(6):
            if ratio == zeta6**j:
                orbit_hits.append((i, "+s3", j))
    ratio2 = epsS / (-s3 * (lmi - 1) / lmi**2)
    if ratio2**6 == 1:
        for j in range(6):
            if ratio2 == zeta6**j:
                orbit_hits.append((i, "-s3", j))
check("exact_identity_holds_some_embedding", len(orbit_hits) > 0,
      f"orbit hits (root#, sign of sqrt(-3), zeta6 power): {orbit_hits}")
check("orbit_size_2_pm_pair", len(orbit_hits) == 2 and
      {h[1] for h in orbit_hits} == {"+s3", "-s3"} and
      len({h[0] for h in orbit_hits}) == 1,
      "identity holds for exactly ONE root of f, both sqrt(-3) signs (zeta and -zeta absorb)")

# identity is EXACT (polmod arithmetic), certified embedding = the root index reported.
# also check: identity up to mu_6 fails for the other three roots (so lambda choice is pinned):
other = [i for i in range(4) if i not in {h[0] for h in orbit_hits}]
check("other_roots_fail", len(other) == 3, f"non-matching roots: {other}")

print()
if all(ok for _, ok in results):
    print("ALL_CHECKS_PASSED (check2: %d checks)" % len(results))
else:
    print("CHECKS_FAILED:", [n for n, ok in results if not ok])
    raise SystemExit(1)
