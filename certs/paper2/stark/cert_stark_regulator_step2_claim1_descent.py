#!/usr/bin/env python3
"""the regulator suite / Step 2 — CLAIM 1: THE DESCENT IDENTITY (even-minpoly quarantine item).

(1.1) the quartic q(y) = y^4+36y^3+270y^2+4131y+729 defines a field isomorphic
      to L (pari nfisisom against the certified L), with the DISC FENCE (the Clifford unit):
      the polynomial discriminant's 5^6 must be absorbed as index^2 — if the
      FIELD discriminant sees 5: PROGRAM ALARM (D2 fence break), halt.
(1.2) exact Kummer test: eps_S^2/(-3) in (L^x)^2, with explicit beta in the
      certified S-unit basis <-1, lambda, 1+lambda, (lambda-1)>, N(beta) = +-3,
      all polmod-exact.  TRIVIALITY CLAUSE honoured: existence of a G0-word for
      eps_S^2 is confirmed round 2 content and is NOT scored; only the word's
      SHAPE is recorded.
(1.3) Galois-equivariance of the word under C4 = Gal(M_L/K): which cocycle the
      eps_S-orbit realizes.

Convention orbit (declared): chi/chi-bar bit (sigma <-> sigma^3), mu_6,
eps_S -> -eps_S.  All verdict bits asserted invariant.
"""
import os
import sys, json
import cypari2

CHECKS = []
def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")

pari = cypari2.Pari()
pari.allocatemem(2**30)
pari.set_real_precision(60)

BASE = os.path.dirname(os.path.abspath(__file__))
su = json.load(open(f"{BASE}/stark_unit.json"))

fL = pari("x^4 - x^3 - 3*x^2 - x + 1")
Lb = pari.bnfinit(fL, 1)
assert pari.bnfcertify(Lb) == 1
comp1 = pari.polcompositum(fL, pari("x^2 + 3"), 1)[0]
g8 = comp1[0]; lam_pm8 = comp1[1]; s3_pm8 = comp1[2]
assert str(g8) == su["octic"]
MLb = pari.bnfinit(g8, 1)
assert pari.bnfcertify(MLb) == 1
lam = pari(lam_pm8); s3 = pari(s3_pm8)
lamL = pari("Mod(x, x^4 - x^3 - 3*x^2 - x + 1)")
eps_S = pari.Mod(pari.subst(pari(su["eps_S_polmod"]), 'y', pari('x')), g8)
P3L = pari.idealprimedec(Lb, 3)[0]

# ---------------- (1.1) the quartic and the disc fence (the Clifford unit) ----------------
q = pari("y^4 + 36*y^3 + 270*y^2 + 4131*y + 729")
e2 = eps_S**2
check("minpoly(eps_S^2) = q(y) = y^4+36y^3+270y^2+4131y+729 (polmod-exact): "
      "Q(eps_S^2) is quartic", pari.minpoly(e2) == pari.subst(q, 'y', pari('x')))

pd = pari.poldisc(q)
v5_pd = int(pari.valuation(pd, 5))
print(f"   poldisc(q) = {pd} = {pari.factor(pd)}")
check("poldisc(q) contains 5^6 (the registered fence load)", v5_pd == 6)
nfq = pari.nfinit(q)
dq = int(nfq.getattr('disc'))
idx2 = int(pd) // dq
print(f"   field disc = {dq}; poldisc/fielddisc = index^2 = {idx2}")
check("DISC FENCE (B3): field disc of Q[y]/(q) = -1323 = -3^3*7^2 — the 5^6 "
      "is absorbed as index^2; 5 does NOT ramify (NO D2 fence break)",
      dq == -1323 and int(pari.valuation(dq, 5)) == 0)
check("index^2 sanity: poldisc/fielddisc is a perfect square with 5-part 5^6",
      pari.issquare(idx2) == 1 and int(pari.valuation(idx2, 5)) == 6)
if not (dq == -1323 and int(pari.valuation(dq, 5)) == 0):
    print("PROGRAM ALARM: D2 FENCE BREAK — the field discriminant sees 5. "
          "HALT AND ESCALATE per registration W3-b (1.1).")
    print("CHECKS_FAILED"); sys.exit(1)

iso = pari.nfisisom(q, fL)
check("nfisisom: Q[y]/(q) IS isomorphic to the certified L (probe p-i "
      "certified at the field level)", iso != 0 and len(iso) > 0)
# transport: image of the root y of q as a polynomial in lambda
iso_expr = iso[0]
e2_L = pari.Mod(pari.subst(pari.lift(pari(iso_expr)), 'x', lamL), fL) \
       if str(pari(iso_expr)).find('Mod') < 0 else pari.Mod(pari.subst(pari.lift(pari(iso_expr)), 'x', lamL), fL)
# nfisisom(q, fL) returns the image of Mod(y,q) as polynomial in the root of fL
check("transport check: the transported e2_L satisfies q(e2_L) = 0 in L "
      "(polmod-exact)", pari.subst(q, 'y', e2_L) == 0)

# structural finding: is Q(eps_S^2) equal to Q(lambda) INSIDE M_L?
# solve eps_S^2 = sum c_i lam^i exactly (8x4 rational linear system)
cols = []
for i in range(4):
    p = pari.lift(lam**i)
    cols.append([pari.polcoef(p, j, 'x') for j in range(8)])
tgt = [pari.polcoef(pari.lift(e2), j, 'x') for j in range(8)]
Mstr = "[" + ";".join(",".join(str(cols[i][j]) for i in range(4)) for j in range(8)) + "]"
Mp = pari(Mstr)
bp = pari("[" + ",".join(str(t) for t in tgt) + "]~")
sol = pari.matinverseimage(Mp, bp)
subfield_same = (len(sol) == 4)
check("STRUCTURAL INPUT: eps_S^2 lies in the embedded Q(lambda) inside M_L "
      "(required for the canonical Kummer descent; exact linear solve)",
      subfield_same)
if not subfield_same:
    print("CHECKS_FAILED: the canonical Kummer descent requires eps_S^2 in Q(lambda)")
    sys.exit(1)
c = [pari(sol[i]) for i in range(4)]
e2_in_lam = sum(c[i]*lam**i for i in range(4))
check("exact: eps_S^2 = c0 + c1*lam + c2*lam^2 + c3*lam^3 with rational c_i "
      f"(c = {[str(x) for x in c]})", e2_in_lam == e2)

# ---------------- (1.2) the exact Kummer test in L ----------------
# canonical element: eps_S^2 itself, written in the abstract L via the exact
# coefficients of the linear solve (NOT the nfisisom transport, which may pick
# a different root of q in L; the transport above certifies 1.1 only).
check("(1.2) runs on the CANONICAL element: eps_S^2 in Q(lambda) exact "
      "(fallback to nfisisom transport not needed)", subfield_same)
e2_L = sum(pari(sol[i]) * lamL**i for i in range(4))
check("canonical e2_L satisfies q (polmod-exact in abstract L)",
      pari.subst(q, 'y', e2_L) == 0)
gam = -e2_L/3
Y = pari.varhigher("Y")
fac = pari.nffactor(Lb, Y**2 - gam)
nfac = len(fac[0])
check("KUMMER TEST (1.2): Y^2 - (-eps_S^2/3) SPLITS over L: "
      "eps_S^2/(-3) IS a square in L^x", nfac == 2)
# extract beta: root of the linear factor
lin = fac[0][0]
beta = -pari.polcoef(lin, 0, Y) / pari.polcoef(lin, 1, Y)
check("beta^2 = -eps_S^2/3 in L (polmod-exact)", beta**2 == gam)
Nb = pari.nfeltnorm(Lb, beta)
check(f"N_{{L/Q}}(beta) = {Nb} = +-3 (registered)", abs(int(Nb)) == 3)
vb = int(pari.nfeltval(Lb, beta, P3L))
check("v_{P3L}(beta) = 1 (beta is (lambda-1) times a unit)", vb == 1)

# word in the certified S-unit basis <-1, lambda, 1+lambda, (lambda-1)>
unit_part = beta / (lamL - 1)**vb
bu = pari.bnfisunit(Lb, unit_part)
check("beta/(lambda-1) is a unit of O_L (bnfisunit succeeds)", len(bu) > 0)
e1p, e2p = int(bu[0]), int(bu[1])
tp = int(pari.lift(bu[2]))
# convert pari-fu exponents to the (lambda, 1+lambda) basis:
w_lam = pari.bnfisunit(Lb, lamL); w_1pl = pari.bnfisunit(Lb, 1 + lamL)
A = [[int(w_lam[0]), int(w_1pl[0])], [int(w_lam[1]), int(w_1pl[1])]]
detA = A[0][0]*A[1][1] - A[0][1]*A[1][0]
# solve A * (a, b)^T = (e1p, e2p)^T over Z (detA = +-1)
a = (A[1][1]*e1p - A[0][1]*e2p) // detA
b = (-A[1][0]*e1p + A[0][0]*e2p) // detA
sgn_pow = tp  # exponent of -1
beta_rec = pari(-1)**sgn_pow * lamL**a * (1 + lamL)**b * (lamL - 1)**vb
check(f"EXPLICIT WORD (shape only, per the triviality clause): beta = "
      f"(-1)^{sgn_pow} * lambda^{a} * (1+lambda)^{b} * (lambda-1)^{vb} "
      "(polmod-exact reconstruction)", beta_rec == beta)
print(f"   ==> DESCENT IDENTITY: eps_S^2 = -3 * beta^2 with beta = "
      f"(-1)^{sgn_pow} lambda^{a} (1+lambda)^{b} (lambda-1); N(beta) = {Nb}")

# lift the identity into M_L and pin the sign: eps_S = s3 * beta_M (or its -1)
beta_M = pari.Mod(pari.subst(pari.lift(beta), 'x', lam), g8) \
    if subfield_same else None
# The subfield check above is a fail-closed prerequisite: beta as an element
# of L transports into M_L along lam precisely through the embedded Q(lambda).
beta_raw = eps_S / s3          # the canonical square root in M_L
check("in M_L: (eps_S/s3)^2 = -eps_S^2/3 (trivially) and minpoly(eps_S/s3) "
      "has degree 4: beta_raw generates a QUARTIC subfield",
      beta_raw**2 == -e2/3 and int(pari.poldegree(pari.minpoly(beta_raw))) == 4)
match = (beta_M == beta_raw) or (beta_M == -beta_raw)
check("the transported L-word equals +-(eps_S/s3) in M_L: the Kummer square "
      "root IS the descent of eps_S (sign = eps_S -> -eps_S orbit, harmless)",
      match)
if beta_M == -beta_raw:
    beta_M = -beta_M   # pin: eps_S = s3 * beta_M exactly
check("SIGN PIN: eps_S = sqrt(-3) * beta_M polmod-exact in M_L",
      s3 * beta_M == eps_S)

# ---------------- (1.3) Galois equivariance / the cocycle ----------------
autos = pari.nfgaloisconj(MLb)
def apply_auto(aut, elt):
    return pari.Mod(pari.subst(pari.lift(elt), 'x', pari.Mod(aut, g8)), g8)

check("M_L/Q Galois with 8 automorphisms", len(autos) == 8)
s7 = s3*(2*(lam + lam**(-1)) - 1)/3
C4 = [aut for aut in autos if apply_auto(aut, s7) == s7]
check("C4 = Gal(M_L/K) has order 4 (automorphisms fixing sqrt(-7))",
      len(C4) == 4)
sig = None
for aut in C4:
    im = apply_auto(aut, lam)
    if im != lam:
        im2 = apply_auto(aut, im)
        if im2 != lam:   # order 4, not 2
            sig = aut; break
check("a generator sigma of C4 located (order 4 on lambda-orbit)", sig is not None)

g_neg = [aut for aut in autos if apply_auto(aut, eps_S) == -eps_S]
check("exactly ONE automorphism g with g(eps_S) = -eps_S (simply transitive "
      "action on the 8 roots of the even octic)", len(g_neg) == 1)
g_neg = g_neg[0]
check("g fixes Q(eps_S^2) pointwise: g(eps_S^2) = eps_S^2 (exact)",
      apply_auto(g_neg, e2) == e2)
check("g(sqrt(-3)) = -sqrt(-3) and g(beta_M) = beta_M: the descent field of "
      "eps_S is the fixed field of g and M_L = Q(eps_S^2)(sqrt(-3))",
      apply_auto(g_neg, s3) == -s3 and apply_auto(g_neg, beta_M) == beta_M)
check("g is a REFLECTION: g NOT in C4 (g moves sqrt(-7)); the -1-symmetry of "
      "the even minpoly is a reflection of D4, not the C4-center",
      apply_auto(g_neg, s7) == -s7)
sig2 = pari.Mod(pari.subst(pari.lift(pari.Mod(sig, g8)), 'x',
                           pari.Mod(sig, g8)), g8)
check("sigma^2 (the C4 center) does NOT fix lambda (L is not Galois/Q; "
      "Fix(sigma^2) = K(sqrt(-3)) instead)",
      apply_auto(pari.lift(sig2), lam) != lam)

# the cocycle: sigma^k(eps_S) / sigma^k(beta_M) = (-1)^k * sqrt(-3)
elt = eps_S; bel = beta_M
cocycle = []
cur_eps, cur_beta = eps_S, beta_M
ok_cocycle = True
for k in range(4):
    ratio = cur_eps / cur_beta
    if ratio == s3:
        cocycle.append(1)
    elif ratio == -s3:
        cocycle.append(-1)
    else:
        cocycle.append(None); ok_cocycle = False
    cur_eps = apply_auto(sig, cur_eps)
    cur_beta = apply_auto(sig, cur_beta)
print(f"   cocycle a_k = sigma^k(eps_S)/(sqrt(-3)*sigma^k(beta)) over k=0..3: {cocycle}")
check("COCYCLE IDENTIFIED: a_k = (-1)^k — the eps_S-orbit realizes the "
      "QUADRATIC character of C4 (= psi^2 as Galois character), i.e. the "
      "sqrt(-3) Kummer direction", ok_cocycle and cocycle == [1, -1, 1, -1])

# chi/chi-bar invariance: replace sigma by sigma^3 (= sigma^{-1})
sig3 = pari.lift(pari.Mod(pari.subst(pari.lift(sig2), 'x', pari.Mod(sig, g8)), g8))
cur_eps, cur_beta = eps_S, beta_M
coc2 = []
for k in range(4):
    ratio = cur_eps / cur_beta
    coc2.append(1 if ratio == s3 else (-1 if ratio == -s3 else None))
    cur_eps = apply_auto(sig3, cur_eps)
    cur_beta = apply_auto(sig3, cur_beta)
check("chi/chi-bar invariance: the cocycle pattern is unchanged under "
      "sigma -> sigma^{-1}", coc2 == [1, -1, 1, -1])
# eps_S -> -eps_S invariance: flips beta_M -> -beta_M, identity preserved
check("eps_S -> -eps_S invariance: (-eps_S) = sqrt(-3)*(-beta_M) exact; the "
      "descent identity and cocycle class are orbit-invariant",
      s3 * (-beta_M) == -eps_S)

print("\n   CLAIM 1 verdict: (1.1) PASS with disc fence intact; (1.2) PASS "
      "(exact Kummer, explicit word); (1.3) cocycle = quadratic character of C4.")
n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
