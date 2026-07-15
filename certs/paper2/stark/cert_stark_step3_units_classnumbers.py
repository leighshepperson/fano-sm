#!/usr/bin/env python3
"""the Stark suite / D1+T1 — Step 3: unit groups, class numbers, regulators.

Registered clauses (the Stark suite, D1/D3-T1):
  * O_L^x (rank 2): DECIDE the index of <-1, lambda, 1+lambda>; exact
    dependence eps = (5+sqrt21)/2 = (1+lambda)^2/lambda recorded.
  * O_{M_L}^x (rank 3, torsion mu_6): NAMED candidate system
    {lambda, 1+lambda, 1+w} (w = unit-circle conjugate), candidate
    Reg ~ 4.6628; grading rule: full decision preferred, else
    "certified subgroup of index <= B".
  * h(L), h(M_L); regulators as certified reals (two precisions).
  * pari/cypari2 PRE-AUTHORIZED as the named instrument for bnfinit
    (degree 8) and the O_L^x index decision; bnfcertify run so the
    outputs are unconditional.
  * Independent-of-pari corroboration: h(L) = 1 and h(M_L) = 1 by
    Minkowski bound + explicit small-norm prime census; mu(M_L) = mu_6
    by the ramification argument; unit norms by resultants.

Note (quote-with-source rule): the Zimmert-1981/Friedman-1989 regulator
lower bound is NOT load-bearing here -- the primary instrument bnfcertify
decides the unit groups outright; the bound citation is recorded in
NOTES.md as the registered fallback route only.
"""
import sys, math
import cypari2
from sympy import (symbols, sqrt, QQ, Poly, CRootOf, Rational, Integer,
                   factorint, primerange, resultant, expand, rem)
import mpmath as mp

CHECKS = []
def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")

pari = cypari2.Pari()
pari.allocatemem(2**30)

t, x = symbols('t x')
fexpr = t**4 - t**3 - 3*t**2 - t + 1

# ------------------------------------------------------------------ L = Q(lambda)
Lb = pari.bnfinit('x^4 - x^3 - 3*x^2 - x + 1', 1)
check("bnfcertify(L) = 1 (class group + units UNCONDITIONAL)", pari.bnfcertify(Lb) == 1)
check("h(L) = 1 (pari)", Lb.getattr('no') == 1)
regL_pari = float(Lb.getattr('reg'))
check("mu(L) = {+-1} (torsion order 2)", Lb.getattr('tu')[0] == 2)
check("unit rank of L is 2 (signature (2,1))", len(Lb.getattr('fu')) == 2)

# independent h(L) = 1: Minkowski bound < 4.35; primes of norm <= 4
# MB = (4!/4^4)(4/pi) sqrt(1323) = (3/(8 pi)) sqrt(1323)*... compute safely
mp.mp.dps = 50
MB_L = mp.mpf(24)/mp.mpf(256) * (4/mp.pi) * mp.sqrt(1323)
check("Minkowski bound of L < 4.35 (= %s)" % mp.nstr(MB_L, 8), MB_L < mp.mpf('4.35'))
# 2 inert: f irreducible mod 2
from sympy import GF
f2 = Poly(fexpr, t, domain=GF(2))
two_inert_in_L = (len(f2.factor_list()[1]) == 1 and
                  f2.factor_list()[1][0][0].degree() == 4)
check("f irreducible mod 2 => 2 inert in L (no primes of norm 2 or 4)",
      two_inert_in_L)
# norm-3 prime: unique (f = (t-1)^4 mod 3) and principal: N(lambda-1) = -3
f3fac = Poly(fexpr, t, domain=GF(3)).factor_list()[1]
check("f = (t-1)^4 mod 3 (unique prime above 3 in L)",
      len(f3fac) == 1 and f3fac[0][1] == 4 and f3fac[0][0].degree() == 1)
Nlm1 = resultant(fexpr, t - 1, t)  # = f(1) * (-1)^4 ... careful: Res(f, t-1) = f(1)
check("N(lambda - 1) = f(1) = -3 => the norm-3 prime is principal => h(L) = 1 "
      "(independent of pari)", Nlm1 == -3)

# unit norms
check("N(lambda) = f(0) = 1 and N(1+lambda) = f(-1) = 1 (both units)",
      fexpr.subs(t, 0) == 1 and fexpr.subs(t, -1) == 1)

# index of <-1, lambda, 1+lambda> in O_L^x  (bnfisunit exact exponents)
u1 = pari.bnfisunit(Lb, 'Mod(x, x^4 - x^3 - 3*x^2 - x + 1)')
u2 = pari.bnfisunit(Lb, 'Mod(x + 1, x^4 - x^3 - 3*x^2 - x + 1)')
M = [[int(u1[0]), int(u1[1])], [int(u2[0]), int(u2[1])]]
detM = M[0][0]*M[1][1] - M[0][1]*M[1][0]
print(f"   exponent matrix of (lambda, 1+lambda) in pari fundamental units: {M}, det = {detM}")
check("DECISION: index [O_L^x : <-1, lambda, 1+lambda>] = 1 (det = +-1) -- "
      "the candidate pair IS fundamental", abs(detM) == 1)

# regulator of <lambda, 1+lambda> as certified real, two precisions; = Reg(L)
def regL_at(dps):
    mp.mp.dps = dps
    # real embeddings: the two real roots of f
    rts = mp.polyroots([1, -1, -3, -1, 1], maxsteps=200, extraprec=200)
    reals = sorted([r.real for r in rts if abs(r.imag) < mp.mpf(10)**(-dps + 10)])
    l1, l2 = reals[1], reals[0]   # lambda > 1 and 1/lambda
    row = lambda a1, a2: [mp.log(abs(a1)), mp.log(abs(a2))]
    r1 = row(l1, l2)
    r2 = row(1 + l1, 1 + l2)
    return abs(r1[0]*r2[1] - r1[1]*r2[0])
R50, R200 = regL_at(50), regL_at(200)
mp.mp.dps = 50
check("Reg(L) certified: 50- and 200-digit values agree to >= 45 digits",
      abs(R50 - R200) < mp.mpf(10)**(-45))
check("Reg(L) matches pari regulator (index-1 confirmation, |diff| < 1e-12): "
      f"{mp.nstr(R50, 20)}", abs(R50 - regL_pari) < 1e-12)

# --------------------------------------------------------------- M_L = L(sqrt-3)
comp = pari.polcompositum('x^4 - x^3 - 3*x^2 - x + 1', 'x^2 + 3')
g8 = comp[0]
check("polcompositum(f, x^2+3) yields a single degree-8 field", len(comp) == 1
      and int(pari.poldegree(g8)) == 8)
MLb = pari.bnfinit(g8, 1)
check("bnfcertify(M_L) = 1 (UNCONDITIONAL)", pari.bnfcertify(MLb) == 1)
check("h(M_L) = 1 (pari)", MLb.getattr('no') == 1)
check("mu(M_L) = mu_6 (pari torsion order 6)", MLb.getattr('tu')[0] == 6)
check("unit rank of M_L is 3 (totally imaginary octic)", len(MLb.getattr('fu')) == 3)
regML_pari = float(MLb.getattr('reg'))
dML = pari.nfdisc(g8)
check("nfdisc(M_L) = 3^6 * 7^4 = 1750329 (pari route; tower routes in step 5)",
      int(dML) == 3**6 * 7**4)

# independent h(M_L) = 1: MB ~ 8.356 < 9 and no prime ideals of norm <= 8
MB_ML = mp.mpf(math.factorial(8))/mp.mpf(8**8) * (4/mp.pi)**4 * mp.mpf(1323)
check("Minkowski bound of M_L < 9 (= %s)" % mp.nstr(MB_ML, 8), MB_ML < 9)
# norms 2,4,8: residue degree over 2 in L is 4 (f irred mod 2), L < M_L => f >= 4
check("primes above 2 in M_L have norm >= 2^4 (2 inert in L, L < M_L): "
      "kills norms 2, 4, 8", two_inert_in_L)
# norm 3: f(P|3) >= f(3 in K) = 2 since K < M_L and 3 inert in K (x^2-x+2 irred mod 3)
k3 = Poly(x**2 - x + 2, x, domain=GF(3))
check("x^2 - x + 2 irreducible mod 3 => 3 inert in K => primes above 3 in M_L "
      "have norm >= 9", len(k3.factor_list()[1]) == 1)
# norm 5: -3 is a non-square mod 5 => sqrt(-3) generates a quadratic ext of F_5
check("-3 non-square mod 5 => no norm-5 primes in M_L (Q(sqrt-3) < M_L)",
      pow(-3 % 5, 2, 5) != 1 and all(pow(a, 2, 5) != (-3) % 5 for a in range(1, 5)))
# norm 7: 7 = P^2 in L with residue degree 2 (f = (t^2+3t+1)^2 mod 7, base
# irreducible), and the residue field of any prime of M_L above 7 contains
# that of its restriction to L => f >= 2 => norm >= 49
f7fac = Poly(fexpr, t, domain=GF(7)).factor_list()[1]
check("f = (t^2+3t+1)^2 mod 7 with irreducible base => norm-7 primes of M_L "
      "excluded (f >= 2 over L)",
      len(f7fac) == 1 and f7fac[0][1] == 2 and f7fac[0][0].degree() == 2
      and len(Poly(f7fac[0][0].as_expr(), t, domain=GF(7)).ground_roots()) == 0)
small_norm_census = (MB_ML < 9 and two_inert_in_L and
                     len(k3.factor_list()[1]) == 1 and
                     pow(-3 % 5, 2, 5) != 1 and
                     all(pow(a, 2, 5) != (-3) % 5 for a in range(1, 5)) and
                     len(f7fac) == 1 and f7fac[0][1] == 2 and
                     f7fac[0][0].degree() == 2 and
                     len(Poly(f7fac[0][0].as_expr(), t, domain=GF(7)).ground_roots()) == 0)
check("=> ONLY ideal of norm <= MB is O itself => h(M_L) = 1 independent of pari",
      small_norm_census)
# mu_6 independent: roots of unity zeta_n need phi(n) | 8 and ram(Q(zeta_n)) in {3,7}:
# phi(n) in {1,2,4,8}: n in {1..} with ram outside {3,7} excluded: n=4,8,16 (ram 2),
# n=5 (5), n=12 (2)... only n | 6 survive.  This is a hand argument;
# the executable torsion result is the preceding PARI computation.
print("[INFO] The ramification exclusion of all roots of unity beyond mu_6 "
      "is a hand argument; |mu(M_L)|=6 is certified above by PARI.")

# locate lambda, sqrt(-3), w inside M_L via polcompositum(..., 1) which returns
# [R, a, b, k]: a = root of f, b = root of x^2+3 inside Q[x]/(R)
comp1 = pari.polcompositum('x^4 - x^3 - 3*x^2 - x + 1', 'x^2 + 3', 1)[0]
lam_pm = comp1[1]           # lambda as a polmod in theta
s3_pm = comp1[2]            # sqrt(-3) as a polmod
Rpol = comp1[0]
check("polcompositum flag-1 compositum equals the bnfinit field", Rpol == g8)
zero_q = pari.substpol(pari('x^4 - x^3 - 3*x^2 - x + 1'), 'x', lam_pm)
check("f(lambda) = 0 in M_L (embedded root exact)", zero_q == 0)
check("(sqrt(-3))^2 = -3 in M_L", pari(s3_pm)**2 == -3)

# w from the exact formula (step-1 identities): z = lambda + 1/lambda,
# sqrt(2-z) = sqrt(-3)/(lambda - 1/lambda), w = ((1-z) + sqrt(2-z))/2
lam_inv_pm = pari(lam_pm)**(-1)
z_pm = pari(lam_pm) + lam_inv_pm
sqrt2mz = pari(s3_pm) / (pari(lam_pm) - lam_inv_pm)
check("(sqrt(-3)/(lambda-1/lambda))^2 = 2 - z exact (the unit-circle radical)",
      pari(sqrt2mz)**2 == 2 - pari(z_pm))
w_pms = [(1 - pari(z_pm) + s*pari(sqrt2mz))/2 for s in (1, -1)]
ok_roots = all(pari.substpol(pari('x^4 - x^3 - 3*x^2 - x + 1'), 'x', wp) == 0
               for wp in w_pms)
check("w and wbar are roots of f in M_L (all four roots located)", ok_roots)
check("w * wbar = 1 exact", pari(w_pms[0])*pari(w_pms[1]) == 1)
w_pm = w_pms[0]   # chi/chi-bar bit: either choice; invariance asserted below

# candidate system {lambda, 1+lambda, 1+w}: exponents in pari fundamental units
def unit_exps(pm):
    v = pari.bnfisunit(MLb, pm)
    return [int(v[i]) for i in range(3)], int(pari.lift(v[3]))
e1, t1 = unit_exps(lam_pm)
e2, t2 = unit_exps(pari(lam_pm) + 1)
e3a, t3a = unit_exps(pari(w_pms[0]) + 1)
e3b, t3b = unit_exps(pari(w_pms[1]) + 1)
def det3(a, b, c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0])
            + a[2]*(b[0]*c[1]-b[1]*c[0]))
d_a = det3(e1, e2, e3a); d_b = det3(e1, e2, e3b)
print(f"   exponent vectors (free part; torsion exp of zeta_6 in parens):")
print(f"     lambda   {e1} (z^{t1})   1+lambda {e2} (z^{t2})")
print(f"     1+w      {e3a} (z^{t3a})   1+wbar  {e3b} (z^{t3b})")
print(f"   index dets: {d_a} (w), {d_b} (wbar)")
# DECISION (exceeds the registered "index <= B" grade): index decided EXACTLY.
check("DECISION: index [O_{M_L}^x : <mu_6, lambda, 1+lambda, 1+w>] = 4 EXACTLY "
      "(named candidate system is NOT fundamental; full group certified by pari)",
      abs(d_a) == 4)
# Smith normal form of the exponent matrix: quotient structure
from sympy import Matrix
from sympy.matrices.normalforms import smith_normal_form
snf = smith_normal_form(Matrix([e1, e2, e3a]))
snf_diag = [snf[i, i] for i in range(3)]
print(f"   SNF of candidate exponent matrix: {snf_diag}")
check("quotient O_{M_L}^x / (mu_6 x candidates) = Z/4 (SNF (1,1,4), cyclic)",
      snf_diag == [1, 1, 4] or snf_diag == [1, 1, -4])
check("chi/chi-bar invariance: the index is the same for w and wbar", abs(d_a) == abs(d_b))
# the 2-power structure: lambda's free part is 2*(second fundamental unit),
# i.e. lambda = zeta_6^t1 * u2^2 -- lambda is a square in O_{M_L}^x up to torsion
check("lambda = zeta_6^%d * u2^2 (free exponent vector [0,2,0]): lambda is a "
      "square in O_{M_L}^x up to mu_6" % t1, e1 == [0, 2, 0])
fu = MLb.getattr('fu')
print(f"   certified fundamental units (polmods in theta):")
for i, uu in enumerate(fu):
    print(f"     u{i+1} = {pari.lift(uu)}")

# candidate regulator ~ 4.6628 (registered value), certified at two precisions
# (mpmath, exact rational polmod coefficients evaluated at octic roots)
g8_coeffs = [Rational(str(c)) for c in pari.Vec(g8)]
def polmod_coeffs(pm):
    return [Rational(str(c)) for c in pari.Vec(pari.lift(pm))]
cand_coeffs = [polmod_coeffs(lam_pm), polmod_coeffs(pari(lam_pm) + 1),
               polmod_coeffs(pari(w_pm) + 1)]
def reg_candidate(dps):
    mp.mp.dps = dps
    rts = mp.polyroots([mp.mpf(c.p)/mp.mpf(c.q) for c in g8_coeffs],
                       maxsteps=500, extraprec=300)
    # 4 conjugate pairs; keep one of each pair
    places, used = [], set()
    for i, v in enumerate(rts):
        if i in used: continue
        for j in range(i + 1, len(rts)):
            if j not in used and abs(rts[j] - mp.conj(v)) < mp.mpf(10)**(-dps + 15):
                used.update({i, j}); places.append(v); break
    assert len(places) == 4, places
    def val(coeffs, place):
        z = mp.mpc(0)
        for c in coeffs:
            z = z*place + mp.mpf(c.p)/mp.mpf(c.q)
        return z
    rows = [[2*mp.log(abs(val(cc, pl))) for pl in places[:3]] for cc in cand_coeffs]
    det = (rows[0][0]*(rows[1][1]*rows[2][2]-rows[1][2]*rows[2][1])
           - rows[0][1]*(rows[1][0]*rows[2][2]-rows[1][2]*rows[2][0])
           + rows[0][2]*(rows[1][0]*rows[2][1]-rows[1][1]*rows[2][0]))
    return abs(det)
Rc50, Rc200 = reg_candidate(50), reg_candidate(200)
mp.mp.dps = 50
print(f"   candidate-system regulator = {mp.nstr(Rc50, 30)} (registered ~ 4.6628)")
check("candidate regulator certified: 50- and 200-digit values agree to >= 40 digits",
      abs(Rc50 - Rc200) < mp.mpf(10)**(-40))
check("candidate Reg ~ 4.6628 as registered (|diff| < 5e-4)",
      abs(Rc50 - mp.mpf('4.6628')) < mp.mpf('5e-4'))
check("candidate regulator = 4 * Reg(M_L) (index 4 confirmed analytically; "
      f"pari Reg = {regML_pari:.10f})", abs(Rc50/4 - regML_pari)/regML_pari < 1e-12)
# certified Reg(M_L) from the certified fundamental units, two precisions
fu_coeffs = [polmod_coeffs(uu) for uu in MLb.getattr('fu')]
def reg_full(dps):
    mp.mp.dps = dps
    rts = mp.polyroots([mp.mpf(c.p)/mp.mpf(c.q) for c in g8_coeffs],
                       maxsteps=500, extraprec=300)
    places, used = [], set()
    for i, v in enumerate(rts):
        if i in used: continue
        for j in range(i + 1, len(rts)):
            if j not in used and abs(rts[j] - mp.conj(v)) < mp.mpf(10)**(-dps + 15):
                used.update({i, j}); places.append(v); break
    def val(coeffs, place):
        z = mp.mpc(0)
        for c in coeffs:
            z = z*place + mp.mpf(c.p)/mp.mpf(c.q)
        return z
    rows = [[2*mp.log(abs(val(cc, pl))) for pl in places[:3]] for cc in fu_coeffs]
    det = (rows[0][0]*(rows[1][1]*rows[2][2]-rows[1][2]*rows[2][1])
           - rows[0][1]*(rows[1][0]*rows[2][2]-rows[1][2]*rows[2][0])
           + rows[0][2]*(rows[1][0]*rows[2][1]-rows[1][1]*rows[2][0]))
    return abs(det)
Rf50, Rf200 = reg_full(50), reg_full(200)
mp.mp.dps = 50
check("Reg(M_L) as certified real: 50/200-digit agreement >= 40 digits; "
      f"Reg(M_L) = {mp.nstr(Rf50, 25)}", abs(Rf50 - Rf200) < mp.mpf(10)**(-40))
check("certified Reg(M_L) * 4 = candidate regulator (exact index relation)",
      abs(4*Rf50 - Rc50) < mp.mpf(10)**(-40))

# h(L)*Reg(L), h(M_L)*Reg(M_L) recorded; regulators as certified reals
print(f"   Reg(L)   = {mp.nstr(R50, 30)}  (h = 1)")
print(f"   Reg(M_L) = {regML_pari:.15f}  (h = 1)")

# eps = (1+lambda)^2/lambda dependence inside the unit lattice (exact):
# exponent vector of eps must equal 2*e2 - e1 + ... i.e. eps = lambda^{-1}(1+lambda)^2
eps_pm = (pari(lam_pm) + 1)**2 / pari(lam_pm)
ee, _ = unit_exps(eps_pm)
check("eps = (1+lambda)^2 / lambda holds in the exponent lattice of O_{M_L}^x",
      all(ee[i] == 2*e2[i] - e1[i] for i in range(3)))

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
