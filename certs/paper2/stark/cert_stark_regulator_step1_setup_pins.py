#!/usr/bin/env python3
"""the regulator suite / Step 1 — SETUP + COMMIT-PINNED the Stark suite ARTIFACTS (registration the regulator suite, binding).

Rebuilds the certified bnf data for L and M_L fresh (bnfcertify = 1), verifies
every imported the Stark suite pin used downstream (stark_unit.json minpoly + polmod,
(eps_S) = P_3^3, unit systems, ramification table), and constructs P_4's delta
from its recorded formula delta = psi2sq(x0), x0 = (-lam^3+3lam^2+3lam-2)/3.

AMPUTATION CLAUSE honoured: nothing here computes toward the rejected
'weak sector = Stark index 2' unit; no physics-side object is touched.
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
sd = json.load(open(f"{BASE}/stark_decision.json"))

# ---------------- L = Q(lambda), the Salem quartic field ----------------
fL = pari("x^4 - x^3 - 3*x^2 - x + 1")
Lb = pari.bnfinit(fL, 1)
check("bnfcertify(L) = 1 (unconditional unit/class data for L)",
      pari.bnfcertify(Lb) == 1)
check("h(L) = 1", int(Lb.getattr('clgp')[0]) == 1)
check("unit rank of L = 2, mu(L) = {+-1}",
      len(Lb.getattr('fu')) == 2 and int(Lb.getattr('tu')[0]) == 2)
check("disc(L) = -1323 = -3^3*7^2", int(Lb.getattr('disc')) == -1323)

lamL = pari("Mod(x, x^4 - x^3 - 3*x^2 - x + 1)")
def word_in_L_units(elt):
    """exact exponents of elt in <-1, lambda, 1+lambda> (returns None if not a unit)"""
    bu = pari.bnfisunit(Lb, elt)
    if len(bu) == 0:
        return None
    fr = [int(bu[i]) for i in range(2)]
    t = int(pari.lift(bu[2]))
    return fr, t

# (lambda, 1+lambda) is a fundamental system: exponent matrix det +-1
wl = word_in_L_units(lamL); wo = word_in_L_units(1 + lamL)
detM = wl[0][0]*wo[0][1] - wl[0][1]*wo[0][0]
check("O_L^x = <-1, lambda, 1+lambda>: exponent matrix of (lambda,1+lambda) "
      f"in pari fu has det {detM} = +-1", abs(detM) == 1)

# exact identities used downstream (polmod-exact):
z = lamL + lamL**(-1)
check("z = lambda + 1/lambda satisfies z^2 - z - 5 = 0 (exact)",
      z**2 - z - 5 == 0)
epsL = z + 2
check("eps = z + 2 = (1+lambda)^2/lambda satisfies eps^2 - 5*eps + 1 = 0 "
      "(fundamental unit of Q(sqrt21), exact)",
      epsL == (1+lamL)**2 / lamL and epsL**2 - 5*epsL + 1 == 0)
check("(z+2)(3-z) = 1: 1/eps = 3 - z (exact; |1+w|^2 = 3-z at the circle "
      "places)", (z+2)*(3-z) == 1)

# ramification of 3 and 7 in L
dec3L = pari.idealprimedec(Lb, 3)
check("3 in L: e=4, f=1, g=1 (totally ramified)",
      len(dec3L) == 1 and int(dec3L[0][2]) == 4 and int(dec3L[0][3]) == 1)
P3L = dec3L[0]
dec7L = pari.idealprimedec(Lb, 7)
check("7 in L: e=2, f=2, g=1",
      len(dec7L) == 1 and int(dec7L[0][2]) == 2 and int(dec7L[0][3]) == 2)
P7L = dec7L[0]
check("N_{L/Q}(lambda-1) = -3 and v_{P3L}(lambda-1) = 1: (lambda-1) = P3L",
      pari.nfeltnorm(Lb, lamL - 1) == -3
      and int(pari.nfeltval(Lb, lamL - 1, P3L)) == 1)

# ---------------- M_L = L(sqrt(-3)) = K_(3), the ray class field ----------------
comp1 = pari.polcompositum(fL, pari("x^2 + 3"), 1)[0]
g8 = comp1[0]; lam_pm8 = comp1[1]; s3_pm8 = comp1[2]
check("compositum octic matches the F1-pinned octic (stark_unit.json)",
      str(g8) == su["octic"])
MLb = pari.bnfinit(g8, 1)
check("bnfcertify(M_L) = 1 (unconditional unit/class data for M_L)",
      pari.bnfcertify(MLb) == 1)
check("h(M_L) = 1", int(MLb.getattr('clgp')[0]) == 1)
check("mu(M_L) = mu_6 and unit rank 3 (totally imaginary octic)",
      int(MLb.getattr('tu')[0]) == 6 and len(MLb.getattr('fu')) == 3)
check("disc(M_L) = 3^6*7^4 = 1750329", int(MLb.getattr('disc')) == 1750329)

lam = pari(lam_pm8)          # lambda inside M_L
s3 = pari(s3_pm8)            # sqrt(-3) inside M_L
check("s3^2 = -3 (exact)", s3**2 == -3)
zM = lam + lam**(-1)
s7 = s3*(2*zM - 1)/3
check("sqrt(-7) = sqrt(-3)*(2z-1)/3 in M_L: s7^2 = -7 (exact)", s7**2 == -7)

# eps_S pin: polmod from stark_unit.json, minpoly re-verified polmod-exact
eps_S = pari.Mod(pari.subst(pari(su["eps_S_polmod"]), 'y', pari('x')), g8)
mp_pin = pari("x^8 + 36*x^6 + 270*x^4 + 4131*x^2 + 729")
check("PIN: minpoly(eps_S) = x^8+36x^6+270x^4+4131x^2+729 (polmod-exact on "
      "the archived eps_S)", pari.subst(mp_pin, 'x', eps_S) == 0
      and pari.minpoly(eps_S) == mp_pin)
check("PIN: minpoly coefficient list matches stark_unit.json",
      [int(c) for c in su["minpoly"]] == [1, 0, 36, 0, 270, 0, 4131, 0, 729])

dec3 = pari.idealprimedec(MLb, 3)
check("3 in M_L: e=4, f=2, g=1 (unique P3, N(P3) = 9; the W2 precision "
      "correction 'e=4, |mu|=6' inherited)",
      len(dec3) == 1 and int(dec3[0][2]) == 4 and int(dec3[0][3]) == 2)
P3 = dec3[0]
check("(eps_S) = P3^3: v_P3(eps_S) = 3 and |N(eps_S)| = 729 = N(P3)^3 "
      "(norm exhausts the valuation => no other support)",
      int(pari.nfeltval(MLb, eps_S, P3)) == 3
      and abs(int(pari.nfeltnorm(MLb, eps_S))) == 729)
pi3 = lam - 1
check("(lambda-1) = P3 in M_L: v_P3 = 1 and |N| = 9 = N(P3)",
      int(pari.nfeltval(MLb, pi3, P3)) == 1
      and abs(int(pari.nfeltnorm(MLb, pi3))) == 9)

dec7 = pari.idealprimedec(MLb, 7)
g7 = len(dec7); e7 = int(dec7[0][2]); f7 = int(dec7[0][3])
print(f"   7 in M_L: g = {g7}, e = {e7}, f = {f7}")
check("7 in M_L: e = 2 (ramified), e*f*g = 8", e7 == 2 and e7*f7*g7 == 8)
dec2 = pari.idealprimedec(MLb, 2)
check("2 in M_L: unramified, residue degree 4, g = 2 (F1 fence data)",
      len(dec2) == 2 and all(int(P[2]) == 1 and int(P[3]) == 4 for P in dec2))

# lambda's word in the certified fundamental units: mu_6 x (square)
bu_lam = pari.bnfisunit(MLb, lam)
fr_lam = [int(bu_lam[i]) for i in range(3)]
t_lam = int(pari.lift(bu_lam[3]))
print(f"   lambda = zeta6^{t_lam} * u1^{fr_lam[0]} * u2^{fr_lam[1]} * u3^{fr_lam[2]}")
check("lambda = zeta6^t * (fundamental unit)^{+-2}: free exponent vector is "
      "2*(unit vector) (F1 lead re-verified)",
      sorted(abs(e) for e in fr_lam) == [0, 0, 2])
# exact reconstruction of the word
zeta6 = pari(MLb.getattr('tu')[1])
fu = MLb.getattr('fu')
rec = zeta6**t_lam
for e, u in zip(fr_lam, fu):
    rec = rec * pari(u)**e
check("word reconstruction is polmod-exact: lambda == zeta6^t * prod u_i^e_i",
      rec == lam)

# ---------------- P_4's delta (allowed import; rebuilt from its formula) --------
x0 = (-lamL**3 + 3*lamL**2 + 3*lamL - 2)/3          # in L
check("x0 = (-lam^3+3lam^2+3lam-2)/3 satisfies psi3 = 3x^4-3x^3-12x^2-12x-1 "
      "(the 49a1 3-division polynomial), exact",
      3*x0**4 - 3*x0**3 - 12*x0**2 - 12*x0 - 1 == 0)
check("inverse pair: lambda = (4+12x0+6x0^2-3x0^3)/7 (exact)",
      (4 + 12*x0 + 6*x0**2 - 3*x0**3)/7 == lamL)
deltaL = 4*x0**3 - 3*x0**2 - 8*x0 - 4               # psi2^2(x0) in L
Nd = pari.nfeltnorm(Lb, deltaL)
check("N_{L/Q}(delta) = -7^6/3^3", Nd == pari("-117649/27"))
check("(delta) in L = P7L^3 * P3L^{-3} (exact valuations)",
      int(pari.nfeltval(Lb, deltaL, P7L)) == 3
      and int(pari.nfeltval(Lb, deltaL, P3L)) == -3)
# delta inside M_L
x0M = (-lam**3 + 3*lam**2 + 3*lam - 2)/3
delta = 4*x0M**3 - 3*x0M**2 - 8*x0M - 4
v7 = [int(pari.nfeltval(MLb, delta, P)) for P in dec7]
v3 = int(pari.nfeltval(MLb, delta, P3))
print(f"   v_P(delta) over 7 in M_L: {v7}; v_P3(delta) = {v3}")
check("(delta) in M_L is supported on {3,7} with v_P3 = -3 and odd valuation "
      "at a prime over 7 (F1 pin '(delta) = P7^3 * P3^-3')",
      v3 == -3 and any(v % 2 == 1 for v in v7))

# decision pins (context for Claims 1/3; not re-derived here)
check("PIN (F1 stark_decision.json): D-bit NO, m_prim 1, [H:G0] = 2",
      sd["D_bit_eps_in_G0"] is False and sd["m_prim"] == 1
      and sd["index_H_over_G0"] == 2)

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
