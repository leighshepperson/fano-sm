#!/usr/bin/env python3
"""the regulator suite / Step 5 — CLAIM 3: WHICH CANONICAL QUADRATIC LAYER DETECTS H/G0.

Two-sided decision (the honest replacement for the amputated unit; closes
the Stark suite quarantine note 'plausibly the same object'):

  candidate (a): the M_L/L step (sqrt(-3) Kummer direction) — decided by (1.2):
      eps_S^2 = -3 beta^2 with beta in L  ==>  L(eps_S) = L(sqrt(-3)) = M_L.
  candidate (b): the K(E[3])/M_L step (sqrt(delta), P_4-minted) — decided by
      the norm-character test: Hilbert symbols (u, delta)_v for
      u in {G0 generators, eps_S} at all places over {2, 3, 7, oo}.
      Registered claim: the character is trivial on G0 and -1 on eps_S IFF the
      Stark refinement is detected by the Klein-quartic 3-torsion layer.
      BOTH outcomes are registered results; expected (p-iii, disclosed, zero
      prediction credit): (b) = NO.

Also certifies probe p-iii exactly: eps_S/delta is NOT a square in M_L
(odd valuation at the primes over 7), sqrt(eps_S) unramified at 7,
sqrt(delta) ramified at 7  ==>  M_L(sqrt(eps_S)) != M_L(sqrt(delta)) = K(E[3]).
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
comp1 = pari.polcompositum(fL, pari("x^2 + 3"), 1)[0]
g8 = comp1[0]; lam_pm8 = comp1[1]; s3_pm8 = comp1[2]
assert str(g8) == su["octic"]
MLb = pari.bnfinit(g8, 1)
check("bnfcertify(M_L) = 1", pari.bnfcertify(MLb) == 1)
nfML = MLb.getattr('nf')
lam = pari(lam_pm8); s3 = pari(s3_pm8)
eps_S = pari.Mod(pari.subst(pari(su["eps_S_polmod"]), 'y', pari('x')), g8)
zeta6 = pari(MLb.getattr('tu')[1])
pi3 = lam - 1
Y = pari.varhigher("Y")

# delta (P_4's pin, rebuilt from the recorded formula)
x0M = (-lam**3 + 3*lam**2 + 3*lam - 2)/3
delta = 4*x0M**3 - 3*x0M**2 - 8*x0M - 4

dec2 = pari.idealprimedec(MLb, 2)
dec3 = pari.idealprimedec(MLb, 3)
dec7 = pari.idealprimedec(MLb, 7)
P3 = dec3[0]
places = [("P2a", dec2[0]), ("P2b", dec2[1]), ("P3", P3),
          ("P7a", dec7[0]), ("P7b", dec7[1])]

# ---------------- probe p-iii, certified exactly ----------------
v_eps = {nm: int(pari.nfeltval(MLb, eps_S, P)) for nm, P in places}
v_del = {nm: int(pari.nfeltval(MLb, delta, P)) for nm, P in places}
print(f"   valuations: eps_S {v_eps}; delta {v_del}")
check("(eps_S) = P3^3 and (delta) = (P7a P7b)^3 * P3^-3 (exact valuations; "
      "the L-level statement '(delta) = P7^3 P3^-3' refines to BOTH primes "
      "over 7 in M_L, each with odd exponent 3)",
      v_eps == {"P2a": 0, "P2b": 0, "P3": 3, "P7a": 0, "P7b": 0}
      and v_del == {"P2a": 0, "P2b": 0, "P3": -3, "P7a": 3, "P7b": 3})
check("PARITY KILL (p-iii): v_P7(eps_S/delta) = -3 ODD at both primes over 7 "
      "=> eps_S/delta is NOT a square in M_L^x (odd local valuation)",
      (v_eps["P7a"] - v_del["P7a"]) % 2 == 1)
fac = pari.nffactor(MLb, Y**2 - eps_S*delta)
check("direct confirmation: Y^2 - eps_S*delta IRREDUCIBLE over M_L "
      "(eps_S*delta ~ eps_S/delta mod squares)", len(fac[0]) == 1)
rd_eps = pari.rnfdisc(nfML, Y**2 - eps_S)
rd_del = pari.rnfdisc(nfML, Y**2 - delta)
v7_eps = [int(pari.idealval(nfML, rd_eps[0], P)) for P in (dec7[0], dec7[1])]
v7_del = [int(pari.idealval(nfML, rd_del[0], P)) for P in (dec7[0], dec7[1])]
print(f"   rnfdisc valuations over 7: sqrt(eps_S) {v7_eps}, sqrt(delta) {v7_del}")
check("RAMIFICATION SPLIT: M_L(sqrt(eps_S)) UNRAMIFIED at 7; "
      "M_L(sqrt(delta)) = K(E[3]) RAMIFIED at 7 "
      "==> the two quadratic layers are DIFFERENT FIELDS — the F1 quarantine "
      "note 'plausibly the same object' is KILLED",
      v7_eps == [0, 0] and all(v >= 1 for v in v7_del))
# delta's conjugates lie in one square class (the Stark suite pin, reconfirmed): the layer
# M_L(sqrt(delta)) and the symbol table are conjugation-independent
autos = pari.nfgaloisconj(MLb)
def apply_auto(aut, elt):
    return pari.Mod(pari.subst(pari.lift(elt), 'x', pari.Mod(aut, g8)), g8)
one_class = True
for aut in autos:
    dltc = apply_auto(aut, delta)
    if len(pari.nffactor(MLb, Y**2 - delta*dltc)[0]) != 2:
        one_class = False
check("all Galois conjugates of delta lie in ONE square class of M_L^x "
      "(F1 pin reconfirmed): K(E[3]) = M_L(sqrt(delta)) canonical; the "
      "symbol table is chi/chi-bar-invariant", one_class)

# ---------------- candidate (a): decided by (1.2) ----------------
gam = -eps_S**2/3
beta_M = eps_S / s3
check("CANDIDATE (a) = YES: eps_S = sqrt(-3) * beta with beta = "
      "(lambda-1)/lambda^2 in L (step-2 identity re-verified polmod-exact); "
      "hence L(eps_S) = L(sqrt(-3)) = M_L: the index-2 Stark refinement IS "
      "the sqrt(-3) Kummer layer over the Salem field",
      beta_M == (lam - 1)/lam**2 or beta_M == -(lam - 1)/lam**2)

# ---------------- candidate (b): the norm-character test ----------------
# u-list: G0 generators (mu_6; the lambda Galois orbit; the (lambda-1) Galois
# orbit = the p3-part) and eps_S
lam_orbit, pi_orbit = [], []
seen_l, seen_p = set(), set()
for aut in autos:
    il = apply_auto(aut, lam); ip = apply_auto(aut, pi3)
    if str(il) not in seen_l:
        seen_l.add(str(il)); lam_orbit.append(il)
    if str(ip) not in seen_p:
        seen_p.add(str(ip)); pi_orbit.append(ip)
check("lambda-orbit has 4 elements; (lambda-1)-orbit has 4 elements",
      len(lam_orbit) == 4 and len(pi_orbit) == 4)

ulist = ([("zeta6", zeta6)]
         + [(f"lam{i}", u) for i, u in enumerate(lam_orbit)]
         + [(f"pi{i}", u) for i, u in enumerate(pi_orbit)]
         + [("eps_S", eps_S)])
table = {}
for nm, u in ulist:
    row = []
    for pnm, P in places:
        h = int(pari.nfhilbert(nfML, u, delta, P))
        row.append(h)
    table[nm] = row
    print(f"   ({nm:6s}, delta)_v over [P2a P2b P3 P7a P7b] = {row}")

# The rational norms give an exact finite-support audit.  Since a field
# automorphism preserves rational norm, the representative checks cover every
# lambda- and pi-orbit member.  Outside {2,3,7}, both Hilbert arguments are
# units at an odd finite place, so its symbol is +1.
finite_support_ok = (
    pari.polsturm(g8) == 0
    and pari.nfeltnorm(MLb, zeta6) == 1
    and all(pari.nfeltnorm(MLb, u) == 1 for u in lam_orbit)
    and all(abs(pari.nfeltnorm(MLb, u)) == 9 for u in pi_orbit)
    and abs(pari.nfeltnorm(MLb, eps_S)) == 3**6
    and pari.nfeltnorm(MLb, delta) == pari("7^12/3^6"))
check("complex places contribute +1 automatically (M_L totally imaginary: "
      "every real-place symbol is trivial); table restricted to the finite "
      "places over {2,3,7} is complete: all other odd places have "
      "v(u) = v(delta) = 0 => symbol +1", finite_support_ok)
import math
check("PRODUCT FORMULA per row: prod of symbols = +1 for every u "
      "(consistency certificate for the table)",
      all(math.prod(table[nm]) == 1 for nm, _ in ulist))

G0_names = [nm for nm, _ in ulist if nm != "eps_S"]
triv_G0 = all(all(h == 1 for h in table[nm]) for nm in G0_names)
eps_nontriv = any(h == -1 for h in table["eps_S"])
detected = triv_G0 and eps_nontriv
check("DECISION b = NO: the norm character is nontrivial on G0 and on eps_S, "
      "so K(E[3]) does not detect H/G0",
      not triv_G0 and eps_nontriv and not detected)

# Hasse cross-check via rnfisnorm (u is a global norm from M_L(sqrt(delta))
# iff all local symbols are +1).  Instrument note: pari's rnfisnorm errors on
# the non-integral delta (v_P3 = -3); we use the INTEGRAL representative
# 9*delta of the SAME square class (9 = 3^2 a rational square; v_P3(9d) = 5),
# so M_L(sqrt(9 delta)) = M_L(sqrt(delta)) and the norm groups coincide.
delta9 = 9*delta
check("9*delta is integral and Y^2 - 9*delta defines the SAME quadratic "
      "extension (9 a square): rnfisnorm may run on it",
      len(pari.nffactor(MLb, Y**2 - delta*delta9)[0]) == 2
      and int(pari.nfeltval(MLb, delta9, P3)) == 5)
rnf = pari.rnfisnorminit(nfML, Y**2 - delta9)
ok_hasse = True
for nm, u in [("eps_S", eps_S), ("lam0", lam_orbit[0]), ("zeta6", zeta6),
              ("pi0", pi_orbit[0])]:
    sol = pari.rnfisnorm(rnf, u)
    is_norm = (pari(sol[1]) == 1)
    symbols_all_plus = all(h == 1 for h in table[nm])
    if is_norm != symbols_all_plus:
        ok_hasse = False
    print(f"   rnfisnorm({nm}): global norm = {is_norm}")
check("HASSE CROSS-CHECK: rnfisnorm (global) agrees with the local symbol "
      "vectors on {eps_S, lam0, pi0, zeta6}", ok_hasse)

# convention orbit: eps_S -> -eps_S multiplies the row by the zeta6^3 = -1 row
row_minus = [int(pari.nfhilbert(nfML, -eps_S, delta, P)) for _, P in places]
prod_row = [a*b for a, b in zip(table["eps_S"],
                                [int(pari.nfhilbert(nfML, pari(-1), delta, P))
                                 for _, P in places])]
check("eps_S -> -eps_S convention orbit: symbol row of -eps_S = "
      "row(eps_S) * row(-1) (multiplicativity, exact); the DECISION bit is "
      "orbit-invariant whenever the character is trivial on G0 (-1 = zeta6^3 "
      "in G0)", row_minus == prod_row)

verdict_b = "YES (two-sided bridge)" if detected else \
            "NO (K(E[3]) does not see the Stark 2-layer)"
print(f"\n   CLAIM 3 verdict: (a) YES — the 2-layer is the sqrt(-3) layer; "
      f"(b) {verdict_b}.")
print("   [expected per disclosed probe p-iii: (b) = NO; zero prediction "
      "credit either way]")

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
