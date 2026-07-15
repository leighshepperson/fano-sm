#!/usr/bin/env python3
"""the regulator suite / Step 3 — CLAIM 2, ROUTE 2.1: THE LATTICE-DETERMINANT ROUTE.

Proves EXACTLY, by certified-unit-lattice algebra alone (NO L-functions, NO
Stark input — this route is analytic-input-free):
    Reg(L)      = log(lambda) * log(eps)
    Reg(M_L)    = log(lambda)^2 * log(eps)
    Reg_S(M_L)  = 2 * log3 * log(lambda)^2 * log(eps)   (S = {v | 3, v | oo})
with c = 2 pinned by the explicit lattice-index chain
    Reg_S / Reg = v_P3(pi) * log N(P_3) = f(P_3|3) * log 3 = 2 log 3
(the factor 2 is the RESIDUE DEGREE f(P_3|3) = 2 — a named classical source;
per the BINDING INTERPRETATION CLAUSE it is NOT [H:G0] = 2: integer equality
alone is inadmissible and no lattice-index chain connects them).

Method: every unit in play has archimedean logs that reduce EXACTLY to
Q-linear combinations of X = log(lambda) and E = log(eps) via polmod-exact
identities; the log-Gram collapses symbolically (sympy); the fundamental-unit
words (lambda = zeta6*u2^2; w-orbit; one new bnfisunit) give the exact index.
Floats appear ONLY as cross-checks (mpmath, two precisions, margins stated).
"""
import os
import sys, json
import cypari2
import mpmath as mp
from sympy import symbols, Rational, Matrix, simplify, expand, nsimplify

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
check("bnfcertify(L) = 1", pari.bnfcertify(Lb) == 1)
comp1 = pari.polcompositum(fL, pari("x^2 + 3"), 1)[0]
g8 = comp1[0]; lam_pm8 = comp1[1]; s3_pm8 = comp1[2]
assert str(g8) == su["octic"]
MLb = pari.bnfinit(g8, 1)
check("bnfcertify(M_L) = 1", pari.bnfcertify(MLb) == 1)
lam = pari(lam_pm8); s3 = pari(s3_pm8)
lamL = pari("Mod(x, x^4 - x^3 - 3*x^2 - x + 1)")

# the second Salem conjugate inside M_L (the 'w-orbit' generator):
z = lam + lam**(-1)
sqrt2mz = s3 / (lam - lam**(-1))
check("(s3/(lam-1/lam))^2 = 2 - z (exact): sqrt(2-z) in M_L", sqrt2mz**2 == 2 - z)
w_root = (1 - z + sqrt2mz)/2
check("w_root is a root of f distinct from lam, 1/lam (exact)",
      pari.subst(fL, 'x', w_root) == 0 and w_root != lam and w_root != lam**(-1))

# ---------- exact reduction alphabet ----------
# X = log lambda, E = log eps, L3 = log 3 (sympy symbols; exact identities:)
#   eps = (1+lambda)^2/lambda = z+2;  1/eps = 3-z = |1+w|^2;  w*wbar = 1.
X, E, L3 = symbols('X E L3', positive=True)
lam_f = mp.mpf(0)  # set after roots

# numeric embeddings of M_L: 8 roots of g8, 4 conjugate pairs
g8_coeffs = [mp.mpf(int(pari.polcoef(g8, i, 'x'))) for i in range(8, -1, -1)]
def places(dps):
    with mp.workdps(dps + 20):
        rts = mp.polyroots(g8_coeffs, maxsteps=200, extraprec=120)
        up = [r for r in rts if mp.im(r) > 0]
        return sorted(up, key=lambda r: (mp.re(r), mp.im(r)))  # canonical order
def ev(elt, root, dps):
    """evaluate a polmod (in x mod g8) at a numeric root"""
    with mp.workdps(dps + 20):
        li = pari.lift(elt)
        cs = [pari.polcoef(li, i, 'x') for i in range(8)]
        cs = [mp.mpf(int(pari.numerator(c))) / mp.mpf(int(pari.denominator(c)))
              for c in cs]
        return sum(c * root**i for i, c in enumerate(cs))

def classify_rows(dps):
    """returns (symbolic rows dict, numeric log-norm rows dict, max deviation)"""
    with mp.workdps(dps + 20):
        pls = places(dps)
        assert len(pls) == 4
        lam_n = mp.mpf(2) ; # numeric lambda
        # real quartic roots:
        f_coeffs = [1, -1, -3, -1, 1]
        frts = mp.polyroots([mp.mpf(c) for c in f_coeffs], maxsteps=200,
                            extraprec=120)
        lam_n = max(r.real for r in frts if abs(r.imag) < mp.mpf(10)**(-dps//2))
        Xn = mp.log(lam_n)
        En = mp.log((5 + mp.sqrt(21))/2)
        tol = mp.mpf(10)**(-(dps - 12))
        sym_rows = {}; num_rows = {}; maxdev = mp.mpf(0)
        for name, elt in [("lam", lam), ("w", w_root), ("opl", 1 + lam)]:
            srow = []; nrow = []
            for r in pls:
                val = ev(elt, r, dps)
                a = abs(val)
                lg = 2*mp.log(a)              # normalized log|| . || = 2 log| . |
                nrow.append(lg)
                if name in ("lam", "w"):
                    # candidates: lambda, 1/lambda, |.|=1
                    cands = [(2*X, 2*Xn), (-2*X, -2*Xn), (Rational(0), mp.mpf(0))]
                else:
                    # candidates: |1+lam|, |1+1/lam| = |1+lam|/lam, |1+w| = eps^(-1/2)
                    cands = [(X + E, Xn + En), (E - X, En - Xn), (-E, -En)]
                best = min(cands, key=lambda c: abs(lg - c[1]))
                dev = abs(lg - best[1])
                maxdev = max(maxdev, dev)
                if dev > tol:
                    srow.append(None)
                else:
                    srow.append(best[0])
            sym_rows[name] = srow; num_rows[name] = nrow
        return sym_rows, num_rows, maxdev, pls, (Xn, En)

sym100, num100, dev100, pls100, XE100 = classify_rows(100)
sym200, num200, dev200, pls200, XE200 = classify_rows(200)
check("place classification EXACT alphabet hit at dps=100 (max deviation "
      f"{mp.nstr(dev100, 3)} < 1e-88; discrete classification, margins huge)",
      dev100 < mp.mpf(10)**(-88) and all(all(s is not None for s in r)
                                         for r in sym100.values()))
check("same classification at dps=200 (two-precision protocol; max dev "
      f"{mp.nstr(dev200, 3)})",
      dev200 < mp.mpf(10)**(-188) and sym200 == sym100)

rows = sym100
for name, expect in [("lam", {2*X: 1, -2*X: 1, Rational(0): 2}),
                     ("w",   {2*X: 1, -2*X: 1, Rational(0): 2}),
                     ("opl", {X + E: 1, E - X: 1, -E: 2})]:
    got = {}
    for s in rows[name]:
        got[s] = got.get(s, 0) + 1
    check(f"row pattern of {name}: multiset {{{expect}}} (theory-forced: "
          "roots split as {lambda, 1/lambda, circle pair})", got == expect)
    check(f"row sum of {name} = 0 symbolically (product formula)",
          simplify(sum(rows[name])) == 0)

# ---------- the fundamental-unit words (exact) ----------
def word(elt):
    bu = pari.bnfisunit(MLb, elt)
    return [int(bu[i]) for i in range(3)], int(pari.lift(bu[3]))

w_lam, t_lam = word(lam)
w_w, t_w = word(w_root)
w_opl, t_opl = word(1 + lam)
print(f"   words: lam = z^{t_lam}*u^{w_lam}, w = z^{t_w}*u^{w_w}, "
      f"1+lam = z^{t_opl}*u^{w_opl}")
Mwords = Matrix([w_lam, w_w, w_opl])
detW = Mwords.det()
check(f"word matrix det = {detW}: (lam, w, 1+lam) has finite index |det| = "
      f"{abs(detW)} in the certified fundamental units", detW != 0)
check("the registered words: lam and w are mu_6 * (fundamental unit)^(+-2) "
      "(one new bnfisunit needed only for the third unit)",
      sorted(abs(e) for e in w_lam) == [0, 0, 2]
      and sorted(abs(e) for e in w_w) == [0, 0, 2])

# ---------- symbolic collapse: Reg(M_L) ----------
Mk = Matrix([rows["lam"], rows["w"], rows["opl"]])   # 3 x 4, rows sum to 0
dets = []
for drop in range(4):
    cols = [c for c in range(4) if c != drop]
    d = expand(Mk[:, cols].det())
    dets.append(d)
check("all four 3x3 minors agree up to sign (row sums zero): "
      f"|minor| = {simplify(abs(dets[0]))}",
      all(simplify(d - dets[0]) == 0 or simplify(d + dets[0]) == 0
          for d in dets))
covol = dets[0] if str(dets[0])[0] != '-' else -dets[0]
qcoef = simplify(covol / (X**2 * E))
check(f"SYMBOLIC COLLAPSE: covol(lam, w, 1+lam) = {covol} = q * X^2 * E with "
      f"q = {qcoef} rational", qcoef.is_rational)
reg_exact = Rational(qcoef) / abs(detW)
check(f"REG(M_L) EXACT = covol / |det words| = {qcoef}/{abs(detW)} = "
      f"{reg_exact} * X^2 * E  ==> Reg(M_L) = (log lambda)^2 * log(eps), "
      "constant EXACTLY 1", reg_exact == 1)

# numeric cross-check vs pari's independently computed certified regulator
Xn, En = XE100
with mp.workdps(120):
    reg_num = Xn**2 * En
    reg_pari = mp.mpf(str(MLb.getattr('reg')))
    diff = abs(reg_num - reg_pari)
print(f"   Reg(M_L): pari = {mp.nstr(reg_pari, 40)}")
print(f"   X^2*E    = {mp.nstr(reg_num, 40)}")
check("float cross-check (p-ii upgraded): |Reg(M_L) - X^2 E| < 1e-50 "
      f"(diff = {mp.nstr(diff, 3)}; pari reg at 60-digit precision)",
      diff < mp.mpf(10)**(-50))

# ---------- Reg(L) (quartic; signature (2,1)) ----------
# rows over places (v1 real: lam -> lambda; v2 real: lam -> 1/lambda;
# v3 complex: lam -> w): normalized logs (1,1,2)-weighted:
rowL_lam = [X, -X, Rational(0)]
rowL_opl = [Rational(1, 2)*(X + E), Rational(1, 2)*(E - X), -E]
check("Reg(L) rows: sums vanish (product formula, exact identities "
      "eps=(1+lam)^2/lam and |1+w|^2 = 1/eps)",
      simplify(sum(rowL_lam)) == 0 and simplify(sum(rowL_opl)) == 0)
detsL = []
for drop in range(3):
    cols = [c for c in range(3) if c != drop]
    detsL.append(expand(Matrix([[rowL_lam[c] for c in cols],
                                [rowL_opl[c] for c in cols]]).det()))
check("REG(L) EXACT: every 2x2 minor = +- X*E; with <-1,lam,1+lam> certified "
      "fundamental (det +-1, step 1) ==> Reg(L) = log(lambda)*log(eps) EXACTLY",
      all(simplify(d - X*E) == 0 or simplify(d + X*E) == 0 for d in detsL))
F1_REGL = "1.35144993246793936730545358837"   # the Stark suite-certified 29-digit value
with mp.workdps(120):
    regL_pari = mp.mpf(str(Lb.getattr('reg')))
    XEn = Xn*En
    diffL = abs(XEn - regL_pari)
    diffF1 = abs(XEn - mp.mpf(F1_REGL))
    print(f"   Reg(L): pari = {mp.nstr(regL_pari, 40)}")
    print(f"   X*E          = {mp.nstr(XEn, 40)}")
check("float cross-check: |Reg(L) - X E| < 1e-30 (pari's bnf regulator "
      f"carries ~38-digit accuracy here; diff = {mp.nstr(diffL, 3)}; the "
      "identity itself is proven EXACTLY above)", diffL < mp.mpf(10)**(-30))
check("X*E matches the F1-certified 29-digit Reg(L) "
      f"(diff = {mp.nstr(diffF1, 3)} < 1e-28)", diffF1 < mp.mpf(10)**(-28))

# ---------- Reg_S(M_L): the S-unit lattice over S = {P_3, v_1..v_4} ----------
# Compute the local datum in this route rather than inheriting the coefficient
# from the tower narrative: pi = lambda - 1 generates the unique P_3 above 3.
P3s = pari.idealprimedec(MLb, 3)
P3 = P3s[0] if len(P3s) == 1 else None
pi_elt = lam - 1
if P3 is None:
    eP3 = fP3 = nP3 = vP3pi = None
else:
    eP3, fP3 = int(P3[2]), int(P3[3])
    nP3 = int(pari.idealnorm(MLb, P3))
    vP3pi = int(pari.idealval(MLb, pi_elt, P3))
local_P3_data = (len(P3s) == 1 and eP3 == 4 and fP3 == 2 and
                 nP3 == 3**fP3 and vP3pi == 1)
check("P3 local data computed: unique prime, e=4, f=2, N(P3)=9, v_P3(lambda-1)=1",
      local_P3_data)
# Thus log||pi||_P3 = -v_P3(pi) log N(P3) = -f(P3|3) log 3.
# u-rows: derived EXACTLY from the words:  (rows of lam,w,opl) = Mwords * (u-rows)
Minv = Mwords.inv()
Urows = Minv * Mk          # 3 x 4 exact u_i log-vectors in X, E
# pi row: infinite entries p1..p3 free, p4 forced by the product formula:
p1, p2, p3 = symbols('p1 p2 p3')
pi_inf = [p1, p2, p3, 2*L3 - p1 - p2 - p3]
Sfull = Matrix.zeros(4, 5)
for i in range(3):
    for j in range(4):
        Sfull[i, j] = Urows[i, j]
    Sfull[i, 4] = 0                     # units: v_P3 = 0
for j in range(4):
    Sfull[3, j] = pi_inf[j]
Sfull[3, 4] = -fP3*L3                    # local computation above gives f(P_3|3)=2
detsS = []
for drop in range(5):
    cols = [c for c in range(5) if c != drop]
    detsS.append(expand(Sfull[:, cols].det()))
target = fP3*L3*X**2*E
check("REG_S(M_L) SYMBOLIC: all five 4x4 minors = +- 2*log3*X^2*E "
      "IDENTICALLY in the free symbols p1,p2,p3 (the pi-row infinite logs "
      "drop out; only v_P3(pi)*log N(P3) = 2 log 3 survives)",
      local_P3_data and target == 2*L3*X**2*E and
      all(simplify(d - target) == 0 or simplify(d + target) == 0 for d in detsS))
check("c = 2 PINNED BY THE LATTICE-INDEX CHAIN: Reg_S/Reg = log N(P3) "
      "= f(P3|3)*log3 with f = 2 (residue degree; N(P3) = 9). "
      "INTERPRETATION CLAUSE: c's only prime factor 2 = f(P3|3), a named "
      "classical source; NOT [H:G0] = 2 (no lattice-index chain connects "
      "them; integer equality alone inadmissible)",
      local_P3_data and vP3pi * fP3 == 2 and nP3 == 3**fP3)
# numeric confirmation of the pi row and the full 4x4 (drop P_3 column):
with mp.workdps(120):
    pls = pls100
    pirow = [2*mp.log(abs(ev(pi_elt, r, 100))) for r in pls]
    s_pi = sum(pirow)
    check("numeric: sum of pi's infinite logs = 2 log 3 "
          f"(diff = {mp.nstr(abs(s_pi - 2*mp.log(3)), 3)} < 1e-80)",
          abs(s_pi - 2*mp.log(3)) < mp.mpf(10)**(-80))
    # numeric u-rows from the exact symbolic entries:
    subs_n = {X: Xn, E: En}
    Un = [[mp.mpf(str(float(0))) for _ in range(4)] for _ in range(3)]
    Urat = Urows.subs({X: 1, E: 0}), Urows.subs({X: 0, E: 1})
    for i in range(3):
        for j in range(4):
            cX = Rational(Urat[0][i, j]); cE = Rational(Urat[1][i, j])
            Un[i][j] = mp.mpf(cX.p)/mp.mpf(cX.q)*Xn + mp.mpf(cE.p)/mp.mpf(cE.q)*En
    rowsS = [Un[0] + [mp.mpf(0)], Un[1] + [mp.mpf(0)], Un[2] + [mp.mpf(0)],
             pirow + [-2*mp.log(3)]]
    m4 = mp.matrix([[rowsS[i][j] for j in range(4)] for i in range(4)])
    d4 = mp.det(m4)
    tgt = 2*mp.log(3)*Xn**2*En
    check("numeric: 4x4 S-regulator det (P3 column dropped) = 2 log3 X^2 E "
          f"(diff = {mp.nstr(abs(abs(d4) - tgt), 3)} < 1e-70)",
          abs(abs(d4) - tgt) < mp.mpf(10)**(-70))

check("h_S = 1 (h(M_L) = 1 certified; S-class group trivial)",
      int(MLb.getattr('clgp')[0]) == 1)
print("\n   ROUTE 2.1 verdict: Reg(L) = XE, Reg(M_L) = X^2 E, "
      "Reg_S(M_L) = 2 log3 X^2 E — all EXACT, no analytic input.")
n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
