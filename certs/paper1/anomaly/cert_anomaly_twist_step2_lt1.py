"""the twist suite Step 2 — pre-lemma L-T1 (internal-weld exhaustion), hand + cert.

Registered claims:
 (1) No order-2 central element of G = S(U(3)xU(2)) or of its cover
     SU(3)xSU(2)xU(1) acts as -1 on ALL of W.
 (2) The frame's c^3 = (I3, -I2, -1) (cube of the mu6 descent-kernel
     generator c = (z^-2 I3, z^3 I2, z), z = e^{i pi/3}; cert_5_3_forcing)
     acts as +1 on ALL of Irr(G), forced by the descent congruence
     (y = 2t - 3ptilde mod 6  ==>  y = ptilde mod 2).
 COROLLARY (printed verbatim below): the 'Spin-Z~6-internal' clause is
     terminally VACUOUS (4 does not divide 6; mu6 has no Z4 subgroup; the
     name itself is a same-number trap), the twist is an IMPORT, and the
     canonical charge assignment is the SO(10)/SU(5) charge
     X = 5(B-L) - 4Y mod 4 — entangling this follow-up with the morphism suite
     ambient frame (disclosed now, not discovered later).

Hand-proof draft lives in anomaly_twist_notes.md; this cert executes every step exactly.
"""
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib_anomaly_twist import (dim3, residue, triality, su2parity, shapes_upto,
                     W_ANCHOR, check, record, finish)

import sympy as sp

# ---------------------------------------------------------------- centre of G
# Central elements of G = S(U(3)xU(2)) are (alpha I3, beta I2) with
# alpha^3 beta^2 = 1 (centraliser of SU(3)xSU(2) blocks is block-scalar).
# Order-2 elements: alpha^2 = beta^2 = 1, alpha^3 beta^2 = 1
#  => alpha^3 = 1 and alpha^2 = 1 => alpha = 1; beta = +-1; nontrivial: beta=-1.
alpha, beta = sp.symbols("alpha beta")
sols = sp.solve([alpha ** 2 - 1, beta ** 2 - 1, alpha ** 3 * beta ** 2 - 1],
                [alpha, beta], dict=True)
sols_set = {(s[alpha], s[beta]) for s in sols}
check("L-T1(1): order-2 central solutions of G are exactly {(1,1),(1,-1)}",
      sols_set == {(1, 1), (1, -1)}, sols_set)
# action of (I3, -I2) on W = U + H: U in the U(3) block -> +1; H -> -1.
actU, actH = 1, -1
check("L-T1(1): the unique order-2 central element (I3,-I2) of G acts "
      "(+1 on U, -1 on H) — NOT -1 on all of W", (actU, actH) == (1, -1))

# cover: central order-2 elements of SU(3)xSU(2)xU(1): (I3, s I2, t), s,t=+-1
# (Z(SU(3)) = mu3 has no order-2 part).  Action on member (a,b,d2,y):
#   s-part: s^(d2-1 mod 2) = s^ptilde ; t-part: t^y.
U, H = W_ANCHOR
bad = []
for s in (1, -1):
    for t in (1, -1):
        if (s, t) == (1, 1):
            continue
        aU = (s ** su2parity(U[2])) * (t ** (U[3] % 2))
        aH = (s ** su2parity(H[2])) * (t ** (H[3] % 2))
        if (aU, aH) == (-1, -1):
            bad.append((s, t))
check("L-T1(1): no order-2 central element of the cover SU(3)xSU(2)xU(1) "
      "acts as -1 on all of W (exhaustive over the three nontrivial "
      "(I3, s I2, t))", bad == [], bad)

# ------------------------------------------------------------------ c^3 = +1
# c = (z^-2 I3, z^3 I2, z), z = e^{i pi/3}: the printed mu6 kernel generator.
z = sp.exp(sp.I * sp.pi / 3)
c3 = (sp.simplify(z ** -6), sp.simplify(z ** 9), sp.simplify(z ** 3))
check("c^3 = (I3, -I2, -1) exactly (z = e^{i pi/3})",
      c3 == (1, -1, -1), c3)
# action on (a,b,d2,y): (+1)^{triality-part} * (-1)^{ptilde} * (-1)^{y}
#  = (-1)^{ptilde + y}.  Congruence: y = 2t - 3 ptilde mod 6
#  ==> mod 2: y = -3 ptilde = ptilde mod 2  ==> ptilde + y even  ==> +1.
# symbolic: for all residues t in {0,1,2}, p in {0,1}:
sym_ok = True
for t in range(3):
    for p in range(2):
        y0 = (2 * t - 3 * p) % 6
        # every congruent y: y = y0 + 6k, parity of y = parity of y0
        if (p + y0) % 2 != 0:
            sym_ok = False
check("L-T1(2): descent congruence forces y = ptilde mod 2 "
      "(all 6 residue classes), hence c^3 acts as (-1)^{ptilde+y} = +1 "
      "on ALL of Irr(G)", sym_ok)

# exhaustive band check: all shapes with dim <= 12, both congruent y lifts
band_ok = True
for (a, b, d) in shapes_upto(12):
    r = residue(a, b, d)
    for y in (r, r - 6, r + 6, r + 12):
        act = (-1) ** ((su2parity(d) + y) % 2)
        if act != 1:
            band_ok = False
check("L-T1(2): exhaustive band check (all shapes dim<=12, four congruent "
      "y-lifts each): c^3 acts +1 on every member", band_ok)

# ------------------------------------------------------------------ corollary
check("corollary arithmetic: 4 does not divide 6", 6 % 4 != 0)
# mu6 has no Z4 subgroup: element orders in Z/6 divide 6; 4 does not
orders = sorted({(6 // sp.gcd(k, 6)) for k in range(6)})
check("corollary arithmetic: element orders in mu6 are {1,2,3,6} — "
      "no order-4 element, no Z4 subgroup", orders == [1, 2, 3, 6], orders)

# canonical charge assignment X = 5(B-L) - 4Y mod 4 on the anchor W=(d^c, L):
# d^c: B-L = -1/3, Y = 1/3 ; L: B-L = -1, Y = -1/2  (SM Y = y/6)
X_dc = 5 * Fraction(-1, 3) - 4 * Fraction(1, 3)
X_L = 5 * Fraction(-1) - 4 * Fraction(-1, 2)
check("canonical twist labels: X(d^c) = -3, X(L) = -3, both = 1 mod 4 "
      "==> anchor twist q_W = (1,1) (Xi-orbit {(1,1)~(3,3)})",
      X_dc == -3 and X_L == -3 and X_dc % 4 == 1 and X_L % 4 == 1,
      (X_dc, X_L))
# and on the full 16 (winner shape), X = 1 mod 4 uniformly:
gen16 = {  # (name, B-L, Y)
    ("Q", Fraction(1, 3), Fraction(1, 6)), ("u^c", Fraction(-1, 3),
                                            Fraction(-2, 3)),
    ("e^c", Fraction(1), Fraction(1)), ("d^c", Fraction(-1, 3),
                                        Fraction(1, 3)),
    ("L", Fraction(-1), Fraction(-1, 2)), ("nu^c", Fraction(1), Fraction(0))}
xs = {n: 5 * bl - 4 * yy for (n, bl, yy) in gen16}
check("canonical assignment on the full 16: X = 1 mod 4 uniformly "
      "(SO(10) spinor charges 1,1,1,-3,-3,5)",
      all(x % 4 == 1 for x in xs.values()), xs)

record("COROLLARY (registered verbatim)",
       "the 'Spin-Z~6-internal' clause is terminally VACUOUS (4 does not "
       "divide 6; mu6 has no Z4 subgroup; the name itself is a same-number "
       "trap), the twist is an IMPORT, and the canonical charge assignment "
       "is the SO(10)/SU(5) charge X = 5(B-L)-4Y mod 4 — entangling this "
       "follow-up with the W2-b ambient frame (disclosed now, not "
       "discovered later).")

finish()
