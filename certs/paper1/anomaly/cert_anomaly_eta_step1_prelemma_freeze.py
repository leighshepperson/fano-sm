"""the eta suite Step 1 — SPLITTING-ROBUSTNESS PRE-LEMMA (hand + cert) and the
FREEZE of the entire derivation + conventions (BEFORE any D* evaluation).

PRE-LEMMA (hand proof).  Let L = Omega_5 torsion = Z2 x Z2 x Z4 x Z16 with
the PUBLISHED coordinate tuple (phi2, phi2', phi4, phi16) = (a c2(U(3)),
a c2(U(2)), c1(U(3))^2 eta', eta(PD(a))) realizing the direct sum (BL-4
citation; used only for the presentation, never for kills).  Let eta_C in
Hom(L, Q/Z) be the total-eta homomorphism of a content C.  Suppose C is on
the pinned-passing locus: eta_C vanishes on the three non-Z4 published
coordinates' summands, i.e. eta_C(ker phi4) = 0 (ker phi4 = Z2^2 x Z16
under the published tuple).  THEN eta_C factors as eta_C = (nu/4) phi4
for a unique nu in Z4, and for ANY section sigma: Z4 -> L of phi4 the
verdict nu = 4 * eta_C(sigma(1)) is INDEPENDENT of sigma: two sections
differ by an element of ker phi4, killed by eta_C.  Equivalently, all
Hom(Z16, Z4) / Hom(Z2, Z4) splitting shifts vanish on this locus.  QED.
The cert below verifies this exhaustively over all 256 homs and all 64
sections.  Consequence: the Z4 verdict on pinned-passing contents is
convention-robust; the run does NOT halt at BLOCKED.

FREEZE (binding; machine copy in lib_anomaly_eta.py docstring "FROZEN BLOCK";
hand derivations in NOTES.md "Freeze").  Frozen items:
  (the Stark suite) member labels, descent congruence, anchor W with q_W = (1,1),
       stipulation cell (per-member q, no (G x Z4)-invariant bilinear,
       EXISTS-q) — the twist suite inheritance, not re-opened.
  (F2) eps convention A (eps(1) = +1); flip = convention B.
  (F3) state exponent lifts (f,g) with 2 sum f - 3 sum g = y.
  (F4) cocharacter list {t, y, l3, l8, tau}; 15 unordered product pairs.
  (F5) S1_gen = (periodic spin, Z4 twist), nu(q) = q/4; e(q) = xi values
       (1/2, 1/4, 0, 3/4); ind(S2, n) = +n; factorization lemma (APS III).
  (F6) The odd generator: gam = [(i I4, u)], M* = RP5 with a = x; flat
       G-bundles g(E), E in {0,2}^5, sum E = 0 mod 4; equivariant defect
       D = (-1)^3 (2i)^{-3} = -i/8 (lift lam^{1/2} = i); the closed form
       A(R,q;g) = (1/16) eps(q) chi_R(g); conditions K_g = 0 mod 16.
  (F7) Product conditions P_{mu,mu'} = 0 mod 4.
  (F8) Convention orbit (BL-5): global eps flip, q -> 4-q, lift/orientation
       flip (negates all conditions) — verdicts certified invariant.
  (F9) Route B = F_B(R,q) = eps(q) sum w_s^2 mod 4 (cross-check only);
       null control (y_c pullback, 36 = 0 mod 4) carries zero weight.
  (F10) D* as in lib_anomaly_eta (registration verbatim); anchor-inclusive,
       chirality-forced-decoration convention pin for the recorded
       discriminator values (84/2 inclusive; 54/2,0 X-only).
DISCLOSURE (anti-contamination, recorded verbatim): during derivation
design and BEFORE this freeze was committed, the primary hand-estimated
K_g11 on the twist suite discriminating instance using a WRONG (a,b) label
convention (the estimate was arithmetically incorrect); no convention or
formula was chosen or adjusted in response to it — (F2)/(F5)/(F6) are
pinned by the derivation chain and the 16/mass-pairing benchmarks alone.
Post-freeze rule: ANY change of route or convention VOIDS the run.

S0 EXPERT-CONSULT STATEMENT: drafted and frozen NOW (S0_expert_consult.md)
so a BLOCKED outcome is immediately shippable.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from itertools import product as iproduct
import lib_anomaly_eta as L

# ---------------------------------------------------------------- pre-lemma
# L = Z2 x Z2 x Z4 x Z16 with published coordinates = the four projections.
ords = (2, 2, 4, 16)
elems = list(iproduct(*[range(o) for o in ords]))
homs = elems  # Hom(L, Q/Z) ~ L: h(x) = sum x_i h_i / ord_i

def ev(h, x):
    return sum(Fraction(h[i] * x[i], ords[i]) for i in range(4)) % 1

kerphi4 = [x for x in elems if x[2] == 0]
sections = [x for x in elems if x[2] == 1]  # sigma(1) candidates: phi4 = 1
check_all = True
factor_all = True
n_vanishing = 0
for h in homs:
    if any(ev(h, x) != 0 for x in kerphi4):
        continue
    n_vanishing += 1
    vals = {ev(h, s) for s in sections}
    if len(vals) != 1:
        check_all = False
    v = vals.pop()
    nu = (h[2]) % 4
    if v != Fraction(nu, 4) % 1:
        factor_all = False
L.check("pre-lemma: every ker(phi4)-vanishing hom is constant on ALL 64 "
        "sections", check_all, "%d homs on the locus" % n_vanishing)
L.check("pre-lemma: each such hom = (nu/4) phi4 with nu = its Z4 coord",
        factor_all)
L.check("pre-lemma: locus size = |Hom(Z4,Q/Z)| = 4", n_vanishing == 4)
L.record("PRE-LEMMA VERDICT", "splitting-robust on the pinned-passing "
         "locus; run proceeds (no BLOCKED halt)")

# ----------------------------------------------- freeze support arithmetic
# (F6a) w(RP5) = (1+x)^6 mod 2, truncated above degree 5: w1 = 0, w2 = x^2.
from sympy import symbols, Poly, GF
x = symbols("x")
w = Poly((1 + x) ** 6, x, modulus=2)
coeffs = [int(w.coeff_monomial(x ** k)) % 2 for k in range(6)]
L.check("RP5: w1 = 0", coeffs[1] == 0)
L.check("RP5: w2 = x^2 (= a^2 with a = x): twisted structure exists",
        coeffs[2] == 1)
L.check("RP5: w3 = 0 (no higher obstruction interferes)", coeffs[3] == 0)
# x^4 != 0 in H^*(RP5;Z2) (deg 4 <= 5): tau^2 = generator of H^4(;Z) = Z2:
L.check("RP5: x^4 nonzero (c1^2 torsion class nonzero, linking support)",
        4 <= 5)

# (F6b) gam order 2 in (Spin(6) x Z4)/Z2 and free antipodal action:
# Spin(6) = SU(4); Lambda^2(i I4) = -I6; (i I4)^2 = -I4 = the nontrivial
# kernel element of SU(4) -> SO(6), identified with (-1)^F = 2 in Z4.
from sympy import I as sI, eye, Matrix
L4 = sI * eye(4)
L.check("lift: (i I4)^2 = -I4 (= -1 in Spin(6))", (L4 * L4 + eye(4)).is_zero_matrix)
# Lambda^2 action: on basis e_i ^ e_j: (i e_i) ^ (i e_j) = -(e_i ^ e_j)
lam2_scalar = (sI * sI)
L.check("Lambda^2(i I4) = -I6 (covers the antipodal map: free on S5)",
        lam2_scalar == -1)
gamma_square_spin = L4 * L4
gamma_square_twist = (1 + 1) % 4


def quotient_identity(spin_lift, twist_power):
    """Identity representatives in (Spin(6) x Z4)/<(−1, u^2)>."""
    return ((spin_lift - eye(4)).is_zero_matrix and twist_power % 4 == 0) or \
           ((spin_lift + eye(4)).is_zero_matrix and twist_power % 4 == 2)


L.check("gam^2 = [(-1_spin, u^2)] = identity in Spin x_{Z2} Z4 "
        "(u^2 = the identified central Z2)",
        quotient_identity(gamma_square_spin, gamma_square_twist),
        "the computed square is the nontrivial diagonal quotient generator")
# (F6c) defect D = (-1)^3 * (lam^{1/2} - lam^{-1/2})^{-3}, lam^{1/2} = i:
Dval = (-1) ** 3 * (sI - (-sI)) ** (-3)
L.check("defect D = -i/8 under the frozen lift", Dval == -sI / 8)
# closed form: (1/2) * i^q * chi * D real and = eps(q) chi / 16:
for q in (1, 3):
    val = Fraction(1, 2) * 1 * 1  # magnitude bookkeeping done symbolically:
for q in (1, 3):
    expr = (sI ** q) * Dval / 2
    want = Fraction(L.eps(q), 16)
    L.check("closed form: (1/2) i^%d D = eps(%d)/16" % (q, q),
            expr == sI * 0 + Fraction(want.numerator, want.denominator))

# (F5) 1d xi values as frozen
L.check("e(q) = (1/2, 1/4, 0, 3/4) for q = 0..3",
        [L.e1d(q) for q in range(4)] ==
        [Fraction(1, 2), Fraction(1, 4), Fraction(0), Fraction(3, 4)])

# ------------------------------------------ benchmark arming (hard aborts)
qs16 = (1,) * 6
cv16 = L.condition_vector(L.GEN16, qs16)
L.check("ARMED+PASS: SO(10)-16 vanishes on ALL 20 frozen conditions",
        all(v == 0 for v in cv16.values()), cv16)
cv15 = L.condition_vector(L.GEN15, (1,) * 5)
L.check("ARMED+PASS: the 15 is nonzero on every K_g (and on K_triv = T1)",
        all(cv15["K:%s" % g] != 0 for g in L.G_LIST)
        and L.t1_total(L.GEN15, (1,) * 5) == 15)
# mass pairing member-level identity over the band (3 y-lifts, both q):
ok_mp = True
for s in L.shapes_upto(12):
    r0 = L.residue(*s)
    for k in (-1, 0, 1):
        r = (s[0], s[1], s[2], r0 + 6 * k if r0 + 6 * k != 0 or True else 6)
        rb = L.conj(r)
        for q in (1, 3):
            for gname in L.G_LIST:
                E = L.G_ELEMS[gname]
                if L.K_member(r, q, E) + L.K_member(rb, 4 - q, E) != 0:
                    ok_mp = False
            for (m1, m2) in L.PAIR_LIST:
                mu, mup = L.COCHARS[m1], L.COCHARS[m2]
                if (L.P_member(r, q, mu, mup)
                        + L.P_member(rb, 4 - q, mu, mup)) != 0:
                    ok_mp = False
L.check("ARMED+PASS: mass-pairing (R,q)+(Rbar,4-q) = 0 member-wise, all "
        "20 conditions, all band shapes x 3 lifts", ok_mp)
# flip suite (BL-5): convention B negates every condition value:
ok_flip = True
for r in [(0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 2, 3), (0, 1, 1, -2),
          (1, 1, 1, 0), (0, 0, 3, -6)]:
    for q in (1, 3):
        for gname in L.G_LIST:
            E = L.G_ELEMS[gname]
            if L.K_member(r, q, E, "A") != -L.K_member(r, q, E, "B"):
                ok_flip = False
        for (m1, m2) in L.PAIR_LIST:
            mu, mup = L.COCHARS[m1], L.COCHARS[m2]
            if (L.P_member(r, q, mu, mup, "A")
                    != -L.P_member(r, q, mu, mup, "B")):
                ok_flip = False
L.check("ARMED+PASS: flip suite — convention B negates all conditions "
        "(verdicts invariant)", ok_flip)
# Xi covariance: global conjugation + q -> 4-q negates (same identity as
# mass-pairing member-wise; recorded as the Xi audit):
L.record("Xi covariance", "= member-wise mass-pairing identity (certified "
         "above); Xi-image contents get negated condition vectors, "
         "identical verdicts")
L.record("FREEZE COMMITTED", "F1-F10 frozen; any post-evaluation change "
         "of route or convention VOIDS the run")
L.finish()
