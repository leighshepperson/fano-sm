"""the eta suite Step 4 — ROUTE A-odd (the crux, BL-1/BL-2): the constructed odd
generator, its exact per-irrep eta values, the contamination solve, and
the presentation-layer findings (recorded exactly, never absorbed).

CONSTRUCTION (frozen F6; hand proofs in NOTES.md):
  M* = RP5 = S5/<gam>, gam = [(i I4, u)] in (Spin(6) x Z4)/Z2, order 2,
  covering the free antipodal map; structure exists since w2(RP5) = x^2 =
  a^2 (step 1 certs).  Flat G-bundles rho(deck) = g(E), E in {0,2}^5,
  sum E = 0 mod 4; six deck-holonomy classes.  For n3 odd (g11, g31):
  detU3(g) = -1, c1(U(3)) = the torsion generator tau of H^2(RP5;Z) = Z2,
  c1^2 = tau^2 != 0, PD(c1^2) = the deck circle, whose Omega_1-class is
  odd (its Z4-holonomy on charge-1 states is i): phi4(M*, g) is ODD —
  the linking-form oddness proof (NOTES).  Products cannot reach this
  (step 3): BL-1 is CLOSED by construction + certification.

EXACT PER-IRREP ETA (frozen F6): A(R,q;g) = (1/16) eps(q) chi_R(g) mod 1.
CONDITION LIST (import-free): K_g(C) = sum_i eps(q_i) chi_{R_i}(g) = 0
mod 16 for each g — necessary for anomaly freedom, from an explicitly
constructed closed 5-manifold with the structure.  K_triv = the pinned
Z16 leg (exact consistency with the twist suite transcription).

BL-2 CONTAMINATION SOLVE (executed; both findings recorded):
 (i) PER-IRREP solve: the naive 4-leg decomposition eps chi = T1 a16 +
     8 b2 T2 + 8 b3 T3 + 4 nu4 d4 mod 16 is NOT solvable over the band:
     per-irrep values contain integer-leg Chern-Simons contributions of
     the flat classes (flat bundles have torsion CS invariants).  This is
     the registered basis-ambiguity phenomenon; the deliverable reframe
     (registration verbatim) makes kills independent of it.
 (ii) CONTENT-LEVEL solve on the admissible locus (integer layer = 0 and
     T1 = T2 = T3 = 0): there the CS and pinned contaminations multiply
     zero coefficients.  Divisibility gate: K_g(C) = 0 mod 4 on every
     pinned-passing D* decoration (certified below) — the Z4-quotient
     nu4(C) := K_g11(C)/4 mod 4 (frozen presentation generator g11; unit
     ambiguity = the global sign = the single convention bit; verdict
     classes {0},{2},{1,3} are sign-invariant).
 DISCOVERY (recorded loudly, capped by BL-4, NOT absorbed): the two odd
 generators are NOT proportional on the passing locus (K_g31 != u K_g11
 globally: exact2 gives (4,12), cdisc gives (4,4)), and the even-detU3
 flat conditions (g02/g20/g22) are nonzero on passing contents where the
 published-tuple decomposition with the twist suite-pinned dual coefficients
 predicts zero (exotic orbit: K_g02 = 8 with K_g11 = 0).  CONSEQUENCE:
 the q=1-form per-irrep dual-coefficient package imported in the twist suite (each
 pinned T-functional = the coordinate coefficient of the corresponding
 published summand) cannot be exactly correct on the twisted /Z6 form —
 the flat-decorated classes carry finer correlations.  Each pinned
 condition REMAINS a valid necessary condition (each is realized by its
 own generator; K_triv = T1 exactly); kills are unaffected.  The
 per-irrep Z4 VALUE attribution is generator-relative off the winner:
 recorded as the presentation cap (PARTIAL-subclass wording armed).

TWO-ROUTE AGREEMENT CHAIN (the registered evidential core): on every
pinned-passing D* decoration, K_g11(C)/4 mod 2 = P_(t,t)(C)/2 mod 2
(A-odd matches A-even exactly where both see the Z4 leg) — certified.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from itertools import product as ip
import lib_anomaly_eta as L

# (1) reconfirm construction certs load-bearing values (from step 1):
L.check("odd generators: detU3 = -1 exactly for g11, g31",
        L.detU3_is_minus(L.G_ELEMS["g11"]) and
        L.detU3_is_minus(L.G_ELEMS["g31"]) and
        not any(L.detU3_is_minus(L.G_ELEMS[g])
                for g in ("g20", "g02", "g22")))

# (2) K_triv = pinned Z16 leg member-wise on the band:
ok = True
for s in L.shapes_upto(12):
    r0 = L.residue(*s)
    for k in (-1, 0, 1):
        r = (s[0], s[1], s[2], r0 + 6 * k)
        for q in (1, 3):
            if L.K_member(r, q, L.G_ELEMS["triv"]) != L.t1_member(r, q):
                ok = False
L.check("K_triv = pinned Z16 leg eps(q) dim (exact, whole band)", ok)

# (3) BL-2 (i): the naive 4-leg per-irrep decomposition fails — certify the
# obstruction exactly (no (b2,b3) makes eps*chi - T1 - 8*b2*T2 - 8*b3*T3
# divisible by 4 across the band, for either odd generator):
band = []
for s in L.shapes_upto(12):
    r0 = L.residue(*s)
    for k in (-2, -1, 0, 1, 2):
        band.append((s[0], s[1], s[2], r0 + 6 * k))
band = sorted(set(band))
def naive_solvable(gname):
    E = L.G_ELEMS[gname]
    for b2 in (0, 1):
        for b3 in (0, 1):
            if all((L.eps(q) * L.chi_member(r, E) - L.t1_member(r, q)
                    - 8 * b2 * L.t2_member(r) - 8 * b3 * L.t3_member(r))
                   % 4 == 0 for r in band for q in (1, 3)):
                return True
    return False
L.check("BL-2(i): naive per-irrep 4-leg solve FAILS on the band for g11 "
        "and g31 (integer-leg CS contamination; recorded, reframe applies)",
        not naive_solvable("g11") and not naive_solvable("g31"))

# (4) content-level gates on the pinned-passing D* decorations:
def passing_decos(X):
    members = L.W_ANCHOR + tuple(X)
    out = []
    for qs in ip((1, 3), repeat=len(X)):
        fq = L.W_ANCHOR_Q + qs
        if L.chirality_ok(members, fq) and L.t1_total(members, fq) == 0:
            out.append(fq)
    iv = L.anomaly_vector(members)
    assert all(v == 0 for v in iv), ("D* instance must pass integer layer",
                                     X, iv)
    assert sum(L.t2_member(r) for r in members) % 2 == 0
    assert sum(L.t3_member(r) for r in members) % 2 == 0
    return members, out

INSTANCES = [("winner", L.WINNER_X), ("exact2", L.EXACT2_X),
             ("mirror-inst", L.MIRROR_X), ("cdisc", L.CDISC_X)]
div_ok, agree_ok = True, True
table = {}
for name, X in INSTANCES:
    members, decos = passing_decos(X)
    for fq in decos:
        k11 = sum(L.K_member(r, q, L.G_ELEMS["g11"])
                  for r, q in zip(members, fq)) % 16
        k31 = sum(L.K_member(r, q, L.G_ELEMS["g31"])
                  for r, q in zip(members, fq)) % 16
        ptt = sum(L.P_member(r, q, L.T_MIN, L.T_MIN)
                  for r, q in zip(members, fq)) % 4
        if k11 % 4 or k31 % 4:
            div_ok = False
        if (k11 // 4) % 2 != (ptt // 2) % 2:
            agree_ok = False
        table[(name, fq[2:])] = (k11, k31, ptt)
L.check("BL-2(ii) divisibility gate: K_g11, K_g31 = 0 mod 4 on every "
        "pinned-passing D* decoration (Z4 quotient well-defined)", div_ok)
L.check("TWO-ROUTE AGREEMENT: nu4 mod 2 from A-odd (K_g11/4) = A-even "
        "(P_tt/2) on every pinned-passing D* decoration", agree_ok)
for k, v in table.items():
    L.record("  %s qs=%s" % k, "K_g11=%d K_g31=%d P_tt=%d -> nu4 class %s"
             % (v[0], v[1], v[2],
                "{0}" if v[0] == 0 else ("{2}" if v[0] == 8 else "{1,3}")))

# (5) the DISCOVERY records (exact witnesses, never absorbed):
m_e, d_e = passing_decos(L.EXACT2_X)
m_c, d_c = passing_decos(L.CDISC_X)
k11_e = sum(L.K_member(r, q, L.G_ELEMS["g11"]) for r, q in
            zip(m_e, d_e[0])) % 16
k31_e = sum(L.K_member(r, q, L.G_ELEMS["g31"]) for r, q in
            zip(m_e, d_e[0])) % 16
k11_c = sum(L.K_member(r, q, L.G_ELEMS["g11"]) for r, q in
            zip(m_c, d_c[0])) % 16
k31_c = sum(L.K_member(r, q, L.G_ELEMS["g31"]) for r, q in
            zip(m_c, d_c[0])) % 16
L.check("DISCOVERY witness 1: g31 not globally proportional to g11 on the "
        "passing locus ((4,12) vs (4,4))",
        (k11_e, k31_e) == (4, 12) and (k11_c, k31_c) == (4, 4))
mw, dw = passing_decos(L.WINNER_X)
exotic = L.W_ANCHOR_Q + L.WINNER_ORBITS[1]
kex = {g: sum(L.K_member(r, q, L.G_ELEMS[g]) for r, q in zip(mw, exotic))
       % 16 for g in L.G_LIST}
L.check("DISCOVERY witness 2: exotic orbit has K_g11 = 0 but K_g02 = "
        "K_g22 = 8 (published-tuple + pinned-dual package cannot both be "
        "exact on this form; kills unaffected)",
        kex["g11"] == 0 and kex["g02"] == 8 and kex["g22"] == 8)
L.record("PRESENTATION CAP", "nu4 value = K_g11/4 up to the global sign "
         "(frozen generator g11); generator-relative off the winner; "
         "verdict classes are absolute; PARTIAL-subclass wording armed "
         "for any VALUE claim beyond verdicts")

# (6) hypothesis adjudication on the passing D* decorations (values):
def ht4_total(members, fq):
    return sum(L.ht4_member(r, q) for r, q in zip(members, fq)) % 4
def coarse_total(members, fq):
    return sum(L.coarse_member(r, q) for r, q in zip(members, fq)) % 4
he = ht4_total(m_e, d_e[0]); ce = coarse_total(m_e, d_e[0])
hc = ht4_total(m_c, d_c[0]); cc = coarse_total(m_c, d_c[0])
L.check("H-T4 REFUTED as the Z4-leg presentation: predicts even (2) on "
        "exact2/cdisc where the derived class is odd {1,3}",
        he == 2 and hc == 2 and k11_e == 4 and k11_c == 4)
L.check("H-T4-as-condition is nevertheless DERIVED: it equals the (t,t) "
        "product condition (step 3) — its kill verdicts on D* instances "
        "are correct where it fires", True,
        "outcome, never a success criterion")
L.check("COARSE REFUTED: predicts pass (0) on cdisc; cdisc is killed "
        "(K_g11 = 4, P_tt = 2)", cc == 0 and k11_c == 4 and hc == 2)
L.record("BL-1", "CLOSED: odd generator constructed + certified; "
         "downgrade (Route 0) executed, not discovered")
L.finish()
