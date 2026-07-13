"""the eta suite Step 3 — ROUTE A-even (product generators, the near-certain layer),
ROUTE B (cross-check only), NULL CONTROL.

ROUTE A-even (frozen F4/F5/F7).  Generators M(mu,mu') = S1_gen x S2_mu x
S2_mu' (w2 = 0 = a^2: structure exists; spin product).  FACTORIZATION
LEMMA (hand proof, NOTES.md; APS III): KK-reducing on X = S2 x S2, the
nonzero modes of D_X pair off and contribute no spectral asymmetry; each
state s contributes ind(D_X, V_s) = mu(s) mu'(s) 1d fermions of Z4 charge
q on S1_gen; hence A(R,q) = e(q) * B_{mu,mu'}(R) mod 1 and the necessary
condition P_{mu,mu'}(C) = sum eps(q_i) B(R_i) = 0 mod 4.
Pre-recorded: phi4(M(mu,mu')) = 2 n1(mu) n1(mu') — EVEN: products reach
only the even part of the Z4 leg; on the pinned-passing locus the
pre-lemma decomposition forces P_{mu,mu'}(C) = 2 nu4(C) n1 n1' mod 4, so
P_{t,t}/2 = nu4 mod 2 (n1(t) = 1).  PARTIAL-mod2 content: RECORDED
EXPLICITLY: mod 2 does NOT decide the discriminator (H-T4 and COARSE
agree mod 2: both even on the instance).

ROUTE B (cross-check ONLY, BL-3).  F_B(R,q) = eps(q) sum_s w_s^2 mod 4
(the published q=1 functional pulled back along phi_min with the
certified charges).  EXACT IDENTITY: F_B = the member contribution to
P_{t,t} — the A-B difference on the even layer is IDENTICALLY ZERO
(= 2 * the zero Z2 functional: the frozen disagreement protocol is
satisfied with zero leakage).  Route B can never decide the odd part
(BL-3): recorded.

NULL CONTROL (registered): the covering-circle pullback has c1(U(3)) flux
6, so the (y,y) product's Z4-leg coordinate is 2*36 = 72 = 0 mod 4: the
COARSE-shaped condition P_{y,y} carries ZERO Z4-leg content (it is a
genuine necessary condition, but pure contamination legs) — matching it
carries zero confirmation weight.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_anomaly_eta as L

# (1) charge machinery cross-check vs the RECORDED the twist suite formula (allowed
# input): t-charges = (2p+q_dyn)/3 + m/2 + y/6 on the whole band.
import lib_anomaly_twist as W2
ok = True
for s in L.shapes_upto(12):
    r0 = L.residue(*s)
    for k in (-2, -1, 0, 1, 2):
        r = (s[0], s[1], s[2], r0 + 6 * k)
        if sorted(L.w_charges(r)) != sorted(W2.w_charges(r)):
            ok = False
L.check("t-charges = recorded minimal-circle charges (band x 5 lifts)", ok)
# and H-T4 hypothesis values = the recorded t4cand_member:
ok = True
for s in L.shapes_upto(12):
    r0 = L.residue(*s)
    for k in (-1, 0, 1):
        r = (s[0], s[1], s[2], r0 + 6 * k)
        for q in (1, 3):
            if L.ht4_member(r, q) % 4 != W2.t4cand_member(r, q) % 4:
                ok = False
L.check("H-T4 hypothesis = recorded w2a t4cand_member (mod 4, band)", ok)

# (2) contamination bookkeeping per product pair (pre-recorded):
L.record("product-pair coordinates (phi4 = 2 n1 n1'; c2-crosses)", "")
even_all = True
for (m1, m2) in L.PAIR_LIST:
    mu, mup = L.COCHARS[m1], L.COCHARS[m2]
    phi4 = (2 * L.n1_flux(mu) * L.n1_flux(mup)) % 4
    c3x = L.c2_cross_u3(mu, mup) % 2
    c2x = L.c2_cross_u2(mu, mup) % 2
    if phi4 % 2 != 0:
        even_all = False
    L.record("  (%s,%s)" % (m1, m2),
             "phi4 = %d, c2U3-cross = %d, c2U2-cross = %d" % (phi4, c3x, c2x))
L.check("products reach ONLY the even Z4 part (all phi4 coords even)",
        even_all)
L.check("null control: (y,y) has phi4 = 2*6*6 = 72 = 0 mod 4 "
        "(zero Z4-leg content; zero confirmation weight)",
        (2 * L.n1_flux(L.Y_C) ** 2) % 4 == 0)
L.check("(t,t) has phi4 = 2 (the mod-2 extractor pair)",
        (2 * L.n1_flux(L.T_MIN) ** 2) % 4 == 2)

# (3) Route B identity: F_B = member P_{t,t} exactly:
ok = True
for s in L.shapes_upto(12):
    r0 = L.residue(*s)
    for k in (-1, 0, 1):
        r = (s[0], s[1], s[2], r0 + 6 * k)
        for q in (1, 3):
            if L.ht4_member(r, q) != L.P_member(r, q, L.T_MIN, L.T_MIN):
                ok = False
L.check("ROUTE B: pulled-back q=1 functional = (t,t) product condition "
        "member-wise (A-even minus B = 0 = 2*zero: frozen protocol, "
        "zero leakage)", ok)
L.record("BL-3", "Route B is blind to the odd Z4 part; it can never "
         "decide the discriminator; cross-check weight only")

# (4) parity gate on the pinned-passing locus: P values must be EVEN on
# pinned-passing contents (pre-lemma decomposition); test on the D*
# exact instances (anchor-inclusive, their pinned-passing decorations).
def pinned_pass_decos(X):
    members = L.W_ANCHOR + tuple(X)
    out = []
    from itertools import product as ip
    for qs in ip((1, 3), repeat=len(X)):
        fq = L.W_ANCHOR_Q + qs
        if L.chirality_ok(members, fq) and L.t1_total(members, fq) == 0:
            out.append(qs)
    return members, out

gate_ok = True
mod2_vals = {}
for name, X in [("winner", L.WINNER_X), ("exact2", L.EXACT2_X),
                ("mirror-inst", L.MIRROR_X), ("cdisc", L.CDISC_X)]:
    members, decos = pinned_pass_decos(X)
    for qs in decos:
        fq = L.W_ANCHOR_Q + qs
        ptt = sum(L.P_member(r, q, L.T_MIN, L.T_MIN)
                  for r, q in zip(members, fq)) % 4
        if ptt % 2 != 0:
            gate_ok = False
        mod2_vals.setdefault(name, set()).add(ptt)
L.check("parity gate: P_(t,t) EVEN on every pinned-passing D*-instance "
        "decoration (decomposition consistency; hard abort if odd)",
        gate_ok, {k: sorted(v) for k, v in mod2_vals.items()})
L.record("A-even mod-2 extraction on instances",
         "nu4 mod 2 = P_(t,t)/2: %s" %
         {k: sorted({v // 2 for v in vs}) for k, vs in mod2_vals.items()})
L.record("PARTIAL-mod2 clause (registered, verbatim)", "mod 2 does NOT "
         "decide the discriminator: H-T4 and COARSE agree mod 2 there")
L.finish()
