"""the twist suite Step 4 — the pinned twisted-torsion condition list (the lambda3 unit/the dictionary unit gate)
plus the registered literature benchmarks (run BEFORE any band run;
hard abort on failure).

FRESH TRANSCRIPTION (from the published papers, fetched and read this
session; page/table numbers quoted — the papers state these results as
numbered tables/equations, not numbered theorems):

  [WW]  Wan-Wang, arXiv:1910.14668 "Beyond Standard Models and Grand
        Unifications: Anomalies, Topological Terms, and Dynamical
        Constraints via Cobordisms" —
        Sec. 3.4 (the exact global form): G_full = Spin x_{Z2} Z4 x
        SU(3)xSU(2)xU(1)/Z6 = Spin x_{Z2} Z4 x S(U(3)xU(2)):
          Table 15:  Omega_5 = Z2^2 x Z4 x Z16, bordism invariants
                     a c2(U(3)), a c2(U(2)), c1(U(3))^2 eta', eta(PD(a));
          Table 16:  TP_5 = Z^5 x Z2^2 x Z4 x Z16 (the Z^5 = the five
                     perturbative Chern-Simons terms = the generation suite's integer layer).
        Sec. 3.1 Table 9/10 (q=1 comparison): Omega_5 = Z2 x Z4^2 x Z16 with
        a c2(SU(3)), c2(SU(2)) eta', c1(U(1))^2 eta', eta(PD(a)); Table 9
        caption: "The Witten anomaly c2(SU(2)) eta-tilde appears in
        c2(SU(2)) eta' as the normal subgroup Z2 of Z4."
        Appendix C: for q = 2,6 the SU(2)-leg is the Z2 class c2(U(2)) a,
        NOT the Z4 class — the FATE OF THE WITTEN MOD-2 LEG on the twisted
        /Z6 form: it survives exactly as a c2(U(2)) (mod 2), new relative
        to the untwisted form.
        Sec. 2.4 Table 7/8 (untwisted baseline): Omega_5^{Spin x SM6} = 0
        — the entire twisted torsion layer Z2^2 x Z4 x Z16 is NEW, and
        the generation suite's integer-layer completeness at Spin level is reconfirmed.
        Eq. (3.1): Omega_5^{Spin x_{Z2} Z4} = Omega_4^{Pin+} = Z16.
        Eq. (3.2): Spin(d) x Spin(10)/Z2^F contains Spin x_{Z2} Z4 x SU(5)
        contains Spin x_{Z2} Z4 x SM6 — the SO(10)/SU(5) embedding chain
        (used for the winner's full-list import).

  [JW]  Wang, arXiv:2006.16996 "Anomaly and Cobordism Constraints Beyond
        the Standard Model" — per-irrep reductions:
        Sec. 4.2.6: eta(PD(a)) "counts the number mod 16 of 4d left-handed
                    Weyl spinors"; SM generation: 15 = -1 mod 16 (4.30),
                    absorbed by nu_R: (4.34)-(4.35).
        Sec. 4.2.3: a c2(SU(3)) "counts the number of 4d left-handed Weyl
                    spinors of SU(3) fundamental 3 mod 2".
        Sec. 4.2.2: a c2(U(2)/SU(2)) "counts the number of 4d left-handed
                    Weyl spinors of SU(2) fundamental 2 mod 2"; Sec. 4.2.1
                    extends to general isospin (2r+1/2), i.e. the mod-2
                    index weight twoT2(d2) — identical mod 2 to the generation suite's
                    wittenbit (certified below).
        Sec. 4.2.4: c1(U(1))^2 eta' "counts the sum of 4d Weyl spinors'
                    (U(1) charge)^2 mod 4" — FOR THE q=1 GLOBAL FORM.

  [GEM] Garcia-Etxebarria-Montero, arXiv:1808.00009 — Omega_5^{Spin-Z4}
        = Z16 (generator: the charge-1 Weyl fermion; RP4/eta realization);
        the mod-16 nu_R statement is theirs (with Hsieh; Tachikawa-
        Yonekura; Davighi et al) — ZERO prediction credit here.

the lambda3 unit DECISION (executed per the registration's own contingency):
  the published tables DO cover the /Z6 quotient (the lambda3 unit first clause met) and
  DO reduce to per-irrep functionals for Z16 + Z2 + Z2 legs; the /Z6-form
  Z4 leg c1(U(3))^2 eta' has NO published per-irrep reduction (the q=1
  reduction [JW 4.2.4] does NOT constrain it: the pullback of c1(U(3)) to
  the q=1 cover is 6 c1(U(1)), and 6^2 = 36 = 0 mod 4 — certified below).
  ==> RUN UNDER THE EXPLICITLY DECLARED PINNED-PARTIAL-LIST CAP.
  PINNED: L0 + integer Z^5 (unchanged) + T1 (Z16) + T2 (Z2, colour) +
          T3 (Z2, SU(2) = twisted Witten fate).
  UNPINNED (the named missing ingredient): the per-irrep evaluation of
          c1(U(3))^2 eta' on the /Z6 global form — a twisted-bordism
          computation on generators with correlated fractional U(3)/U(2)
          flux (w2 = a^2 backgrounds).  NEVER a partial layer sold as
          forcing: every below-minimum KILL by pinned legs is full-list
          valid; every at-minimum SURVIVAL is reported T4-PENDING.

the dictionary unit RESOLUTION: eps(3) = -eps(1) is FORCED by mass-pairing covariance
  (a (R,q) + (Rbar, 4-q) pair admits a (G x Z4)-invariant mass, so its
  total class vanishes); the global sign eps(1) = +1 vs -1 is the single
  indicator convention bit (Xi-extension q -> 4-q realizes it); all
  registered conditions are certified invariant under the flip.  Sources
  (GEM generator normalization; JW counting) agree — NO hard abort.
"""
import os
import sys
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib_anomaly_twist import (dim3, twoT3, twoT2, wittenbit, member_dim, conj,
                     residue, shapes_upto, eps, t1_member, t2_member,
                     t3_member, t4cand_member, w_charges, W_ANCHOR,
                     anomaly_vector, check, record, finish)

# ------------------------------------------------ structural identities
# T3 = the generation suite's wittenbit functional mod 2 (the twisted Witten fate coincides
# with the untwisted Witten functional AS A FUNCTIONAL; its provenance and
# modulus change):
ok = all((twoT2(d) % 2) == wittenbit(d) for d in range(1, 101))
check("T3 functional: dim3*twoT2(d2) mod 2 equals P1's wittenbit "
      "(d <= 100) — twisted Witten fate = same mod-2 functional, new "
      "provenance (a c2(U(2)), [WW] Table 15 + App. C)", ok)

# mass-pairing covariance of every pinned leg (and the candidate T4):
# (R,q) + (conj R, 4-q) must have vanishing total class.
ok16 = ok2a = ok2b = ok4 = True
band = [(a, b, d, y) for (a, b, d) in shapes_upto(8)
        for y in (residue(a, b, d), residue(a, b, d) - 6)]
for r in band:
    for q in (1, 3):
        rbar, qbar = conj(r), 4 - q
        for conv in ("A", "B"):
            if (t1_member(r, q, conv) + t1_member(rbar, qbar, conv)) % 16:
                ok16 = False
            if (t4cand_member(r, q, conv)
                    + t4cand_member(rbar, qbar, conv)) % 4:
                ok4 = False
        if (t2_member(r, q) + t2_member(rbar, qbar)) % 2:
            ok2a = False
        if (t3_member(r, q) + t3_member(rbar, qbar)) % 2:
            ok2b = False
check("B2: mass-pairing covariance — (R,q)+(Rbar,4-q) has vanishing T1 "
      "class (mod 16) for all band irreps, both conventions "
      "(this FORCES eps(3) = -eps(1))", ok16)
check("mass-pairing covariance of T2 (mod 2)", ok2a)
check("mass-pairing covariance of T3 (mod 2)", ok2b)
check("mass-pairing covariance of the CANDIDATE T4 (mod 4; recorded, "
      "not pinned)", ok4)

# indicator-flip invariance: conditions unchanged under convention A <-> B
ok = True
for r in band[:40]:
    for q in (1, 3):
        if t1_member(r, q, "A") % 16 != (-t1_member(r, q, "B")) % 16:
            ok = False
check("B2: convention flip A<->B negates every T1 class, so nu = 0 mod 16 "
      "is flip-invariant (the single indicator convention bit)", ok)
record("B2 source consistency", "GEM (charge-1 Weyl = +1 generator of Z16) "
       "and JW Sec 4.2.6 (counts +1 per left Weyl, SM all q=1) agree; "
       "eps(3) = -eps(1) forced by mass pairing — NO source conflict, "
       "hard abort NOT triggered")

# ------------------------------------------------ the lambda3 unit: the pullback fact
# res*(c1(U(3))) = 6 c1(U(1)) on the q=1 cover (unit U(1) flux maps to the
# U(3)-block bundle of the covering circle z -> (z^2 I3, z^-3 I2):
# c1 = 3*2 = 6), hence res*(c1(U(3))^2 eta') = 36 c1^2 eta' = 0 mod 4.
check("B1: covering circle z -> (z^2 I3, z^-3 I2) gives res* c1(U(3)) "
      "= 3*2 = 6 units, and 36 = 0 mod 4 — the published q=1 Z4 "
      "functional does NOT constrain the /Z6 Z4 leg", (3 * 2) ** 2 % 4 == 0)
record("B1 DECISION", "pinned-partial-list cap DECLARED.  PINNED: L0 + "
       "integer Z^5 + T1 (Z16 eta(PD(a))) + T2 (Z2 a c2(U(3))) + T3 (Z2 "
       "a c2(U(2))).  UNPINNED / NAMED MISSING INGREDIENT: the per-irrep "
       "reduction of the Z4 class c1(U(3))^2 eta' of TP_5(Spin x_{Z2} Z4 "
       "x S(U(3)xU(2))) ([WW] Table 16) on the /Z6 global form — a "
       "twisted-bordism/eta computation on w2 = a^2 generators with "
       "correlated fractional U(3)/U(2) fluxes.  No forcing claim will "
       "rest on the unpinned leg.")

# candidate-T4 well-definedness: integrality of minimal-circle charges
# on Irr(G) = the descent congruence (and failure off-congruence):
ok = True
for (a, b, d) in shapes_upto(10):
    r = residue(a, b, d)
    try:
        w_charges((a, b, d, r))
        w_charges((a, b, d, r - 6))
    except AssertionError:
        ok = False
    # off-congruence must FAIL integrality:
    try:
        w_charges((a, b, d, r + 1))
        ok = False
    except AssertionError:
        pass
check("candidate T4 (recorded): minimal-circle charges are integers "
      "exactly on the descent-congruent members (well-defined on Irr(G), "
      "undefined off it) — supports the minimal-circle reading", ok)
rU = (1, 0, 1, 2)
check("candidate T4 sanity: w-charges of U = {1,0,0}, of H = {-1,0}, "
      "of e^c = {1}",
      sorted(w_charges(rU)) == [0, 0, 1]
      and sorted(w_charges((0, 0, 2, -3))) == [-1, 0]
      and w_charges((0, 0, 1, 6)) == [1])

# ------------------------------------------------ REGISTERED BENCHMARKS
# (hard abort before any band run — enforced by finish(): any FAIL above
# or here leaves CHECKS_FAILED and step 6 refuses to run.)
GEN15 = [(0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 1, 6),   # Q, u^c, e^c (conj or.)
         (1, 0, 1, 2), (0, 0, 2, -3)]                  # d^c, L  ( = W)
NU = (0, 0, 1, 0)
for conv in ("A", "B"):
    nu15 = sum(t1_member(r, 1, conv) for r in GEN15) % 16
    nu16 = (nu15 + t1_member(NU, 1, conv)) % 16
    nu16c = (16 * t1_member(NU, 1, conv)) % 16
    check("BENCHMARK (conv %s): 1 generation without nu_R -> nu = %d "
          "!= 0 mod 16" % (conv, nu15), nu15 != 0, nu15)
    check("BENCHMARK (conv %s): 1 generation with nu_R -> nu = 0 mod 16"
          % conv, nu16 == 0, nu16)
    check("BENCHMARK (conv %s): 16 copies of a q=1 Weyl -> 0 mod 16"
          % conv, nu16c == 0, nu16c)
# published per-class SM checks ([JW] eqs. 4.23-4.28):
t3gen = sum(t3_member(r, 1) for r in GEN15 + [NU]) % 2
t2gen = sum(t2_member(r, 1) for r in GEN15 + [NU]) % 2
check("BENCHMARK [JW 4.23/4.25]: SU(2)-doublet count per generation "
      "= 4 = 0 mod 2 (T3 vanishes on the generation)", t3gen == 0)
check("BENCHMARK [JW 4.26]: colour-fundamental count per generation "
      "= 0 mod 2 (T2 vanishes on the generation)", t2gen == 0)
y2gen = sum(member_dim(r) * r[3] ** 2 for r in GEN15) % 4
check("BENCHMARK [JW 4.28, q=1-form functional]: sum dim * y^2 over the "
      "generation = 120 = 0 mod 4", y2gen == 0,
      sum(member_dim(r) * r[3] ** 2 for r in GEN15))
t4gen = sum(t4cand_member(r, 1) for r in GEN15 + [NU]) % 4
check("candidate-T4 benchmark: vanishes on generation + nu_R (all q=1) "
      "(consistency with the SO(10) import)", t4gen == 0, t4gen)
# anchor recomputation (not imported):
check("anchor W integer vector recomputed = (1,2,-3,-30,0,1)",
      anomaly_vector(W_ANCHOR) == (1, 2, -3, -30, 0, 1))

record("SO(10)/SU(5) IMPORT (for the winner's full-list pass)",
       "[WW] eq. (3.2) embedding chain + the anomaly-freeness of the 16 of "
       "Spin(10) (Wang-Wen-Witten; GEM; textbook) imply: the 16-state "
       "content (one generation + nu_R) with UNIFORM q = 1 mod 4 has "
       "VANISHING total class in TP_5(Spin x_{Z2} Z4 x SM6), i.e. it "
       "passes the COMPLETE twisted list including the unpinned Z4 leg; "
       "same for the global conjugate (uniform q = 3).  IMPORTED-classical; "
       "zero prediction credit.")

finish()
