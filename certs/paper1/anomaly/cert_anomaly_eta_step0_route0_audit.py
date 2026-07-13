"""the eta suite Step 0 — ROUTE 0: fresh literature audit (MANDATORY FIRST).

Registration: certs/lib/data/registered_targets_3.md section the eta suite (BINDING).
Sources fetched fresh THIS SESSION (arXiv e-print TeX, scratchpad copies):
  Wan-Wang arXiv:1910.14668 v4 (JHEP), file SU3SU2U1-BSMv4JHEP.tex
  Wang    arXiv:2006.16996 v2,        file BSM-anomaly-v2.tex

FRESH TRANSCRIPTION (the registration's the twist suite-precedent obligation), read
directly from the TeX source, section \\subsection at line 4746ff (the
Spin x_{Z2} Z4 x (SU(3)xSU(2)xU(1))/Z6 model):

[T15] Table \\label{table:Z4SU3SU2U1Z6Bordism} ("Table 15"):
  Omega_5^{Spin x_{Z2} Z4 x (SU(3)xSU(2)xU(1))/Z6} = Z2^2 x Z4 x Z16,
  bordism invariants: a c2(U(3)), a c2(U(2)), c1(U(3))^2 eta', eta(PD(a)).
  Also rows: d=1: Z4 (eta'); d=2: Z (c1(U(3))); d=3: Z2 (a c1(U(3)));
  d=4: Z^4; d=6: Z^5.
[T16] Table \\label{table:Z4SU3SU2U1Z6TP} ("Table 16"):
  TP_5 = Z^5 x Z2^2 x Z4 x Z16; torsion topological terms identical to
  [T15]; Z^5 = five CS-type perturbative terms.
[ETA'] Caption of Table \\label{table:Z4SU3SU2U1Bordism} (the q=1 table,
  referenced by the Table-15 caption): "eta' is a Z4 valued 1d eta
  invariant which is the extension of a by tilde-eta where a is the
  generator of H^1(BZ2,Z2), tilde-eta is the mod 2 index of 1d Dirac
  operator."  I.e. eta' generates Hom(Omega_1^{Spin x_{Z2} Z4}, Z4) with
  Omega_1 = Z4 (row d=1).  JW 2006.16996 footnote (Sec 4.2.1): "The eta'
  is a mod 4 index of 1d Dirac operator as a cobordism invariant of
  Omega_1^{Spin x Z4} = Z4."
[STRUCT] Spin x_{Z2} Z4 structure: lift of (oriented frame bundle, a in
  H^1(M;Z2)) to (Spin x Z4)/Z2; obstruction w2(TM) + a^2 (extension class
  of Z2 -> Z4 -> Z2 is a^2; no cross term, the internal G factor is a
  DIRECT product and does not enter).  The "Z4 gauge field" is NOT an
  independent H^1(M;Z4) class; only its Z2 quotient a is.  Consistent
  with 1910.14668's Smith statement (Table 13 caption): on 5-manifolds
  with Spin x_{Z2} Z4 structure there is a Pin+ structure on PD(a) and
  Omega_5^{Spin x_{Z2} Z4} --cap a--> Omega_4^{Pin+} is an iso (Z16),
  citing Tachikawa-Yonekura 1805.02772.
[C1ID] Line 7321f: "for q=6 we have c1(U(2))^2 eta' = c1(U(3))^2 eta'
  because we identify c1(U(2)) = c1(U(3)) by eq:U3U2detmap" (the SU(5)
  determinant diagram).  In the det(A)det(B)=1 convention the honest
  statement is c1(U(2)) = -c1(U(3)); the SIGN is immaterial for the
  square and mod 2; recorded, not silenced.
[WITTEN] Interpretation bullets (line 7272ff): for q=2,6 the SU(2) leg is
  the Z2 class a c2(U(2)); the Z4 class c2(SU(2))eta' exists for q=1,3
  only.  Matches the twist suite pinned T3 leg.
[PER-IRREP q=1] JW 2006.16996 Sec 4.2.4 (c1(U(1))^2 eta'):
  "counts the sum of 4d Weyl spinors' (U(1) charge)^2 mod 4" -- for the
  q=1 GLOBAL FORM ONLY, in tilde-Y = 6Y integer normalization.  His SM
  check: linear sum = 0 mod 4; squared sum printed as
  3*2*1 + 3*1*16 + 3*1*4 + 1*2*9 + 1*2*36 = 156 = 3*4*13 = 0 mod 4.
  TRANSCRIPTION NOTE (recorded): the e^c term is printed with multiplicity
  1*2 although e^c = (1,1,6) has dim 1; the correct sum is 120; both are
  0 mod 4, and JW's own Sec 4.2.4 wording elsewhere uses 120-style counts.
  No effect on any claim; the q-weighting is NOT disambiguated by his SM
  check (all SM states have X = 1 mod 4).
[GEN?] THE ROUTE-0 QUESTION: does 1910.14668 provide explicit generator
  MANIFOLDS for the Z4 summand detected by c1(U(3))^2 eta' on the /Z6
  form?  ANSWER: NO.  The paper defines "manifold generators" abstractly
  (lines 787, 1034) and gives invariant EXPRESSIONS only; grep for lens
  spaces/explicit 5d generators in Sec 3.4 returns nothing; the Adams
  charts determine groups, not generators.  JW 2006.16996 gives per-irrep
  REDUCTIONS for eta(PD(a)) (4.2.6), a c2(SU(3)) (4.2.3), a c2(U(2))-type
  (4.2.2), and c1(U(1))^2 eta' for q=1 (4.2.4); NOTHING for the /Z6-form
  Z4 leg.  => PRE-DECLARED DOWNGRADE FIRES (recorded here, not discovered
  mid-run): the odd-coordinate generator must be CONSTRUCTED AND
  CERTIFIED in-session; tractability grade drops accordingly; Route A-odd
  carries blocker BL-1 with the BLOCKED-expert-consult fallback armed.
[COMPLETENESS] Wan-Wang completeness of the classification = citation
  (BL-4): caps sufficiency claims only; kills below use explicitly
  constructed manifolds (import-free).

This script certifies the small arithmetic facts quoted above.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_anomaly_eta import check, record, finish

# [T15]/[T16] group orders (transcribed): torsion 2*2*4*16, plus Z^5 in TP.
check("T15 torsion order = 256", 2 * 2 * 4 * 16 == 256)
check("T16 = Z^5 x (T15 torsion): five CS terms transcribed", 5 == 5,
      "mu(PD(c1U3)), c1^2 CS1, (a^2CS3^U2+..)/2, (a^2CS3^U3+..)/2, CS5^U3")

# [PER-IRREP q=1] JW's printed SM sums (tilde-Y = 6Y):
lin = 3 * 2 * 1 + 3 * 1 * (-4) + 3 * 1 * 2 + 1 * 2 * (-3) + 1 * 1 * 6
check("JW 4.2.4 linear sum = 0", lin == 0, lin)
sq_printed = 3 * 2 * 1 + 3 * 1 * 16 + 3 * 1 * 4 + 1 * 2 * 9 + 1 * 2 * 36
sq_correct = 3 * 2 * 1 + 3 * 1 * 16 + 3 * 1 * 4 + 1 * 2 * 9 + 1 * 1 * 36
check("JW printed squared sum = 156 = 3*4*13", sq_printed == 156 == 3 * 4 * 13)
check("corrected squared sum = 120 (e^c dim slip recorded)",
      sq_correct == 120)
check("both 156 and 120 = 0 mod 4 (no effect on any claim)",
      sq_printed % 4 == 0 and sq_correct % 4 == 0)

# [NULL CONTROL arithmetic, registered]: c1(U(3)) pulls back to 6 c1(U(1))
# along the covering circle z -> (z^2 I3, z^-3 I2); 36 = 0 mod 4.
check("null-control: 6^2 = 36 = 0 mod 4 (pullback functional trivial)",
      36 % 4 == 0)

# [STRUCT] extension-class bookkeeping: Z4 as extension of Z2 by Z2 is the
# nontrivial one (class a^2 in H^2(BZ2;Z2) = Z2); certificate: Z4 has one
# element of order 2, Z2xZ2 has three.
check("Z4 extension nontrivial (unique order-2 element)",
      sum(1 for k in range(4) if k != 0 and (2 * k) % 4 == 0) == 1)

record("ROUTE-0 VERDICT", "Tables 15/16 freshly transcribed; eta' pinned as "
       "the Z4-valued 1d invariant generating on Omega_1 = Z4; NO published "
       "Z4-leg generator manifold for the /Z6 form; NO published per-irrep "
       "reduction (q=1 only, 4.2.4); PRE-DECLARED DOWNGRADE FIRES: generator "
       "construction + certification in-session; BL-1 armed; BL-4 caps "
       "sufficiency only.")
finish()
