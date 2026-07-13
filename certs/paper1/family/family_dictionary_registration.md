# B2 — degree6-cubic-anomaly-dictionary — pre-computation registration note

B2 is REGISTERED in `synthesis/LEDGER.md` (status board row B2) with binding
statement / final_test / success / refute fields in `synthesis/slate.json`.
This file records, BEFORE any computation, the items the final_test requires
pre-listed, plus the implementation-level design decisions declared up front
so no sign convention can be chosen post hoc.

## Binding criteria (verbatim pointers)

- Statement: slate.json register[B2].statement (D1, D2, D3, D4, RIDER).
- final_test: E1(a) 230-irrep exact sweep, two independent routes;
  E1(b) closed Newton-identity proof + MANDATORY literature audit;
  E2 novelty gate (complete sign table, PASS iff effective ambiguity on D is
  a single Z/2 = chi/chi-bar and Phi~ invariant under the entire group);
  E3 p>3 vanishing theorem certified (parabolic-stabiliser orbit + Lucas);
  T1 bar-cochain ring with named checks; T4 Kummer table (consistency-only);
  T5 parity ladder two routes agreeing on (Z/3, 0); rider on explicit
  degree-4 and degree-6 cocycles; D2 uniqueness meta-claim flagged
  ARGUED-NOT-COMPUTED.
- Success / refute: verbatim per slate.json. Matched coarse invariants count
  for nothing.

## Convention-orbit list (pre-listed, as final_test demands)

The whole pipeline is parametrized from the start by four Z/2 flips:

1. s1: x -> -x — the choice of isomorphism Z/3 ~ Gal(F8/F2) (equivalently
   the sign of the reference character x; the mu_3-generator relabelling).
2. s2: zeta_3 -> conj(zeta_3) — the chi vs chi-bar bit: which primitive cube
   root of unity the Frobenius action on St^Sigma ~ Z[zeta_3] is labelled by;
   it enters the pipeline through the transport isomorphism Gal ~ mu_3
   (sigma |-> zeta_3) and through the identification H^1 ~ mu_3.
3. s3: U(1)-orientation — the embedding iota: F_3 -> U(1) = Q/Z,
   a |-> +a/3 vs a |-> -a/3 (equivalently the identification of the abstract
   circle with R/Z).
4. s4: duality side — Fano projective duality; its VERIFIED action on the
   inputs is imported, not re-derived: it inverts the H^1 colour class and
   fixes the H^3 anomaly class (Sector I / Sector III, CONFIRMED).

Declared treatment of s3 (BEFORE computation): a convention flip must be
applied COHERENTLY, i.e. to every occurrence of the convention at once.
For s3 that means both the map iota used to build the U(1)-valued anomaly
class AND the identification H^3(-;U(1)) ~ H^4(-;Z) (Bockstein of
0 -> Z -> R -> U(1) -> 0) conjugate together: conjugation of U(1) lifts to
(-1, -1, conj) on the exponential sequence, so the connecting map picks up
the compensating -1. Concretely the orientation-coherent integral lift is
Phi~ := o * Bock_{Q/Z}(iota_o(u)), o in {+1,-1}. The code verifies BOTH the
coherent lift (basis of the registered verdict) and the naive partial flip
(reported in the table for honesty).

## Pre-recorded expected outputs for the consistency-only arms

These arms carry NO evidential weight; their outputs are derived in advance
and the run only confirms bookkeeping:

- T1 named checks: beta(x cup beta x) = y^2; Phi~ = y^2 up to unit;
  D = +/- y^3 != 0; res c_1(fund) = res c_2(fund) = 0, res c_3(fund) = y^3.
- T4 Kummer table (fundamental rows): res c_3(fund SU(p)) coefficient
  = C(p,3) mod p = 1, 0, 0, 0, 0 for p = 3, 5, 7, 11, 13. Only p = 3 survives.
- T5 parity ladder: H^4(SL(2,7);Z)_(3) = Z/3 and H^6(SL(2,7);Z)_(3) = 0,
  by (i) stable elements over C3 with a MACHINE-VERIFIED inversion chain map
  giving y -> -y (hence +1 on H^4, -1 on H^6), Swan/cyclic-Sylow cited; and
  (ii) an explicit period-4 Dic_3 = Q12 resolution (d^2 = 0 and exactness by
  SNF/HNF), expected H^2 = Z/4, H^3 = 0, H^4 = Z/12, H^5 = 0, H^6 = Z/4,
  3-parts (Z/3, 0) in degrees (4, 6). Routes must agree on (Z/3, 0).
- Rider: pullback by mu_3-inversion on explicit cocycles: +1 on H^4 = <y^2>,
  -1 on H^6 = <y^3> (and -1 on H^2 = <y>, sanity).

## Evidence arms vs consistency arms (strict separation)

- EVIDENCE: E1(a) 230-irrep two-route sweep; E1(b) proof; E2 sign table;
  E3 family theorem.
- CONSISTENCY-ONLY: T1, T4, T5, rider. Pre-recorded outputs above.

## Charge convention declared for E1 (pinned by T1's named check)

Centre charges are taken under z = zeta_3 * I in Z(SU(3)), i.e. the
convention in which the fundamental (1,0) has charge multiset (1,1,1),
giving res c_3(fund) = e_3(1,1,1) y^3 = +y^3 — exactly T1's named check.
The opposite convention negates the dictionary sign; that bit is the E2
Z/2 and is reported there, never silently absorbed.

## Scripts

- b2_step1_su3_dictionary_E1a.py — E1(a), 230 irreps, GT weight multisets,
  route 1 (p_3 / mod-18) vs route 2 (Whitney e_3 of the actual centre-charge
  multiset), integrality, calibration, triality lemma instances.
- b2_step2_newton_proof_E1b.py — E1(b) machine side: symbolic GT sums
  (e_1 = 0, closed p_3), Newton p_3 = 3 e_3 at e_1 = 0, Fermat step,
  integrality by finite residue proof; hand proof written in NOTES.md.
- b2_step3_bar_cochain_T1.py — T1 named checks + rider cocycle checks.
- b2_step4_sign_table_E2.py — the 16-combination sign table, effective
  ambiguity group on D, Phi~ invariance.
- b2_step5_family_theorem_E3.py — E3 theorem certification (Lucas sweep,
  SU(5)/SU(7) instances, free C_p-orbit lemma instances, c_p detection in
  degree 2p, 2p = 6 iff p = 3) + T4 Kummer table.
- b2_step6_parity_ladder_T5.py — T5 both routes on SL(2,7) built fresh.

All exact integer / rational arithmetic (sympy where needed); floats never
used for identities.
