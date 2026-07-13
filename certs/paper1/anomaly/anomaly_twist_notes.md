# W2-a primary — NOTES (twisted-structure completion, re-posed L-nuR)

Registration: `prize/registrations_wave2.md` section **W2-a** (binding,
adjudicated; the original 'add the mod-16 condition and rerun' wording
stays REJECTED). Gate: **P1 CONFIRMED** (twin 61/61) + PROVEN — open.
Paper spine verified at pinned commit
`8fd2042f61c3bc0a95b4db291e84a843b392f97d`.
Python: the lab virtualenv python (sympy 1.14). Exact arithmetic only.

Primary scripts (each prints named [PASS]/[FAIL] + ALL_CHECKS_PASSED):

| script | checks |
|---|---|
| w2a_step1_gate_universe.py | 11/11 |
| w2a_step2_lt1.py | 10/10 |
| w2a_step3_lt2.py | 5/5 |
| w2a_step4_conditions.py | 20/20 |
| w2a_step5_ct0.py | 4/4 |
| w2a_step6_headline.py | 26/26 |
| w2a_step7_cells.py | 4/4 |
| **total (w2a_run_all.py)** | **80/80, 0 failed** |

Canonical node table for the twin diff: `w2a_step6_nodes.txt` (832 nodes,
D <= 12, declared stage order). Session probe scripts archived under
`design-sanity/` (zero prediction credit).

## Per-clause outcomes

### GATE + spine + universe — PASS
P1 CONFIRMED/PROVEN in the LEDGER status board (void-clause not
triggered); paper repo HEAD = pinned 8fd2042 exactly. Fresh engine node
censuses 346 / 832 match the P1 engine node-for-node. **Registered point
prediction reproduced: decorated universe census at D <= 12 = 45,754** —
this pins the census convention: per-member-slot q in {1,3} assignments
(sum of 2^(#slots) over shape nodes); the anchor's two slots are not
counted, consistent with the canonical anchor twist below.

**DISCLOSURE DEVIATION (recorded):** the registration describes
`twist_feasibility.py` as archived under the investigation's
design-sanity/; it is ABSENT on disk. Recorded exactly; zero effect on
this primary (all computations fresh); confirmation weight rests on the
blind twin + fresh transcription per the registration's own anti-smuggle
clause.

### L-T1 (internal-weld exhaustion) — PROVEN-grade (hand + cert), PASS

**Hand proof.** (1) Central elements of G = S(U(3)xU(2)) are
(alpha I3, beta I2) with alpha^3 beta^2 = 1 (they must centralise the
SU(3) x SU(2) blocks, hence are block-scalar). Order 2 forces
alpha^2 = beta^2 = 1 and alpha^3 beta^2 = 1, so alpha = alpha^3 = 1 and
beta = +-1: the unique nontrivial order-2 central element is (I3, -I2),
which acts +1 on U and -1 on H — not -1 on all of W. In the cover
SU(3)xSU(2)xU(1), Z(SU(3)) = mu3 has odd order, so order-2 central
elements are (I3, s I2, t), s,t = +-1; such an element acts on a member
(a,b,d2,y) by s^{ptilde} t^{y}; on U (ptilde = 0, y = 2) every one of
them acts by t^2 = +1 — none acts -1 on all of W. (2) The mu6
descent-kernel generator is c = (z^-2 I3, z^3 I2, z), z = e^{i pi/3}
(cert_5_3_forcing), so c^3 = (I3, -I2, -1); it acts on (a,b,d2,y) by
(-1)^{ptilde + y}; the printed congruence y = 2t - 3 ptilde (mod 6)
gives y = ptilde (mod 2), hence c^3 acts as **+1 on all of Irr(G)**
(it lies in the descent kernel — the congruence is exactly its
triviality). QED. Cert: symbolic + exhaustive band (all shapes
dim <= 12, four congruent lifts each).

**COROLLARY (registered verbatim, printed by the cert):** the
'Spin-Z~6-internal' clause is terminally VACUOUS (4 does not divide 6;
mu6 has no Z4 subgroup — element orders in mu6 are {1,2,3,6}; the name
itself is a same-number trap), the twist is an IMPORT, and the canonical
charge assignment is the SO(10)/SU(5) charge X = 5(B-L) - 4Y mod 4 —
entangling this follow-up with the W2-b ambient frame (disclosed now,
not discovered later). Computed exactly: X(d^c) = X(L) = -3 = 1 mod 4,
so the **anchor W carries the canonical twist q_W = (1,1)** (Xi-orbit
{(1,1) ~ (3,3)}); on the full 16 the X-charges are (1,1,1,-3,-3,5), all
= 1 mod 4.

### L-T2 (parity collapse) — PROVEN-grade (hand + cert), PASS

**Hand proof.** The Z16 leg's per-state contribution is eps(q) = +-1 for
q in {1,3} (GEM generator normalisation; eps(3) = -eps(1) is forced by
mass pairing, below), an odd residue; hence nu(content) = total state
count (mod 2), independent of the decoration, of y, and of every other
leg. The P1 winner W u X_P1 has 15 states, odd, so nu is odd and
nu != 0 mod 16 for every decoration under both indicator conventions
(cert: exhaustive over 2^5 x 2). Since W contributes 5 states (odd),
any twisted completion X must have D(X) odd. QED. **This kill uses only
the Z16 leg, so it is valid for the full twisted list regardless of the
B1 cap.** Pipeline corollary: the whole D = 10 and D = 12 bands die by
parity — including the P1 winner at D = 10.

### STIPULATION CELL — executed as fixed; cell table recorded (step 7)
Chosen cell: per-member q in {1,3}; chirality = no (G x Z4)-invariant
bilinear (conjugate pair admissible iff q + q' != 0 mod 4 — the
mechanism that re-admits the singlet: the nu-nu bilinear carries
Z4-charge 2); EXISTS-q quantifier; anchor twist canonical (1,1) per the
L-T1 corollary. The other three cells, computed exactly
(registered parenthetical "headline unposable / false / plural"):

| cell | computed outcome |
|---|---|
| FORALL-q reading | UNPOSABLE — admissible set empty at every D <= 12 (a q-flip moves nu by 2 dim; only the two dim-8 singleton nodes are flip-invariant and both die on su3cube, and carry nu = 5 mod 8 regardless) |
| (G)-only chirality, EXISTS q | FALSE — the registered winner is predicate-excluded a priori ((1,1)_0 is real); the whole D = 11 band is exactly empty (every survivor family pins Ubar or Hbar against the anchor); min > 12 in-band |
| one GLOBAL q (no per-member labels) | PLURAL — the predicate never binds (all bilinears carry Z4-charge 2) and nu = 5 + D = 0 mod 16 at D = 11, so all 7 integer-layer-solvable D=11 nodes tie |

The original L-nuR wording fixed none of the three stipulations — trebly
ill-posed, exactly as adjudicated.

### CONDITIONS: fresh transcription — PASS; **B1 fires as anticipated**

Fresh transcription (papers fetched and read this session; the results
are numbered tables/equations, not theorems):

- **Wan-Wang arXiv:1910.14668, Sec. 3.4** (exactly the frame's global
  form, written by them as Spin x_{Z2} Z4 x S(U(3)xU(2))):
  **Table 15**: Omega_5 = Z2^2 x Z4 x Z16 with bordism invariants
  a c2(U(3)), a c2(U(2)), c1(U(3))^2 eta', eta(PD(a));
  **Table 16**: TP_5 = Z^5 x Z2^2 x Z4 x Z16 (Z^5 = the five
  perturbative terms = P1's integer layer, unchanged).
- **Sec. 3.1 Tables 9/10** (q=1 comparison): Omega_5 = Z2 x Z4^2 x Z16;
  Table 9 caption: "The Witten anomaly c2(SU(2)) eta-tilde appears in
  c2(SU(2)) eta' as the normal subgroup Z2 of Z4."
  **Appendix C**: for q = 2,6 the SU(2) leg degrades to the Z2 class
  c2(U(2)) a. **FATE OF THE WITTEN MOD-2 LEG on the twisted /Z6 form:**
  it survives exactly as a c2(U(2)) mod 2 — as a FUNCTIONAL identical to
  P1's wittenbit (certified: twoT2(d) mod 2 = [d = 2 mod 4], d <= 100),
  but now a genuine independent torsion condition (on untwisted SM6 it
  was absorbed; Sec. 2.4 Tables 7/8: Omega_5^{Spin x SM6} = 0, which
  also reconfirms P1's completeness citation).
- **Wang arXiv:2006.16996 Sec. 4.2** (per-irrep reductions):
  4.2.6 eta(PD(a)) counts left Weyls mod 16 (SM generation: 15 = -1);
  4.2.3 a c2(SU(3)) counts colour fundamentals mod 2 (general irrep:
  instanton zero-mode weight 2T3(a,b) d2, the same generalisation as
  Witten's anomaly to higher isospin per 4.2.1);
  4.2.2 a c2(U(2)) counts SU(2) doublets mod 2 (general: dim3 twoT2(d2));
  4.2.4 c1(U(1))^2 eta' counts sum of (U(1) charge)^2 mod 4 — **for the
  q = 1 global form only**.
- **GEM arXiv:1808.00009**: Omega_5^{Spin x_{Z2} Z4} = Z16 (charge-1
  Weyl = generator) — the mod-16 nu_R statement is theirs (with Hsieh,
  Tachikawa-Yonekura, Davighi et al): ZERO prediction credit.

**B1 DECISION (the registration's own contingency, executed):** the
published tables DO cover the /Z6 quotient and DO reduce to per-irrep
functionals for the Z16 + Z2 + Z2 legs; the /Z6-form Z4 leg
c1(U(3))^2 eta' has **no published per-irrep reduction**, and the
published q=1 functional does not constrain it — the pullback of
c1(U(3)) along the covering circle z -> (z^2 I3, z^-3 I2) is
6 c1(U(1)), and 36 = 0 mod 4 (certified). Therefore: **run under the
explicitly declared pinned-partial-list cap.**
PINNED: L0 + integer Z^5 + T1 (Z16: sum eps(q) dim3 d2 mod 16) +
T2 (Z2: sum 2T3 d2 mod 2) + T3 (Z2: sum dim3 twoT2 mod 2).
**UNPINNED / NAMED MISSING INGREDIENT: the per-irrep evaluation of
c1(U(3))^2 eta' in TP_5(Spin x_{Z2} Z4 x S(U(3)xU(2))) on the /Z6
global form** — a twisted-bordism/eta computation on w2 = a^2
generators carrying correlated fractional U(3)/U(2) fluxes. Never a
partial layer sold as forcing: every kill below used pinned legs only
(full-list-valid); every at-minimum survival is graded T4-PENDING.
A CANDIDATE functional (recorded, NOT pinned) is implemented for the
sensitivity report: eps(q) x (sum of squared minimal-circle charges
w_s = (2p+q_dyn)/3 + m/2 + y/6) mod 4; its well-definedness on exactly
Irr(G) (integrality of every w_s = the descent congruence) is certified,
and it obeys mass-pairing covariance and the SO(10) benchmark.

**B2 RESOLUTION — no hard abort.** eps(3) = -eps(1) is FORCED by
mass-pairing covariance ((R,q) + (Rbar,4-q) admits an invariant mass, so
its total class vanishes; certified on the whole band, mod 16/2/2/4).
The global sign is the single indicator convention bit (= the Xi
q -> 4-q extension); every condition is certified invariant under the
flip. GEM and JW normalisations agree — sources do not conflict.

**BENCHMARKS (before any band run; hard abort armed, not triggered):**
1 generation without nu_R -> nu = 15 (conv A) / 1 (conv B), nonzero;
with nu_R -> 0; 16 copies of a q=1 Weyl -> 0; JW (4.23)/(4.25) doublet
count 4 = 0 mod 2; JW (4.26) colour count = 0 mod 2; JW (4.28)
sum dim y^2 = 120 = 0 mod 4; candidate-T4 = 0 on generation + nu_R;
anchor vector (1,2,-3,-30,0,1) recomputed.

### C-T0 (twist-trivial control) — PASS exactly; hard abort not triggered
Fresh engine (no code shared with p1_lib) in P1 mode reproduces P1's
exact terminal state on all 832 nodes: node-by-node stage match against
`p1_step3_nodes.txt` and `p1_step4_nodes.txt`, SOLVED solution multisets
literal, registered kill census (297/31/0/4/13/1) reproduced.

### HEADLINE — branch (i) fires IN THE B1-CAPPED FORM; branch (ii) does NOT fire

Stage census (declared order; 832 nodes): kill-a-su3cube 719,
kill-a-witten(T3) 72, kill-a-T2colour 0, kill-a-congruence 0,
kill-p-Z16parity 24, kill-b-linear 4, kill-q-Z16 2, kill-f-Z16uniform 3,
kill-c-family-empty 1 (Pell certificate), FAMILY-SURVIVES-PINNED 5,
SURVIVES-PINNED 2. (Notable: the new colour leg T2 and the congruence
never kill in-band; every kill is full-list-valid.)

- **min D = 11 — EXACT and FULL-LIST-VALID.** Every node at D <= 10 is
  dead under pinned legs + integer layer alone (kills survive any
  completion of the condition list); D = 12 dies wholesale by Z16
  parity; the D = 11 band is nonempty (the winner passes the complete
  list via the SO(10)/SU(5) import). **Zero UNDECIDED below the
  minimum.** No twist-protected completion at odd D < 11 survives —
  branch (ii) does not fire.
- **The winner.** The node {(1,1),(1,1),(3bar,2),(3,1)} has exactly one
  exact solution, the registered X = {(3bar,2)_1, (3,1)_-4, (1,1)_6,
  (1,1)_0}; W u X = 16 Weyl states; **EXTERIOR IDENTITY SUBTRACTION-FREE:
  W u X = Lambda^odd W literally, with det W = (1,1)_0 the restored
  slot.** Winning twist orbits under the pinned list (slots nu, e^c, Q,
  u^c): **(1,1,1,1)** — the canonical SO(10)-spinor assignment, which
  passes the COMPLETE twisted list by the imported anomaly-freeness of
  the 16 (Wan-Wang (3.2) embedding chain; Wang-Wen-Witten; GEM) — and
  **(3,3,3,1)** — an exotic orbit, T4-pending (it also passes the
  candidate functional: 0 mod 4). Xi maps each orbit to its global
  4-q flip.
- **Plurality at the minimum (uniqueness = secondary claim, plurality
  allowed and recorded).** Seven D=11 nodes survive the pinned list:
  the winner node; {(1,1),(1,2)_3,(1,5)_0,(3bar,1)_-2} (exact, all-q-1
  only, candidate-T4 = 2); and five infinite y-families (each with
  explicit exact witnesses): the L0-repaired mirror {(1,1)x6,(1,2),
  (3bar,1)}, {(1,1)x3,(1,2),(1,3),(3bar,1)}, {(1,1)x2,(1,2)x3,(3bar,1)},
  and the two SINGLET-FREE families {(1,2),(1,3),(1,3),(3bar,1)} and
  {(1,2),(3bar,1),(3bar,1),(3,1)}. All non-winner survivors are
  **T4-PENDING** (named B1 ingredient).
- **The 'odd-twist G-singlet is FORCED' sentence is T4-PENDING and may
  NOT be recorded as forced under the cap** ("never a partial layer sold
  as forcing"): the two singlet-free families survive the pinned list,
  and members of both even pass the candidate functional (candidate-T4
  values {0,2} across their members). What IS exact: the canonical
  minimal completion (the winner) exists, is full-list-consistent, and
  contains the odd-twist G-singlet; min D = 11 is exact.
- **Capped recorded sentence (nothing stronger permitted):** "Under the
  imported twisted structure, min D = 11 with the 16-state SO(10)-spinor
  shape W u X = Lambda^odd W as the canonical full-list-certified
  minimizer; whether the odd-twist G-singlet is forced across ALL
  minimizers, and whether the winner is unique, awaits the named
  missing twisted-bordism ingredient (the /Z6 Z4-leg per-irrep
  functional)." NEVER 'the frame forces nu_R'.
- **kill-c-family-empty (a nice exact by-product).** The bounded witness
  search exhausted on exactly one node, {(1,1),(1,1),(1,2),(1,4),
  (3bar,1)} at D=11; its family was then decided EXACTLY: the cubic
  reduces to T^2 = 36(81 m^2 + 56 m + 9), i.e.
  (162m+56)^2 - (18V)^2 = 220; the finite divisor-pair enumeration of
  220 gives m = 0 only, whose singlet hypercharges {33,15} violate L0 —
  the family has NO integer solutions at all (an integer-layer kill,
  full-list-valid; no BLOCKED-at-node).

### Pre-named threats — adjudicated exactly (killed or recorded, never silenced)
- **D=5 twisted mirror W u Wbar: DEAD, and dies ONLY via equal-odd-charge
  Z16 addition, exactly as registered.** It passes the entire integer
  layer and T2/T3; weakened chirality against the canonical anchor twist
  forces EQUAL odd charges on both mirror pairs (only qs = (1,1)
  survives chirality); the Z16 class then ADDS: nu = 10 (conv A) /
  6 (conv B), nonzero under both indicator conventions.
- **D=11 'Z4-protected mirror' AS WRITTEN — Wbar + {(1,1)_{+-1},
  (1,1)_{+-2},(1,1)_{+-3}}: killed by L0 membership** (every such
  singlet has y != 0 mod 6 — the descent congruence, the mildest
  registered condition). Killed, not silenced.
- **Its L0-compatible repair (y = +-6,+-12,+-18): NOT killed at pinned
  level** — the node {(1,1)x6,(1,2),(3bar,1)} survives the pinned legs
  with the all-equal-q decoration (nu = 16 = 0), and the exact instance
  y = (+-6,+-12,+-18) even passes the candidate T4 (value 0 mod 4).
  RECORDED EXACTLY: for the repaired mirror the registered conditions do
  not do the killing; its fate is T4-pending. (This is a deviation from
  the registration's expectation that the registered conditions kill the
  D=11 threat; the as-written threat dies on L0, the repair does not die
  at pinned level. Recorded loudly, not absorbed.)

### Controls — PASS
C-T0 exact (above); benchmarks pass before the band run under both
conventions; **Xi-audit extended by q -> 4-q**: the full flipped rerun
(anchor Wbar, twist (3,3), negated targets) matches stage-by-stage on
all 832 nodes, with flipped survivor sets equal to the Xi-images.

### SAME-NUMBER GUARDS (registered verbatim; printed by step 6)
16 = 15+1 is imported and proves nothing about the frame; the frame's
proven 2-layer is mod-2 torsion, invisible at depth 2^4 — success may
NOT be spun as the frame predicting 16; the D=11 numerical collision
with the C-b colour-blind exotic is meaningless; Witten-mod-2 vs Z16
2-primary conflation forbidden; no generation counting, no '3 nu_R' —
the generation blind spot stays intact; at G-level 'nu_R' means only
'odd-twist G-singlet' (indistinguishable from a sterile singlet without
the imported label).

### DISCLOSURE (registered verbatim; printed by step 7)
mod-16-forces-nu_R is published textbook material
(Garcia-Etxebarria-Montero 2018; Hsieh; Tachikawa-Yonekura; Davighi et
al) — ZERO prediction credit; the only novel content is universe-wide
minimal-uniqueness inside the frame's Irr(G). Per the anti-smuggle
precedent, confirmation weight rests on the blind twin + a FRESH
transcription of the imported condition list (this primary's
transcription is fresh; the twin must do its own).

## Terminal state (primary)

- Pre-lemmas L-T1, L-T2: hand + cert, PASS (PROVEN-grade pending twin).
- Benchmarks + C-T0: PASS (hard aborts armed, never triggered).
- B2: resolved, no source conflict.
- B1: **fires exactly as the registration anticipated** — executed as
  the declared pinned-partial-list cap; missing ingredient NAMED (the
  /Z6-form Z4-leg per-irrep functional).
- Headline: **branch (i) fires in the capped form** — min D = 11 exact
  and full-list-valid; the registered winner is the canonical
  full-list-certified minimizer with the singlet restored
  (Lambda^odd W subtraction-free); branch (ii) does NOT fire; zero
  UNDECIDED below minimum; **uniqueness and the singlet-forcing sentence
  are BLOCKED at the minimum via B1** (T4-pending survivor families
  named, two singlet-free).
- Grade: **MIXED** — capped-positive layer COMPUTED (promotion to
  CONFIRMED rests on the blind twin per protocol); full-forcing clause
  BLOCKED(B1) with the ingredient named.

## Quarantine-worthy leads (marked as such; no promotion without registration)

1. **(QUARANTINE) The T4 discriminator pair.** The two candidate
   Z4-functionals genuinely disagree on canonical content: on the
   singlet-free survivor instance X = {(1,2)_3,(3bar,1)_-2 x2,(3,1)_2}
   the minimal-circle candidate gives 2 mod 4 (kill) while the coarse
   q=1-form functional gives sum dim y^2 = 84 = 0 mod 4 (pass). The
   missing-ingredient computation (c1(U(3))^2 eta' per-irrep on the /Z6
   form) is therefore DECIDABLE-BY-EXPERIMENT against these instances
   and would settle, in one stroke: winner uniqueness, the
   singlet-forcing sentence, and the exotic winner orbit (3,3,3,1).
   Sharp, self-contained target for a future registration.
2. **(QUARANTINE) The exotic twist orbit.** The winner admits exactly
   two pinned-passing orbits: canonical (1,1,1,1) and exotic (3,3,3,1)
   (= flip of Q, e^c, nu against u^c). Both pass the candidate T4. If
   the true Z4 leg kills the exotic orbit, the SO(10)-spinor assignment
   is forced as the unique twist — a clean 'the twist labels are
   rigid' statement. If not, the twisted frame admits a non-SO(10)
   charge assignment on generation-shaped matter — either way
   informative.
3. **(QUARANTINE) Pell-certificate technique.** Family emptiness by
   reduction of the residual cubic to a finite factorization
   ((162m+56)^2 - (18V)^2 = 220) decided a rank-2 node exactly where
   bounded search exhausted; reusable wherever two moving singlets ride
   a one-parameter line.
4. Bookkeeping facts worth the twin's attention: kill-a-T2colour = 0
   and kill-a-congruence = 0 in-band (the new colour leg and L0 never
   kill at shape level at D <= 12); the entire D = 12 band dies by
   parity alone.
