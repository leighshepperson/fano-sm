# B4 — mckay-bratteli-hub-augmentation: execution registration

Written BEFORE any computation (2026-07-11). The binding statement /
final_test / success / refute are the B4 entry of `synthesis/slate.json`,
verbatim; this file only (1) splits them into per-subclaim pass/fail lines
as the final_test demands ("Register primary (a)-(d) and secondary S2 leg
with separate criteria"), and (2) pins the operational interpretations that
the entry leaves to the executor, FIXED NOW so no post-hoc choice occurs.
LEDGER.md registration is the orchestrator's; this file is the in-directory
copy (execution rules forbid this agent writing outside `bridges/b4/`).

## Binding inputs (verbatim from slate.json B4)

- Node/edge rule PRE-FIXED verbatim: nodes = Irr(SL2(F3)) individually PLUS
  one external node [3] = the chi/chi-bar ORBIT {3, 3bar} of SL(2,7) colour
  triplets (well-defined only if Res(3) = Res(3bar) — named precondition);
  internal edges a_ij = <rho_i tensor V2, rho_j> (McKay); external edges
  e_i = <Res 3, rho_i> (Bratteli); no variants post hoc.
- Scope: IV<->I diagram-level bridge only; NO claim on chi_T = f*Phi_3^2;
  Sector II not bridged; weak-sector mu_3 never identified with Singer
  colour mu_3.

## Primary subclaims and their criteria

(a) McKay(SL2(F3), V2) = E6^(1); hub = the unique 3-dim irrep rho3;
    marks = dims; **identical for all three faithful V2 (mu_3-twist
    orbit)**. PASS: 7-node graph iso to E6^(1) exactly, hub = rho3, the
    GCM nullvector proportional to the dimension vector, and the three
    adjacency matrices (one per faithful 2-dim W) identical. FAIL: any part
    false — recorded per-part (the three-V2 clause is evaluated separately
    from the E6^(1)/hub/marks clause so a partial kill is visible).
(b) Exactly the two chi(-I) = +3 triplet pullbacks of SL(2,7) restrict
    irreducibly; Res(3) = Res(3bar) = rho3 as exact characters (precondition
    for the external node). PASS: <Res W, Res W>_H computed for ALL 10
    nontrivial W in Irr(SL(2,7)); = 1 exactly for the two triplets; exact
    character equality Res3 = Res3bar = chi_rho3 in Q(zeta_12). FAIL: any
    other W restricting irreducibly, either triplet reducible, or
    Res(3) != Res(3bar). Dimension-forcing recorded: dim W > 3 forces
    reducibility (max dim Irr(SL2(F3)) = 3); content = 1 bit + bookkeeping.
(c) Full 7-component edge vector e = delta_hub; assembled 8-node GCM
    isomorphic to H5.3's T by exact 8!-search, pendant -> pendant; 3bar
    variant identical. PASS/FAIL as stated.
(d) Twist permutations (tensor by chi, chibar) = the two arm 3-cycles fixing
    hub AND pendant (via the exact character identity rho3 tensor chi =
    rho3); Galois flip as class power-map for BOTH k in {5, 11}, same node
    involution; Aut(T) recomputed fresh by 8!-enumeration; <twists, flip> =
    Aut(T) = S3 fixing pendant; H5.3's pre-registered fold rule (orbits
    independent; a^fold_IJ = sum_{j in J} a_ij, well-definedness over
    representatives checked — imported verbatim from
    investigations/inv5_folding/h5_3_hub_folding.py) applied to the
    twist-C3 orbits and the full-S3 orbits (same partition required), both
    yielding P = [[2,-1,0,0],[-1,2,-1,0],[0,-3,2,-1],[0,0,-1,2]] exactly
    under the canonical labelling (tips=linear chars, mids=2-dims, hub=rho3,
    extra=external). PASS/FAIL as stated.

Both duality S4 classes: the two SL(2,7)-conjugacy classes of SL2(F3)
subgroups (= even halves of the two 2.S4 normalizer classes covering the two
PSL(2,7) S4 classes). The ENTIRE pipeline runs on one representative of
each; all reported canonical outputs must be identical. Canonical node
order pinned now: [triv, chi, chibar, V2, V2', V2'', rho3, ext] with
V2 = the unique FS-indicator −1 (symplectic) 2-dim, V2' = V2⊗chi,
V2'' = V2⊗chibar, and {chi, chibar} ordered by the declared convention bit;
every reported matrix must be invariant under the simultaneous
chi<->chibar, V2'<->V2'' swap (making outputs bit-independent), and this
invariance is itself a named check.

## Secondary S2 leg criteria

(i)  N := N_{2G}(SL2(F3)): |N| = 48, N/H = C2, unique involution (binary
     octahedral profile; order-profile (1,9,8,6) for N/±1 + trivial centre +
     faithful S3 = Nbar/V4 action on V4\{1} recorded); conjugation-induced
     node permutation on the 8-node graph = the Galois flip exactly,
     node-by-node, for EVERY element of N \ H.
(ii) Enumerate all 6 bijections V4\{1} -> arms. Interpretation pinned NOW
     (before computation), since "the homomorphism sending transposition
     classes to the flip and 3-cycle classes to twist rotations" does not
     name a unique map (no homomorphism sends all three transposition
     cosets to the single flip f):
     - I1 (diagnostic): for each bijection b, the transported iso psi_b
       must send transposition cosets to flip-type elements and 3-cycle
       cosets to twist rotations. (Expected vacuously true for all 6;
       recorded, carries no evidential weight.)
     - I2 (diagnostic, the UNCORRECTED mechanism): equivariance demanding
       b(s.x) = f(b(x)) for ALL odd cosets s simultaneously (psi non-
       homomorphic). Expected count 0 — documents WHY conjugation alone
       cannot produce the S3 (it factors through S4/A4).
     - I3 (the registered check): pin psi on A4/V4 by the canonical iso
       A4/V4 = H^ab (= H/Q8) followed by the duality pairing to the twist
       group Hom(H^ab, C*) fixed by the declared chi/chi-bar bit
       (beta(w,w) = zeta_3 vs zeta_3^2 — generator-independent, exactly one
       bit); psi on odd cosets: each of the 3 homomorphic extensions
       (which transposition coset |-> the conjugation-realized flip f).
       PASS for (ii): for EVERY pinned extension, EXACTLY ONE of the 6
       bijections is equivariant (existence; uniqueness = Z(S3) = 1
       torsor argument, as the entry's own parenthetical states), and the
       6 resulting (psi, b) pairs form a single orbit under
       {chi-bit} x {inner S3-conjugation}. The residual base-point (inner /
       twist-C3) ambiguity of the POINTWISE pairing V4\{1} <-> arms is
       reported honestly; whether it constitutes an "undocumented choice"
       is adjudicated as follows, fixed now: the abstract identification
       S4/V4 = Aut(T) up to simultaneous conjugation needs no choice beyond
       the bit (PASS-compatible); the pointwise anchoring is exactly the
       deck-tower ingredient of (iv) and inherits its BLOCKED state if (iv)
       is BLOCKED.
(iii) Semidirect relation: flip o twist o flip = twist^{-1} as node
     permutations; odd cosets invert the 3-cycle cosets in Nbar/V4;
     fold-compatibility: every element of <twists, flip> preserves each
     fold cell setwise, and the fold partitions (twist-C3 vs full S3)
     coincide.
(iv) Deck-tower realization (S4/V4 acting on the conductor-plane 3-set)
     matched against cert_7_1's conductor plane, or recorded BLOCKED with
     the named ingredient: "registered derivation of the S4/V4-action on
     the conductor-plane 3-set". Timeboxed pre-scan (cert_7_1 + companion
     repo grep) found the conductor plane (an F_3-plane: pullback 2-plane +
     tau) but NO derivation of any S4/V4-action on a 3-set attached to it;
     unless the computation surfaces one in-session, (iv) is BLOCKED.

## Method pins (fixed before computation)

- Fresh code; SL(2,7) built directly as 2x2 matrices over F_7 with det 1
  (336 elements), pure integer arithmetic.
- Character tables of SL(2,7) (11 classes) and of each SL2(F3) (7 classes)
  by Dixon–Schneider mod p = 337 (337 prime, 337 ≡ 1 mod 168 = exp SL(2,7),
  hence also ≡ 1 mod 12 = exp SL2(F3)). Integrality-bound exactness
  argument (written into each cert): every target quantity — multiplicity,
  inner product, adjacency entry, eigenvalue multiplicity — is a rational
  integer m with a priori bound 0 <= m <= 64 < 337, computed in F_337 as
  the image of the true value under a fixed ring homomorphism
  Z[zeta_168] -> F_337 (zeta_168 |-> e^2 for a fixed generator e of
  F_337^x); the residue therefore determines m exactly.
- Cyclotomic cross-check (mandated as optional; executed): exact Q(zeta_12)
  arithmetic (basis 1, z, z^2, z^3; z^4 = z^2 - 1) for all 7 H-characters
  and all Res-values (H-element orders divide 12), obtained by the Dixon
  eigenvalue-multiplicity lift from the mod-337 table; exact orthogonality
  verified; exact values must reduce back to the mod-337 table; ALL
  headline identities ((a) adjacency, (b) restriction norms and character
  equalities, (c) edge vector, (d) twist/flip identities) are computed in
  BOTH arithmetics and must agree.
- Honest-death discipline: any registered expectation that fails is
  recorded FAIL with the exact computed values; bounded searches that
  exhaust go BLOCKED with the ingredient named; no post-hoc criterion
  edits. Post-hoc observations go to the exploratory quarantine section of
  NOTES.md.
