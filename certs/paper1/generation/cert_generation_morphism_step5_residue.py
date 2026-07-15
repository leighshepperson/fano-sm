#!/usr/bin/env python3
"""the morphism suite Step 5 — C-R' internal-arithmetic frame-boundedness.

  (1) L0' trivial (global lift lemma, step 2 + NOTES 2.1): no congruence
      layer; no mod-2 Witten leg (pi_4(SU(5)) = 0).  The only in-program
      residue that could act ambiently is the mod-3 shadow of the cubic.
  (2) Mod-5 centre shadow does NOT factor through anomalies:
      A(10) = 1, A(15) = 9 = 4 (mod 5) at EQUAL 5-ality 2 -- instantiating
      PROVEN the dictionary unit-D3 4d-invisibility on the ambient group.  A contradiction
      here is a program alarm; checked over the whole sample box.
  (3) OPTIONAL UPGRADE (registered, provable) -- residue-transfer lemma:
      A_SU5(R) = Sigma m * d2 * A3^Z(r3) EXACTLY over Z (block embeddings
      preserve the cubic index; hand proof NOTES 2.4), hence
      A_SU5(R) = Sigma m * d2 * A3(res R) (mod 3) with A3 the dictionary unit dictionary
      charge C(dim,3)(p-q) mod 3.  Fresh three-route SU(3) dictionary
      recompute included (closed form / C(dim,3)(a-b) / weight cube sums).
  (4) The C-R' analogue is then NONEMPTY: residue-minimal completion of W'
      under the mod-3 condition alone = mirror 5bar at D = 5, unique --
      matching the generation suite's internal/imported division of labour (C-R: mirror at 5).
"""
import itertools
import sys

from lib_generation_morphism import (ANTIFUND, FUND, Harness, TRIV, a3_int, a3_mod3_b2,
                     a3_weight_route, anomaly, dim_su3, dim_su5,
                     multisets_up_to_dim, restrict_su5)


def fiveality(a):
    return sum(k * ak for k, ak in enumerate(a, start=1)) % 5


def main():
    h = Harness("cert_generation_morphism_step5_residue")

    # ---- (1) L0' trivial / no Witten leg -----------------------------------
    print("  [INFO] Ambient SU(5) has no descent-congruence layer, and "
          "pi_4(SU(5))=0 is the cited classical reason there is no Witten "
          "leg.  These structural inputs are not proved by this finite "
          "residue calculation.")

    # ---- (2) mod-5 shadow does not factor through anomalies ----------------
    h.check("5-ality(10)=2_and_5-ality(15)=2_equal",
            fiveality((0, 1, 0, 0)) == 2 == fiveality((2, 0, 0, 0)))
    h.check("A(10)=1,_A(15)=9==4_mod5_DIFFER_at_equal_5-ality",
            anomaly((0, 1, 0, 0)) % 5 == 1 and
            anomaly((2, 0, 0, 0)) % 5 == 4)
    # program-alarm scan: does A mod 5 factor through 5-ality on the box?
    box = [t for t in itertools.product(range(3), repeat=4)
           if dim_su5(t) <= 300]
    classes = {}
    for t in box:
        classes.setdefault(fiveality(t), set()).add(anomaly(t) % 5)
    factors = all(len(v) == 1 for v in classes.values())
    h.check("mod5_shadow_does_NOT_factor_through_anomalies_(no_alarm)",
            not factors)

    # ---- (3) residue-transfer lemma ----------------------------------------
    # fresh SU(3) dictionary, three routes, colour irreps dim <= 12
    colour = [(a, b) for a in range(4) for b in range(4)
              if dim_su3((a, b)) <= 12]
    ok = all(a3_int(ab) == a3_weight_route(ab) for ab in colour)
    h.check("su3_dictionary_closed_form_==_weight_cube_sums_dim<=12", ok)
    ok = all(a3_int(ab) % 3 == a3_mod3_b2(ab) for ab in colour)
    h.check("su3_dictionary_mod3_==_B2_C(dim,3)(a-b)_dim<=12", ok)

    # exact Z-identity over the sample box (branchings recomputed exactly)
    ok_exact = True
    for t in box:
        lhs = anomaly(t)
        rhs = sum(m * lab[2] * a3_int((lab[0], lab[1]))
                  for lab, m in restrict_su5(t))
        if lhs != rhs:
            ok_exact = False
    h.check(f"transfer_lemma_EXACT_A_SU5(R)=Sum_m*d2*A3Z(r3)_on_all_"
            f"{len(box)}_box_irreps", ok_exact)
    # the registered mod-3 statement follows
    ok_mod3 = True
    for t in box:
        rhs = sum(m * lab[2] * a3_mod3_b2((lab[0], lab[1]))
                  for lab, m in restrict_su5(t)) % 3
        if anomaly(t) % 3 != rhs:
            ok_mod3 = False
    h.check("transfer_lemma_mod3_A_SU5(R)=Sum_m*d2*A3(resR)_mod3_box", ok_mod3)

    # ---- (4) residue-minimal completion ------------------------------------
    universe = [TRIV, FUND, ANTIFUND]
    items = [(a, dim_su5(a)) for a in universe]
    nodes = [n for n in multisets_up_to_dim(items, 5) if n]
    sols = {}
    for node in nodes:
        X = [items[i][0] for i in node]
        D = sum(items[i][1] for i in node)
        if (anomaly(FUND) + sum(anomaly(a) for a in X)) % 3 == 0:
            sols.setdefault(D, []).append(tuple(sorted(X)))
    h.check("residue_minimal_completion_min_D_=_5", min(sols) == 5)
    h.check("residue_minimal_completion_unique_=_mirror_5bar",
            sols[min(sols)] == [(ANTIFUND,)])
    print("  [INFO] The computed unique mod-3 completion is the mirror "
          "5bar at D=5.  Its agreement with Paper I's C-R control is a "
          "cross-certificate comparison, not an additional local check.")

    # FIXED WORDING record (verbatim, registered):
    print("  [record] 'in the ambient frame the program's proven residue "
          "layer (mu3 dictionary + mu2 Witten) contributes nothing to the "
          "forcing beyond the anchor and the frame; the forcing engine is "
          "one imported classical functional; the anchor demand itself is "
          "frame-stable (A(W') = +/-1 != 0)'")
    h.check("fixed_wording_recorded_and_instantiated_A(W')=+1",
            anomaly(FUND) == 1 and anomaly(ANTIFUND) == -1)

    sys.exit(h.finish())


if __name__ == "__main__":
    main()
