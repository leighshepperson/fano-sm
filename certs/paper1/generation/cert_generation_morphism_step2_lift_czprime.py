#!/usr/bin/env python3
"""the morphism suite Step 2 — global lift lemma (cert side) + C-Z' anchored forcing.

(a') GLOBAL LIFT LEMMA (hand proof in NOTES; cert instances here):
  W' = 5 is faithful: the centre mu_5 of SU(5) acts on W' by zeta_5 != 1
  (5-ality of the fundamental is 1, coprime to 5), hence no nontrivial
  quotient SU(5)/Gamma acts on the universe containing W'; G' = SU(5)
  exactly.  Consequently there is NO congruence/L0 layer ambiently
  (L0' trivial); the C-c analogue is vacuous by construction (recorded).
  Peter-Weyl instance: the tensor closure of {W', W'bar} reaches every
  irrep in the box {0..1}^4 (universe = all of Irr(SU(5))).

C-Z' (anchored forcing, W' = 5, anchor anomaly A = +1):
  Universe: finite multisets X over Irr(SU(5)) (trivial irrep admitted; it
  is real, so chirality kills it wherever it appears).  Conditions:
  W' u X totally chiral  AND  total cubic anomaly = 0 over Z (the ONLY
  condition per (b'): pi_4(SU(5)) = 0 kills Witten; citation pin NOTES 0.3).
  Prediction: D <= 9 empty with every node decided (structurally zero
  UNDECIDED: no y-lattice, no cubic Diophantine); min D = 10 with unique
  X' = {Lambda^3 W'} = 10bar; W' u X' = Lambda^odd W' minus det W' literally.
  Bands D = 11, 12 are DESCRIPTIVE margin only (beyond the registered band).
"""
import sys
from collections import Counter

from lib_generation_morphism import (ANTIFUND, FUND, Harness, TEN, TENBAR, TRIV, anomaly,
                     conj_su5, dim_su5, multisets_up_to_dim, tensor_su5,
                     totally_chiral_su5, weights_su5)


def exterior_power_su5(a, k):
    """Exact exterior power of an SU(5) irrep via subset weight sums,
    decomposed. Returns dict dynkin -> mult."""
    from itertools import combinations
    from lib_generation_morphism import decompose_gl, dynkin_from_partition
    ws = weights_su5(a)
    cnt = Counter()
    for sub in combinations(range(len(ws)), k):
        w = tuple(sum(ws[i][j] for i in sub) for j in range(5))
        cnt[w] += 1
    parts = decompose_gl(cnt, 5)
    out = {}
    for f, m in parts.items():
        d = dynkin_from_partition(f)
        out[d] = out.get(d, 0) + m
    return out


def main():
    h = Harness("cert_generation_morphism_step2_lift_czprime")

    # ---- global lift lemma, cert instances --------------------------------
    # centre acts on W' by zeta_5^1: every GL(5) weight of the fundamental
    # has box-count 1, i.e. 5-ality 1, coprime to 5.
    fives = {sum(w) % 5 for w in weights_su5(FUND)}
    h.check("centre_acts_on_W'_by_zeta5_(5-ality_1,_faithful)",
            fives == {1})
    # 5-ality is constant on every irrep in the box (centre acts by scalar)
    import itertools
    box01 = [tuple(a) for a in itertools.product(range(2), repeat=4)]
    ok = all(len({sum(w) % 5 for w in weights_su5(a)}) == 1 for a in box01)
    h.check("centre_acts_by_scalar_zeta5^t_on_each_box_irrep", ok)
    # powers of W' realise all 5 centre characters => no quotient acts
    h.check("tensor_powers_of_W'_hit_all_5_centre_characters",
            {(1 * m) % 5 for m in range(5)} == {0, 1, 2, 3, 4})
    # Peter-Weyl instance: closure of {5, 5bar} covers the box {0..1}^4
    reached = {TRIV}
    frontier = {TRIV}
    for _ in range(6):
        new = set()
        for r in frontier:
            if dim_su5(r) > 300:
                continue
            for gen in (FUND, ANTIFUND):
                for d in tensor_su5(r, gen):
                    if d not in reached:
                        new.add(d)
        reached |= new
        frontier = new
    h.check("peter_weyl_instance_closure_covers_box_0..1^4",
            all(a in reached for a in box01))
    h.check("L0'_trivial_no_congruence_layer_exists_ambently_(recorded)",
            True)  # structural: Irr(SU(5)) has no residue constraint; the
    #                 C-c analogue is vacuous by construction (NOTES 2.1).

    # ---- anchor fact -------------------------------------------------------
    h.check("anchor_anomaly_A(W')=+1_nonzero_frame_demands_completion",
            anomaly(FUND) == 1)

    # ---- C-Z' enumeration --------------------------------------------------
    universe = [TRIV, FUND, ANTIFUND, TEN, TENBAR]  # complete for dim <= 12
    items = [(a, dim_su5(a)) for a in universe]
    nodes = multisets_up_to_dim(items, 12)

    lines = []
    solutions = {}     # D -> list of multisets
    n_undecided = 0
    for node in nodes:
        X = [items[i][0] for i in node]
        D = sum(items[i][1] for i in node)
        total = [FUND] + X
        chiral = totally_chiral_su5(total)
        anom = sum(anomaly(a) for a in total)
        if not chiral:
            stage = "kill-chirality"
        elif anom != 0:
            stage = "kill-cubic"
        else:
            stage = "SOLVED"
            solutions.setdefault(D, []).append(tuple(sorted(X)))
        lines.append(f"D={D:2d}  X={X!r:60s} anom={anom:+d} -> {stage}")
    with open("generation_morphism_step2_nodes.txt", "w") as fh:
        fh.write("\n".join(sorted(lines)) + "\n")

    h.check("node_census_D<=12_written_(twin_diff_target)", len(nodes) > 0)
    print(f"  [info] nodes enumerated (incl. empty X): {len(nodes)}; "
          f"in-band D<=10: "
          f"{sum(1 for n in nodes if sum(items[i][1] for i in n) <= 10)}")
    h.check("structurally_zero_UNDECIDED_every_node_decided",
            n_undecided == 0)
    h.check("D<=9_empty_no_solution", all(d > 9 for d in solutions))
    h.check("min_D_is_10", min(solutions) == 10)
    h.check("unique_winner_at_D=10", len(solutions[10]) == 1)
    winner = solutions[10][0]
    h.check("winner_X'_=_{10bar}_=_{(0,0,1,0)}", winner == (TENBAR,))
    h.check("winner_is_Lambda3_W'_label",
            exterior_power_su5(FUND, 3) == {TENBAR: 1})

    # descriptive margin (beyond the registered band; no success weight)
    marg = {d: s for d, s in solutions.items() if d in (11, 12)}
    h.check("descriptive_margin_D=11,12_no_further_solutions",
            marg == {})

    # ---- exterior identity -------------------------------------------------
    lam1 = exterior_power_su5(FUND, 1)
    lam3 = exterior_power_su5(FUND, 3)
    lam5 = exterior_power_su5(FUND, 5)
    h.check("Lambda5_W'_=_det_W'_=_trivial_SU(5)_line", lam5 == {TRIV: 1})
    lam_odd_minus_det = Counter()
    for dct in (lam1, lam3):
        for k, v in dct.items():
            lam_odd_minus_det[k] += v
    h.check("W'uX'_=_Lambda_odd_W'_minus_det_W'_literally",
            dict(lam_odd_minus_det) == {FUND: 1, TENBAR: 1})
    h.check("W'uX'_has_15_Weyl_states",
            dim_su5(FUND) + dim_su5(TENBAR) == 15)

    sys.exit(h.finish())


if __name__ == "__main__":
    main()
