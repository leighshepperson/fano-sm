#!/usr/bin/env python3
"""the morphism suite Step 3 — C-B' correspondence (gate the Clifford unit OPEN: the generation suite CONFIRMED+PROVEN).

  (1) Block embedding pinned by res(5) = (3,1)_2 + (1,2)_-3 = W: the frame
      DERIVES the generation suite's primitive pair via 6Y = diag(2,2,2,-3,-3).
  (2) res(X') = the generation suite's X = {(3bar,2)_1, (3,1)_-4, (1,1)_6} LABEL BY LABEL.
  (3) Identity-not-coincidence: res o Lambda^3 = Lambda^3 o res (exact);
      both winners are Lambda^3(anchor) in their frames; res preserves
      dimension, so min D = 10 = C(5,3) twice is one identity.
      Lambda^odd(C^5) minus det = 5 + 10bar is the classical identity
      underlying the generation suite's S2.
  (4) Congruence compatibility: every restricted component satisfies the generation suite's
      descent congruence y = 2t - 3p~ (mod 6) (im(res) c Irr(G) although
      no congruence layer exists ambiently).
  (5) THE OPEN CELL: search D <= 24 for the minimal totally chiral SU(5)
      multiset whose restriction is NOT totally chiral. Either outcome is
      a finding. (D = 25 probe is DESCRIPTIVE, beyond the registered band,
      marked as such.)
"""
import sys
from collections import Counter
from itertools import combinations

from lib_generation_morphism import (ADJ24, ANTIFUND, FIFTEEN, FIFTEENBAR, FUND, Harness,
                     P1_W, P1_X, TEN, TENBAR, TRIV, decompose_gl, dim_su5,
                     dim_sm, descent_congruence_ok, dynkin_from_partition,
                     multisets_up_to_dim, restrict_su5,
                     restrict_weights_to_sm, totally_chiral_sm,
                     totally_chiral_su5, weights_su5)


def sm_multiset(labels_with_mult):
    """Expand dict/tuple label->mult into a sorted list."""
    out = []
    for lab, m in labels_with_mult:
        out.extend([lab] * m)
    return sorted(out)


def restrict_multiset(su5_labels):
    out = []
    for a in su5_labels:
        out.extend(sm_multiset(restrict_su5(a)))
    return sorted(out)


def exterior_cube_sm(sm_weightvecs):
    """Exterior cube on the SM side: 3-subsets of the restricted GL(5)
    weight list, restricted and decomposed into the generation suite labels."""
    cnt = Counter()
    for sub in combinations(range(len(sm_weightvecs)), 3):
        w = tuple(sum(sm_weightvecs[i][j] for i in sub) for j in range(5))
        cnt[w] += 1
    return restrict_weights_to_sm(list(cnt.elements()))


def main():
    h = Harness("cert_generation_morphism_step3_correspondence")

    print("  [INFO] The B3 gate status is maintained in the review ledger; "
          "this correspondence route neither establishes nor upgrades it.")

    # ---- (1) res(5) = W ----------------------------------------------------
    resW = sm_multiset(restrict_su5(FUND))
    h.check("res(5)_=_(3,1)_2_+_(1,2)_-3_=_P1_W_label_by_label",
            resW == sorted(P1_W))

    # ---- (2) res(X') = the generation suite X ------------------------------------------------
    resX = sm_multiset(restrict_su5(TENBAR))
    h.check("res(10bar)_=_{(3bar,2)_1,(3,1)_-4,(1,1)_6}_=_P1_X_label_by_label",
            resX == sorted(P1_X))
    h.check("res_preserves_dimension_10=4+3+3... (6+3+1)",
            sum(dim_sm(l) for l in resX) == 10)

    # ---- (3) identity, not coincidence ------------------------------------
    # res o Lambda^3 = Lambda^3 o res on the anchor:
    lam3_then_res = sm_multiset(restrict_su5(TENBAR))  # res(Lambda^3 5)
    res_then_lam3 = sm_multiset(
        sorted(exterior_cube_sm(list(weights_su5(FUND))).items()))
    h.check("res_o_Lambda3_=_Lambda3_o_res_on_the_anchor_exact",
            lam3_then_res == res_then_lam3)
    # both winners are Lambda^3(anchor); res preserves dim; C(5,3) = 10
    h.check("min_D_identity_C(5,3)=10_both_frames",
            dim_su5(TENBAR) == 10 and sum(dim_sm(l) for l in resX) == 10)
    print("  [INFO] The classical identity Lambda^odd(C^5)-det = 5 + 10bar "
          "is imported packaging; this route checks its restriction on the "
          "specified anchor, not the general identity.")

    # ---- (4) congruence compatibility of im(res) ---------------------------
    import itertools
    box = [a for a in itertools.product(range(3), repeat=4)
           if dim_su5(a) <= 300]
    ok = True
    for a in box:
        for lab, m in restrict_su5(a):
            if not descent_congruence_ok(lab):
                ok = False
    h.check("im(res)_satisfies_P1_descent_congruence_on_all_box_irreps", ok)

    # ---- (5) THE OPEN CELL -------------------------------------------------
    # SU(5) irreps of dim <= 24: band + adjoint 24 (band-completeness cert,
    # step 1, extended: only new label with dim in (15, 24] is (1,0,0,1)).
    all_box = [a for a in itertools.product(range(4), repeat=4)]
    upto24 = sorted([a for a in all_box if 0 < dim_su5(a) <= 24
                     and a != TRIV],
                    key=lambda a: (dim_su5(a), a))
    h.check("open_cell_universe_dim<=24_is_band+24",
            sorted(upto24) == sorted([FUND, ANTIFUND, TEN, TENBAR,
                                      FIFTEEN, FIFTEENBAR, ADJ24]))

    items = [(a, dim_su5(a)) for a in upto24]
    nodes = [n for n in multisets_up_to_dim(items, 24) if n]
    lines = []
    violators = []
    n_chiral = 0
    for node in nodes:
        X = [items[i][0] for i in node]
        D = sum(items[i][1] for i in node)
        if not totally_chiral_su5(X):
            lines.append(f"D={D:2d}  X={X!r:52s} -> not-SU5-chiral (domain)")
            continue
        n_chiral += 1
        res = restrict_multiset(X)
        ok = totally_chiral_sm(res)
        lines.append(f"D={D:2d}  X={X!r:52s} -> res_chiral={ok}")
        if not ok:
            violators.append((D, X, res))
    with open("generation_morphism_step3_opencell_nodes.txt", "w") as fh:
        fh.write("\n".join(sorted(lines)) + "\n")
    print(f"  [info] open-cell nodes: {len(nodes)} total, "
          f"{n_chiral} SU(5)-totally-chiral")
    h.check("open_cell_D<=24_NO_chirality-breaking_restriction_exists",
            violators == [])
    h.check("open_cell_finding_res_is_morphism_of_forcing_problems_in_band",
            violators == [])

    # descriptive D = 25 probe (BEYOND the registered band; lead only,
    # no claim weight): {15, 10bar} and {15bar, 10}
    for pair, name in (((FIFTEEN, TENBAR), "{15,10bar}"),
                       ((FIFTEENBAR, TEN), "{15bar,10}")):
        chi5 = totally_chiral_su5(list(pair))
        res = restrict_multiset(list(pair))
        chsm = totally_chiral_sm(res)
        print(f"  [lead-descriptive] D=25 {name}: SU5-chiral={chi5}, "
              f"res chiral={chsm}, res={res}")
    print("  [INFO] The D=25 probe is descriptive and outside the registered "
          "open-cell band; it carries no success weight.")

    sys.exit(h.finish())


if __name__ == "__main__":
    main()
