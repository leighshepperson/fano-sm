#!/usr/bin/env python3
"""the morphism suite Step 4 — C-b' anchor-flip control (the sharpest new theorem-let).

  (1) Unanchored ambient minimum: minimal nonempty totally chiral
      anomaly-free multiset over Irr(SU(5)) has D = 15 and the minimiser
      set is EXACTLY the generation Xi'-orbit {5bar+10 ~ 5+10bar}
      (flagged classical folklore, exactly certified).  Versus the generation suite's
      unanchored D = 11 colour-blind exotic.
  (2) 5-line hand lemma (NOTES 2.3), cert instances: the weights of any
      nontrivial SU(5) irrep span the full 4-dim dual Cartan; hence no
      nontrivial irrep restricts colour-blind; hence the generation suite's exotic is not
      in im(res) -- the coarser MENU does the anchor's exclusion work.
  (3) Two-sided quantitative 'menu not count': the anchor is load-bearing
      blockwise (11 < 15), NOT ambiently (unanchored minimum = the same
      generation orbit the anchored problem forces).
"""
import itertools
import sys

from lib_generation_morphism import (ANTIFUND, FIFTEEN, FIFTEENBAR, FUND, Harness, P1_EXOTIC,
                     TEN, TENBAR, TRIV, anomaly, conj_su5, dim_su5,
                     multisets_up_to_dim, restrict_su5, totally_chiral_su5,
                     weights_su5)


def main():
    h = Harness("cert_generation_morphism_step4_anchorflip")

    # ---- (1) unanchored ambient minimum ------------------------------------
    universe = [TRIV, FUND, ANTIFUND, TEN, TENBAR, FIFTEEN, FIFTEENBAR]
    items = [(a, dim_su5(a)) for a in universe]
    nodes = [n for n in multisets_up_to_dim(items, 15) if n]
    lines = []
    sols = {}
    for node in nodes:
        X = [items[i][0] for i in node]
        D = sum(items[i][1] for i in node)
        chiral = totally_chiral_su5(X)
        anom = sum(anomaly(a) for a in X)
        if chiral and anom == 0:
            sols.setdefault(D, []).append(tuple(sorted(X)))
            stage = "SOLVED"
        elif not chiral:
            stage = "kill-chirality"
        else:
            stage = "kill-cubic"
        lines.append(f"D={D:2d}  X={X!r:56s} anom={anom:+d} -> {stage}")
    with open("generation_morphism_step4_unanchored_nodes.txt", "w") as fh:
        fh.write("\n".join(sorted(lines)) + "\n")
    print(f"  [info] unanchored nodes D<=15 (nonempty): {len(nodes)}")

    h.check("unanchored_D<=14_empty", all(d >= 15 for d in sols))
    h.check("unanchored_min_D_=_15", min(sols) == 15)
    want = sorted([tuple(sorted((ANTIFUND, TEN))),
                   tuple(sorted((FUND, TENBAR)))])
    h.check("unanchored_minimisers_EXACTLY_{5bar+10,_5+10bar}",
            sorted(sols[15]) == want)
    a, b = sorted(sols[15])
    h.check("the_two_minimisers_form_one_Xi'_orbit",
            tuple(sorted(conj_su5(x) for x in a)) == b)
    from lib_generation_morphism import P1_EXOTIC as _EX
    from lib_generation_morphism import dim_sm as _dsm
    h.check("versus_P1_unanchored_D=11_colour_blind_exotic_(11<15)",
            sum(_dsm(l) for l in _EX) == 11 and 11 < 15)

    # ---- (2) span lemma cert instances -------------------------------------
    box = [t for t in itertools.product(range(3), repeat=4)
           if t != TRIV and dim_su5(t) <= 300]
    ok_span = True
    ok_colour = True
    for t in box:
        ws = [list(w[:4]) for w in
              ({tuple(x - w[4] for x in w) for w in
                set(weights_su5(t))} )]
        # span test in the 4-dim "m_i - m_5" coordinates of the dual Cartan
        import sympy as sp
        M = sp.Matrix(ws)
        if M.rank() != 4:
            ok_span = False
        # colour-blindness test: every component of res must be checked;
        # colour-blind would mean ALL components have SU(3) label (0,0)
        res = restrict_su5(t)
        if all(lab[0] == 0 and lab[1] == 0 for lab, m in res):
            ok_colour = False
    h.check(f"span_lemma_weights_of_all_{len(box)}_nontrivial_box_irreps"
            "_span_full_dual_Cartan", ok_span)
    h.check("no_nontrivial_box_irrep_restricts_colour_blind", ok_colour)

    # exotic not in im(res): every nonempty multiset in im(res) contains,
    # per nontrivial member, a colourful SM label; per trivial member, the
    # label (0,0,1,0).  the generation suite's exotic contains neither kind.
    exotic_labels = set(P1_EXOTIC)
    h.check("P1_exotic_is_colour_blind_and_contains_no_(0,0,1,0)",
            all(l[0] == 0 and l[1] == 0 for l in exotic_labels)
            and (0, 0, 1, 0) not in exotic_labels)
    # over the box: every nontrivial irrep's res contains a colourful label
    ok = all(any(lab[0] + lab[1] > 0 for lab, m in restrict_su5(t))
             for t in box)
    h.check("every_nontrivial_box_irrep_res_contains_colourful_component",
            ok)
    h.check("exotic_NOT_in_im(res)_multiset_level_(lemma_+_cert)", ok and
            all(l[0] == 0 and l[1] == 0 for l in exotic_labels))

    # ---- (3) two-sided quantitative record ---------------------------------
    h.check("menu_not_count_two_sided:_blockwise_11<15_load_bearing;"
            "_ambient_unanchored_min_=_generation_orbit_15",
            min(sols) == 15 and sorted(sols[15]) == want and 11 < 15)

    sys.exit(h.finish())


if __name__ == "__main__":
    main()
