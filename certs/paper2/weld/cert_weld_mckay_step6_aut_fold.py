#!/usr/bin/env python3
"""the McKay unit step 6 — claim (d): twists + Galois flip = Aut(T) = S3; fold = P.

Registered final_test clause: "twist permutations = the two arm 3-cycles
fixing hub AND pendant (via the character identity Res3 tensor chi = Res3,
checked exactly); Galois flip as class power-map for BOTH k in {5, 11},
same node involution; Aut(T) recomputed fresh by 8!-enumeration,
<twists, flip> = Aut(T) = S3 fixing pendant; claim 5.3's pre-registered fold
rule applied to the twist-C3 orbits and full S3 orbits (same partition),
both yielding P exactly under the canonical labelling."

Canonical labelling of the fold cells (matching claim 5.3's registered
ordering (tips, mids, hub, extra)): tips = the three linear-character
nodes, mids = the three 2-dim nodes, hub = rho3, extra = external [3].

Run: python cert_weld_mckay_step6_aut_fold.py
"""
import sys

from lib_weld_mckay import (NEGI, P, P_H53, duality_contexts, dixon_schneider,
                    fold, gpow, graph_isos, h_context, inner_exact,
                    lift_row_on, mckay_adjacency, pointwise_exact)

CHECKS = []


def check(label, ok):
    CHECKS.append((label, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {label}")
    return ok


def perm_compose(p, q):
    """(p o q)(i) = p[q[i]]"""
    return tuple(p[q[i]] for i in range(len(q)))


def main():
    G, gdG, q8s, hs, ccs, nq_of = duality_contexts()
    charsG, _ = dixon_schneider(gdG)
    kneg = gdG.class_of[NEGI]
    triplet = next(c for c in charsG
                   if c["deg"] == 3 and c["vals"][kneg] == 3 % P)

    outs = {}
    for name, cc in (("A", ccs[0]), ("B", ccs[1])):
        print(f"--- duality class {name} ---")
        hctx = h_context(G, gdG, cc[0])
        gdH = hctx["gd"]
        exact = hctx["exact"]
        order = hctx["order"]
        lab = hctx["labels"]

        # assembled 8-node GCM (as certified in step 5)
        A7 = mckay_adjacency(hctx, "V2")
        rex = lift_row_on(gdG, triplet["vals"], 3, gdH.reps)
        e = [inner_exact(rex, exact[i], gdH.sizes) for i in order]
        gcm = [[2 if i == j else -A7[i][j] for j in range(7)] + [-e[i]]
               for i in range(7)]
        gcm.append([-x for x in e] + [2])

        # ---- twist permutations: rho |-> rho (x) ell, ell in {chi, chibar}
        def twist_perm(ell_idx):
            p = []
            for i in order:
                prod = pointwise_exact(exact[i], exact[ell_idx])
                j = next(jj for jj in range(7) if exact[jj] == prod)
                p.append(order.index(j))
            p.append(7)   # external node
            return tuple(p)

        tw = twist_perm(lab["chi"])
        twb = twist_perm(lab["chibar"])
        arm_rot = {(0, 1, 2), (0, 2, 1)}   # 3-cycles on linear nodes

        def cycle_of(p, start):
            c, x = [start], p[start]
            while x != start:
                c.append(x)
                x = p[x]
            return tuple(c)

        check(f"{name}_twist_chi_order3",
              perm_compose(tw, perm_compose(tw, tw))
              == tuple(range(8)) and tw != tuple(range(8)))
        check(f"{name}_twist_chibar_is_inverse_twist",
              perm_compose(tw, twb) == tuple(range(8)))
        check(f"{name}_twists_fix_hub_and_pendant",
              tw[6] == 6 and tw[7] == 7 and twb[6] == 6 and twb[7] == 7)
        check(f"{name}_twists_are_the_two_arm_3cycles",
              {cycle_of(tw, 0), cycle_of(twb, 0)} == arm_rot
              and tw[3] in (4, 5) and sorted(cycle_of(tw, 3)) == [3, 4, 5])
        check(f"{name}_twists_are_graph_automorphisms",
              all(gcm[tw[i]][tw[j]] == gcm[i][j]
                  for i in range(8) for j in range(8))
              and all(gcm[twb[i]][twb[j]] == gcm[i][j]
                      for i in range(8) for j in range(8)))
        # the exact character identity rho3 (x) chi = rho3 (pendant fixing)
        check(f"{name}_rho3_tensor_chi_eq_rho3_exact",
              pointwise_exact(exact[lab["rho3"]], exact[lab["chi"]])
              == exact[lab["rho3"]]
              and pointwise_exact(exact[lab["rho3"]], exact[lab["chibar"]])
              == exact[lab["rho3"]])

        # ---- Galois flip as class power-map, k = 5 and k = 11
        def power_perm(k):
            p = []
            for i in order:
                # chi_i^(k)(g) := chi_i(g^k) as an exact row
                row = [exact[i][gdH.class_of[gpow(rep, k)]]
                       for rep in gdH.reps]
                j = next(jj for jj in range(7) if exact[jj] == row)
                p.append(order.index(j))
            p.append(7)
            return tuple(p)

        f5 = power_perm(5)
        f11 = power_perm(11)
        flip = (0, 2, 1, 3, 5, 4, 6, 7)
        check(f"{name}_powermap_k5_eq_k11_same_involution", f5 == f11)
        check(f"{name}_flip_swaps_chi_chibar_V2p_V2pp_fixes_rest",
              f5 == flip)
        check(f"{name}_flip_is_graph_automorphism",
              all(gcm[f5[i]][f5[j]] == gcm[i][j]
                  for i in range(8) for j in range(8)))

        # ---- Aut(T) fresh by 8!-enumeration on the assembled graph
        autos = graph_isos(gcm, gcm)
        check(f"{name}_AutT_order_6", len(autos) == 6)
        nonab = any(perm_compose(p, q) != perm_compose(q, p)
                    for p in autos for q in autos)
        check(f"{name}_AutT_nonabelian_S3", nonab)
        check(f"{name}_AutT_fixes_pendant_and_hub",
              all(p[7] == 7 and p[6] == 6 for p in autos))
        gen = {tuple(range(8))}
        frontier = [tuple(range(8))]
        while frontier:
            new = []
            for x in frontier:
                for g in (tw, f5):
                    y = perm_compose(g, x)
                    if y not in gen:
                        gen.add(y)
                        new.append(y)
            frontier = new
        check(f"{name}_twists_and_flip_generate_AutT",
              gen == set(map(tuple, autos)))

        # ---- fold: twist-C3 orbits vs full S3 orbits, canonical labelling
        def orbits(perms):
            cells = []
            seen = set()
            for i in range(8):
                if i in seen:
                    continue
                orb = {i}
                frontier2 = [i]
                while frontier2:
                    x = frontier2.pop()
                    for p in perms:
                        if p[x] not in orb:
                            orb.add(p[x])
                            frontier2.append(p[x])
                seen |= orb
                cells.append(sorted(orb))
            return sorted(cells)

        cells_tw = orbits([tw])
        cells_s3 = orbits(list(map(tuple, autos)))
        check(f"{name}_twistC3_orbits_eq_fullS3_orbits",
              cells_tw == cells_s3)
        check(f"{name}_orbit_partition_tips_mids_hub_extra",
              cells_tw == [[0, 1, 2], [3, 4, 5], [6], [7]])
        ordered = [[0, 1, 2], [3, 4, 5], [6], [7]]   # tips, mids, hub, extra
        for tag, cells in (("twistC3", cells_tw), ("fullS3", cells_s3)):
            cells_ordered = [sorted(c) for c in ordered]
            fm, err = fold(gcm, cells_ordered)
            check(f"{name}_fold_{tag}_admissible", err is None)
            check(f"{name}_fold_{tag}_equals_P_exactly", fm == P_H53)
        outs[name] = {"tw": tw, "flip": f5, "cells": cells_tw}
    check("duality_classes_identical_outputs", outs["A"] == outs["B"])

    print()
    ok = all(o for _, o in CHECKS)
    print(f"ALL_CHECKS_PASSED = {ok}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
