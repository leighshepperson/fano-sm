#!/usr/bin/env python3
"""the McKay unit step 5 — claim (c): assemble the 8-node augmented graph and match T.

Registered rule (verbatim): nodes = Irr(SL2(F3)) PLUS one external node
[3] := the chi/chi-bar orbit {3, 3bar} of SL(2,7) colour triplets
(precondition Res(3) = Res(3bar) verified in step 4); internal edges
a_ij = <rho_i (x) V2, rho_j> (McKay, the FS = -1 symplectic V2 — see step
3: it is the unique faithful 2-dim for which the registered rule yields a
symmetric diagram); external edges e_i = <Res 3, rho_i> (Bratteli).

Registered checks: full 7-component edge vector e = delta_hub; assembled
8-node matrix exactly isomorphic (8! search) to claim 5.3's T (imported
verbatim), pendant -> pendant; 3bar variant identical.

Run: python cert_weld_mckay_step5_assembly.py
"""
import sys

from lib_weld_mckay import (NEGI, P, T_H53, duality_contexts, dixon_schneider,
                    graph_isos, h_context, inner_exact, lift_row_on,
                    mckay_adjacency)

CHECKS = []


def check(label, ok):
    CHECKS.append((label, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {label}")
    return ok


def assemble(hctx, gdG, triplet):
    """8x8 GCM in canonical order [triv,chi,chibar,V2,V2',V2'',rho3,ext]."""
    gdH = hctx["gd"]
    A7 = mckay_adjacency(hctx, "V2")
    rex = lift_row_on(gdG, triplet["vals"], 3, gdH.reps)
    e = [inner_exact(rex, hctx["exact"][i], gdH.sizes)
         for i in hctx["order"]]
    A8 = [[A7[i][j] for j in range(7)] + [e[i]] for i in range(7)]
    A8.append(e + [0])
    gcm = [[2 if i == j else -A8[i][j] for j in range(8)] for i in range(8)]
    return gcm, e


def main():
    G, gdG, q8s, hs, ccs, nq_of = duality_contexts()
    charsG, _ = dixon_schneider(gdG)
    kneg = gdG.class_of[NEGI]
    triplets = [c for c in charsG
                if c["deg"] == 3 and c["vals"][kneg] == 3 % P]

    outs = {}
    for name, cc in (("A", ccs[0]), ("B", ccs[1])):
        print(f"--- duality class {name} ---")
        hctx = h_context(G, gdG, cc[0])
        gcm3, e3 = assemble(hctx, gdG, triplets[0])
        gcm3b, e3b = assemble(hctx, gdG, triplets[1])
        check(f"{name}_e_vector_delta_hub", e3 == [0, 0, 0, 0, 0, 0, 1])
        check(f"{name}_3bar_variant_identical",
              gcm3 == gcm3b and e3 == e3b)
        print("   assembled GCM (canonical order; node 7 = external [3]):")
        for row in gcm3:
            print("      " + " ".join(f"{x:2d}" for x in row))
        # exact iso against claim 5.3's T by full 8! search; T's pendant is node 7
        isos = graph_isos(gcm3, T_H53)
        check(f"{name}_assembled_iso_to_T_H53 (8! search, "
              f"{len(isos)} isomorphisms)", len(isos) > 0)
        check(f"{name}_pendant_to_pendant (external |-> T-node 7 in EVERY "
              "isomorphism)", len(isos) > 0
              and all(p[7] == 7 for p in isos))
        check(f"{name}_hub_to_hub (rho3 |-> T-hub 0 in every isomorphism)",
              len(isos) > 0 and all(p[6] == 0 for p in isos))
        check(f"{name}_iso_count_6 (= |Aut(T)| = |S3|)", len(isos) == 6)
        outs[name] = (gcm3, e3, len(isos))
    check("duality_classes_identical_outputs", outs["A"] == outs["B"])

    print()
    ok = all(o for _, o in CHECKS)
    print(f"ALL_CHECKS_PASSED = {ok}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
