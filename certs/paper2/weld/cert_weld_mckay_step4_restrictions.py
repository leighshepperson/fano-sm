#!/usr/bin/env python3
"""the McKay unit step 4 — claim (b): restriction norms and the external-node
precondition.

Registered final_test clause: "<Res W, Res W> for every nontrivial W in
Irr(SL(2,7)); exactly the two chi(-I) = +3 triplets give 1;
Res(3) = Res(3bar) = rho3 as exact characters."

Named precondition of the external node [3] (statement): well-defined only
if Res(3) = Res(3bar) — verified here as an exact Q(zeta_12) character
identity, not merely numerically.

Dimension-forcing bookkeeping (recorded, as the statement demands): the
largest irreducible of SL2(F3) is 3-dimensional, so every W with
dim W > 3 restricts reducibly for free; the CONTENT of (b) is the single
bit that the two 3-dim triplet pullbacks stay irreducible (plus the
chi(-I) = -3 possibility being empty: there are no faithful 3-dims).

All norms are computed BOTH mod 337 and in exact Q(zeta_12); the two must
agree (integrality bound: <Res W, Res W> <= (dim W)^2 = 64 < 337).

Run: python cert_weld_mckay_step4_restrictions.py
"""
import sys

from lib_weld_mckay import (NEGI, duality_contexts, dixon_schneider, h_context,
                    inner_exact, inner_modp, lift_row_on, P)

CHECKS = []


def check(label, ok):
    CHECKS.append((label, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {label}")
    return ok


def main():
    G, gdG, q8s, hs, ccs, nq_of = duality_contexts()
    charsG, diagG = dixon_schneider(gdG)
    kneg = gdG.class_of[NEGI]
    triv_G = next(c for c in charsG
                  if all(v == 1 for v in c["vals"]))
    nontriv = [c for c in charsG if c is not triv_G]
    check("G_ten_nontrivial_irreps", len(nontriv) == 10)
    triplets = [c for c in charsG
                if c["deg"] == 3 and c["vals"][kneg] == 3 % P]
    check("two_triplets_with_chi_minusI_plus3", len(triplets) == 2)

    outs = {}
    for name, cc in (("A", ccs[0]), ("B", ccs[1])):
        print(f"--- duality class {name} ---")
        hctx = h_context(G, gdG, cc[0])
        gdH = hctx["gd"]
        exact = hctx["exact"]
        chars = hctx["chars"]
        lab = hctx["labels"]

        # mod-337 Res rows on H-classes (value of chi_W at the G-class of
        # each H-class representative)
        def res_row_modp(c):
            return [c["vals"][gdG.class_of[rep]] for rep in gdH.reps]

        norm_table = []
        for c in sorted(nontriv, key=lambda c: (c["deg"], c["vals"])):
            rp = res_row_modp(c)
            n_p = inner_modp(rp, rp, gdH)
            rex = lift_row_on(gdG, c["vals"], c["deg"], gdH.reps)
            n_ex = inner_exact(rex, rex, gdH.sizes)
            assert n_ex % P == n_p, "exact vs mod-p norm disagreement"
            central = "+" if c["vals"][kneg] == c["deg"] % P else "-"
            norm_table.append((c["deg"], central, n_ex))
        print(f"   <Res W, Res W> by (dim, chi(-I) sign): {norm_table}")
        irred = [row for row in norm_table if row[2] == 1]
        check(f"{name}_exactly_two_irreducible_restrictions",
              len(irred) == 2)
        check(f"{name}_the_two_are_the_plus3_triplets",
              all(row[0] == 3 and row[1] == "+" for row in irred))
        check(f"{name}_all_other_norms_ge_2",
              all(row[2] >= 2 for row in norm_table if row not in irred))
        check(f"{name}_dimension_forcing_bookkeeping (every dim>3 norm>=2)",
              all(row[2] >= 2 for row in norm_table if row[0] > 3))

        # exact character identities: Res(3) = Res(3bar) = rho3
        r3 = lift_row_on(gdG, triplets[0]["vals"], 3, gdH.reps)
        r3b = lift_row_on(gdG, triplets[1]["vals"], 3, gdH.reps)
        rho3_row = exact[lab["rho3"]]
        check(f"{name}_precondition_Res3_eq_Res3bar_exact", r3 == r3b)
        check(f"{name}_Res3_eq_rho3_exact_character", r3 == rho3_row)
        check(f"{name}_Res3bar_eq_rho3_exact_character", r3b == rho3_row)
        # multiplicity vector <Res 3, rho_i> for step 5 (Bratteli edges)
        evec = [inner_exact(r3, exact[i], gdH.sizes) for i in hctx["order"]]
        evec_p = [inner_modp(res_row_modp(triplets[0]),
                             chars[i]["vals"], gdH) for i in hctx["order"]]
        assert [x % P for x in evec] == evec_p
        print(f"   e vector (canonical order): {evec}")
        check(f"{name}_e_vector_is_delta_rho3",
              evec == [0, 0, 0, 0, 0, 0, 1])
        outs[name] = {"norms": norm_table, "e": evec}
    check("duality_classes_identical_outputs", outs["A"] == outs["B"])

    print()
    ok = all(o for _, o in CHECKS)
    print(f"ALL_CHECKS_PASSED = {ok}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
