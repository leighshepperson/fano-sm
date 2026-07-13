#!/usr/bin/env python3
"""the McKay unit step 2: character tables via Dixon-Schneider mod p = 337.

Registered final_test clause: "Character tables via Dixon-Schneider mod
p = 337 with the integrality-bound exactness argument written into the
cert (all target quantities are integers < 337); optional cyclotomic
cross-check of the 7 H-characters."

The integrality-bound exactness argument is in lib_weld_mckay.py's module
docstring (cert level). This step:
  * computes the SL(2,7) table mod 337 (11 irreps; degree multiset
    {1,3,3,4,4,6,6,6,7,8,8}; orthogonality; the 6 PSL-factoring vs 5
    faithful irreps split by chi(-I) = +-chi(1));
  * computes both SL2(F3) tables mod 337 (degrees {1,1,1,2,2,2,3});
  * executes the cyclotomic cross-check: exact Q(zeta_12) lift of all 7
    H-characters by eigenvalue-multiplicity Dixon lift (multiplicities are
    integers in [0, deg] < 337, hence exact), exact orthogonality, and
    reduction back to the mod-337 table;
  * Frobenius-Schur indicators of the H-irreps (exact): the three faithful
    2-dims split as FS = -1 (one, the symplectic V2) and FS = 0 (two,
    V2 (x) chi and V2 (x) chibar) — recorded here because claim (a)'s
    "identical for all three faithful V2" clause is adjudicated in step 3;
  * requires identical outputs for both duality classes.

Run: python cert_weld_mckay_step2_character_tables.py
"""
import sys

from lib_weld_mckay import (NEGI, duality_contexts, dixon_schneider, h_context)

CHECKS = []


def check(label, ok):
    CHECKS.append((label, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {label}")
    return ok


def main():
    G, gdG, q8s, hs, ccs, nq_of = duality_contexts()

    charsG, diagG = dixon_schneider(gdG)
    check("G_DS_11_irreps", len(charsG) == 11)
    check("G_DS_degrees_1_3_3_4_4_6_6_6_7_8_8",
          sorted(c["deg"] for c in charsG) == [1, 3, 3, 4, 4, 6, 6, 6, 7, 8, 8])
    check("G_DS_sum_squares_336", diagG["sum_squares"])
    check("G_DS_first_column", diagG["first_col"])
    check("G_DS_row_orthogonality_modp", diagG["row_orth"])

    kneg = gdG.class_of[NEGI]
    psl = [c for c in charsG if c["vals"][kneg] == c["deg"] % 337]
    faith = [c for c in charsG if c["vals"][kneg] == (-c["deg"]) % 337]
    check("G_split_PSL_vs_faithful_covers_all",
          len(psl) + len(faith) == 11)
    check("G_PSL_degrees_1_3_3_6_7_8",
          sorted(c["deg"] for c in psl) == [1, 3, 3, 6, 7, 8])
    check("G_faithful_degrees_4_4_6_6_8",
          sorted(c["deg"] for c in faith) == [4, 4, 6, 6, 8])
    check("G_two_triplets_chi_minusI_plus3",
          len([c for c in psl if c["deg"] == 3]) == 2)

    outs = {}
    for name, cc in (("A", ccs[0]), ("B", ccs[1])):
        hctx = h_context(G, gdG, cc[0])
        gdH = hctx["gd"]
        chars = hctx["chars"]
        check(f"H_{name}_DS_7_irreps_degrees_1112223",
              sorted(c["deg"] for c in chars) == [1, 1, 1, 2, 2, 2, 3])
        check(f"H_{name}_DS_row_orthogonality_modp", hctx["diag"]["row_orth"])
        check(f"H_{name}_cyclotomic_lift_exact_orthogonality",
              hctx["orth_ok"])
        check(f"H_{name}_cyclotomic_lift_reduces_to_modp_table",
              hctx["red_ok"])
        lab = hctx["labels"]
        fs = hctx["fs"]
        check(f"H_{name}_FS_indicators_linears_+1",
              fs[lab["triv"]] == 1 and fs[lab["chi"]] == 0
              and fs[lab["chibar"]] == 0)
        # nontrivial linears are complex => FS 0; trivial +1; rho3 real +1
        check(f"H_{name}_FS_rho3_+1", fs[lab["rho3"]] == 1)
        check(f"H_{name}_FS_unique_symplectic_V2_-1",
              fs[lab["V2"]] == -1 and fs[lab["V2p"]] == 0
              and fs[lab["V2pp"]] == 0)
        # canonical-order character table (bit-invariant fingerprint):
        # degrees in canonical node order + FS in canonical node order
        outs[name] = {
            "degs": [chars[i]["deg"] for i in hctx["order"]],
            "fs": [fs[i] for i in hctx["order"]],
        }
        print(f"   H_{name} canonical degrees {outs[name]['degs']}, "
              f"FS {outs[name]['fs']}")
    check("duality_classes_identical_outputs", outs["A"] == outs["B"])

    print()
    ok = all(o for _, o in CHECKS)
    print(f"ALL_CHECKS_PASSED = {ok}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
