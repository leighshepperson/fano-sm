#!/usr/bin/env python3
"""the McKay unit step 1: build SL(2,7) fresh from F_7 matrices; find the SL2(F3)
subgroups; verify exactly TWO duality conjugacy classes (of 7 each); their
normalizers have order 48 with N/H = C2 and a unique involution.

Registered inputs: slate.json the McKay unit final_test ("Build SL(2,7) from repo
primitives (fresh code); run BOTH duality S4 classes, require identical
outputs") — this step establishes the two classes and the normalizer facts
consumed by steps 3-7.

Run: python cert_weld_mckay_step1_group_subgroups.py
"""
import sys
from math import lcm

from lib_weld_mckay import (GroupData, build_sl27, duality_contexts, elt_order,
                    gconj, ginv, gmul, normalizer, IDG, NEGI)

CHECKS = []


def check(label, ok):
    CHECKS.append((label, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {label}")
    return ok


def main():
    G, gdG, q8s, hs, ccs, nq_of = duality_contexts()

    check("G_order_336", len(G) == 336)
    check("G_class_count_11", gdG.r == 11)
    orders = sorted(set(gdG.rep_orders))
    check(f"G_element_orders_{orders}", orders == [1, 2, 3, 4, 6, 7, 8, 14])
    check("G_exponent_168", lcm(*[elt_order(g) for g in G]) == 168)
    check("G_unique_involution_minusI",
          [g for g in G if elt_order(g) == 2] == [NEGI])
    check("p337_prime_1_mod_168",
          all(337 % q for q in range(2, 19)) and 337 % 168 == 1)

    check("q8_count_14", len(q8s) == 14)
    check("sl23_count_14", len(hs) == 14)
    check("sl23_all_order_24", all(len(h) == 24 for h in hs))
    check("sl23_two_conjugacy_classes", len(ccs) == 2)
    check("sl23_classes_of_7_each", sorted(len(c) for c in ccs) == [7, 7])

    HA, HB = sorted(ccs[0][0]), sorted(ccs[1][0])
    conj_AB = any(frozenset(gconj(g, h) for h in HA) == frozenset(HB)
                  for g in G)
    check("duality_reps_nonconjugate_in_G", not conj_AB)

    for name, Hs in (("A", HA), ("B", HB)):
        Hset = frozenset(Hs)
        gens = Hs[:24]
        N = normalizer(G, Hset, gens)
        check(f"N_{name}_order_48", len(N) == 48)
        check(f"N_{name}_contains_H", Hset <= set(N))
        check(f"N_{name}_over_H_index_2_cyclic", len(N) // len(Hs) == 2)
        check(f"N_{name}_unique_involution (binary octahedral profile)",
              [g for g in N if elt_order(g) == 2] == [NEGI])
        check(f"N_{name}_equals_normalizer_of_its_Q8",
              set(N) == set(nq_of[Hset]))
        # H group-theory sanity: unique involution, Sylow-2 = Q8 normal
        gdH = GroupData(Hs)
        check(f"H_{name}_class_count_7", gdH.r == 7)
        check(f"H_{name}_unique_involution",
              [g for g in Hs if elt_order(g) == 2] == [NEGI])
        check(f"H_{name}_order_profile_1_1_6_8_8",
              sorted((elt_order(gdH.reps[k]), gdH.sizes[k])
                     for k in range(7)) ==
              [(1, 1), (2, 1), (3, 4), (3, 4), (4, 6), (6, 4), (6, 4)])

    print()
    ok = all(o for _, o in CHECKS)
    print(f"ALL_CHECKS_PASSED = {ok}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
