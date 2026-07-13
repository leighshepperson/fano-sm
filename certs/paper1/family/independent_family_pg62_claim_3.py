"""
the PG(6,2) suite adversarial twin — claim (3): the control row.

Same family construction for PG(2,2)/PG(3,2)/PG(4,2)/PG(5,2) (n = 3,4,5,6):
rank of the N(Sigma)-fixed part = 0/2/2/6, zero exactly at the Fano case.
Each rank computed TWO independent ways (direct saturated fixed-kernel rank
on the constructed module; ambient counting lemma via direct N(Sigma)-orbit
enumeration on pairs).

Anchors and forks:
  - n=3 anchor: the constructed M^Sigma is the paper's PROVEN St^Sigma
    (Thm 3.3): rank 2, Frobenius satisfies A^2 + A + I = 0 (acts as zeta_3),
    H^1(C_3; M) = Z/3 (Thm 3.4 torsion).
  - fork test: ORDERED-pair variant fails the control row (reported).
  - transitivity lemma: C_n transitive on B iff 2^{n-1}-1 <= n iff n = 3.

Own primitive polynomials, chosen as the LARGEST primitive polynomial of
each degree in integer encoding (deliberately not the standard smallest).
"""

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from lib_family_pg62_twin import F2n, poly_is_irreducible_mod2
from lib_family_pg62_twin_family import (build_pair_orbit_data, frobenius_orbits_on_B,
                         perm_matrix, action_on_sub_model,
                         action_on_quot_model, mat_mul,
                         group_cohomology_cyclic)

CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


def largest_primitive_poly(n):
    """largest int-encoded degree-n primitive polynomial over F_2."""
    for c in range((1 << (n + 1)) - 1, 1 << n, -1):
        if not (c & 1):
            continue
        if not poly_is_irreducible_mod2(c, n):
            continue
        if F2n(n, c).is_primitive():
            return c
    raise RuntimeError("none found")


def ambient_orbit_count(F, use_frob=True):
    """number of <mult-by-x (, frobenius)> orbits on unordered pairs of
    nonzero field elements. Direct enumeration."""
    pts = list(range(1, F.q))
    pairs = [(p, r) for p in pts for r in pts if p < r]
    idx = {pr: i for i, pr in enumerate(pairs)}
    seen = [False] * len(pairs)
    cnt = 0
    gens = [lambda p: F.mul(p, 2)]
    if use_frob:
        gens.append(lambda p: F.sq(p))
    for s in range(len(pairs)):
        if seen[s]:
            continue
        cnt += 1
        stack = [pairs[s]]
        seen[s] = True
        while stack:
            p, r = stack.pop()
            for g in gens:
                a, c = g(p), g(r)
                k = (min(a, c), max(a, c))
                if not seen[idx[k]]:
                    seen[idx[k]] = True
                    stack.append(k)
    return cnt


def ordered_variant_orbit_count(n, poly):
    """fork test: Sigma-orbits on ORDERED pairs (= F^* \\ {1} via ratio),
    then Frobenius orbits thereon; returns #Frobenius orbits."""
    F = F2n(n, poly)
    # Sigma-orbit of ordered pair (p,r), p != r <-> ratio r*p^{-1} in F^*\{1}
    ratios = [r for r in range(2, F.q)]  # elements != 0,1
    idx = {r: i for i, r in enumerate(ratios)}
    seen = [False] * len(ratios)
    cnt = 0
    for s in range(len(ratios)):
        if seen[s]:
            continue
        cnt += 1
        r = ratios[s]
        while not seen[idx[r]]:
            seen[idx[r]] = True
            r = F.sq(r)
    return cnt


print("=" * 72)
print("P5 twin: control row n = 3,4,5,6 (+ n = 7 for the full row)")
print("=" * 72)

EXPECT = {3: 0, 4: 2, 5: 2, 6: 6, 7: 8}
row_direct_sub = {}
row_direct_quot = {}
row_counting = {}
orbit_counts = {}
cycle_types = {}
ordered_row = {}

for n in (3, 4, 5, 6, 7):
    poly = largest_primitive_poly(n)
    F = F2n(n, poly)
    print(f"\n--- n = {n}: PG({n-1},2), poly int {poly} = {bin(poly)} ---")
    check(f"n{n}_poly_primitive", F.is_primitive() and
          poly_is_irreducible_mod2(poly, n), f"poly {bin(poly)}")

    data = build_pair_orbit_data(n, poly)
    NB = len(data["orbits"])
    npts = F.q - 1
    check(f"n{n}_B_size_2^{n-1}-1", NB == 2 ** (n - 1) - 1, f"|B| = {NB}")
    check(f"n{n}_Sigma_free_on_pairs",
          all(s == npts for s in data["orbit_sizes"]) and data["invariant_ok"]
          and data["invariant_distinct"])

    pi = data["pi"]
    fo = frobenius_orbits_on_B(pi)
    orbit_counts[n] = len(fo)
    cycle_types[n] = data["cycle_type"]
    print(f"    Frobenius cycle type on B: {data['cycle_type']}"
          f"  -> {len(fo)} orbits")

    A_sub, T_sub = action_on_sub_model(pi)
    A_quot = action_on_quot_model(pi)
    coh_sub = group_cohomology_cyclic(A_sub, n)
    coh_quot = group_cohomology_cyclic(A_quot, n)
    row_direct_sub[n] = coh_sub["fixed_rank"]
    row_direct_quot[n] = coh_quot["fixed_rank"]

    # ambient counting route
    cnt = ambient_orbit_count(F)
    row_counting[n] = cnt - 1
    check(f"n{n}_ambient_orbits_match_B_level", cnt == len(fo),
          f"ambient N(Sigma)-orbits on pairs = {cnt}")

    check(f"n{n}_rank_fixed_direct_sub_={EXPECT[n]}",
          coh_sub["fixed_rank"] == EXPECT[n],
          f"direct saturated kernel rank = {coh_sub['fixed_rank']}")
    check(f"n{n}_rank_fixed_direct_quot_={EXPECT[n]}",
          coh_quot["fixed_rank"] == EXPECT[n])
    check(f"n{n}_rank_counting_lemma_={EXPECT[n]}",
          row_counting[n] == EXPECT[n],
          f"#orbits - 1 = {cnt} - 1 = {row_counting[n]}")

    # H^1 for the record (registered only for n = 7, and n=3 anchor below)
    print(f"    [record] H^1(C_{n}; M_sub) torsion {coh_sub['H1_torsion']}"
          f" free {coh_sub['H1_free_rank']}; "
          f"H^1(C_{n}; M_quot) torsion {coh_quot['H1_torsion']}")

    # n=3 anchor to the paper's PROVEN Thm 3.3/3.4
    if n == 3:
        # A^2 + A + I = 0 on the rank-2 module
        A = A_sub
        A2 = mat_mul(A, A)
        s = [[A2[i][j] + A[i][j] + (1 if i == j else 0) for j in range(2)]
             for i in range(2)]
        check("n3_anchor_Frobenius_acts_as_zeta3_A2+A+I=0",
              all(all(v == 0 for v in r) for r in s) and len(A) == 2)
        check("n3_anchor_H1_C3_is_Z/3_matches_paper_Thm3.4",
              coh_sub["H1_torsion"] == [3] and coh_sub["H1_free_rank"] == 0)

    # ordered-pair fork
    ordered_row[n] = ordered_variant_orbit_count(n, poly) - 1

print("\n" + "-" * 72)
row = [row_direct_sub[n] for n in (3, 4, 5, 6)]
check("control_row_0_2_2_6", row == [0, 2, 2, 6], f"row = {row}")
check("zero_exactly_at_Fano",
      row_direct_sub[3] == 0 and all(row_direct_sub[n] > 0 for n in (4, 5, 6, 7)))
check("full_row_with_n7_is_0_2_2_6_8",
      [row_direct_sub[n] for n in (3, 4, 5, 6, 7)] == [0, 2, 2, 6, 8])
check("both_models_agree_whole_row",
      all(row_direct_sub[n] == row_direct_quot[n] == row_counting[n]
          for n in (3, 4, 5, 6, 7)))

# transitivity lemma: C_n transitive on B iff 2^{n-1}-1 <= n iff n = 3
trans = {n: orbit_counts[n] == 1 for n in orbit_counts}
check("transitive_iff_n3", trans == {3: True, 4: False, 5: False, 6: False, 7: False},
      f"{trans}")
check("inequality_2^(n-1)-1<=n_iff_n3_range_3_to_12",
      all(((2 ** (n - 1) - 1) <= n) == (n == 3) for n in range(3, 13)))

# ordered-pair fork: report
ord_row = [ordered_row[n] for n in (3, 4, 5, 6)]
check("fork_ordered_pairs_FAILS_control_row", ord_row != [0, 2, 2, 6],
      f"ordered-variant row = {ord_row} (unordered fork is the one that holds)")

print("\nsummary:")
print("  n:              3  4  5  6  7")
print("  #Frob orbits: ", [orbit_counts[n] for n in (3, 4, 5, 6, 7)])
print("  rank direct:  ", [row_direct_sub[n] for n in (3, 4, 5, 6, 7)])
print("  rank counting:", [row_counting[n] for n in (3, 4, 5, 6, 7)])
print("  ordered fork: ", [ordered_row[n] for n in (3, 4, 5, 6, 7)])
print("  cycle types:  ", {n: cycle_types[n] for n in (3, 4, 5, 6, 7)})

print("=" * 72)
fails = [nm for nm, ok in CHECKS if not ok]
print(f"checks: {sum(1 for _, ok in CHECKS if ok)}/{len(CHECKS)} passed")
if not fails:
    print("ALL_CHECKS_PASSED")
else:
    print("FAILED:", fails)
    sys.exit(1)
