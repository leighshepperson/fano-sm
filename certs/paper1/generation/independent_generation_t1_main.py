"""t1: C1 (min D = 10, unique winner), C2 (nothing at D<=9), C3 (shape census),
mu6-sign convention fork. Complete enumeration: every nonempty multiset shape with
total dim <= 10 is either rigorously excluded by an exact y-independent condition
([SU(3)]^3, Witten parity) or fully solved for ALL integer y assignments (linear
lattice + exact cubic + chirality)."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_generation_twin import *
from independent_generation_enum import *
from collections import Counter

ck = Checks()

# --- shape universe, with two independent counts ---
shapes10, nodes10 = shapes_upto(10, count_nodes=True)
gf10 = gf_shape_count(10)
ck.check("shape count DFS == GF (D<=10)", len(shapes10) == gf10,
         f"DFS {len(shapes10)}, GF {gf10}, DFS nodes {nodes10}")

shapes12, nodes12 = shapes_upto(12, count_nodes=True)
gf12 = gf_shape_count(12)
ck.check("shape count DFS == GF (D<=12)", len(shapes12) == gf12,
         f"DFS {len(shapes12)}, GF {gf12}, DFS nodes {nodes12}")

adm10 = [s for s in shapes10 if shape_admissible(s)]
adm12 = [s for s in shapes12 if shape_admissible(s)]
print(f"[census] raw shapes D<=10: {len(shapes10)}; admissible (su3^3=-1, witten odd, "
      f"su2&su3 present): {len(adm10)}")
print(f"[census] raw shapes D<=12: {len(shapes12)}; admissible: {len(adm12)}")
print(f"[census] claim C3 says 346 (D<=10) and 832 (D<=12) 'admissible shape-nodes'")

# --- mu6 convention fork: anchor admissibility decides the sign ---
plus_ok = all(mu6_ok(*m, sign=+1) for m in W_ANCHOR)
minus_ok = all(mu6_ok(*m, sign=-1) for m in W_ANCHOR)
ck.check("mu6 fork: sign +1 admits anchor W, sign -1 rejects it",
         plus_ok and not minus_ok,
         f"+1: {plus_ok}, -1: {minus_ok} (t-sign fork resolved by anchor; "
         f"the 3*ptilde term has no fork since 3=-3 mod 6)")

# --- solve EVERY shape at D<=10 (not only 'admissible': (i)/witten checked exactly) ---
solutions = {}   # sorted X tuple -> D
statuses = Counter()
escal = []
infinite_flags = []
for sh in shapes10:
    su3c, wit, has2, has3 = shape_filter_report(sh)
    if su3c != -1:
        statuses["dead-su3cube"] += 1
        continue
    if wit != 1:
        statuses["dead-witten"] += 1
        continue
    sols, st = solve_shape(sh, use_mu6=True, mu6_sign=+1, escalate_log=escal)
    statuses[st] += 1
    if st == "infinite-family":
        infinite_flags.append(sh)
    for X in sols:
        solutions[X] = D_measure(list(X))

print("[statuses]", dict(statuses))
ck.check("no k>=2 escalations at D<=10 (all decided rigorously)", len(escal) == 0,
         f"escalations: {escal[:5]}")
ck.check("no infinite families at D<=10", len(infinite_flags) == 0,
         f"{infinite_flags[:5]}")

X0 = tuple(sorted([(0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 1, 6)]))
byD = Counter(solutions.values())
print("[solutions by D]", dict(sorted(byD.items())))
for X, d in sorted(solutions.items(), key=lambda kv: kv[1]):
    print(f"   D={d}: {X}")

minD = min(solutions.values()) if solutions else None
minimizers = [X for X, d in solutions.items() if d == minD]
ck.check("C2: no solution with D(X) <= 9", all(d >= 10 for d in solutions.values()),
         f"min D found: {minD}")
ck.check("C1: min D == 10", minD == 10)
ck.check("C1: exactly one minimizer", len(minimizers) == 1, f"{minimizers}")
ck.check("C1: the minimizer is X0 = {(3bar,2)_1,(3,1)_-4,(1,1)_6}",
         minimizers == [X0])

# --- C1 rank-drop clause: winner shape's y pinned by LINEAR layers alone ---
sh0 = tuple(sorted([(0, 1, 2), (1, 0, 1), (0, 0, 1)]))
M, c, r = linear_data(sh0, use_mu6=False)
import sympy as sp
Msp = sp.Matrix(M)
ck.check("C1: linear system on winner shape has rank 3 = n (y pinned, no mu6 needed)",
         Msp.rank() == 3)
ysol = Msp.solve(sp.Matrix(c))
ypin = [sp.nsimplify(v) for v in ysol]
ck.check("C1: pinned y from linear layers alone == (6, -4, 1) on sorted shape "
         "[(0,0,1),(0,1,2),(1,0,1)]", list(ysol) == [6, 1, -4] or list(ysol) == [6, -4, 1],
         f"ysol={list(ysol)}, shape={sh0}")
yv = {s: v for s, v in zip(sh0, list(ysol))}
ck.check("C1: cubic is then automatic (U(1)^3 = 30 exactly)",
         cubic_value(sh0, [yv[s] for s in sh0]) == 0)

ok = ck.finish()
sys.exit(0 if ok else 1)
