"""t6: margin scan — full exact enumeration extended to D <= 12 (beyond the
claims) to locate the nearest competitor completions above the minimum."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_generation_twin import *
from independent_generation_enum import *
from collections import Counter

ck = Checks()
X0 = tuple(sorted([(0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 1, 6)]))

sols = {}
stat = Counter()
esc = []
inf = []
for sh in shapes_upto(12):
    su3c, wit, _, _ = shape_filter_report(sh)
    if su3c != -1:
        stat["dead-su3cube"] += 1
        continue
    if wit != 1:
        stat["dead-witten"] += 1
        continue
    s, st = solve_shape(sh, escalate_log=esc)
    stat[st] += 1
    if st == "infinite-family":
        inf.append(sh)
    for X in s:
        sols[X] = D_measure(list(X))

print("[t6] statuses D<=12:", dict(stat))
print("[t6] all anchored solutions D<=12:")
for X, d in sorted(sols.items(), key=lambda kv: kv[1]):
    print(f"   D={d}: {X}")
ck.check("t6: no infinite families at D<=12", not inf, f"inf={inf[:3]}")

# ---- resolve the k=2 escalations exactly ----
# Expected single case: winner shape + two extra (0,0,1) singlets at D=12.
# Free block = three SU(3)xSU(2) singlets, y = 6*alpha, with (from the lattice)
# sum alpha = s1 and sum alpha^3 = s3. If (s1,s3) = (1,1) the cubic factors as
# a product of three linear forms whose zero set forces {alpha} = {1, s, -s}:
# always a conjugate singlet pair (s != 0) or a self-conjugate zero (s = 0),
# so the entire family is chirality-dead.
import sympy as sp
esc_resolved = 0
for (sh, y0, B) in esc:
    n = len(sh)
    free_idx = [i for i in range(n) if any(v[i] != 0 for v in B)]
    if not all(sh[i] == (0, 0, 1) for i in free_idx):
        print(f"[t6] UNRESOLVED escalation (non-singlet free block): {sh}")
        continue
    if len(free_idx) != 3 or len(B) != 2:
        print(f"[t6] UNRESOLVED escalation (unexpected free block size): {sh}")
        continue
    t1, t2 = sp.symbols('t1 t2', integer=True)
    ts = [t1, t2]
    ys = {}
    for i in free_idx:
        expr = sp.expand(sp.Integer(y0[i]) + sum(ts[j] * B[j][i] for j in range(2)))
        coeffs = sp.Poly(expr, t1, t2).coeffs()
        assert all(int(cc) % 6 == 0 for cc in coeffs), "singlet charge not 6Z"
        ys[i] = sp.expand(expr / 6)
    alphas = [ys[i] for i in free_idx]
    s1 = sp.expand(sum(alphas))
    F = sp.expand(sum(a ** 3 for a in alphas))
    # pinned cubic residue: total X cubic must be 30
    pinned_cubic = sum(dim3(p, q) * d2 * y0[i] ** 3
                       for i, (p, q, d2) in enumerate(sh) if i not in free_idx)
    s3 = sp.Rational(30 - pinned_cubic, 216)
    ck.check(f"t6-esc: free-singlet block has (s1,s3)=(1,1) for {sh}",
             sp.simplify(s1 - 1) == 0 and s3 == 1)
    G = sp.factor(sp.expand(F - 1))
    fl = sp.factor_list(G)
    lin_factors = [f for (f, m) in fl[1] if sp.total_degree(f) == 1]
    ck.check(f"t6-esc: cubic factors into 3 linear forms for {sh}",
             len(lin_factors) == 3 and abs(fl[0]) == 3,
             f"factor_list={fl}")
    # each linear factor's vanishing forces one alpha = 1 and the other two to
    # sum to zero -> conjugate pair (0,0,1,6s)+(0,0,1,-6s) or double zero:
    all_lines_dead = True
    for f in lin_factors:
        sols_line = sp.solve(f, ts, dict=True)
        # substitute the line into alphas and check: some alpha == 1 identically
        # and the remaining two sum to 0 identically
        sub = sols_line[0] if sols_line else None
        if sub is None:
            all_lines_dead = False; break
        avals = [sp.expand(a.subs(sub)) for a in alphas]
        ones = [i for i, a in enumerate(avals) if sp.simplify(a - 1) == 0]
        if not ones:
            all_lines_dead = False; break
        rest = [a for i, a in enumerate(avals) if i != ones[0]]
        if sp.simplify(rest[0] + rest[1]) != 0:
            all_lines_dead = False; break
    ck.check(f"t6-esc: every solution line is chirality-dead (alpha={{1,s,-s}}) "
             f"for {sh}", all_lines_dead)
    if all_lines_dead:
        esc_resolved += 1
ck.check("t6: every shape at D<=12 decided exactly (escalations resolved by exact "
         "factorization)", esc_resolved == len(esc) and not inf,
         f"esc={len(esc)}, resolved={esc_resolved}")
ck.check("t6: X0 still the unique solution up to D<=12 (margin >= 3)",
         set(sols) == {X0},
         f"solutions: {sols}")
ok = ck.finish()
sys.exit(0 if ok else 1)
