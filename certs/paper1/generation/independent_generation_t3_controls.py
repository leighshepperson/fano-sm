"""t3: controls C4 (chirality off), C5 (anchor off), C6 (mu6 off), and the
Witten-convention fork rerun."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_generation_twin import *
from independent_generation_enum import *
from collections import Counter

ck = Checks()
X0 = tuple(sorted([(0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 1, 6)]))

# ================= C4: chirality-off control =================
# Enumerate ALL shapes at D<=5 with chirality dropped; claim: min D = 5, unique
# minimizer Wbar = {(3bar,1)_-2, (1,2)_3}, and W u Wbar vector-like.
sols4 = {}
stat4 = Counter()
esc4 = []
inf4 = []
for sh in shapes_upto(5):
    su3c, wit, _, _ = shape_filter_report(sh)
    if su3c != -1 or wit != 1:
        continue
    sols, st = solve_shape(sh, chiral=False, escalate_log=esc4)
    stat4[st] += 1
    if st == "infinite-family":
        inf4.append(sh)
    for X in sols:
        sols4[X] = D_measure(list(X))
print("[C4] statuses D<=5 chirality-off:", dict(stat4))
ck.check("C4: no escalations/infinite families at D<=5", not esc4 and not inf4)
Wbar = tuple(sorted([(0, 1, 1, -2), (0, 0, 2, 3)]))
minD4 = min(sols4.values()) if sols4 else None
mins4 = sorted(X for X, d in sols4.items() if d == minD4)
print("[C4] solutions D<=5 chirality-off:", sols4)
ck.check("C4: minimal chirality-off completion is unique Wbar at D=5",
         minD4 == 5 and mins4 == [Wbar], f"minD={minD4}, mins={mins4}")
fullv = list(W_ANCHOR) + list(Wbar)
ck.check("C4: W u Wbar is exactly vector-like (conj closes the multiset)",
         sorted(conj(m) for m in fullv) == sorted(fullv))
ck.check("C4: W u Wbar passes all six layers", all_anomalies_vanish(fullv))
ck.check("C4: Wbar members satisfy mu6", all(mu6_ok(*m) for m in Wbar))

# ================= C5: anchor-off control =================
S5 = [(0, 0, 2, 3)] * 3 + [(0, 0, 2, -9), (0, 0, 1, 12), (0, 0, 1, -6), (0, 0, 1, -6)]
rep5 = anomaly_report(S5)
print("[C5] anomaly_report(S5):", rep5)
ck.check("C5: D(S5) == 11", D_measure(S5) == 11)
ck.check("C5: S5 satisfies mu6 memberwise", all(mu6_ok(*m) for m in S5))
ck.check("C5: S5 all six layers vanish (incl. Witten: 4 doublets, even)",
         all_anomalies_vanish(S5))
ck.check("C5: S5 totally chiral", totally_chiral(S5))
ck.check("C5: S5 is not generation-shaped (SU(3)-blind: no colored member)",
         all((p, q) == (0, 0) for (p, q, d2, y) in S5))

# ================= C6: mu6-off (simply-connected) control =================
sols6 = {}
stat6 = Counter()
esc6 = []
inf6 = []
for sh in shapes_upto(10):
    su3c, wit, _, _ = shape_filter_report(sh)
    if su3c != -1 or wit != 1:
        continue
    sols, st = solve_shape(sh, use_mu6=False, escalate_log=esc6)
    stat6[st] += 1
    if st == "infinite-family":
        inf6.append(sh)
    for X in sols:
        sols6[X] = D_measure(list(X))
print("[C6] statuses D<=10 mu6-off:", dict(stat6))
ck.check("C6: no escalations/infinite families at D<=10 without mu6",
         not esc6 and not inf6, f"esc={esc6[:3]}, inf={inf6[:3]}")
minD6 = min(sols6.values()) if sols6 else None
mins6 = sorted(X for X, d in sols6.items() if d == minD6)
print("[C6] all solutions D<=10 mu6-off:", sols6)
ck.check("C6: unconstrained-y minimum is still 10 with the same unique winner",
         minD6 == 10 and mins6 == [X0], f"minD={minD6}, mins={mins6}")
ck.check("C6: mu6 congruence not load-bearing (solution sets identical at D<=10)",
         set(sols6) == {X0})

# ================= Witten-convention fork =================
# Spec's concrete form only fixes d2=2. My exact form: only d2 = 2 mod 4 carries
# the Z2 anomaly (T2 half-integral). Alternative naive reading: ALL even d2 count.
# Rerun the D<=10 scan under the naive convention; report whether conclusions move.
def witten_naive(shape):
    return sum(dim3(p, q) for (p, q, d2) in shape if d2 % 2 == 0) % 2

sols_w = {}
esc_w = []
for sh in shapes_upto(10):
    su3c, _, _, _ = shape_filter_report(sh)
    if su3c != -1 or witten_naive(sh) != 1:
        continue
    # solve WITHOUT the built-in witten check biting differently: the linear/cubic
    # machinery is witten-free; final all_anomalies_vanish uses the exact (2 mod 4)
    # form, so for the fork we re-validate manually.
    n = len(sh)
    M, c, r = linear_data(sh)
    u0, basis = solve_integer_linear(M, c)
    if u0 is None:
        continue
    y0 = [6 * u0[i] + r[i] for i in range(n)]
    B = [[6 * v[i] for i in range(n)] for v in basis]
    if pinned_kill(sh, y0, B):
        continue
    if len(B) == 0:
        if cubic_value(sh, y0) == 0:
            X = [(p, q, d2, yy) for (p, q, d2), yy in zip(sh, y0)]
            if totally_chiral(list(W_ANCHOR) + X) and all(mu6_ok(*m) for m in X):
                sols_w[tuple(sorted(X))] = D_measure(X)
    elif len(B) == 1:
        import sympy as sp
        t = sp.Symbol('t')
        Q = sp.expand(sum(dim3(p, q) * d2 * (y0[i] + B[0][i] * t) ** 3
                          for i, (p, q, d2) in enumerate(sh)) - 30)
        if not sp.Poly(Q, t).is_zero:
            for root in sp.Poly(Q, t).ground_roots():
                if root.is_integer:
                    y = [y0[i] + B[0][i] * int(root) for i in range(n)]
                    X = [(p, q, d2, yy) for (p, q, d2), yy in zip(sh, y)]
                    if totally_chiral(list(W_ANCHOR) + X) and all(mu6_ok(*m) for m in X):
                        sols_w[tuple(sorted(X))] = D_measure(X)
    else:
        esc_w.append(sh)
print("[fork] naive-even-Witten candidate solutions D<=10:", sols_w, "escal:", esc_w)
ck.check("fork: Witten convention (2 mod 4 exact vs all-even naive) does not change "
         "the D<=10 answer: same unique winner either way",
         not esc_w and set(sols_w) == {X0} and sols_w[X0] == 10)

ok = ck.finish()
sys.exit(0 if ok else 1)
