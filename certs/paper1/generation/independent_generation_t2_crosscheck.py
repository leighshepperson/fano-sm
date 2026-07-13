"""t2: independent cross-checks of the t1 machinery.
 (a) randomized verification of the integer linear solver (SNF) against
     exhaustive box enumeration;
 (b) fully independent banded brute-force (second code path, no SNF, no sympy
     root-finding) over all admissible shapes at D<=10 with |y|<=30;
 (c) diagnostic: per-admissible-shape kernel dimension k and kill reason."""
import os
import sys, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_generation_twin import *
from independent_generation_enum import *

ck = Checks()
random.seed(20260711)

# ---------- (a) randomized SNF solver verification ----------
def box_solutions(M, b, lo, hi, n):
    sols = set()
    def rec(i, u):
        if i == n:
            if all(sum(M[r][j] * u[j] for j in range(n)) == b[r] for r in range(len(M))):
                sols.add(tuple(u))
            return
        for v in range(lo, hi + 1):
            rec(i + 1, u + [v])
    rec(0, [])
    return sols

def in_lattice(u, u0, basis, n):
    """Is u in u0 + Z-span(basis)? basis columns are independent (SNF V unimodular)."""
    import sympy as sp
    k = len(basis)
    d = sp.Matrix([u[i] - u0[i] for i in range(n)])
    if k == 0:
        return all(x == 0 for x in d)
    A = sp.Matrix(n, k, lambda i, j: basis[j][i])
    t = (A.T * A).inv() * (A.T * d)   # exact rational; unique since full column rank
    if A * t != d:
        return False
    return all(x.is_integer for x in t)

fails = 0
for trial in range(300):
    m = random.randint(1, 3)
    n = random.randint(1, 4)
    M = [[random.randint(-4, 4) for _ in range(n)] for _ in range(m)]
    b = [random.randint(-6, 6) for _ in range(m)]
    u0, basis = solve_integer_linear(M, b)
    if u0 is not None:
        # lattice points really solve the system
        if not all(sum(M[r][j] * u0[j] for j in range(n)) == b[r] for r in range(m)):
            fails += 1; continue
        if not all(all(sum(M[r][j] * v[j] for j in range(n)) == 0 for r in range(m)) for v in basis):
            fails += 1; continue
    bs = box_solutions(M, b, -4, 4, n)
    if u0 is None:
        if bs:
            fails += 1
        continue
    # completeness: every exhaustive box solution lies on the lattice
    if not all(in_lattice(u, u0, basis, n) for u in bs):
        fails += 1
ck.check("SNF integer solver: 300 randomized trials vs exhaustive box", fails == 0,
         f"failures: {fails}")

# ---------- (b) independent banded brute force at D<=10, |y|<=30 ----------
BAND = 30
shapes10 = shapes_upto(10)
adm = [s for s in shapes10 if shape_admissible(s)]

def brute_shape(shape, band=BAND):
    """All y assignments with mu6 congruence, |y|<=band, satisfying E1,E2,E3,cubic,
    chirality. Independent arithmetic (no SNF)."""
    n = len(shape)
    coefs1 = [2 * d2 * int(2 * T3(p, q)) for (p, q, d2) in shape]      # 4*d2*T3 (int)
    # E1 doubled again to keep ints: use 4*d2*T3*y = -4
    coefs2 = [dim3(p, q) * d2 * (d2 * d2 - 1) for (p, q, d2) in shape]  # = 12*dim3*T2
    coefs3 = [dim3(p, q) * d2 for (p, q, d2) in shape]
    targ1, targ2, targ3 = -4, 18, 0
    ys_options = []
    for (p, q, d2) in shape:
        r = mu6_residue(p, q, d2)
        opts = [y for y in range(-band, band + 1) if y % 6 == r]
        ys_options.append(opts)
    maxrem1 = [0] * (n + 1)
    maxrem2 = [0] * (n + 1)
    maxrem3 = [0] * (n + 1)
    for i in range(n - 1, -1, -1):
        maxrem1[i] = maxrem1[i + 1] + abs(coefs1[i]) * band
        maxrem2[i] = maxrem2[i + 1] + abs(coefs2[i]) * band
        maxrem3[i] = maxrem3[i + 1] + abs(coefs3[i]) * band
    found = []
    def rec(i, s1, s2, s3, y):
        if abs(targ1 - s1) > maxrem1[i] or abs(targ2 - s2) > maxrem2[i] or abs(targ3 - s3) > maxrem3[i]:
            return
        if i == n:
            X = [(p, q, d2, yy) for (p, q, d2), yy in zip(shape, y)]
            if sum(c * yy ** 3 for c, yy in zip(coefs3, y)) != 30:
                return
            if not totally_chiral(list(W_ANCHOR) + X):
                return
            found.append(tuple(sorted(X)))
            return
        for yy in ys_options[i]:
            rec(i + 1, s1 + coefs1[i] * yy, s2 + coefs2[i] * yy, s3 + coefs3[i] * yy, y + [yy])
    rec(0, 0, 0, 0, [])
    return set(found)

bf_solutions = set()
for sh in adm:
    bf_solutions |= brute_shape(sh)
X0 = tuple(sorted([(0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 1, 6)]))
print(f"[brute] banded brute-force solutions at D<=10, |y|<={BAND}: {sorted(bf_solutions)}")
ck.check("brute force (independent path) finds exactly {X0} at D<=10 in band",
         bf_solutions == {X0})
for X in bf_solutions:
    ck.check(f"brute-force solution re-verified by anomaly_report: {X}",
             all_anomalies_vanish(list(W_ANCHOR) + list(X)))

# ---------- (c) diagnostics on the 18 admissible shapes ----------
print("\n[diag] admissible shapes at D<=10 (shape | D | n | k | status):")
for sh in adm:
    M, c, r = linear_data(sh)
    u0, basis = solve_integer_linear(M, c)
    k = len(basis) if basis is not None else None
    sols, st = solve_shape(sh)
    Dsh = sum(slot_dim(s) for s in sh)
    print(f"   {sh} | D={Dsh} | n={len(sh)} | k={'-' if u0 is None else k} | {st}"
          + (f" | sols={sorted(sols)}" if sols else ""))

ok = ck.finish()
sys.exit(0 if ok else 1)
