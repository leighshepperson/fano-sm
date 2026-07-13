"""
independent_gauge_colour_selftest.py -- adversarial self-validation of the twin's exact linear
algebra against sympy's independent implementation, plus property tests.
"""

import random
import sys

import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from lib_gauge_colour_twin import (
    row_hnf_transform, int_right_kernel, RowspanReducer, snf_with_vinv,
    quotient_of_lattices, identity, mat_mul, mat_vec, transpose, is_zero,
)

from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form

random.seed(20260711)

checks = []


def check(name, ok):
    checks.append((name, ok))
    print(("[PASS] " if ok else "[FAIL] ") + name)


def rand_mat(m, n, lo=-4, hi=4, density=0.8):
    return [[random.randint(lo, hi) if random.random() < density else 0
             for _ in range(n)] for _ in range(m)]


# ---- 1. HNF transform property: U*M == H, U unimodular, echelon ----
ok = True
for trial in range(40):
    m, n = random.randint(1, 8), random.randint(1, 8)
    M = rand_mat(m, n)
    H, U, r, piv = row_hnf_transform(M)
    if mat_mul(U, M) != H:
        ok = False
    dU = Matrix(U).det()
    if dU not in (1, -1):
        ok = False
    # echelon structure: pivot cols strictly increasing, zeros below rank rows
    if piv != sorted(piv) or len(piv) != r:
        ok = False
    for i in range(r, m):
        if not is_zero(H[i]):
            ok = False
check("selftest_hnf_transform_properties_40_random", ok)

# ---- 2. integer kernel: M k = 0, rank correct, saturated ----
ok = True
for trial in range(40):
    m, n = random.randint(1, 7), random.randint(1, 8)
    M = rand_mat(m, n)
    K = int_right_kernel(M)
    for k in K:
        if not is_zero(mat_vec(M, k)):
            ok = False
    rk = Matrix(M).rank()
    if len(K) != n - rk:
        ok = False
    if K:
        # saturated: SNF invariants of the basis matrix are all 1
        inv, _, _ = snf_with_vinv(K)
        if any(d != 1 for d in inv):
            ok = False
check("selftest_int_kernel_exact_and_saturated_40_random", ok)

# ---- 3. SNF invariants agree with sympy ----
ok = True
for trial in range(50):
    m, n = random.randint(1, 7), random.randint(1, 7)
    M = rand_mat(m, n, lo=-6, hi=6)
    inv, Vinv, rank = snf_with_vinv(M)
    S = smith_normal_form(Matrix(M), domain=ZZ)
    sym = sorted(abs(S[i, i]) for i in range(min(m, n)) if S[i, i] != 0)
    if sorted(inv) != sym:
        ok = False
    # divisibility chain
    for i in range(len(inv) - 1):
        if inv[i + 1] % inv[i] != 0:
            ok = False
    # Vinv rows generate the quotient factors: d_i * Vinv[i] in rowspan(M),
    # and c * Vinv[i] not in rowspan(M) for 0 < c < d_i
    red = RowspanReducer(M)
    for i, d in enumerate(inv):
        if not red.contains([d * x for x in Vinv[i]]):
            ok = False
        for c in range(1, d):
            if red.contains([c * x for x in Vinv[i]]):
                ok = False
check("selftest_snf_vs_sympy_and_generator_property_50_random", ok)

# ---- 4. RowspanReducer coords are exact ----
ok = True
for trial in range(40):
    m, n = random.randint(1, 6), random.randint(1, 8)
    B = rand_mat(m, n)
    coeff = [random.randint(-5, 5) for _ in range(m)]
    w = [sum(coeff[i] * B[i][j] for i in range(m)) for j in range(n)]
    red = RowspanReducer(B)
    c = red.coords(w)
    if c is None:
        ok = False
    else:
        w2 = [sum(c[i] * B[i][j] for i in range(m)) for j in range(n)]
        if w2 != w:
            ok = False
check("selftest_rowspan_coords_exact_40_random", ok)

# ---- 5. quotient invariants on known examples ----
inv, fr, tors = quotient_of_lattices(identity(2), [[1, 0], [0, 3]])
ok = (inv == [1, 3] and fr == 0 and len(tors) == 1 and tors[0][0] == 3)
# Z^2 / <(2,1)>  =  Z  (saturated line)
inv2, fr2, tors2 = quotient_of_lattices(identity(2), [[2, 1]])
ok = ok and (inv2 == [1] and fr2 == 1 and len(tors2) == 0)
# Z^2 / <(2,0),(0,2)> = (Z/2)^2
inv3, fr3, tors3 = quotient_of_lattices(identity(2), [[2, 0], [0, 2]])
ok = ok and (inv3 == [2, 2] and fr3 == 0 and len(tors3) == 2)
check("selftest_quotient_known_examples", ok)

nfail = sum(1 for _, o in checks if not o)
print()
if nfail == 0:
    print("ALL_CHECKS_PASSED (%d checks)" % len(checks))
else:
    print("FAILURES: %d of %d" % (nfail, len(checks)))
    sys.exit(1)
