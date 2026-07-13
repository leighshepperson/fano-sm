"""
independent_gauge_colour_rep_check.py -- construction-level claims for unit the colour unit (adversarial twin).

  * Fano plane / Heawood incidence boundary (14 x 21), rank 13.
  * St = saturated integer kernel, rank 8; fundamental-cycle basis is a
    saturated Z-basis (SNF of the 8x21 basis matrix = identity block).
  * rho: G -> GL_8(Z) explicit; well-defined (exact re-expansion check for
    all 168 elements); homomorphism verified EXHAUSTIVELY on all 168^2
    pairs; faithful.
  * character of rho equals the Steinberg character (8,0,-1,0,1,1) on the
    classes ordered (1a,2a,3a,4a,7a,7b); irreducibility via sum chi^2 = |G|.
  * Sylow-3 is C3 (56 elements of order 3, 28 subgroups, n_3 = 28);
    C_G(g) = <g>; N_G(<g>) has order 6, nonabelian (= S3); an inverting
    involution t exists; all order-3 elements are G-conjugate (fusion) and
    an explicit conjugator aligning a generic order-3 element with the
    Singer-normalizer Frobenius element is exhibited.
"""

import sys
import numpy as np

import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from lib_gauge_colour_twin import (
    Steinberg, compose, perm_inverse, perm_order, identity,
    row_hnf_transform, snf_with_vinv, int_right_kernel, mat_mul, is_zero,
)

checks = []


def check(name, ok, extra=""):
    checks.append((name, ok))
    print(("[PASS] " if ok else "[FAIL] ") + name + (("  " + extra) if extra else ""))


st = Steinberg()
G = st.G
E = tuple(range(1, 8))

# ---- construction ----
check("group_order_168", len(G) == 168)
check("fano_7_points_7_lines_21_incidences",
      len(st.lines) == 7 and len(st.edges) == 21
      and all(len(L) == 3 for L in st.lines)
      and len(set(st.edges)) == 21)

# each pair of points on exactly one line
ok = True
for a in range(1, 8):
    for b in range(a + 1, 8):
        if sum(1 for L in st.lines if a in L and b in L) != 1:
            ok = False
check("fano_axiom_two_points_one_line", ok)

_, _, rD, _ = row_hnf_transform(st.D)
check("boundary_14x21_rank_13", rD == 13)

# basis cycles lie in ker D
ok = all(is_zero([sum(st.D[r][e] * c[e] for e in range(21)) for r in range(14)])
         for c in st.basis)
check("cycle_basis_in_kernel", ok)

inv_b, _, rk_b = snf_with_vinv(st.basis)
check("st_rank8_saturated_basis", rk_b == 8 and inv_b == [1] * 8,
      "SNF invariants of 8x21 basis = %s" % inv_b)

# independent kernel computation must give the same lattice
K_direct = int_right_kernel(st.D)
from lib_gauge_colour_twin import RowspanReducer
red_basis = RowspanReducer(st.basis)
red_direct = RowspanReducer(K_direct)
ok = (len(K_direct) == 8
      and all(red_basis.contains(k) for k in K_direct)
      and all(red_direct.contains(c) for c in st.basis))
check("st_equals_full_integer_kernel_both_inclusions", ok)

# ---- rho: well-defined, homomorphism (exhaustive), faithful ----
ok = all(st.verify_rho_column(g) for g in G)
check("rho_well_defined_all_168_exact_reexpansion", ok)

R = np.array([st.rho(g) for g in G], dtype=np.int64)
idx = st.idx
mult = np.zeros((168, 168), dtype=np.int64)
for i, g in enumerate(G):
    for j, h in enumerate(G):
        mult[i, j] = idx[compose(g, h)]

ok = True
for i in range(168):
    prod = R[i] @ R          # (168, 8, 8)
    if not np.array_equal(prod, R[mult[i]]):
        ok = False
        break
check("rho_homomorphism_exhaustive_28224_pairs", ok)

# guard against any dtype surprise: re-verify 300 random pairs in pure python
import random
random.seed(7)
ok = True
for _ in range(300):
    i, j = random.randrange(168), random.randrange(168)
    if mat_mul(st.rho(G[i]), st.rho(G[j])) != st.rho(G[int(mult[i, j])]):
        ok = False
check("rho_homomorphism_python_int_spotcheck_300", ok)

check("rho_identity_is_I", st.rho(E) == identity(8))
check("rho_faithful", len({tuple(map(tuple, st.rho(g))) for g in G}) == 168)

# ---- conjugacy classes and Steinberg character ----
elem_class = {}
classes = []
for g in G:
    if g in elem_class:
        continue
    cls = set()
    for h in G:
        cls.add(compose(h, compose(g, perm_inverse(h))))
    ci = len(classes)
    classes.append(sorted(cls))
    for x in cls:
        elem_class[x] = ci

class_data = []
for cls in classes:
    reps = cls[0]
    o = perm_order(reps)
    traces = {sum(st.rho(x)[i][i] for i in range(8)) for x in cls}
    class_data.append((o, len(cls), traces))
check("six_conjugacy_classes", len(classes) == 6)
check("character_constant_on_classes", all(len(t) == 1 for (_, _, t) in class_data))

ordered = sorted([(o, sz, list(t)[0]) for (o, sz, t) in class_data])
expected = [(1, 1, 8), (2, 21, 0), (3, 56, -1), (4, 42, 0), (7, 24, 1), (7, 24, 1)]
check("steinberg_character_(8,0,-1,0,1,1)_on_(1a,2a,3a,4a,7a,7b)",
      ordered == expected, "got %s" % ordered)

chi2 = sum((sum(st.rho(g)[i][i] for i in range(8))) ** 2 for g in G)
check("character_norm_one_irreducible_sum_chi2_eq_168", chi2 == 168)

# ---- Sylow-3 local structure ----
order3 = [g for g in G if perm_order(g) == 3]
check("count_56_elements_of_order3", len(order3) == 56)
sylows = {frozenset((E, g, compose(g, g))) for g in order3}
check("n3_eq_28_sylow3_is_C3", len(sylows) == 28 and 28 % 3 == 1)

# choose the canonical g used downstream: the Frobenius element sigma in the
# normalizer of the first Singer C7 (documented alignment with claim 4)
s7 = next(g for g in G if perm_order(g) == 7)
C7 = [E]
p = s7
while p != E:
    C7.append(p)
    p = compose(p, s7)
C7set = set(C7)
N7 = [h for h in G
      if compose(h, compose(s7, perm_inverse(h))) in C7set]
check("normalizer_of_singer_C7_has_order_21", len(N7) == 21)
sigma = next(h for h in N7 if perm_order(h) == 3)
# which power does Frobenius induce on the Singer cycle?
conj_s = compose(sigma, compose(s7, perm_inverse(sigma)))
kpow = C7.index(conj_s)
check("frobenius_twists_singer_nontrivially", kpow in (2, 4), "sigma s sigma^-1 = s^%d" % kpow)

g3 = sigma
g3sq = compose(g3, g3)
cent = [h for h in G if compose(h, g3) == compose(g3, h)]
check("centralizer_of_g_is_<g>", sorted(cent) == sorted([E, g3, g3sq]))

Ng = [h for h in G
      if compose(h, compose(g3, perm_inverse(h))) in (g3, g3sq)]
nonab = any(compose(x, y) != compose(y, x) for x in Ng for y in Ng)
check("normalizer_of_<g>_is_S3", len(Ng) == 6 and nonab)

invol_inverting = [h for h in Ng if perm_order(h) == 2
                   and compose(h, compose(g3, perm_inverse(h))) == g3sq]
check("three_inverting_involutions_exist", len(invol_inverting) == 3)
t = invol_inverting[0]
check("t_squared_is_identity", compose(t, t) == E)

# fusion: g and g^2 are G-conjugate (single class 3a) and conjugate inside N
check("g_and_g2_conjugate_in_G_and_in_N",
      elem_class[g3] == elem_class[g3sq]
      and compose(t, compose(g3, perm_inverse(t))) == g3sq)

# explicit alignment witness: generic first order-3 element vs sigma
g0 = order3[0]
h_wit = next((h for h in G
              if compose(h, compose(g0, perm_inverse(h))) in (g3, g3sq)), None)
check("sylow3_alignment_conjugator_exists_g0_to_sigma", h_wit is not None,
      "h g0 h^-1 in {sigma, sigma^2} for h = %s (g0 = %s)" % (h_wit, g0))

nfail = sum(1 for _, o in checks if not o)
print()
print("sigma (Frobenius, order 3) =", g3)
print("t (inverting involution)   =", t)
print("singer s (order 7)         =", s7)
if nfail == 0:
    print("ALL_CHECKS_PASSED (%d checks)" % len(checks))
else:
    print("FAILURES: %d of %d" % (nfail, len(checks)))
    sys.exit(1)
