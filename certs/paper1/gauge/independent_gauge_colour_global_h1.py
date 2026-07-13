"""
independent_gauge_colour_global_h1.py -- direct computation of H^1(G; St) and H^0(G; St),
independent of stable elements (adversarial twin, unit the colour unit).

ROUTE A (presentation-free, provably complete): a crossed homomorphism
  f: G -> M is determined by (f(a), f(b)) for any generating pair (a,b);
  the pair extends to a crossed hom iff the labelling of the FULL Cayley
  graph is consistent: f(xs) = f(x) + x.f(s) for all x in G, s in {a,b}.
  Z^1(G;M) = integer kernel of the stacked consistency conditions
  (336 edges x 8 rows = 2688 x 16).  H^1 = Z^1 / B^1 by exact SNF.

ROUTE B (Fox derivatives from the Hurwitz presentation):
  Gamma = < a, b | a^2, b^3, (ab)^7, [a,b]^4 >.  The presentation is
  validated in-session by sympy's independent Todd-Coxeter coset
  enumeration (|Gamma| = 168), and (a,b) is realized in G with the same
  relations and <a,b> = G, so Gamma = G.  Z^1 = kernel of the 32 x 16
  linearized relator matrix (Fox derivatives).  Must agree with Route A.

Also: H^0(G;St) = 0; the 2- and 7-parts of H^1(G;St) vanish (read off the
exact SNF invariants); H^1(S3;St) 3-part as an independent corroboration of
the +1 mirror sign; and the explicit global generator cocycle restricted to
the Sylow-3 hits the local generator (explicit, theorem-free verification
that the 3-part of H^1(G) injects into the t-invariants of H^1(C3)).
"""

import sys
import numpy as np

import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from lib_gauge_colour_twin import (
    Steinberg, compose, perm_inverse, perm_order, identity, transpose,
    mat_mul, mat_vec, vec_sub, is_zero,
    int_right_kernel, RowspanReducer, snf_with_vinv, quotient_of_lattices,
)

checks = []


def check(name, ok, extra=""):
    checks.append((name, ok))
    print(("[PASS] " if ok else "[FAIL] ") + name + (("  " + extra) if extra else ""))


st = Steinberg()
G = st.G
E = tuple(range(1, 8))
idx = st.idx

# ---------------------------------------------------------------
# find a Hurwitz generating pair (a, b): a^2 = b^3 = (ab)^7 = [a,b]^4 = 1
# ---------------------------------------------------------------
invol = [g for g in G if perm_order(g) == 2]
ord3 = [g for g in G if perm_order(g) == 3]


def closure(gens):
    seen = set(gens) | {E}
    frontier = list(seen)
    while frontier:
        new = []
        for x in frontier:
            for s in gens:
                y = compose(x, s)
                if y not in seen:
                    seen.add(y)
                    new.append(y)
        frontier = new
    return seen


pair = None
for a in invol:
    for b in ord3:
        ab = compose(a, b)
        if perm_order(ab) != 7:
            continue
        comm = compose(perm_inverse(a),
                       compose(perm_inverse(b), compose(a, b)))
        if perm_order(comm) != 4:
            continue
        if len(closure((a, b))) == 168:
            pair = (a, b)
            break
    if pair:
        break
check("hurwitz_pair_found_a2_b3_ab7_comm4_generating", pair is not None)
a, b = pair

# ---------------------------------------------------------------
# ROUTE A: Cayley-graph crossed homomorphisms
# ---------------------------------------------------------------
R = {g: np.array(st.rho(g), dtype=np.int64) for g in G}
I8 = np.eye(8, dtype=np.int64)
Ea = np.hstack([I8, np.zeros((8, 8), dtype=np.int64)])   # (m_a, m_b) -> m_a
Eb = np.hstack([np.zeros((8, 8), dtype=np.int64), I8])

W = {E: np.zeros((8, 16), dtype=np.int64)}
frontier = [E]
while frontier:
    new = []
    for x in frontier:
        for s, Es in ((a, Ea), (b, Eb)):
            y = compose(x, s)
            if y not in W:
                W[y] = W[x] + R[x] @ Es
                new.append(y)
    frontier = new
check("cayley_bfs_covers_group", len(W) == 168)

cond_rows = []
for x in G:
    for s, Es in ((a, Ea), (b, Eb)):
        y = compose(x, s)
        Cblk = W[x] + R[x] @ Es - W[y]
        cond_rows.extend(Cblk.tolist())
check("cayley_condition_matrix_2688x16", len(cond_rows) == 2688)

Z1 = int_right_kernel(cond_rows)
check("Z1_G_St_rank_8", len(Z1) == 8, "rank Z^1 = %d" % len(Z1))

Ra, Rb = st.rho(a), st.rho(b)
B1 = []
for k in range(8):
    row = [Ra[r][k] - (1 if r == k else 0) for r in range(8)] \
        + [Rb[r][k] - (1 if r == k else 0) for r in range(8)]
    B1.append(row)

invA, freeA, torsA = quotient_of_lattices(Z1, B1)
check("H1_G_St_cayley_eq_Z3",
      freeA == 0 and [d for d in invA if d > 1] == [3],
      "invariants %s" % invA)
check("H1_G_St_no_2_part_no_7_part",
      all(d % 2 != 0 and d % 7 != 0 for d in invA))
gen16 = torsA[0][1]        # generator crossed hom, as (f(a), f(b)) in Z^16

# ---------------------------------------------------------------
# ROUTE B: Fox derivatives from the presentation (+ coset enumeration)
# ---------------------------------------------------------------
from sympy.combinatorics.free_groups import free_group
from sympy.combinatorics.fp_groups import FpGroup

Fgrp, fa, fb = free_group("a b")
Gamma = FpGroup(Fgrp, [fa ** 2, fb ** 3, (fa * fb) ** 7,
                       (fa ** -1 * fb ** -1 * fa * fb) ** 4])
order_gamma = Gamma.order()
check("presentation_order_168_by_independent_coset_enumeration",
      order_gamma == 168, "|Gamma| = %s" % order_gamma)

relators = ["aa", "bbb", "ab" * 7, "abbab" * 4]   # [a,b] = a b^2 a b (a=a^-1, b^-1=b^2)
ok = True
fox_rows = []
for w in relators:
    prefix = E
    L = np.zeros((8, 16), dtype=np.int64)
    for ch in w:
        Es = Ea if ch == "a" else Eb
        L += R[prefix] @ Es
        prefix = compose(prefix, a if ch == "a" else b)
    if prefix != E:
        ok = False
    fox_rows.extend(L.tolist())
check("relators_evaluate_to_identity_in_G", ok)

Z1_fox = int_right_kernel(fox_rows)
redA = RowspanReducer(Z1)
redB = RowspanReducer(Z1_fox)
ok = (len(Z1_fox) == len(Z1)
      and all(redB.contains(v) for v in Z1)
      and all(redA.contains(v) for v in Z1_fox))
check("fox_kernel_equals_cayley_kernel_as_lattices", ok)

invB, freeB, torsB = quotient_of_lattices(Z1_fox, B1)
check("H1_G_St_fox_eq_Z3",
      freeB == 0 and [d for d in invB if d > 1] == [3],
      "invariants %s" % invB)

# ---------------------------------------------------------------
# H^0(G; St) = 0
# ---------------------------------------------------------------
stack = [[Ra[r][c] - (1 if r == c else 0) for c in range(8)] for r in range(8)] \
      + [[Rb[r][c] - (1 if r == c else 0) for c in range(8)] for r in range(8)]
K0 = int_right_kernel(stack)
check("H0_G_St_eq_0", len(K0) == 0)

# ---------------------------------------------------------------
# corroboration: H^1(S3; St) 3-part, S3 = N_G(<sigma>)
# ---------------------------------------------------------------
s7 = next(g for g in G if perm_order(g) == 7)
C7 = set()
p = s7
while True:
    C7.add(p)
    if p == E:
        break
    p = compose(p, s7)
N7 = [h for h in G if compose(h, compose(s7, perm_inverse(h))) in C7]
sigma = next(h for h in N7 if perm_order(h) == 3)
sigma2 = compose(sigma, sigma)
Ng = [h for h in G if compose(h, compose(sigma, perm_inverse(h))) in (sigma, sigma2)]
t = next(h for h in Ng if perm_order(h) == 2
         and compose(h, compose(sigma, perm_inverse(h))) == sigma2)

WS = {E: np.zeros((8, 16), dtype=np.int64)}
frontier = [E]
while frontier:
    new = []
    for x in frontier:
        for s, Es in ((sigma, Ea), (t, Eb)):
            y = compose(x, s)
            if y not in WS:
                WS[y] = WS[x] + R[x] @ Es
                new.append(y)
    frontier = new
check("s3_subgroup_order_6", len(WS) == 6 and set(WS) == set(Ng))

cond_s3 = []
for x in Ng:
    for s, Es in ((sigma, Ea), (t, Eb)):
        y = compose(x, s)
        cond_s3.extend((WS[x] + R[x] @ Es - WS[y]).tolist())
Z1_s3 = int_right_kernel(cond_s3)
Rsig, Rt = st.rho(sigma), st.rho(t)
B1_s3 = []
for k in range(8):
    row = [Rsig[r][k] - (1 if r == k else 0) for r in range(8)] \
        + [Rt[r][k] - (1 if r == k else 0) for r in range(8)]
    B1_s3.append(row)
invS3, freeS3, torsS3 = quotient_of_lattices(Z1_s3, B1_s3)
three_part = [d for d in invS3 if d % 3 == 0]
check("H1_S3_St_3part_eq_Z3_(corroborates_plus_sign_on_H1)",
      freeS3 == 0 and len(three_part) == 1 and three_part[0] % 9 != 0,
      "invariants %s" % invS3)

# ---------------------------------------------------------------
# explicit link: restrict the global generator cocycle to <sigma>
# ---------------------------------------------------------------
f_sigma = (W[sigma] @ np.array(gen16, dtype=np.int64)).tolist()
A = st.rho(sigma)
A2 = mat_mul(A, A)
Nmat = [[(1 if r == c else 0) + A[r][c] + A2[r][c] for c in range(8)] for r in range(8)]
AmI = [[A[r][c] - (1 if r == c else 0) for c in range(8)] for r in range(8)]
check("global_generator_restricts_to_sigma_cocycle",
      is_zero(mat_vec(Nmat, f_sigma)))
red_im = RowspanReducer(transpose(AmI))
check("restriction_to_C3_is_NONZERO_in_H1_C3_St",
      not red_im.contains(f_sigma))
# and it is t-invariant in H^1(C3;St): T(I+A) f_sigma == f_sigma mod im(A-I)
T = st.rho(t)
U1 = mat_mul(T, [[(1 if r == c else 0) + A[r][c] for c in range(8)] for r in range(8)])
check("restriction_is_t_invariant_class_(stability_seen_directly)",
      red_im.contains(vec_sub(mat_vec(U1, f_sigma), f_sigma)))

nfail = sum(1 for _, o in checks if not o)
print()
print("H^1(G;St) = Z/3 exactly (invariants %s): 3-part Z/3, 2-part 0, 7-part 0"
      % invA)
if nfail == 0:
    print("ALL_CHECKS_PASSED (%d checks)" % len(checks))
else:
    print("FAILURES: %d of %d" % (nfail, len(checks)))
    sys.exit(1)
