"""
independent_gauge_colour_local_cohomology.py -- the contested the colour unit claims (adversarial twin).

Local cohomology at the Sylow-3 subgroup P = <sigma> (sigma = Frobenius of
the Singer normalizer, so the colour C3 and the Sylow C3 are the SAME
subgroup here; conjugacy of all order-3 elements was verified separately).

METHOD 1 (periodic resolution):
    ... -> Z[P] --(g-1)--> Z[P] --N--> Z[P] --(g-1)--> Z[P] --eps--> Z -> 0
  cochain complex  M --(A-I)--> M --N--> M --(A-I)--> M ...
  H^1 = ker N / im(A-I),  H^3 = same spot (period 2) but the t-action in
  degree 3 differs from degree 1 by the resolution factor.
  The t-action is computed from an EXPLICIT phi-semilinear chain map
  (phi: g -> g^2 = t^-1 g t) with u_0 = 1, u_1 = 1+g, u_2 = 2, u_3 = 2(1+g),
  every chain-map identity verified exactly in Z[C3]; the induced action on
  Hom(F_i, M) = M is m -> T . u_i(A) . m  composed with beta = T = rho(t).

METHOD 2 (bar resolution, fully independent):
  full inhomogeneous bar complex C^n = Maps(P^n, M) up to degree 4 with the
  standard differential; H^1, H^2, H^3 by exact integer SNF; the t-action on
  cochains is (t.f)(x_1..x_n) = T f(t^-1 x_1 t, ..., t^-1 x_n t) (a cochain
  map -- verified as an exact matrix identity); signs read off by exact
  membership of  t.z -/+ z  in the coboundary lattice.

Also: robustness of the signs over several (g, t) choices, the stable-element
consequence for H^*(G; St)_(3), and claim 4 (Singer block Z[zeta_3],
H^1 injectivity).
"""

import sys
import time
from itertools import product

import numpy as np

import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from lib_gauge_colour_twin import (
    Steinberg, compose, perm_inverse, perm_order, identity, transpose,
    mat_mul, mat_vec, vec_add, vec_sub, is_zero,
    int_right_kernel, RowspanReducer, snf_with_vinv, quotient_of_lattices,
    c3_mul, c3_phi, c3_eval,
)

checks = []


def check(name, ok, extra=""):
    checks.append((name, ok))
    print(("[PASS] " if ok else "[FAIL] ") + name + (("  " + extra) if extra else ""))


st = Steinberg()
G = st.G
E = tuple(range(1, 8))

# --- same canonical choices as independent_gauge_colour_rep_check.py (recomputed, not imported) ---
s7 = next(g for g in G if perm_order(g) == 7)
C7 = [E]
p = s7
while p != E:
    C7.append(p)
    p = compose(p, s7)
N7 = [h for h in G if compose(h, compose(s7, perm_inverse(h))) in set(C7)]
sigma = next(h for h in N7 if perm_order(h) == 3)
sigma2 = compose(sigma, sigma)
Ng = [h for h in G if compose(h, compose(sigma, perm_inverse(h))) in (sigma, sigma2)]
t = next(h for h in Ng if perm_order(h) == 2
         and compose(h, compose(sigma, perm_inverse(h))) == sigma2)

A = st.rho(sigma)
T = st.rho(t)
I8 = identity(8)
A2 = mat_mul(A, A)
Nmat = [[I8[r][c] + A[r][c] + A2[r][c] for c in range(8)] for r in range(8)]

check("A_has_order_3", mat_mul(A, A2) == I8 and A != I8)
check("T_is_involution", mat_mul(T, T) == I8)
Tinv = T  # t^2 = e
check("TAT^-1_equals_A2_matrix_level", mat_mul(T, mat_mul(A, Tinv)) == A2)

# =====================================================================
# METHOD 1: periodic resolution
# =====================================================================

AmI = [[A[r][c] - I8[r][c] for c in range(8)] for r in range(8)]
kerN = int_right_kernel(Nmat)              # rows = basis of ker N (saturated)
kerAmI = int_right_kernel(AmI)             # = M^{C3} = H^0(C3; St)
check("H0_C3_St_free_rank2", len(kerAmI) == 2)
check("kerN_rank_6", len(kerN) == 6)

im_AmI_gens = transpose(AmI)               # columns of (A-I) as rows
im_N_gens = transpose(Nmat)

# H^1 = H^3-spot = ker N / im(A-I)
inv1, free1, tors1 = quotient_of_lattices(kerN, im_AmI_gens)
check("H1_C3_St_periodic_eq_Z3",
      free1 == 0 and [d for d in inv1 if d > 1] == [3],
      "invariants %s" % inv1)
mu = tors1[0][1]                            # generator of the Z/3, in Z^8

# H^2 = ker(A-I) / im N   (also the Tate Hhat^0 spot)
inv2, free2, tors2 = quotient_of_lattices(kerAmI, im_N_gens)
H2_periodic = [d for d in inv2 if d > 1]
check("H2_C3_St_periodic_computed", free2 == 0,
      "invariants %s -> H2 = %s" % (inv2, H2_periodic if H2_periodic else "0"))

# H^3 (period-2): same presentation ker N / im(A-I) -- recorded as Z/3
check("H3_C3_St_periodic_eq_Z3_(period_2)",
      free1 == 0 and [d for d in inv1 if d > 1] == [3])

# --- explicit chain map for phi: g -> g^2 (= t^-1 g t), exact in Z[C3] ---
one = [1, 0, 0]
gg = [0, 1, 0]
Nring = [1, 1, 1]
gm1 = [-1, 1, 0]
u0, u1, u2, u3 = one, [1, 1, 0], [2, 0, 0], [2, 2, 0]

ok = True
# augmentation of u0 is 1
ok &= (sum(u0) == 1)
# d_1 tau_1 = tau_0 d_1 :  u1*(g-1) == phi(g-1)*u0
ok &= (c3_mul(u1, gm1) == c3_mul(c3_phi(gm1), u0))
# d_2 tau_2 = tau_1 d_2 :  u2*N == phi(N)*u1
ok &= (c3_mul(u2, Nring) == c3_mul(c3_phi(Nring), u1))
# d_3 tau_3 = tau_2 d_3 :  u3*(g-1) == phi(g-1)*u2
ok &= (c3_mul(u3, gm1) == c3_mul(c3_phi(gm1), u2))
check("chain_map_u0_u1_u2_u3_verified_in_Z[C3]", ok)

# induced maps on M:  m -> T u_i(A) m
U1 = mat_mul(T, c3_eval(u1, [I8, A, A2]))     # degree 1: T (I + A)
U3 = mat_mul(T, c3_eval(u3, [I8, A, A2]))     # degree 3: 2 T (I + A)

# sanity: U1 preserves ker N and im(A-I)
redN = RowspanReducer(kerN)
red_im = RowspanReducer(im_AmI_gens)
ok = all(redN.contains(mat_vec(U1, k)) for k in kerN)
ok &= all(red_im.contains(mat_vec(U1, w)) for w in im_AmI_gens)
check("t_action_preserves_kerN_and_im(A-I)", ok)

# chain-map ambiguity is invisible on cohomology:
# u1' = u1 + N and u3' = u3 + N induce the same map on ker N (T N m = 0 there)
ok = all(is_zero(mat_vec(mat_mul(T, Nmat), k)) for k in kerN)
check("chain_map_ambiguity_lambda_N_acts_as_zero_on_kerN", ok)


def sign_of_action(image_vec, gen, membership):
    """Return +1 / -1 according to image_vec == +/- gen mod the image lattice."""
    plus = membership.contains(vec_sub(image_vec, gen))
    minus = membership.contains(vec_add(image_vec, gen))
    assert plus != minus, "action is neither +1 nor -1 (or both) -- impossible on Z/3"
    return 1 if plus else -1


w1 = mat_vec(U1, mu)
w3 = mat_vec(U3, mu)
sign1_periodic = sign_of_action(w1, mu, red_im)
sign3_periodic = sign_of_action(w3, mu, red_im)
check("SIGN_t_on_H1_periodic_is_PLUS_1", sign1_periodic == 1,
      "computed sign = %+d" % sign1_periodic)
check("SIGN_t_on_H3_periodic_is_MINUS_1", sign3_periodic == -1,
      "computed sign = %+d" % sign3_periodic)

# =====================================================================
# METHOD 2: bar resolution (independent)
# =====================================================================

t_bar0 = time.time()
Anp = [np.array(I8, dtype=np.int64), np.array(A, dtype=np.int64),
       np.array(A2, dtype=np.int64)]


def tup_index(tup):
    ix = 0
    for v in tup:
        ix = 3 * ix + v
    return ix


def bar_differential(n):
    """Matrix of d^n : C^n -> C^{n+1} (sizes 8*3^n -> 8*3^(n+1))."""
    din, dout = 8 * 3 ** n, 8 * 3 ** (n + 1)
    D = np.zeros((dout, din), dtype=np.int64)
    for tup in product(range(3), repeat=n + 1):
        rb = tup_index(tup) * 8
        # first term: A^{x1} f(x2..x_{n+1})
        cb = tup_index(tup[1:]) * 8
        D[rb:rb + 8, cb:cb + 8] += Anp[tup[0]]
        # middle terms
        for i in range(1, n + 1):
            merged = tup[:i - 1] + (((tup[i - 1] + tup[i]) % 3),) + tup[i + 1:]
            cb = tup_index(merged) * 8
            D[rb:rb + 8, cb:cb + 8] += (-1) ** i * np.eye(8, dtype=np.int64)
        # last term: (-1)^{n+1} f(x1..xn)
        cb = tup_index(tup[:n]) * 8
        D[rb:rb + 8, cb:cb + 8] += (-1) ** (n + 1) * np.eye(8, dtype=np.int64)
    return D


def bar_taction(n):
    """Matrix of (t.f)(x) = T f(t^-1 x t) = T f(x^-1 exponents) on C^n."""
    dim = 8 * 3 ** n
    Tm = np.zeros((dim, dim), dtype=np.int64)
    Tnp = np.array(T, dtype=np.int64)
    for tup in product(range(3), repeat=n):
        rb = tup_index(tup) * 8
        src = tuple((-v) % 3 for v in tup)
        cb = tup_index(src) * 8
        Tm[rb:rb + 8, cb:cb + 8] = Tnp
    return Tm


d = [bar_differential(n) for n in range(4)]     # d0..d3
tau = [bar_taction(n) for n in range(5)]        # tau0..tau4

ok = all(not (d[n + 1] @ d[n]).any() for n in range(3))
check("bar_d_squared_zero_degrees_0_to_3", ok)
ok = all(np.array_equal(tau[n] @ tau[n], np.eye(8 * 3 ** n, dtype=np.int64))
         for n in range(5))
check("bar_t_action_is_involution", ok)
ok = all(np.array_equal(d[n] @ tau[n], tau[n + 1] @ d[n]) for n in range(4))
check("bar_t_action_is_cochain_map_degrees_0_to_3", ok)

d_py = [dd.tolist() for dd in d]

# H^1 bar
K1 = int_right_kernel(d_py[1])
inv_b1, free_b1, tors_b1 = quotient_of_lattices(K1, transpose(d_py[0]))
check("H1_C3_St_bar_eq_Z3",
      free_b1 == 0 and [x for x in inv_b1 if x > 1] == [3],
      "invariants %s (kernel rank %d)" % (inv_b1, len(K1)))
z1 = tors_b1[0][1]
red_im0 = RowspanReducer(transpose(d_py[0]))
w = (tau[1] @ np.array(z1, dtype=np.int64)).tolist()
sign1_bar = sign_of_action(w, z1, red_im0)
check("SIGN_t_on_H1_bar_is_PLUS_1", sign1_bar == 1,
      "computed sign = %+d" % sign1_bar)

# H^2 bar (consistency with periodic H^2)
K2 = int_right_kernel(d_py[2])
inv_b2, free_b2, tors_b2 = quotient_of_lattices(K2, transpose(d_py[1]))
H2_bar = [x for x in inv_b2 if x > 1]
check("H2_bar_matches_H2_periodic",
      free_b2 == 0 and H2_bar == H2_periodic,
      "bar %s vs periodic %s" % (H2_bar if H2_bar else "0",
                                 H2_periodic if H2_periodic else "0"))

# H^3 bar -- the heavy exact computation
print("  ... computing full integer kernel of d^3 (648x216), exact HNF ...")
K3 = int_right_kernel(d_py[3])
print("      kernel rank = %d   (%.1fs)" % (len(K3), time.time() - t_bar0))
inv_b3, free_b3, tors_b3 = quotient_of_lattices(K3, transpose(d_py[2]))
check("H3_C3_St_bar_eq_Z3",
      free_b3 == 0 and [x for x in inv_b3 if x > 1] == [3],
      "invariants: %d ones + %s (kernel rank %d)"
      % (sum(1 for x in inv_b3 if x == 1), [x for x in inv_b3 if x > 1], len(K3)))
z3 = tors_b3[0][1]
red_im2 = RowspanReducer(transpose(d_py[2]))
w = (tau[3] @ np.array(z3, dtype=np.int64)).tolist()
sign3_bar = sign_of_action(w, z3, red_im2)
check("SIGN_t_on_H3_bar_is_MINUS_1", sign3_bar == -1,
      "computed sign = %+d" % sign3_bar)

check("methods_agree_on_both_signs",
      sign1_bar == sign1_periodic and sign3_bar == sign3_periodic)

# =====================================================================
# robustness of the signs over the convention orbit and other Sylow-3s
# =====================================================================


def periodic_signs(g3, tt):
    """(sign on H^1, sign on H^3) for the pair (g3, tt), periodic method."""
    Ag = st.rho(g3)
    Tg = st.rho(tt)
    Ag2 = mat_mul(Ag, Ag)
    Ng_ = [[(1 if r == c else 0) + Ag[r][c] + Ag2[r][c] for c in range(8)]
           for r in range(8)]
    AmIg = [[Ag[r][c] - (1 if r == c else 0) for c in range(8)] for r in range(8)]
    kn = int_right_kernel(Ng_)
    gens = transpose(AmIg)
    invq, fr, trs = quotient_of_lattices(kn, gens)
    assert fr == 0 and [x for x in invq if x > 1] == [3]
    mug = trs[0][1]
    redg = RowspanReducer(gens)
    Ug1 = mat_mul(Tg, [[(1 if r == c else 0) + Ag[r][c] for c in range(8)]
                       for r in range(8)])
    s1 = sign_of_action(mat_vec(Ug1, mug), mug, redg)
    Ug3 = [[2 * x for x in row] for row in Ug1]
    s3 = sign_of_action(mat_vec(Ug3, mug), mug, redg)
    return s1, s3


pairs = []
# all three inverting involutions for sigma, and the generator choice sigma^2
invs = [h for h in Ng if perm_order(h) == 2
        and compose(h, compose(sigma, perm_inverse(h))) == sigma2]
for tt in invs:
    pairs.append((sigma, tt))
pairs.append((sigma2, invs[0]))
# two other Sylow-3 subgroups
others = []
for g in G:
    if perm_order(g) == 3 and g not in (sigma, sigma2):
        others.append(g)
        if len(others) == 2:
            break
for g3 in others:
    g3sq = compose(g3, g3)
    tt = next(h for h in G if perm_order(h) == 2
              and compose(h, compose(g3, perm_inverse(h))) == g3sq)
    pairs.append((g3, tt))

ok = True
detail = []
for (g3, tt) in pairs:
    s1, s3 = periodic_signs(g3, tt)
    detail.append((s1, s3))
    if (s1, s3) != (1, -1):
        ok = False
check("signs_robust_over_%d_(g,t)_choices" % len(pairs), ok,
      "all (sign_H1, sign_H3) = %s" % detail)

# =====================================================================
# stable-element consequence (Cartan-Eilenberg XII.10.1 + Burnside fusion:
# P abelian Sylow => fusion controlled by N_G(P); P cyclic of prime order
# => intersections P ^ P^x are 1 or P, so stability = N/PC-invariance;
# here C_G(P) = P and N/P = <t>, so stable = t-invariants)
# =====================================================================

H1_G_3part = "Z/3" if sign1_periodic == 1 else "0"
H3_G_3part = "Z/3" if sign3_periodic == 1 else "0"
check("stable_elements_H1_G_St_3part_eq_Z3_NONZERO", H1_G_3part == "Z/3",
      "t-invariants of H1(C3;St) = " + H1_G_3part)
check("stable_elements_H3_G_St_3part_eq_0", H3_G_3part == "0",
      "t-invariants of H3(C3;St) = " + H3_G_3part)

# =====================================================================
# claim 4: Singer block St^Sigma = Z[zeta_3], colour compatibility
# =====================================================================

As = st.rho(s7)
AsmI = [[As[r][c] - (1 if r == c else 0) for c in range(8)] for r in range(8)]
F = int_right_kernel(AsmI)                       # C7-fixed sublattice
inv_F, _, rkF = snf_with_vinv(F)
check("singer_fixed_sublattice_rank2_saturated",
      len(F) == 2 and inv_F == [1, 1])

# sigma normalizes <s7> hence acts on F; matrix S (row convention)
redF = RowspanReducer(F)
Srows = []
ok = True
for frow in F:
    img = mat_vec(A, frow)                        # A = rho(sigma)
    co = redF.coords(img)
    if co is None:
        ok = False
        break
    Srows.append(co)
check("frobenius_preserves_singer_fixed_lattice", ok)
S = Srows
S2_ = mat_mul(S, S)
ok = (mat_mul(S, S2_) == identity(2)
      and [[S2_[r][c] + S[r][c] + (1 if r == c else 0) for c in range(2)]
           for r in range(2)] == [[0, 0], [0, 0]]
      and S[0][0] + S[1][1] == -1
      and S[0][0] * S[1][1] - S[0][1] * S[1][0] == 1)
check("frobenius_acts_as_primitive_cube_root_x2+x+1_eq_0_det1_tr-1", ok,
      "S = %s  =>  St^Sigma = Z[zeta_3], Frobenius = x zeta_3" % S)

# H^1(C3_Frobenius; St^Sigma): norm is ZERO on F, so H^1 = F / (S-1)F
NS = [[(1 if r == c else 0) + S[r][c] + S2_[r][c] for c in range(2)] for r in range(2)]
check("norm_of_frobenius_on_singer_block_is_zero", NS == [[0, 0], [0, 0]])
SmI = [[S[r][c] - (1 if r == c else 0) for c in range(2)] for r in range(2)]
invS, freeS, torsS = quotient_of_lattices(identity(2), SmI)
check("H1_C3_StSigma_eq_Z3", freeS == 0 and [x for x in invS if x > 1] == [3],
      "invariants %s" % invS)
muF_coords = torsS[0][1]
muF = [sum(muF_coords[i] * F[i][j] for i in range(2)) for j in range(8)]

# the inclusion-induced map on H^1: muF must be a 1-cocycle for sigma on St
check("singer_class_lands_in_kerN_of_big_lattice",
      is_zero(mat_vec(Nmat, muF)))
# injectivity: muF not a coboundary in the big lattice
check("colour_compatibility_injective_H1_map",
      not red_im.contains(muF),
      "muF not in (A-I)Z^8")
# identify the image against the H^1(C3;St) generator mu
cls = None
for c in (1, 2):
    if red_im.contains(vec_sub(muF, [c * x for x in mu])):
        cls = c
        break
check("singer_class_maps_to_generator_of_H1_C3_St", cls is not None,
      "image class = %s * [mu]" % cls)

# alignment documentation: the C3 used everywhere above IS the Frobenius C3
check("alignment_sylow3_equals_frobenius_C3_by_construction",
      sigma in N7 and perm_order(sigma) == 3)

nfail = sum(1 for _, o in checks if not o)
print()
print("SUMMARY: sign(t on H1) = %+d (both methods), sign(t on H3) = %+d (both methods)"
      % (sign1_periodic, sign3_periodic))
print("=> H^1(G;St)_(3) = %s, H^3(G;St)_(3) = %s (stable elements)"
      % (H1_G_3part, H3_G_3part))
if nfail == 0:
    print("ALL_CHECKS_PASSED (%d checks)" % len(checks))
else:
    print("FAILURES: %d of %d" % (nfail, len(checks)))
    sys.exit(1)
