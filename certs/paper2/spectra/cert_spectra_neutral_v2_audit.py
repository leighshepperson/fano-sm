#!/usr/bin/env python
"""the flavour-shadow suite-N V2 HOSTILE SMUGGLE AUDIT — exact checks + sibling menu.

Named [PASS]/[FAIL] checks; exact sympy arithmetic throughout.
"""
import itertools
import sympy as sp

sq2 = sp.sqrt(2)
checks = []


def check(name, cond):
    ok = bool(cond)
    checks.append((name, ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")


# ---------------------------------------------------------------- Fano incidence
# Fano plane lines (points 0..6, standard difference-set construction {1,2,4} mod 7)
lines = [sorted(((1 + s) % 7, (2 + s) % 7, (4 + s) % 7)) for s in range(7)]
N = sp.Matrix(7, 7, lambda i, j: 1 if j in lines[i] else 0)
NNT = N * N.T
check("incidence_NNT_eq_2I_plus_J", NNT == 2 * sp.eye(7) + sp.ones(7, 7))
ev = NNT.eigenvals()
check("transverse_eigenvalue_2_mult_6", ev.get(sp.Integer(2), 0) == 6)
check("allones_eigenvalue_9_mult_1", ev.get(sp.Integer(9), 0) == 1)
check("detN_squared_576", (N.det()) ** 2 == 576)  # det NN^T = 2^6*9

# ---------------------------------------------------------------- Pell arithmetic
u1 = 1 + sq2                       # fundamental unit, norm -1
check("fundamental_unit_norm_minus1", sp.expand((1 + sq2) * (1 - sq2)) == -1)
u2 = sp.expand(u1 ** 2)
check("u2_is_3_plus_2sqrt2", u2 == 3 + 2 * sq2)
check("u2_totally_positive", sp.simplify(3 - 2 * sq2) > 0)
check("u1_NOT_totally_positive", (1 - sq2) < 0)

B = sp.Matrix([[6, -1], [1, 0]])
check("companion_B_satisfies_B2_6B_I", (B * B - 6 * B + sp.eye(2)).is_zero_matrix)
evB = sorted(B.eigenvals().keys(), key=lambda x: sp.N(x))
check("B_eigenvalues_3pm2sqrt2",
      sp.simplify(evB[0] - (3 - 2 * sq2)) == 0 and sp.simplify(evB[1] - (3 + 2 * sq2)) == 0)

# ---------------------------------------------------------------- half-transfer C
b = sp.symbols('b', integer=True)
det_cond = sp.solve(sp.Eq(2 - b ** 2, 1), b)
check("det_one_forces_b_pm1", sorted(det_cond) == [-1, 1])
C = sp.Matrix([[sq2, 1], [1, sq2]])
Cm = sp.Matrix([[sq2, -1], [-1, sq2]])
D = sp.diag(1, -1)
check("chamber_conjugation_flips_b", sp.simplify(D * C * D - Cm).is_zero_matrix)
check("chamber_same_eigenvalues", C.eigenvals() == Cm.eigenvals())
evC = sorted(C.eigenvals().keys(), key=lambda x: sp.N(x))
check("C_eigenvalues_sqrt2_pm_1",
      sp.simplify(evC[1] - (sq2 + 1)) == 0 and sp.simplify(evC[0] - (sq2 - 1)) == 0)
# NOTE: C's large eigenvalue 1+sqrt2 has norm -1 -> C is NOT the totally positive unit;
# C^2 is.
C2 = sp.expand(C * C)
check("C2_matrix", C2 == sp.Matrix([[3, 2 * sq2], [2 * sq2, 3]]))
evC2 = sorted(C2.eigenvals().keys(), key=lambda x: sp.N(x))
check("C2_eigenvalues_3pm2sqrt2",
      sp.simplify(evC2[1] - (3 + 2 * sq2)) == 0 and sp.simplify(evC2[0] - (3 - 2 * sq2)) == 0)

M = sp.expand(C2 - sp.eye(2))
M2 = sp.expand(M * M)
evM2 = sorted(M2.eigenvals().keys(), key=lambda x: sp.N(x))
check("C2mI_sq_eigenvalues_12pm8sqrt2",
      sp.simplify(evM2[1] - (12 + 8 * sq2)) == 0 and sp.simplify(evM2[0] - (12 - 8 * sq2)) == 0)
ratio = sp.simplify((12 + 8 * sq2) / (12 - 8 * sq2))
check("ratio_identity_17_plus_12sqrt2", sp.simplify(ratio - (17 + 12 * sq2)) == 0)
check("17_12sqrt2_is_u1_pow4", sp.expand(u1 ** 4) == 17 + 12 * sq2)
check("17_12sqrt2_is_u2_sq", sp.expand(u2 ** 2) == 17 + 12 * sq2)

# ---------------------------------------------------------------- SHIFT NO-OP LEMMA
# For ANY det-1 matrix with reciprocal eigenvalue pair (lam, 1/lam), lam>1:
#   eigenvalue ratio of A            = lam^2
#   squared-gap ratio of (A - I)^2   = ((lam-1)/(1/lam - 1))^2 = lam^2
# i.e. the "- I" shift and the extra squaring EXACTLY cancel: the readout of any
# such return A is always lam^2, period.  The C^2 - I construction is a no-op
# dressing of "eigenvalue ratio of C^2".
lam = sp.symbols('lam', positive=True)
shift_ratio = sp.simplify(((lam - 1) / (1 / lam - 1)) ** 2)
check("shift_noop_lemma_symbolic", sp.simplify(shift_ratio - lam ** 2) == 0)
evratio = sp.simplify(lam / (1 / lam))
check("plain_eigenratio_equals_lam_sq", sp.simplify(evratio - lam ** 2) == 0)

# Concrete: C-I route gives u1^2, C^2-I gives u1^4, C^3-I gives u1^6.
for k in (1, 2, 3):
    Ck = sp.expand(C ** k)
    Mk = sp.expand((Ck - sp.eye(2)) ** 2)
    evk = sorted(Mk.eigenvals().keys(), key=lambda x: sp.N(x))
    r = sp.radsimp(sp.nsimplify(evk[1] / evk[0], [sq2]))
    check(f"CkmI_sq_ratio_k{k}_is_u1_pow_{2*k}",
          sp.expand(r - sp.expand(u1 ** (2 * k))) == 0)

# B route gives the SAME number without any half-transfer:
evB2 = sp.simplify(evB[1] / evB[0])
check("B_eigenratio_already_17_12sqrt2", sp.simplify(evB2 - (17 + 12 * sq2)) == 0)

# ---------------------------------------------------------------- S3 / radical point
# PGL2(F3) ~ S4 acts on the 4 points of P^1(F_3); point stabilizer has order 6 (S3)
# and the action is TRANSITIVE (all four points conjugate -> radical not selectable
# from the abstract line: the parent audit's own obstruction).
import itertools as it
F3 = [0, 1, 2]
pts = []  # projective points as normalized pairs
for x in [(1, 0), (0, 1), (1, 1), (1, 2)]:
    pts.append(x)


def act(g, p):
    a, bb, c, d = g
    x, y = p
    xx, yy = (a * x + bb * y) % 3, (c * x + d * y) % 3
    if xx != 0:
        inv = pow(xx, 1, 3)
        # normalize: scale so first nonzero coord is 1
        s = pow(xx, -1, 3)
        return ((xx * s) % 3, (yy * s) % 3)
    s = pow(yy, -1, 3)
    return (0, (yy * s) % 3)


gl = [g for g in it.product(F3, repeat=4) if (g[0] * g[3] - g[1] * g[2]) % 3 != 0]
# PGL2(F3) = GL2(F3)/centre {I, 2I}
seen = set()
pgl = []
for g in gl:
    g2 = tuple((2 * x) % 3 for x in g)
    if g2 in seen:
        continue
    seen.add(g)
    pgl.append(g)
check("PGL2F3_order_24", len(pgl) == 24)
orb = {act(g, pts[0]) for g in pgl}
check("action_transitive_all_4_points_conjugate", len(orb) == 4)
stab = [g for g in pgl if act(g, pts[0]) == pts[0]]
check("point_stabilizer_order_6_S3", len(stab) == 6)

# C^3 = 1 + Std_2 splitting: projection I - J/3 has kernel <(1,1,1)>
P = sp.eye(3) - sp.ones(3, 3) / 3
check("projection_kernel_is_111", (P * sp.Matrix([1, 1, 1])).is_zero_matrix)
check("projection_rank_2", P.rank() == 2)

# ---------------------------------------------------------------- SIBLING MENU
print("\n================ SIBLING MENU (equally-canonical variants) ================")
menu = []


def add(name, val, prov):
    menu.append((name, sp.simplify(val), prov))


# unit-power ladder reachable by variant conventions
add("u^1 = 1+sqrt2", u1, "fundamental unit itself (norm -1 kept; e.g. unsquared gap of C-I route read as sqrt)")
add("u^2 = 3+2sqrt2", u2, "totally positive unit / C eigenvalue ratio / (C-I)^2 gap ratio / UNSQUARED gap ratio of C^2-I")
add("u^3 = 7+5sqrt2", sp.expand(u1**3), "cube of fundamental unit (odd-power convention, norm -1)")
add("u^4 = 17+12sqrt2 [CLAIMED]", sp.expand(u1**4), "C^2 route: (C^2-I)^2 gap ratio = C^2 eigenratio = B eigenratio")
add("u^5", sp.expand(u1**5), "fifth power (odd-power convention)")
add("u^6 = 197.99", sp.expand(u1**6), "C^3 half-transfer route / (C^3-I)^2 gap ratio / cube of positive unit")
add("u^8 = 1153.98", sp.expand(u1**8), "masses = eigenvalues of C^2 directly -> Delta m^2 ratio = (u^4)^2")
# non-Pell siblings from the SAME incidence identity
add("9/2", sp.Rational(9, 2), "full-form eigenvalue ratio of NN^T (9 on all-ones vs 2 transverse) — no transverse restriction")
add("9", sp.Integer(9), "all-ones eigenvalue of NN^T taken alone")
add("2", sp.Integer(2), "transverse eigenvalue taken alone")
add("81/4", sp.Rational(81, 4), "squared full-form ratio (same squaring convention applied to 9/2)")
add("(9/2)^... trace tr(C^2)=6", sp.Integer(6), "trace readout of the return (trace of B or C^2)")
add("det/norm 576 = (det N)^2", sp.Integer(576), "determinant readout of incidence")

for name, val, prov in menu:
    print(f"  {sp.N(val, 8):>12}  {name:<32}  <- {prov}")

print(f"\nMENU SIZE (distinct numeric readouts): {len(set(sp.N(v, 20) for _, v, _ in menu))}")

# density near 34: which menu entries land within +-5% of 33.97
near = [(n, sp.N(v, 6)) for n, v, _ in menu if abs(sp.N(v) - 33.97) / 33.97 < 0.05]
print(f"menu entries within 5% of 33.97: {near}")

# NuFIT-style band check (illustrative): observed ratio ~ 33.8 +/- ~1
obs_lo, obs_hi = 32.4, 35.3   # generous +-4% band
inband = [(n, sp.N(v, 6)) for n, v, _ in menu if obs_lo < sp.N(v) < obs_hi]
print(f"menu entries inside generous observational band [{obs_lo},{obs_hi}]: {inband}")
check("only_u4_lands_in_band", len(inband) == 1)

print()
if all(ok for _, ok in checks):
    print("ALL_CHECKS_PASSED")
else:
    print("SOME_CHECKS_FAILED:", [n for n, ok in checks if not ok])
