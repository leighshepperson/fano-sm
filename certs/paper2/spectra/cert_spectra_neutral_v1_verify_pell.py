#!/usr/bin/env python
"""the flavour-shadow suite-N V1: exact verification of thm:neutral (neutral Pell theorem).

Fresh code, exact arithmetic (sympy). Checks (a)-(e) of the registration.
Source: fano_heawood_finite_shape_theorem.tex thm:neutral (~lines 2056-2160).
"""
import itertools
import sympy as sp
from sympy import sqrt, Rational, Matrix, eye, ones, zeros, simplify, nsimplify

CHECKS = []


def check(name, cond, detail=""):
    status = "PASS" if cond else "FAIL"
    CHECKS.append((name, cond))
    print(f"[{status}] {name}" + (f" -- {detail}" if detail else ""))


# ---------------------------------------------------------------------------
# (a) Fano plane built from scratch: points = nonzero vectors of F_2^3,
#     lines = kernels of nonzero functionals. Incidence N: N[l,p] = 1 iff
#     point p lies on line l (i.e. <l,p> = 0 over F_2).
# ---------------------------------------------------------------------------
pts = [v for v in itertools.product((0, 1), repeat=3) if any(v)]
assert len(pts) == 7
N = Matrix(7, 7, lambda l, p: 1 if sum(a * b for a, b in zip(pts[l], pts[p])) % 2 == 0 else 0)

# sanity: 3 points per line, 3 lines per point, two lines meet once
check("a1_line_sizes", all(sum(N.row(i)) == 3 for i in range(7)) and all(sum(N.col(j)) == 3 for j in range(7)),
      "each line has 3 points, each point on 3 lines")
G = N * N.T
J7 = ones(7, 7)
check("a2_NNT_eq_2I_plus_J", G == 2 * eye(7) + J7, "NN^T = 2I + J exactly")

# transverse subspace = orthogonal complement of all-ones; on it the form is 2I.
P7 = eye(7) - J7 / 7  # orthogonal projector onto transverse subspace
check("a3_transverse_form_2I", simplify(P7 * G * P7 - 2 * P7) == zeros(7, 7),
      "P(NN^T)P = 2P: form restricts to 2*identity on transverse subspace")
# explicit basis check: v_i = e_i - e_7, i=1..6; Gram in G equals Gram in 2I
Vb = Matrix.hstack(*[Matrix([1 if k == i else (-1 if k == 6 else 0) for k in range(7)]) for i in range(6)])
check("a4_transverse_basis_gram", (Vb.T * G * Vb) == 2 * (Vb.T * Vb),
      "on an explicit basis of the sum-zero space, x^T NN^T y = 2 x^T y")

# ---------------------------------------------------------------------------
# (b) Z[sqrt2] unit arithmetic.
# ---------------------------------------------------------------------------
s2 = sqrt(2)


def norm(a, b):  # N(a + b*sqrt2)
    return a * a - 2 * b * b


check("b1_fund_unit_norm", norm(1, 1) == -1, "N(1+sqrt2) = -1")

# fundamentality: no unit u = a+b*sqrt2 with 1 < u < 1+sqrt2. For units >1,
# a,b >= 1 (standard), so enumerate small a,b exhaustively well past the bound.
fund_ok = True
for a in range(0, 10):
    for b in range(0, 10):
        if norm(a, b) in (1, -1):
            u = a + b * s2
            if 1 < u < 1 + s2 and sp.simplify(u - (1 + s2)) != 0:
                fund_ok = False
check("b2_fund_unit_minimal", fund_ok, "no unit strictly between 1 and 1+sqrt2 (a,b < 10 exhaustive; units>1 have small coeffs)")

check("b3_1plussqrt2_not_totally_positive", sp.simplify(1 - s2) < 0, "conjugate 1-sqrt2 < 0")
sq = sp.expand((1 + s2) ** 2)
check("b4_square_is_3plus2sqrt2", sq == 3 + 2 * s2, "(1+sqrt2)^2 = 3+2sqrt2")
check("b5_totally_positive", (3 + 2 * s2 > 0) and (3 - 2 * s2 > 0) and norm(3, 2) == 1,
      "3+2sqrt2 and conjugate 3-2sqrt2 both positive, norm +1")
check("b6_inverse", sp.expand((3 + 2 * s2) * (3 - 2 * s2)) == 1, "(3+2sqrt2)^{-1} = 3-2sqrt2")
# primitivity as totally positive unit: the totally positive units >1 are (1+sqrt2)^{2k}; smallest is (1+sqrt2)^2.
tp_min_ok = True
for a in range(0, 10):
    for b in range(-9, 10):
        if norm(a, b) == 1:
            u = a + b * s2
            uc = a - b * s2
            if u > 1 and uc > 0 and sp.simplify(u - (3 + 2 * s2)) < 0:
                tp_min_ok = False
check("b7_primitive_totally_positive", tp_min_ok, "no totally positive unit in (1, 3+2sqrt2) with |a|,|b|<10")

B = Matrix([[6, -1], [1, 0]])
check("b8_companion_identity", (B * B - 6 * B + eye(2)) == zeros(2, 2), "B^2 - 6B + I = 0")
evB = B.eigenvals()
check("b9_companion_eigenvalues",
      set(sp.simplify(e) for e in evB) == {sp.simplify(3 + 2 * s2), sp.simplify(3 - 2 * s2)},
      "eigenvalues of B are 3+-2sqrt2")

# ---------------------------------------------------------------------------
# (c) The half-transfer C_b.
# ---------------------------------------------------------------------------
b = sp.symbols('b')
Cb = Matrix([[s2, b], [b, s2]])
det_solutions = sp.solve(sp.Eq(Cb.det(), 1), b)
check("c1_det_one_forces_b", set(det_solutions) == {-1, 1}, "det C_b = 2-b^2 = 1 forces b = +-1")

D = sp.diag(1, -1)
C1 = Matrix([[s2, 1], [1, s2]])
Cm1 = Matrix([[s2, -1], [-1, s2]])
check("c2_chamber_flip", sp.simplify(D * C1 * D.inv() - Cm1) == zeros(2, 2),
      "diag(1,-1)-conjugation sends b=+1 to b=-1")
check("c2b_flip_preserves_spectrum",
      set(map(sp.simplify, C1.eigenvals())) == set(map(sp.simplify, Cm1.eigenvals())),
      "the flip preserves the two eigenvalues")

C2 = sp.expand(C1 * C1)
check("c3_C_squared", C2 == Matrix([[3, 2 * s2], [2 * s2, 3]]), "C^2 = [[3,2sqrt2],[2sqrt2,3]]")
check("c4_C2_eigenvalues",
      set(map(sp.simplify, C2.eigenvals())) == {sp.simplify(3 + 2 * s2), sp.simplify(3 - 2 * s2)},
      "eigenvalues of C^2 are 3+-2sqrt2")

# ---------------------------------------------------------------------------
# (d) The readout.
# ---------------------------------------------------------------------------
M = sp.expand((C2 - eye(2)) ** 2)
evM = sorted((sp.simplify(e) for e in M.eigenvals()), key=lambda x: sp.N(x))
check("d1_readout_eigenvalues",
      evM == [sp.simplify(12 - 8 * s2), sp.simplify(12 + 8 * s2)],
      "eigenvalues of (C^2-I)^2 are 12-+8sqrt2")
ratio = sp.radsimp((12 + 8 * s2) / (12 - 8 * s2))
check("d2_ratio_exact", sp.simplify(ratio - (17 + 12 * s2)) == 0, "(12+8sqrt2)/(12-8sqrt2) = 17+12sqrt2 exactly")
check("d3_ratio_is_unit_squared", sp.expand((3 + 2 * s2) ** 2) == 17 + 12 * s2, "(3+2sqrt2)^2 = 17+12sqrt2")
num = sp.N(17 + 12 * s2, 20)
check("d4_numeric", abs(num - sp.Float("33.970562748477140585", 20)) < sp.Float("1e-15"),
      f"17+12sqrt2 = {num}")
# Y_N^* Y_N = (C^2-I)^2 for any isometric embedding W (W^*W = I_2), symbol-free check:
W = Matrix([[1, 0], [0, 1], [0, 0]])  # a concrete isometry C^2 -> C^3
YN = W * (C2 - eye(2))
check("d5_YN_gram", sp.expand(YN.T * YN) == M, "Y_N^T Y_N = (C^2-I)^2 for isometric W; rank-2 image in C^3")
check("d5b_one_null_direction", YN.rank() == 2, "source rank 2, target dim 3: exactly one null direction")

# ---------------------------------------------------------------------------
# (e) PGL2(F3) = S4; radical-point stabilizer = S3; C^3 = 1 + Std_2.
# ---------------------------------------------------------------------------
p = 3
# projective line P^1(F3): 4 points, normalized representatives
proj_pts = [(1, 0)] + [(x, 1) for x in range(p)]


def normalize(v):
    x, y = v[0] % p, v[1] % p
    if y != 0:
        yin = pow(y, -1, p)
        return ((x * yin) % p, 1)
    xin = pow(x, -1, p)
    return (1, 0)


# all invertible 2x2 over F3, as action on P^1 (i.e., PGL2(F3) as a permutation group)
perms = set()
for a1, a2, a3, a4 in itertools.product(range(p), repeat=4):
    if (a1 * a4 - a2 * a3) % p == 0:
        continue
    perm = tuple(proj_pts.index(normalize((a1 * x + a2 * y, a3 * x + a4 * y))) for (x, y) in proj_pts)
    perms.add(perm)
check("e1_PGL2F3_order24", len(perms) == 24, "PGL2(F3) has order 24 acting faithfully on the 4 points of P^1(F3)")

# S4 check: the action on 4 points is faithful (order 24 = |S4|) and is all of S4
import math
all_s4 = set(itertools.permutations(range(4)))
check("e2_PGL2F3_is_S4", perms == all_s4, "the permutation image is the full symmetric group S4")

# stabilizer of one point (the 'radical point' = distinguished quotient point); take point 0 = (1:0)
stab = [g for g in perms if g[0] == 0]
check("e3_stabilizer_order6", len(stab) == 6, "point stabilizer has order 6")
induced = set(tuple(g[i] - 1 for i in (1, 2, 3)) for g in stab)  # action on the 3 remaining points
check("e4_stabilizer_is_S3", induced == set(itertools.permutations(range(3))),
      "stabilizer acts on the 3 non-fixed points as the full S3")

# S3 permutation representation on C^3 splits as trivial + Std_2 with projector I - J/3
J3 = ones(3, 3)
P3 = eye(3) - J3 / 3
perm_mats = [Matrix(3, 3, lambda i, j: 1 if g[j] == i else 0) for g in induced]
check("e5_projector", sp.simplify(P3 * P3 - P3) == zeros(3, 3) and P3 * Matrix([1, 1, 1]) == zeros(3, 1),
      "I-J/3 is idempotent with kernel <(1,1,1)>")
check("e6_projector_equivariant", all(sp.simplify(g * P3 - P3 * g) == zeros(3, 3) for g in perm_mats),
      "I-J/3 commutes with the whole S3 action (splitting is equivariant)")
check("e7_trivial_summand", all(g * Matrix([1, 1, 1]) == Matrix([1, 1, 1]) for g in perm_mats),
      "<(1,1,1)> is the trivial summand")
# irreducibility of Std_2 by character norm: chi_perm(g) = #fixed points; chi_std = chi_perm - 1
chi_norm = Rational(0)
for g in induced:
    fixed = sum(1 for i in range(3) if g[i] == i)
    chi_norm += (fixed - 1) ** 2
chi_norm = chi_norm / 6
check("e8_Std2_irreducible", chi_norm == 1, "character norm of Std_2 equals 1: irreducible, so C^3 = 1 + Std_2")

# ---------------------------------------------------------------------------
print()
n_pass = sum(1 for _, ok in CHECKS if ok)
n_fail = len(CHECKS) - n_pass
print(f"{n_pass} passed, {n_fail} failed of {len(CHECKS)}")
if n_fail == 0:
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED")
    raise SystemExit(1)
