#!/usr/bin/env python3
"""the lambda3 unit adversarial twin - part 2: free-layer claims 6 and 7.

ALLOWED INPUT: the registered construction of the Cartan forms and Salem
returns from investigation 1 (which imports the paper cert cert_7_1_deck_conductor).
I re-implement that construction FRESH below (5 lines of data + my own
reflection/return code) and never import the cert:
    attachment Cartans:  C_i = J * (affine-A2 Gram + unit attachment at
    node i) * J,  J = diag(1,-1,1,1), i = 0,1,2  (det -3 each);
    returns: all 24 orderings of the 4 simple reflections of each Cartan.
Registered representative pair used for the certificates:
    C = C_0,  M = s0 s1 s2 s3  (charpoly f = t^4 - t^3 - 3t^2 - t + 1).
The mod-3 statements are checked for ALL distinct returns of all three
Cartans, not just the representative.

Claim 6 conventions tested (the claim admits two readings of
"3 * Lambda_3^dual with the restricted form"):
  (a) LITERAL: the lattice 3*Lambda_3^dual with the restriction of the
      ambient bilinear form C.  Its Gram in any basis has det -243 != -3,
      so it CANNOT be GL_4(Z)-congruent to (Z^4, C).  Reported.
  (b) RESCALED (the sqrt(3)-rescaled dual, standard for 3-elementary
      lattices): same lattice, form C/3 -- equivalently Lambda_3^dual with
      form 3C; integral because disc(Lambda_3) = (Z/3)^3.  Certificate
      searched and exhibited.

Certificates are equivariant GL_4(Z)-congruences U found by exact search
inside the 4-dimensional integer intertwiner lattice
{X : X * op_src = op_tgt * X}, then verified by direct matrix identities.

Column-vector convention throughout, matching part 1.
"""
import itertools
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import lib_weld_lambda3_twin as il

CHECKS = []


def check(name, ok, extra=""):
    CHECKS.append((name, bool(ok)))
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                         ("  -- " + extra) if extra else ""))


F_COEFFS = [1, -1, -3, -1, 1]           # t^4 - t^3 - 3t^2 - t + 1

# =====================================================================
# fresh reconstruction of the three attachment Cartans and their returns
# =====================================================================
J = [[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]


def cartan(i):
    A = [[2, -1, -1, 0], [-1, 2, -1, 0], [-1, -1, 2, 0], [0, 0, 0, 2]]
    A[i][3] = -1
    A[3][i] = -1
    return il.mat_mul(il.mat_mul(J, A), J)

CARTANS = [cartan(i) for i in range(3)]
check("fl_cartans_det_minus3",
      all(il.mat_det_frac(Ci) == -3 for Ci in CARTANS))
check("fl_cartans_sig_3_1",
      all(il.signature_sym(Ci) == (3, 1, 0) for Ci in CARTANS))


def reflections(Cm):
    refs = []
    for i in range(4):
        S = il.eye(4)
        for j in range(4):
            S[i][j] -= Cm[i][j]
        refs.append(S)
    return refs

returns = []          # (cartan_index, M)
for ci, Cm in enumerate(CARTANS):
    refs = reflections(Cm)
    assert all(il.mat_eq(il.mat_mul(il.mat_mul(il.transpose(S), Cm), S), Cm)
               for S in refs)
    for order in itertools.permutations(range(4)):
        M = il.eye(4)
        for i in order:
            M = il.mat_mul(M, refs[i])
        returns.append((ci, M))

distinct = {}
for ci, M in returns:
    key = tuple(tuple(row) for row in M)
    distinct.setdefault(key, (M, set()))[1].add(ci)
check("fl_72_ordered_36_distinct", len(returns) == 72 and len(distinct) == 36,
      "%d ordered, %d distinct" % (len(returns), len(distinct)))
check("fl_all_returns_charpoly_f",
      all(il.charpoly_int(M) == F_COEFFS for _, M in returns))
check("fl_all_returns_preserve_their_cartan",
      all(il.mat_eq(il.mat_mul(il.mat_mul(il.transpose(M), CARTANS[ci]), M),
                    CARTANS[ci]) for ci, M in returns))

# registered representative pair for the certificates
C = CARTANS[0]
refs0 = reflections(C)
M0 = il.eye(4)
for i in (0, 1, 2, 3):
    M0 = il.mat_mul(M0, refs0[i])
check("fl_registered_pair_charpoly_f", il.charpoly_int(M0) == F_COEFFS,
      "M = s0 s1 s2 s3 of C_0")

# =====================================================================
# claim 6a: M mod 3 regular unipotent + unique invariant hyperplane,
#           for ALL 36 distinct returns
# =====================================================================
def mod3(A):
    return [[a % 3 for a in row] for row in A]


def matmul3(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(4)) % 3
             for j in range(4)] for i in range(4)]


def regular_unipotent(M):
    Nm = mod3(il.mat_sub(M, il.eye(4)))
    N2 = matmul3(Nm, Nm)
    N3 = matmul3(N2, Nm)
    N4 = matmul3(N3, Nm)
    return (not il.is_zero(N3)) and il.is_zero(N4)


def invariant_hyperplanes(M):
    """Hyperplanes of F_3^4 <-> functionals phi (normalised: first nonzero
    entry = 1), 40 of them; H_phi is M-invariant iff phi o M is proportional
    to phi.  Returns (total, list of invariant phi)."""
    Mm = mod3(M)
    seen = set()
    invariant = []
    for phi in itertools.product(range(3), repeat=4):
        if all(v == 0 for v in phi):
            continue
        lead = next(v for v in phi if v != 0)
        if lead != 1:
            continue
        seen.add(phi)
        psi = tuple(sum(phi[i] * Mm[i][j] for i in range(4)) % 3
                    for j in range(4))
        if psi == phi or psi == tuple((2 * v) % 3 for v in phi):
            invariant.append(phi)
    assert len(seen) == 40
    return len(seen), invariant

ok_ru = all(regular_unipotent(M) for M, _ in distinct.values())
check("c6_all36_mod3_regular_unipotent", ok_ru,
      "(M-I)^3 != 0 and (M-I)^4 = 0 over F_3, all 36 distinct returns")
ok_hp = True
for M, _ in distinct.values():
    total, inv = invariant_hyperplanes(M)
    if total != 40 or len(inv) != 1:
        ok_hp = False
check("c6_all36_exactly_one_invariant_hyperplane_of_40", ok_hp)

# =====================================================================
# claim 6b: Lambda_3 for the registered pair
# =====================================================================
_, inv_phis = invariant_hyperplanes(M0)
phi = inv_phis[0]
# generators of {x in Z^4 : phi.x = 0 mod 3}: 3e_i plus lifts of a basis of
# ker phi over F_3; HNF-canonicalise rows, transpose to column basis
gens = [[3 if i == j else 0 for j in range(4)] for i in range(4)]
for x in itertools.product(range(3), repeat=4):
    if any(x) and sum(phi[i] * x[i] for i in range(4)) % 3 == 0:
        gens.append(list(x))
BlamT = il.row_hnf(gens)            # 4x4, rows
Blam = il.transpose(BlamT)          # columns = basis of Lambda_3
dlam = il.mat_det_frac(Blam)
check("c6_lambda3_index_3", abs(dlam) == 3, "det of basis = %s" % dlam)
coords = il.mat_mul(il.mat_inv_frac(Blam), il.mat_mul(M0, Blam))
check("c6_lambda3_M_stable", il.is_integral(coords))
AL = il.int_cast(coords)            # M acting in the Lambda_3 basis
check("c6_AL_charpoly_f", il.charpoly_int(AL) == F_COEFFS)

GL = il.mat_mul(il.mat_mul(il.transpose(Blam), C), Blam)
check("c6_lambda3_gram_det_minus27_snf_1333",
      il.mat_det_frac(GL) == -27 and il.snf_diag(GL) == [1, 3, 3, 3],
      "det=%s snf=%s" % (il.mat_det_frac(GL), il.snf_diag(GL)))
check("c6_lambda3_sig_3_1", il.signature_sym(GL) == (3, 1, 0))

# uniqueness of the M-stable index-3 sublattice: an index-3 subgroup of Z^4
# contains 3Z^4, so it is the preimage of a hyperplane of F_3^4; M-stable
# sublattices <-> M-invariant hyperplanes, and there is exactly one (above).

# =====================================================================
# claim 6c: 3 * Lambda_3^dual, both form conventions
# =====================================================================
# dual basis D (columns): D^T C Blam = I
D = il.mat_inv_frac(il.mat_mul(il.transpose(Blam), C))
assert il.mat_eq(il.mat_mul(il.mat_mul(il.transpose(D), C), Blam),
                 [[Fraction(int(i == j)) for j in range(4)] for i in range(4)])
E = il.int_cast(il.mat_scal(3, D))     # columns = basis of 3*Lambda_3^dual
check("c6_3dual_integral", True, "3*Lambda_3^dual has integer coordinates")
check("c6_3dual_inside_lambda3",
      il.is_integral(il.mat_mul(il.mat_inv_frac(Blam), E)),
      "3*Lambda_3^dual subset Lambda_3 (disc is 3-elementary)")

Gram2 = il.mat_mul(il.mat_mul(il.transpose(E), C), E)   # literal restriction
det2 = il.mat_det_frac(Gram2)
check("c6_convention_LITERAL_impossible", det2 == -243,
      "literal restricted form has det %s != det C = -3: NOT congruent"
      % det2)
H = il.int_cast(il.mat_scal(Fraction(1, 3), Gram2))     # rescaled form
check("c6_rescaled_form_integral_det_minus3",
      il.mat_det_frac(H) == -3 and il.snf_diag(H) == il.snf_diag(C),
      "H = Gram/3, det=%s, snf=%s" % (il.mat_det_frac(H), il.snf_diag(H)))
A2op = il.int_cast(il.mat_mul(il.mat_inv_frac(E), il.mat_mul(M0, E)))
check("c6_operator_on_3dual_integral_charpoly_f",
      il.charpoly_int(A2op) == F_COEFFS)

# =====================================================================
# equivariant congruence search machinery
# =====================================================================
def intertwiner_basis(op_src, op_tgt):
    """Saturated Z-basis of {X in Z^{4x4} : X op_src = op_tgt X},
    via the 16x16 linear system (built entrywise, no Kron conventions)."""
    rows = []
    for i in range(4):
        for j in range(4):
            row = [0] * 16
            for k in range(4):
                for l in range(4):
                    coef = 0
                    if i == k:
                        coef += op_src[l][j]      # (X op_src)[i][j]
                    if j == l:
                        coef -= op_tgt[i][k]      # (op_tgt X)[i][j]
                    row[4 * k + l] += coef
            rows.append(row)
    ker = il.int_kernel_cols(rows)                # 16 x dim
    mats = []
    for c in range(len(ker[0])):
        vec = [ker[r][c] for r in range(16)]
        mats.append([[vec[4 * k + l] for l in range(4)] for k in range(4)])
    return mats


def find_equivariant_congruence(op_src, op_tgt, G_src, G_tgt,
                                radius=12):
    """Find integer U with U op_src = op_tgt U, U^T G_tgt U = G_src,
    |det U| = 1.  Exhaustive box search over the intertwiner lattice."""
    Ks = intertwiner_basis(op_src, op_tgt)
    if len(Ks) != 4:
        return None, len(Ks)
    # precompute for the [0][0] prefilter
    for c in itertools.product(range(-radius, radius + 1), repeat=4):
        if all(v == 0 for v in c):
            continue
        nz = next(v for v in c if v != 0)
        if nz < 0:                    # -U works iff U does
            continue
        col0 = [sum(c[m] * Ks[m][i][0] for m in range(4)) for i in range(4)]
        q00 = sum(col0[i] * G_tgt[i][j] * col0[j]
                  for i in range(4) for j in range(4))
        if q00 != G_src[0][0]:
            continue
        X = [[sum(c[m] * Ks[m][i][j] for m in range(4)) for j in range(4)]
             for i in range(4)]
        P = il.mat_mul(il.mat_mul(il.transpose(X), G_tgt), X)
        if not il.mat_eq(P, G_src):
            continue
        if abs(il.mat_det_frac(X)) == 1:
            return X, 4
    return None, 4


def verify_certificate(U, op_src, op_tgt, G_src, G_tgt):
    return (abs(il.mat_det_frac(U)) == 1
            and il.mat_eq(il.mat_mul(U, op_src), il.mat_mul(op_tgt, U))
            and il.mat_eq(il.mat_mul(il.mat_mul(il.transpose(U), G_tgt), U),
                          G_src))


def fmt(U):
    return str(U)

M0_inv = il.mat_inv_int(M0)

# ---- claim 6 certificate: (Z^4, C, M or M^-1) ~ (3*Lambda_3^dual, H, A2op)
res6 = {}
for tag, src_op in (("M", M0), ("M^-1", M0_inv)):
    U, dim = find_equivariant_congruence(src_op, A2op, C, H)
    res6[tag] = U
    if U is not None:
        ok = verify_certificate(U, src_op, A2op, C, H)
        check("c6_certificate_operator_%s" % tag, ok,
              "U=%s, U*%s=A2op*U, U^T H U = C, det +-1" % (fmt(U), tag))
found6 = [tag for tag, U in res6.items() if U is not None]
check("c6_rescaled_congruence_exists", len(found6) > 0,
      "conjugated operator realised as: %s" % (found6,))

# ---- claim 7 certificate: (K_f, Gram, w|K_f) ~ (Lambda_3, C|, M^{+-1}|)
with open(os.path.join(HERE, "kf_data.json")) as fh:
    kf = json.load(fh)
Gf = kf["Gf"]
wf = kf["wf"]
check("c7_handoff_consistent",
      il.charpoly_int(wf) == F_COEFFS and il.mat_det_frac(Gf) == -27
      and kf["C_registered"] == C,
      "part-1 K_f package loaded; same registered C")

AL_inv = il.mat_inv_int(AL)
res7 = {}
for tag, tgt_op in (("M", AL), ("M^-1", AL_inv)):
    # U : (K_f, Gf, wf) -> (Lambda_3, GL, tgt_op);  U wf = tgt_op U,
    # U^T GL U = Gf
    U, dim = find_equivariant_congruence(wf, tgt_op, Gf, GL)
    res7[tag] = U
    if U is not None:
        ok = verify_certificate(U, wf, tgt_op, Gf, GL)
        check("c7_certificate_operator_%s" % tag, ok,
              "U=%s, U*wf=%s|Lambda3*U, U^T (C|Lambda3) U = Gram(K_f)"
              % (fmt(U), tag))
found7 = [tag for tag, U in res7.items() if U is not None]
check("c7_equivariant_isometry_exists", len(found7) > 0,
      "w|K_f matches: %s" % (found7,))

# =====================================================================
bad = [n for n, ok in CHECKS if not ok]
print()
print("checks: %d passed, %d failed" % (len(CHECKS) - len(bad), len(bad)))
if bad:
    print("FAILED:", bad)
    sys.exit(1)
print("ALL_CHECKS_PASSED")
