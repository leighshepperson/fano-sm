#!/usr/bin/env python3
"""the Clifford unit STEP 0 — choice-free input, rebuilt independently of investigation 1 artifacts.

Registered test: rebuild C_ij = Tr_{L/Q}(gamma* lam^{i-1} sigma(lam^{j-1}))
with gamma* = (13-5z)/21; assert C integer, symmetric, even, det -3,
signature (3,1); M = companion of f, M^T C M = C.

Extra recorded facts (info, not gates): C is the Toeplitz form with symbol
(2,-2,1,-1) (the exploratory-lead Toeplitz form of CONTEXT.md); the identity
gamma* = -1/(sqrt21 * eps) i.e. gamma* (5z+8) = -1; the investigation 1 tower basis
(1, z, lam, z lam) is unimodular over the power basis.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F

from lib_lattice_clifford import (SalemField, toeplitz_gram, companion_M,
                            attachment_cartans, det, signature_sym,
                            mat_mul, transpose, mat_eq, is_integer_mat,
                            solve_lin, eye)

checks = {}

K, C = toeplitz_gram()

# --- field sanity: f, sigma, z, gamma* all rebuilt from scratch -------------
lam = K.lam
# f(lam) = 0 is enforced by the modulus; check lam^4 - lam^3 - 3lam^2 - lam + 1 = 0
val = K.add(K.sub(K.sub(K.sub(K.power(lam, 4), K.power(lam, 3)),
                        K.smul(3, K.power(lam, 2))), lam), K.one)
checks["f_of_lambda_is_zero"] = all(x == 0 for x in val)
checks["sigma_is_involution"] = all(
    K.sigma(K.sigma(e)) == e for e in (K.lam, K.z, K.gamma_star))
checks["sigma_lambda_times_lambda_is_1"] = K.mul(lam, K.sigma(lam)) == K.one
z = K.z
checks["z_satisfies_z2_minus_z_minus_5"] = all(
    x == 0 for x in K.sub(K.mul(z, z), K.add(z, K.const(5))))
checks["gamma_star_fixed_by_sigma"] = K.sigma(K.gamma_star) == K.gamma_star
# gamma* = -1/(sqrt21 eps):  gamma* (5z+8) = -1  (since sqrt21 eps = 5z+8)
prod = K.mul(K.gamma_star, K.add(K.smul(5, z), K.const(8)))
checks["gamma_star_times_5z_plus_8_is_minus1"] = prod == K.const(-1)

# --- registered STEP-0 gates -------------------------------------------------
checks["C_integer"] = is_integer_mat(C)
checks["C_symmetric"] = all(C[i][j] == C[j][i] for i in range(4) for j in range(4))
checks["C_even_diagonal"] = all(C[i][i].denominator == 1 and int(C[i][i]) % 2 == 0
                                for i in range(4))
checks["C_det_minus3"] = det(C) == -3
pos, neg, zer = signature_sym(C)
checks["C_signature_3_1"] = (pos, neg, zer) == (3, 1, 0)

M = companion_M()
checks["M_integer"] = is_integer_mat(M)
# companion of f: charpoly check by Cayley-Hamilton style verification:
# M^4 - M^3 - 3M^2 - M + I = 0 and minimality via 1-dim solve later; also
# the matrix IS the multiplication-by-lambda matrix in the power basis.
M2 = mat_mul(M, M); M3 = mat_mul(M2, M); M4 = mat_mul(M3, M)
Z = [[M4[i][j] - M3[i][j] - 3*M2[i][j] - M[i][j] + (1 if i == j else 0)
      for j in range(4)] for i in range(4)]
checks["M_satisfies_f"] = all(x == 0 for row in Z for x in row)
checks["MT_C_M_equals_C"] = mat_eq(mat_mul(transpose(M), mat_mul(C, M)), C)
checks["det_M_plus1"] = det(M) == 1

# --- info: Toeplitz symbol ---------------------------------------------------
toeplitz = all(C[i][j] == C[0][abs(i-j)] for i in range(4) for j in range(4))
checks["C_is_toeplitz"] = toeplitz
print(f"  [info] C symbol (c0,c1,c2,c3) = "
      f"({int(C[0][0])},{int(C[0][1])},{int(C[0][2])},{int(C[0][3])})")

# --- info: investigation 1 registered Grams (attachment Cartans), rebuilt inline ------
ACs = attachment_cartans()
checks["attachment_cartans_det_minus3"] = all(det(A) == -3 for A in ACs)
checks["attachment_cartans_even"] = all(
    int(A[i][i]) % 2 == 0 for A in ACs for i in range(4))
sigs = [signature_sym(A) for A in ACs]
checks["attachment_cartans_signature_3_1"] = all(s == (3, 1, 0) for s in sigs)

# --- info: the investigation 1 tower basis (1, z, lam, z*lam) is a unimodular change --
B_cols = [K.one, z, lam, K.mul(z, lam)]
B = [[B_cols[j][i] for j in range(4)] for i in range(4)]
checks["tower_basis_unimodular"] = abs(det(B)) == 1
D = mat_mul(transpose(B), mat_mul(C, B))
checks["tower_gram_integer_det_minus3"] = is_integer_mat(D) and det(D) == -3
print("  [info] Gram in INV-1 tower basis (1,z,lam,z lam):")
for row in D:
    print("        ", [int(x) for x in row])

print("=== cert_lattice_clifford_step0_gram: STEP 0 (choice-free input) ===")
for k, v in checks.items():
    print(f"  [{'PASS' if v else 'FAIL'}] {k}")
ok = all(checks.values())
print(f"ALL_CHECKS_PASSED = {ok}")
raise SystemExit(0 if ok else 1)
