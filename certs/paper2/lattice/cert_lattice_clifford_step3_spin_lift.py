#!/usr/bin/env python3
"""the Clifford unit STEP 3 — spin lift of the Coxeter return M.

Registered test:
  * solve gamma e_i = (M e_i) gamma on the 16-dim algebra; assert the
    solution space is 1-dimensional (gamma unique up to scalar);
  * N(gamma) = gamma rev(gamma) is a scalar; theta(M) = its squarefree
    part; GATE: theta(M) = +1 (else REFUTED);
  * independent Cartan-Dieudonne factorisation cross-check (isotropic-pivot
    fallback documented in lib_lattice_clifford.cartan_dieudonne);
  * Zassenhaus lemma det((I+M)/2) = f(-1)/16 recorded as corollary;
    all routes must agree.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F

from lib_lattice_clifford import (CliffordOrder, toeplitz_gram, companion_M,
                            spin_lift, cartan_dieudonne, squarefree_part,
                            det, eye, mat_mul, mat_eq, mat_vec)

checks = {}

K, C = toeplitz_gram()
M = companion_M()
cl = CliffordOrder(C)

# ---- route 1: the Clifford-group lift --------------------------------------
res = spin_lift(cl, M)
checks["kernel_dim_1"] = res["kernel_dim"] == 1
gamma = res["gamma"]
checks["gamma_even"] = res["gamma_even"]
checks["N_gamma_scalar"] = res["N_scalar"]
nu = res["N_value"]
print(f"  [info] primitive integer gamma = {gamma}")
print(f"  [info] N(gamma) = gamma rev(gamma) = {nu}; "
      f"squarefree part = {res['spinor_class']}")
checks["N_gamma_nonzero"] = nu != 0
checks["SPINOR_NORM_GATE_theta_M_plus1"] = res["spinor_class"] == 1

# gamma implements M: gamma e_i gamma^{-1} = M e_i (verified via the defining
# equation; re-check explicitly on the four generators)
impl_ok = True
for i in range(4):
    ei = cl.vector([1 if k == i else 0 for k in range(4)])
    Mei = cl.vector([M[r][i] for r in range(4)])
    if cl.mul(gamma, ei) != cl.mul(Mei, gamma):
        impl_ok = False
checks["gamma_implements_M"] = impl_ok

# ---- route 2: Cartan-Dieudonne ----------------------------------------------
vs, prod_ok, spin_cd = cartan_dieudonne(C, M)
checks["CD_product_reconstructs_M"] = prod_ok
checks["CD_even_number_of_reflections"] = len(vs) % 2 == 0
print(f"  [info] Cartan-Dieudonne: {len(vs)} reflections, vectors = {vs}")
print(f"  [info] spinor class via CD = {spin_cd}")
checks["CD_spinor_class_plus1"] = spin_cd == 1
checks["routes_1_2_agree"] = spin_cd == res["spinor_class"]

# cross-check: the Clifford product of the CD reflection vectors implements M
# and has N = product of the q(v_i) (same square class as route 1)
g2 = cl.one()
for v in vs:
    g2 = cl.mul(g2, cl.vector(v))
impl2 = True
for i in range(4):
    ei = cl.vector([1 if k == i else 0 for k in range(4)])
    Mei = cl.vector([M[r][i] for r in range(4)])
    if cl.mul(g2, ei) != cl.mul(Mei, g2):
        impl2 = False
checks["CD_clifford_product_implements_M"] = impl2
# the two lifts differ by a rational scalar (kernel is 1-dim)
coords1 = cl.coords(gamma)
coords2 = cl.coords(g2)
ratio = None
for a, b in zip(coords1, coords2):
    if a != 0 or b != 0:
        if a == 0 or b == 0:
            ratio = False
            break
        r = b / a
        if ratio is None:
            ratio = r
        elif r != ratio:
            ratio = False
            break
checks["CD_lift_proportional_to_gamma"] = bool(ratio)

# ---- route 3: Zassenhaus ----------------------------------------------------
# f(-1) = 1 + 1 - 3*1 + 1 + 1 ... compute exactly from the polynomial
f_m1 = F(1)*1 - F(-1) - 3*F(1) - F(-1) + 1     # (-1)^4 - (-1)^3 - 3(-1)^2 - (-1) + 1
checks["f_at_minus1_equals_1"] = f_m1 == 1
IplusM_half = [[(F(1 if i == j else 0) + M[i][j]) / 2 for j in range(4)]
               for i in range(4)]
dz = det(IplusM_half)
checks["zassenhaus_det_I_plus_M_over_2_eq_f_m1_over_16"] = dz == f_m1 / 16
checks["zassenhaus_class_plus1"] = squarefree_part(dz) == 1
checks["all_three_routes_agree_plus1"] = (
    res["spinor_class"] == spin_cd == squarefree_part(dz) == 1)
print(f"  [info] Zassenhaus: det((I+M)/2) = {dz} = f(-1)/16; class +1")
# corollary hypothesis: M has no eigenvalue -1 (f(-1) != 0)
checks["M_has_no_eigenvalue_minus1"] = f_m1 != 0

print("=== cert_lattice_clifford_step3_spin_lift: STEP 3 ===")
for k, v in checks.items():
    print(f"  [{'PASS' if v else 'FAIL'}] {k}")
ok = all(checks.values())
print(f"ALL_CHECKS_PASSED = {ok}")
raise SystemExit(0 if ok else 1)
