#!/usr/bin/env python3
"""Blue-sky probe: is the colour Z/3 the Galois group Gal(F_8/F_2)?

Computations:
  A. Field structure canonically attached to the Singer object:
     R := {0} u Sigma is closed under matrix addition mod 2  =>  R = F_2[Sigma]
     is a field with 8 elements, Sigma = R^*.
  B. N_G(Sigma) has order 21, C_G(Sigma) = Sigma, and conjugation induces a
     canonical iso  nu : N_G(Sigma)/Sigma -> Gal(R/F_2) = <Frobenius r->r^2>.
     Hom_T(Sigma,Sigma) = N/Sigma has 3 elements; composition table = C3 and
     matches nu.
  C. The three morphisms act on St^Sigma (rank 2): identity + two order-3
     integral matrices with char poly x^2+x+1  =>  St^Sigma iso Z[zeta_3]
     as Z[Gal]-lattice; hence H^1(Gal; St^Sigma) = Z/3, H^0 = 0.
     Verified directly on the one-object (Singer) subcomplex.
  D. The torsion generator t of H^1(category) restricts, under the full-
     subcategory projection pi, to a generator of H^1(Singer subcomplex).
     => T(H^1) -> H^1(Gal(F_8/F_2); St^Sigma) is an isomorphism.
  E. Support localisation: does the class of t admit a cocycle representative
     supported ONLY on the Singer block coordinates (over Z, and mod 3)?
"""
from __future__ import annotations
import sys, itertools
import sympy as sp

import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

from group import all_gl3f2, matmul, ID, order_of, apply
from category import build, INV, PERM
from intlinalg import saturated_kernel, smith_torsion, snf_with_transforms
from capalgebra import order_in_cokernel

G = all_gl3f2()
checks = {}

print("building transporter category complex ...", flush=True)
data = build()
d0, d1 = data["d0"], data["d1"]
C0, C1, C2, C1i = data["C0"], data["C1"], data["C2"], data["C1i"]
sub, morph, basis = data["sub"], data["morph"], data["basis"]
CN = "C7 Singer"
Sigma = sub[CN]

# ---------------- A. canonical field structure ----------------
ZERO = ((0, 0, 0), (0, 0, 0), (0, 0, 0))
def madd(g, h):
    return tuple(tuple((a ^ b) for a, b in zip(cg, ch)) for cg, ch in zip(g, h))
R = set(Sigma) | {ZERO}
checks["R_has_8_elements"] = len(R) == 8
checks["R_closed_under_addition"] = all(madd(x, y) in R for x in R for y in R)
checks["R_contains_identity"] = ID in R
checks["R_commutative"] = all(matmul(x, y) == matmul(y, x) for x in Sigma for y in Sigma)
# so R is a commutative ring with 8 elements in which every nonzero elt is
# invertible (Sigma is a group) => the intrinsic field F_2[Sigma] of order 8.

# Frobenius of R as squaring
def frob(r):
    return matmul(r, r)
checks["frobenius_is_additive_on_R"] = all(frob(madd(x, y)) == madd(frob(x), frob(y)) for x in R for y in R)
checks["frobenius_order_3_on_R"] = any(frob(r) != r for r in R) and all(
    frob(frob(frob(r))) == r for r in R)

# ---------------- B. normalizer = GammaL(1,8), quotient = Gal ----------------
NG = [g for g in G if all(matmul(matmul(g, s), INV[g]) in Sigma for s in Sigma)]
CG = [g for g in G if all(matmul(g, s) == matmul(s, g) for s in Sigma)]
checks["normalizer_order_21"] = len(NG) == 21
checks["centralizer_equals_Sigma"] = set(CG) == set(Sigma)

def galois_exponent(g):
    """k in {0,1,2} with  g r g^-1 = r^(2^k) for ALL r in R, else None."""
    for k in range(3):
        if all(matmul(matmul(g, r), INV[g]) ==
               (r if k == 0 else frob(r) if k == 1 else frob(frob(r))) for r in R):
            return k
    return None

kmap = {g: galois_exponent(g) for g in NG}
checks["every_normalizer_elt_acts_as_field_auto"] = all(v is not None for v in kmap.values())
checks["nu_surjective_onto_Gal"] = sorted(set(kmap.values())) == [0, 1, 2]
checks["ker_nu_equals_Sigma"] = set(g for g, k in kmap.items() if k == 0) == set(Sigma)
# homomorphism check
checks["nu_is_homomorphism"] = all(
    (kmap[matmul(a, b)] - kmap[a] - kmap[b]) % 3 == 0 for a in NG for b in NG)

# transporter / Hom set
T = [g for g in G if all(matmul(matmul(g, s), INV[g]) in Sigma for s in Sigma)]
checks["transporter_equals_normalizer"] = set(T) == set(NG)
reps = morph[(CN, CN)]
checks["Hom_C7_C7_has_3_elements"] = len(reps) == 3
kreps = {g: kmap[g] for g in reps}
checks["Hom_hits_all_three_Galois_elts"] = sorted(kreps.values()) == [0, 1, 2]

# composition matches nu: coset of g2*g1 has exponent k1+k2 mod 3
def coset_key(g):
    return frozenset(matmul(s, g) for s in Sigma)
coset_of = {coset_key(g): kmap[g] for g in NG}
checks["composition_table_is_C3_matching_Gal"] = all(
    coset_of[coset_key(matmul(g2, g1))] == (kreps[g1] + kreps[g2]) % 3
    for g1 in reps for g2 in reps)

# ---------------- C. action on St^Sigma ----------------
dimS = basis[CN].shape[1]
checks["St_Sigma_rank_2"] = dimS == 2

def restriction(g, a, b):
    Ba, Bb = basis[a], basis[b]
    pj = PERM[INV[g]]
    cols = []
    for k in range(Bb.shape[1]):
        u = Bb[:, k]
        gu = sp.zeros(Bb.rows, 1)
        for i in range(Bb.rows):
            gu[pj[i], 0] = u[i, 0]
        sol, _ = Ba.gauss_jordan_solve(gu)
        cols.append(sol)
    return sp.Matrix.hstack(*cols)

Fm = {g: restriction(g, CN, CN) for g in reps}
id_rep = [g for g in reps if kreps[g] == 0][0]
fr_rep = [g for g in reps if kreps[g] == 1][0]
fr2_rep = [g for g in reps if kreps[g] == 2][0]
checks["identity_morphism_acts_as_I"] = Fm[id_rep] == sp.eye(2)
A = Fm[fr_rep]
B = Fm[fr2_rep]
checks["frobenius_action_integral_order_3"] = (A**3 == sp.eye(2)) and (A != sp.eye(2))
checks["frobenius_charpoly_x2+x+1"] = sp.Poly(A.charpoly().as_expr(), sp.Symbol('lambda')).all_coeffs() == [1, 1, 1]
checks["frob2_is_A_squared"] = B == A * A
# fixed points / norm on the lattice
checks["H0_Gal_StSigma_zero"] = (A - sp.eye(2)).rank() == 2
checks["norm_map_zero_on_StSigma"] = (sp.eye(2) + A + A * A) == sp.zeros(2, 2)
# => St^Sigma is a rank-1 torsion-free Z[zeta3]-module, Z[zeta3] a PID
#    => St^Sigma iso Z[zeta3] with Frobenius acting as multiplication by a
#    primitive cube root of unity.

# ---------------- one-object Singer subcomplex ----------------
sing1 = [n for n, (m, i) in enumerate(C1) if m[0] == CN and m[1] == CN]
sing0 = [n for n, (a, i) in enumerate(C0) if a == CN]
sing2 = [n for n, (pair, i) in enumerate(C2)
         if pair[0][0] == CN and pair[0][1] == CN and pair[1][1] == CN]
checks["singer_block_sizes_6_2_18"] = (len(sing1), len(sing0), len(sing2)) == (6, 2, 18)

d0_sub = d0[sing1, :][:, sing0]
d1_sub = d1[sing2, :][:, sing1]
# chain-map sanity: the singer rows of d0/d1 have no support outside singer cols
checks["d0_singer_rows_supported_on_singer_cols"] = all(
    d0[r, c] == 0 for r in sing1 for c in range(d0.cols) if c not in sing0)
checks["d1_singer_rows_supported_on_singer_cols"] = all(
    d1[r, c] == 0 for r in sing2 for c in range(d1.cols) if c not in sing1)

K_sub = saturated_kernel(d1_sub)
checks["ker_d1_sub_rank_2"] = K_sub.shape[1] == 2
# express im(d0_sub) in K_sub coordinates
X_sub = sp.Matrix.hstack(*[K_sub.gauss_jordan_solve(d0_sub[:, j])[0] for j in range(d0_sub.cols)])
checks["X_sub_integral"] = all(sp.Rational(X_sub[i, j]).q == 1 for i in range(X_sub.rows) for j in range(X_sub.cols))
tors_sub = smith_torsion(X_sub)
checks["H1_singer_subcomplex_is_Z3"] = tors_sub == [3] and X_sub.rank() == 2
print("H^1(one-object Singer subcomplex) torsion invariants:", tors_sub, flush=True)

# ---------------- D. torsion generator of big H^1 restricts to generator ----
print("Smith normal form of big d0 (164x16) with transforms ...", flush=True)
U, S, V = snf_with_transforms(d0)
diag = [S[i, i] for i in range(16)]
checks["big_d0_smith_1x15_then_3"] = diag == [1] * 15 + [3]
j3 = 15
Uinv = U.inv()
t = Uinv[:, j3]  # torsion generator of coker(d0), order 3
checks["t_order_3_in_coker_d0"] = order_in_cokernel(d0, list(t)) == 3
checks["3t_in_im_d0"] = (d0 * V[:, j3] == 3 * t)
checks["t_is_a_cocycle_d1_t_0"] = (d1 * t).is_zero_matrix

# restriction to singer block
pi_t = t[sing1, :]
checks["pi_t_in_ker_d1_sub"] = (d1_sub * pi_t).is_zero_matrix
# class of pi(t) in H^1_sub = coker(X_sub) via K_sub coords
y, _ = K_sub.gauss_jordan_solve(pi_t)
checks["pi_t_integral_in_Ksub_coords"] = all(sp.Rational(y[i]).q == 1 for i in range(2))
ord_pi_t = order_in_cokernel(X_sub, list(y))
checks["pi_t_generates_H1_sub_order_3"] = ord_pi_t == 3
print("order of pi(t) in H^1(Singer subcomplex):", ord_pi_t, flush=True)

# ---------------- E. supported representative ----------------
nonsing = [r for r in range(d0.rows) if r not in sing1]
A_ns = d0[nonsing, :]
b_ns = t[nonsing, :]
r1, r2 = A_ns.rank(), sp.Matrix.hstack(A_ns, b_ns).rank()
rationally = (r1 == r2)
integrally = False
if rationally:
    integrally = (order_in_cokernel(A_ns, list(b_ns)) == 1)
checks["singer_supported_representative_over_Q"] = rationally
print("representative supported on Singer block: rational =", rationally,
      "| integral =", integrally, flush=True)
# mod 3 version
M3 = sp.Matrix(A_ns).applyfunc(lambda x: x % 3)
aug3 = sp.Matrix.hstack(M3, b_ns.applyfunc(lambda x: x % 3))
def gf3_rank(M):
    M = [[int(M[i, j]) % 3 for j in range(M.cols)] for i in range(M.rows)]
    rows, cols = len(M), len(M[0])
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i][c] % 3:
                piv = i; break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = 1 if M[r][c] == 1 else 2
        M[r] = [(x * inv) % 3 for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(a - f * b) % 3 for a, b in zip(M[i], M[r])]
        r += 1
        if r == rows:
            break
    return r
checks["singer_supported_representative_mod3"] = gf3_rank(M3) == gf3_rank(aug3)

print()
print("=== independent_gauge_galois_colour: mu_3 = Gal(F_8/F_2) probe ===")
ok = True
for k, v in checks.items():
    print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = ok and bool(v)
print(f"ALL_CHECKS_PASSED = {ok}")
