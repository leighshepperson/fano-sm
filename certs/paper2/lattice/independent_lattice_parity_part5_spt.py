"""
the parity suite twin -- Part 5: the composed SPT class in H^3(BGal; U(1)) is duality-fixed.

Chain (all explicit, normalized bar cochains for C3 = Gal):
  xi  in H^1(C3; Z[zeta_3]) = Z/3            (Part 4 module M, generator)
  Phi = reduction at the unique prime over 3: lambda = 1 - zeta_3,
        M/lambda M = F_3 (trivial C3-action);  x := Phi(xi) in H^1(C3; F_3)
  beta = Bockstein of 0 -> Z/3 -> Z/9 -> Z/3 -> 0:  beta(x) in H^2(C3; F_3)
  omega = x U beta(x) in H^3(C3; F_3) -> H^3(C3; U(1)) = Z/3 (nontrivial SPT).

Duality (Part 2: fixes Gal pointwise; Part 3: acts on M by u = -zeta_3^j):
  sign A (coefficient-class sign): u reduces to -1 mod lambda, so x -> -x. (-1)
  sign B (Bockstein factor):       beta(-x) = -beta(x) in H^2.              (-1)
  composed: omega -> (-x) U beta(-x) = (+1) omega : duality-FIXED.
Both signs are tracked separately and the cancellation (-1)*(-1) = +1 is
verified at cochain level, plus nontriviality of omega in H^3(C3;U(1)) via the
connecting isomorphism H^3(C3;Q/Z) = H^4(C3;Z) = Z/3.
"""

import sys
from itertools import product
from fractions import Fraction
from independent_lattice_parity_common import (mat_mul, mat_vec, mat_add, mat_sub, mat_scal, eye, zeros,
                       mat_eq, is_zero_mat, kernel_int, snf_with_transforms,
                       left_inverse_saturated, solve_int, mat_inv_unimodular)

PASS, FAIL = [], []
def check(name, ok, detail=""):
    tag = "[PASS]" if ok else "[FAIL]"
    print(f"{tag} {name}" + (f"  -- {detail}" if detail else ""))
    (PASS if ok else FAIL).append(name)

# ------------------------------------------------------------------
# arithmetic of Z[zeta_3]: lambda = 1 - zeta, unique prime over 3
# ------------------------------------------------------------------
ZETA = [[0, -1], [1, -1]]
lam = mat_sub(eye(2), ZETA)                      # multiplication by 1-zeta
lam2 = mat_mul(lam, lam)
minus3zeta = mat_scal(-3, ZETA)
check("lambda_squared_is_minus3zeta", mat_eq(lam2, minus3zeta),
      "(1-zeta)^2 = -3 zeta, so (3) = (lambda)^2: 3 is ramified, ONE prime above it")
U2, D2, V2 = snf_with_transforms(lam)
check("residue_field_F3", [D2[0][0], D2[1][1]] == [1, 3], "Z[zeta]/lambda = F_3")

# reduction map M = Z^2 -> F3 = M/lambda M, computed from the SNF of lambda:
# U2 lam V2 = diag(1,3)  =>  M/lam M = Z^2/(lam Z^2), iso via y = U2 m, class = y[1] mod 3
def red(mvec):
    return mat_vec(U2, mvec)[1] % 3

# t = zeta acts trivially on the residue field:
check("action_trivial_on_residue",
      all(red(mat_vec(ZETA, [a, b])) == red([a, b]) for a in range(-4, 5) for b in range(-4, 5)))
# the realized units reduce to -1:
minus_units = [mat_scal(-1, m) for m in (eye(2), ZETA, mat_mul(ZETA, ZETA))]
check("minus_units_reduce_to_minus1",
      all(all(red(mat_vec(u, [a, b])) == (-red([a, b])) % 3 for a in range(-3, 4) for b in range(-3, 4))
          for u in minus_units),
      "coefficient-class sign of every realized transport = -1 (odd) on F_3")

# ------------------------------------------------------------------
# normalized bar complex machinery (coefficients: Z^dim with action, or Z/n trivial)
# ------------------------------------------------------------------
def tuples(k):
    return list(product((1, 2), repeat=k))

def tuple_index(k):
    return {t: i for i, t in enumerate(tuples(k))}

def delta_matrix(k, act_pows, dim_m):
    src, dst = tuples(k), tuples(k + 1)
    src_idx = tuple_index(k)
    D = zeros(len(dst) * dim_m, len(src) * dim_m)
    for r, tup in enumerate(dst):
        rest = tup[1:]
        if all(x != 0 for x in rest):
            A = act_pows[tup[0]]
            cidx = src_idx[rest]
            for i in range(dim_m):
                for j in range(dim_m):
                    D[r * dim_m + i][cidx * dim_m + j] += A[i][j]
        for i_pos in range(1, k + 1):
            merged = (tup[i_pos - 1] + tup[i_pos]) % 3
            if merged == 0:
                continue
            newt = tup[:i_pos - 1] + (merged,) + tup[i_pos + 1:]
            cidx = src_idx[newt]
            sgn = (-1) ** i_pos
            for i in range(dim_m):
                D[r * dim_m + i][cidx * dim_m + i] += sgn
        head = tup[:-1]
        cidx = src_idx[head]
        sgn = (-1) ** (k + 1)
        for i in range(dim_m):
            D[r * dim_m + i][cidx * dim_m + i] += sgn
    return D

ACT_M = {0: eye(2), 1: ZETA, 2: mat_mul(ZETA, ZETA)}
ACT_TRIV = {0: [[1]], 1: [[1]], 2: [[1]]}
deltas_M = [delta_matrix(k, ACT_M, 2) for k in range(3)]
deltas_T = [delta_matrix(k, ACT_TRIV, 1) for k in range(6)]   # trivial coeffs, delta_0..delta_5

# mod-p linear algebra (for F3 / Z9 cochain checks)
def solve_mod(A, b, n):
    """solve A y = b mod n (A integer matrix)."""
    m = len(A); k = len(A[0])
    M = [[A[i][j] % n for j in range(k)] + [b[i] % n] for i in range(m)]
    # Gaussian elimination mod prime n (n = 3 here)
    assert n == 3
    piv_cols = []
    r = 0
    for c in range(k):
        p = None
        for i in range(r, m):
            if M[i][c] % 3 != 0:
                p = i; break
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = 1 if M[r][c] % 3 == 1 else 2
        M[r] = [(x * inv) % 3 for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] % 3:
                f = M[i][c]
                M[i] = [(x - f * y) % 3 for x, y in zip(M[i], M[r])]
        piv_cols.append(c)
        r += 1
    for i in range(r, m):
        if M[i][k] % 3 != 0:
            return None
    y = [0] * k
    for i, c in enumerate(piv_cols):
        y[c] = M[i][k]
    # verify
    Ay = mat_vec(A, y)
    if any((a - bb) % 3 for a, bb in zip(Ay, b)):
        return None
    return y

# ------------------------------------------------------------------
# generator xi of H^1(C3;M) and its reduction x = Phi(xi)
# ------------------------------------------------------------------
d1M = deltas_M[1]
Kcols = kernel_int(d1M, 4)
K1M = [[c[i] for c in Kcols] for i in range(4)]
LK1M = left_inverse_saturated(K1M)
d0M = deltas_M[0]
ImM = [[d0M[i][j] for j in range(2)] for i in range(4)]
XM = mat_mul(LK1M, ImM)
UM, DM, VM = snf_with_transforms(XM)
i3 = [i for i in range(len(Kcols)) if DM[i][i] == 3][0]
UMinv = mat_inv_unimodular(UM)
z0 = [UMinv[i][i3] for i in range(len(Kcols))]
xi = mat_vec(K1M, z0)                       # 1-cocycle, values xi(t^1), xi(t^2) in Z^2
check("xi_is_cocycle", all(v == 0 for v in mat_vec(d1M, xi)))
def clsM(z):
    return mat_vec(UM, z)[i3] % 3
check("xi_generates_H1", clsM(z0) % 3 != 0)

# reduction to F3 cochain: x(g) = red(xi(g))
x = [red(xi[0:2]), red(xi[2:4])]            # values at t, t^2 in F3
# x must be a nonzero hom C3 -> F3
check("Phi_xi_nonzero_hom", (x[0] * 2) % 3 == x[1] and x[0] % 3 != 0,
      f"x(t)={x[0]}, x(t^2)={x[1]}: reduction is an isomorphism on H^1 (generator -> generator)")

# duality on x: xi -> u xi with u = -zeta^j; verify class of Phi(u xi) = -[x]
sign_A_ok = True
for u in minus_units:
    uxi = mat_vec([[u[0][0],u[0][1],0,0],[u[1][0],u[1][1],0,0],
                   [0,0,u[0][0],u[0][1]],[0,0,u[1][0],u[1][1]]], xi)
    ux = [red(uxi[0:2]), red(uxi[2:4])]
    # compare with -x as cochains: for homs C3->F3, cochain equality == class equality
    if ux != [(-x[0]) % 3, (-x[1]) % 3]:
        sign_A_ok = False
check("signA_coefficient_class_sign_minus1", sign_A_ok,
      "x -> -x under every realized transport: the tracked coefficient-class sign is -1")

# ------------------------------------------------------------------
# Bockstein and cup product (trivial coefficients)
# ------------------------------------------------------------------
def bockstein1(xv):
    """beta of a 1-cocycle x with values in Z/3 (trivial action):
    lift to {0,1,2} in Z, beta(g,h) = (xt(g)+xt(h)-xt(gh))/3 with xt(e)=0."""
    xt = {0: 0, 1: xv[0] % 3, 2: xv[1] % 3}
    out = []
    for (g, h) in tuples(2):
        val = xt[g] + xt[h] - xt[(g + h) % 3]
        assert val % 3 == 0
        out.append((val // 3) % 3)
    return out                                # 2-cochain F3, tuples (1,1),(1,2),(2,1),(2,2)

def cup12(xv, bv):
    """(x U b)(g,h,k) = x(g) * b(h,k) mod 3 (trivial action)."""
    xt = {1: xv[0] % 3, 2: xv[1] % 3}
    bidx = tuple_index(2)
    out = []
    for (g, h, k) in tuples(3):
        out.append((xt[g] * bv[bidx[(h, k)]]) % 3)
    return out

bx = bockstein1(x)
# beta(x) is a 2-cocycle mod 3
d2T = deltas_T[2]
check("beta_x_cocycle", all(v % 3 == 0 for v in mat_vec(d2T, bx)))
# beta(x) nontrivial in H^2(C3;F3)
d1T = deltas_T[1]
check("beta_x_nontrivial_H2", solve_mod(d1T, bx, 3) is None,
      "beta(x) generates H^2(C3;F3)")

omega = cup12(x, bx)
d3T = deltas_T[3]
check("omega_cocycle", all(v % 3 == 0 for v in mat_vec(d3T, omega)))
d2T_ = deltas_T[2]
check("omega_nontrivial_mod3", solve_mod(d2T_, omega, 3) is None,
      "x U beta(x) is a GENERATOR of H^3(C3;F3) = Z/3")

# sign B: beta(-x) = -beta(x) in H^2 (cochain-level difference is a coboundary)
mx = [(-x[0]) % 3, (-x[1]) % 3]
bmx = bockstein1(mx)
diffB = [(a + b) % 3 for a, b in zip(bmx, bx)]          # beta(-x) - (-beta(x))
solB = solve_mod(d1T, diffB, 3)
check("signB_bockstein_sign_minus1", solB is not None,
      "[beta(-x)] = -[beta(x)]: the tracked Bockstein-factor sign is -1")

# composed class: omega' = (-x) U beta(-x); claim [omega'] = [omega] (duality-FIXED)
omega2 = cup12(mx, bmx)
diff = [(a - b) % 3 for a, b in zip(omega2, omega)]
sol = solve_mod(d2T_, diff, 3)
check("SPT_class_duality_fixed", sol is not None,
      "(-x) U beta(-x) ~ x U beta(x): net sign (-1)*(-1) = +1, cancellation explicit")

# and the naive coefficient action on H^3(C3;F3) alone is -1 (so the fixedness is
# genuinely the cancellation of TWO odd signs, not triviality):
momega = [(-v) % 3 for v in omega]
sol_neg = solve_mod(d2T_, [(a - b) % 3 for a, b in zip(momega, omega)], 3)
check("minus_omega_not_cohomologous", sol_neg is None,
      "-omega is NOT cohomologous to omega: a single -1 would move the class; "
      "the observed invariance requires exactly the (-1)^2 cancellation")

# ------------------------------------------------------------------
# U(1) level: omega is nontrivial in H^3(C3; Q/Z) = H^4(C3; Z) = Z/3,
# and duality fixes the U(1) class as well.
# ------------------------------------------------------------------
def connecting_H4(om):
    """om: 3-cocycle mod 3 (values 0..2). Lift to Z, divide by 3, take delta:
    integral 4-cocycle representing the image in H^4(C3;Z)."""
    om_int = [v % 3 for v in om]
    d_om = mat_vec(deltas_T[3], om_int)
    assert all(v % 3 == 0 for v in d_om)
    return [v // 3 for v in d_om]

b4 = connecting_H4(omega)
d4T = deltas_T[4]
check("connecting_image_is_cocycle", all(v == 0 for v in mat_vec(d4T, b4)))

# H^4(C3;Z) = Z/3 (computed, not assumed)
K4cols = kernel_int(d4T, len(d4T[0]))
K4 = [[c[i] for c in K4cols] for i in range(len(d4T[0]))]
LK4 = left_inverse_saturated(K4)
Im4 = [[deltas_T[3][i][j] for j in range(len(deltas_T[3][0]))] for i in range(len(deltas_T[3]))]
X4 = mat_mul(LK4, Im4)
assert mat_eq(mat_mul(K4, X4), Im4)
U4, D4, V4 = snf_with_transforms(X4)
inv4 = sorted(D4[i][i] for i in range(min(len(D4), len(D4[0]))) )
check("H4_C3_Z_is_Z3", [v for v in inv4 if v != 1] == [3],
      f"invariants {inv4}")

check("omega_nontrivial_in_U1", solve_int(deltas_T[3], b4) is None,
      "delta(omega/3) is not an integral coboundary: [omega] != 0 in H^3(C3;U(1))")
b4p = connecting_H4(omega2)
diff4 = [a - b for a, b in zip(b4p, b4)]
check("U1_class_duality_fixed", solve_int(deltas_T[3], diff4) is not None,
      "the U(1)=Q/Z classes of omega and its duality image agree")

# ------------------------------------------------------------------
# explicit sign status board
# ------------------------------------------------------------------
print()
print("        sign ledger (tracked separately):")
print("          coefficient-class sign on x = Phi(xi):     -1   (u = -zeta^j == -1 mod lambda)")
print("          Bockstein-factor sign on beta(x):          -1   (beta is additive)")
print("          composed SPT class x U beta(x):        (-1)^2 = +1  -> duality-FIXED")
print("          [a single -1 would NOT fix the class: -omega !~ omega, checked]")

print()
print(f"checks passed: {len(PASS)}, failed: {len(FAIL)}")
if not FAIL:
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED:", FAIL)
    sys.exit(1)
