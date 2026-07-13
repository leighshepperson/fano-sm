"""
the parity suite twin -- Part 4: duality sign on H^k(C_3; Z[zeta_3]), k = 1 and 3.

C_3 = Gal(F8/F2) acts on M = Z[zeta_3] (as Z^2, basis (1, zeta)) through
t = multiplication by zeta_3 = [[0,-1],[1,-1]].  A Z[zeta_3]-linear transport
of duality is multiplication by a unit u in {+-zeta_3^j}.  Duality fixes Gal
pointwise (Part 2), so the compatible pair is (id_C3, u) and the induced map
on H^k(C_3; M) is the coefficient map.

Method (deliberately not the 2-periodic shortcut): normalized bar resolution,
integral cochains, exact SNF; induced maps evaluated on explicit cocycle
generators modulo explicit coboundaries.

Claim to test, with the convention fork made explicit:
  - literal reading: sign is -1 in both k=1,3 for EVERY u in +-zeta^Z (all six);
  - realized reading: the transports realized by the geometry are the MINUS
    units (Part 3), and for every minus unit the sign is -1 in both k=1 and 3.
We compute the full 6 x {1,3} table and report which reading holds.
"""

import sys
from itertools import product
from independent_lattice_parity_common import (mat_mul, mat_vec, mat_add, mat_sub, mat_scal, eye, zeros,
                       transpose, mat_eq, is_zero_mat, kernel_int,
                       snf_with_transforms, left_inverse_saturated, solve_int,
                       mat_inv_unimodular)

PASS, FAIL = [], []
def check(name, ok, detail=""):
    tag = "[PASS]" if ok else "[FAIL]"
    print(f"{tag} {name}" + (f"  -- {detail}" if detail else ""))
    (PASS if ok else FAIL).append(name)

ZETA = [[0, -1], [1, -1]]
T_POW = [eye(2), ZETA, mat_mul(ZETA, ZETA)]

# normalized bar cochain complex for C3 = {0,1,2}, coefficients M = Z^2, action t^g
# C^k = maps {1,2}^k -> M ; vector = concat over tuples (lex order) of M-coords.
def tuples(k):
    return list(product((1, 2), repeat=k))

def tuple_index(k):
    return {t: i for i, t in enumerate(tuples(k))}

def delta_matrix(k, act_pows, dim_m):
    """matrix of delta: C^k -> C^{k+1}; act_pows[g] = matrix of g on M (g=0,1,2)."""
    src, dst = tuples(k), tuples(k + 1)
    src_idx = tuple_index(k)
    D = zeros(len(dst) * dim_m, len(src) * dim_m)
    for r, tup in enumerate(dst):
        # term 0: t^{g1} . c(g2..g_{k+1})
        rest = tup[1:]
        if all(x != 0 for x in rest):
            A = act_pows[tup[0]]
            cidx = src_idx[rest]
            for i in range(dim_m):
                for j in range(dim_m):
                    D[r * dim_m + i][cidx * dim_m + j] += A[i][j]
        # middle terms
        for i_pos in range(1, k + 1):
            merged = (tup[i_pos - 1] + tup[i_pos]) % 3
            if merged == 0:
                continue
            newt = tup[:i_pos - 1] + (merged,) + tup[i_pos + 1:]
            cidx = src_idx[newt]
            sgn = (-1) ** i_pos
            for i in range(dim_m):
                D[r * dim_m + i][cidx * dim_m + i] += sgn
        # last term
        head = tup[:-1]
        cidx = src_idx[head]
        sgn = (-1) ** (k + 1)
        for i in range(dim_m):
            D[r * dim_m + i][cidx * dim_m + i] += sgn
    return D

ACT = {0: T_POW[0], 1: T_POW[1], 2: T_POW[2]}
deltas = [delta_matrix(k, ACT, 2) for k in range(5)]   # delta_0 .. delta_4

ok = all(is_zero_mat(mat_mul(deltas[k + 1], deltas[k])) for k in range(4))
check("bar_complex_d2_zero", ok, "normalized bar differentials compose to zero")

def cohomology(k):
    """H^k = ker(delta_k)/im(delta_{k-1}); returns (kernel basis Kk (n x r),
    coordinate matrix X of image in kernel basis, U, D of SNF(X), invariants)."""
    dk = deltas[k]
    n = len(dk[0])
    Kcols = kernel_int(dk, n)
    Kk = [[c[i] for c in Kcols] for i in range(n)]
    r = len(Kcols)
    LK = left_inverse_saturated(Kk)
    dprev = deltas[k - 1]
    # image columns
    m = len(dprev[0])
    Im = [[dprev[i][j] for j in range(m)] for i in range(n)]
    X = mat_mul(LK, Im)
    assert mat_eq(mat_mul(Kk, X), Im), "image not inside kernel?!"
    U, D, V = snf_with_transforms(X)
    inv = [D[i][i] for i in range(min(len(D), len(D[0])))]
    return dict(K=Kk, LK=LK, X=X, U=U, D=D, inv=inv, rank=r)

H1 = cohomology(1)
H3 = cohomology(3)
inv1 = sorted(x for x in H1["inv"] if x != 1)
inv3 = sorted(x for x in H3["inv"] if x != 1)
# free part: rank of kernel minus rank of image must agree for finiteness
rk_im1 = sum(1 for x in H1["inv"] if x != 0)
rk_im3 = sum(1 for x in H3["inv"] if x != 0)
check("H1_C3_M_is_Z3", inv1 == [3] and rk_im1 == H1["rank"], f"invariants {H1['inv']}")
check("H3_C3_M_is_Z3", inv3 == [3] and rk_im3 == H3["rank"], f"invariants {H3['inv']}")

H2 = cohomology(2)
inv2 = sorted(x for x in H2["inv"] if x != 1)
check("H2_C3_M_is_0", inv2 == [] and sum(1 for x in H2["inv"] if x != 0) == H2["rank"],
      f"invariants {H2['inv']} (2-periodicity sanity: even positive degree vanishes)")

def unit_action_sign(Hk, k, u):
    """induced action of coefficient map u (2x2, commuting with t) on H^k = Z/3."""
    dim_m = 2
    n = len(Hk["K"])
    # cochain map: block diagonal u
    def apply_u(vec):
        out = []
        for i in range(0, len(vec), dim_m):
            out.extend(mat_vec(u, vec[i:i + dim_m]))
        return out
    U, D, X, K, LK = Hk["U"], Hk["D"], Hk["X"], Hk["K"], Hk["LK"]
    r = Hk["rank"]
    i3 = [i for i in range(min(r, len(D[0]))) if D[i][i] == 3][0]
    Uinv = mat_inv_unimodular(U)
    z0 = [Uinv[i][i3] for i in range(r)]                 # generator, kernel coords
    def cls(z):
        return mat_vec(U, z)[i3] % 3
    # sanity: image classes vanish
    # apply u to the generator cocycle
    gen_cochain = mat_vec(K, z0)
    img = apply_u(gen_cochain)
    # check img is still a cocycle
    assert all(v == 0 for v in mat_vec(deltas[k], img))
    zi = mat_vec(LK, img)
    assert mat_vec(K, zi) == img
    lam = cls(zi)
    return lam

UNITS = {}
for j in range(3):
    UNITS[f"+zeta^{j}"] = T_POW[j]
    UNITS[f"-zeta^{j}"] = mat_scal(-1, T_POW[j])

# verify units commute with the action (Z[zeta]-linearity of the transport)
check("units_commute_with_action",
      all(mat_eq(mat_mul(u, ZETA), mat_mul(ZETA, u)) for u in UNITS.values()))

table = {}
for name, u in UNITS.items():
    l1 = unit_action_sign(H1, 1, u)
    l3 = unit_action_sign(H3, 3, u)
    table[name] = (l1, l3)
    print(f"        u = {name:8s}:  action on H^1 = {l1} (mod 3), on H^3 = {l3} (mod 3)")

minus_all_minus1 = all(table[f"-zeta^{j}"] == (2, 2) for j in range(3))
plus_all_plus1 = all(table[f"+zeta^{j}"] == (1, 1) for j in range(3))
literal_all_six_minus1 = all(v == (2, 2) for v in table.values())

check("minus_units_give_minus1_in_both_degrees", minus_all_minus1,
      "every REALIZED transport (-zeta^j, Part 3) acts by -1 on H^1 AND H^3")
check("signs_equal_in_k1_and_k3", all(v[0] == v[1] for v in table.values()),
      "no extra degree-dependent sign between k=1 and k=3")
check("plus_units_give_plus1", plus_all_plus1,
      "convention fork: literal 'all six units give -1' is FALSE; "
      "+zeta^j acts by +1.  The claim holds exactly for the minus coset, "
      "which is the coset the geometry realizes (Part 3).")
print(f"        literal 'all six give -1' reading: {literal_all_six_minus1}")

# independent cross-check of H^1 by the periodic (norm) description
NORM = mat_add(mat_add(T_POW[0], T_POW[1]), T_POW[2])
check("norm_zero_on_M", is_zero_mat(NORM), "1+zeta+zeta^2 = 0: H^1 = M/(1-zeta)M")
lam_min = mat_sub(eye(2), ZETA)
U2, D2, V2 = snf_with_transforms(lam_min)
check("M_mod_lambda_is_F3", [D2[0][0], D2[1][1]] == [1, 3],
      "(1-zeta) has index 3: H^1(C3;M) = Z/3 by the periodic description too")

print()
print(f"checks passed: {len(PASS)}, failed: {len(FAIL)}")
if not FAIL:
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED:", FAIL)
    sys.exit(1)
