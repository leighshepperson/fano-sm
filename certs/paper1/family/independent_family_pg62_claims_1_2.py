"""
the PG(6,2) suite adversarial twin — claims (1) and (2): PG(6,2).

Fresh construction, own primitive polynomial, exact arithmetic.

(1) H^1(C_7; M^Sigma) = Z/7, a SINGLE copy, by exact SNF of the
    periodic-resolution differentials (norm / sigma-1), plus the freeness
    structure by a DIRECT explicit-basis decomposition
    M^Sigma  =  Z[C_7]^8  (+)  I_{C_7}   (I_{C_7} ~ Z[zeta_7]).
(2) rank of the N(Sigma) = C_127:C_7 - fixed part = 8, NONZERO, two ways:
    way 1: direct saturated Frobenius-fixed kernel rank on M^Sigma;
    way 2: counting lemma  rank (Z[X]_0)^H = #H-orbits(X) - 1  with the
           N(Sigma)-orbits on the 8001 pairs enumerated at ambient level.
Plus ambient certificates: Sigma is Singer, C(Sigma)=Sigma,
N(Sigma) = C_127 : C_7 (order 889) via the char-poly conjugacy argument.
"""

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from sympy import Matrix, symbols, Poly
from lib_family_pg62_twin import (F2n, poly_is_irreducible_mod2, snf_transforms,
                      kernel_basis, IntSolver, quotient_invariants,
                      snf_invariants_crosscheck)
from lib_family_pg62_twin_family import (build_pair_orbit_data, frobenius_orbits_on_B,
                         perm_matrix, action_on_sub_model,
                         action_on_quot_model, mat_mul, mat_pow_sum,
                         mat_sub_id, group_cohomology_cyclic)

CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


# ---------------------------------------------------------------- GF(2) matrices
def m2_mul(A, B, n):
    """A, B: tuples of row-bitmasks (n rows, n cols)."""
    Bt = [0] * n  # columns of B as bitmasks
    for i in range(n):
        for j in range(n):
            if (B[i] >> j) & 1:
                Bt[j] |= (1 << i)
    return tuple(
        sum(((bin(A[i] & Bt[j]).count("1") & 1) << j) for j in range(n))
        for i in range(n))


def m2_pow(A, e, n):
    R = tuple(1 << i for i in range(n))
    while e:
        if e & 1:
            R = m2_mul(R, A, n)
        A = m2_mul(A, A, n)
        e >>= 1
    return R


def m2_from_cols(cols, n):
    """cols[j] = bitmask image of e_j; convert to row-bitmask tuple."""
    rows = [0] * n
    for j, c in enumerate(cols):
        for i in range(n):
            if (c >> i) & 1:
                rows[i] |= (1 << j)
    return tuple(rows)


def m2_apply(A, v, n):
    """A row-bitmask matrix applied to vector bitmask v."""
    r = 0
    for i in range(n):
        if bin(A[i] & v).count("1") & 1:
            r |= (1 << i)
    return r


def m2_charpoly_mod2(A, n):
    """char poly of a 0/1 row-bitmask matrix, reduced mod 2, as bitmask int."""
    M = Matrix(n, n, lambda i, j: (A[i] >> j) & 1)
    x = symbols('x')
    cp = M.charpoly(x)
    mask = 0
    for k, c in enumerate(reversed(Poly(cp.as_expr(), x).all_coeffs())):
        if int(c) % 2:
            mask |= (1 << k)
    return mask


def gf2_nullspace_dim(rows, ncols):
    """dimension of nullspace of an F_2 matrix given as list of row bitmasks."""
    rows = [r for r in rows if r]
    rank = 0
    pivots = []
    for r in rows:
        for p, pr in pivots:
            if (r >> p) & 1:
                r ^= pr
        if r:
            p = r.bit_length() - 1
            pivots.append((p, r))
            rank += 1
    return ncols - rank


# =================================================================== SETUP
N = 7
POLY = 0b10011101  # x^7 + x^4 + x^3 + x^2 + 1   (my own choice)

print("=" * 72)
print("P5 twin: PG(6,2) construction with poly x^7+x^4+x^3+x^2+1")
print("=" * 72)

F = F2n(N, POLY)
check("poly_irreducible_sympy", poly_is_irreducible_mod2(POLY, N))
check("poly_primitive_order_of_x_is_127", F.order_of_x() == 127,
      f"order = {F.order_of_x()}")

# Singer matrix S (mult by x) and Frobenius matrix Fm (v -> v^2), as F_2 matrices
S = m2_from_cols(F.mult_matrix(2), N)
Fm = m2_from_cols(F.frob_matrix(), N)
I7 = tuple(1 << i for i in range(N))

# S order 127 (127 prime: S != I and S^127 = I suffices)
check("Singer_S_order_127", m2_pow(S, 127, N) == I7 and S != I7)
check("Frobenius_F_order_7",
      m2_pow(Fm, 7, N) == I7 and Fm != I7)

# F S F^-1 = S^2  <=>  F S = S^2 F
check("Frobenius_normalises_Singer_FSF^-1=S^2",
      m2_mul(Fm, S, N) == m2_mul(m2_pow(S, 2, N), Fm, N))

# char poly of S = POLY, irreducible
cpS = m2_charpoly_mod2(S, N)
check("charpoly_S_equals_defining_poly", cpS == POLY, f"charpoly mask {bin(cpS)}")

# Centralizer of S in Mat_7(F_2): solve X S = S X  (49 unknowns over F_2).
# Rows of the linear system: for each (i,j), sum_k X_ik S_kj - S_ik X_kj = 0.
Scols = [[(S[i] >> j) & 1 for i in range(N)] for j in range(N)]  # Scols[j][i]=S_ij? careful below
Sij = [[(S[i] >> j) & 1 for j in range(N)] for i in range(N)]
sys_rows = []
for i in range(N):
    for j in range(N):
        row = 0
        for k in range(N):
            # coefficient of X_ik : S_kj
            if Sij[k][j]:
                row ^= (1 << (i * N + k))
            # coefficient of X_kj : S_ik
            if Sij[i][k]:
                row ^= (1 << (k * N + j))
        sys_rows.append(row)
cent_dim = gf2_nullspace_dim(sys_rows, N * N)
check("centralizer_algebra_dim_7_so_C(Sigma)=Sigma", cent_dim == 7,
      f"dim centralizer algebra = {cent_dim}; units = 2^7-1 = 127 = |Sigma|")

# N(Sigma)/Sigma via conjugacy classes of S^k: S^k ~ S in GL(7,2) iff same
# char poly (both cyclic/irreducible). Compute {k in 1..126 : cp(S^k) = cp(S)}.
same_cp = []
Sk = I7
for k in range(1, 127):
    Sk = m2_mul(Sk, S, N)
    if m2_charpoly_mod2(Sk, N) == POLY:
        same_cp.append(k)
check("N(Sigma)_index_set_is_powers_of_2", same_cp == [1, 2, 4, 8, 16, 32, 64],
      f"{same_cp}")
check("N(Sigma)_is_C127_colon_C7_order_889", len(same_cp) == 7,
      "|N(Sigma)| = 127*7 = 889, split by the Frobenius matrix")

# =================================================================== PAIR ORBITS
data = build_pair_orbit_data(N, POLY)
orbits, pi = data["orbits"], data["pi"]
NB = len(orbits)

check("pairs_count_8001", sum(len(o) for o in orbits) == 8001)
check("Sigma_acts_freely_all_orbits_size_127",
      all(s == 127 for s in data["orbit_sizes"]),
      f"sizes set = {sorted(set(data['orbit_sizes']))}")
check("num_Sigma_orbits_B_is_63", NB == 63)
check("orbit_invariant_r_rinv_constant_and_distinct",
      data["invariant_ok"] and data["invariant_distinct"])

check("Frobenius_cycle_type_on_B_is_[7]^9", data["cycle_type"] == [7] * 9,
      f"cycle type {data['cycle_type']}")

# Burnside cross-check: phi^k has no fixed classes for k=1..6
fixed_counts = []
for k in range(1, 7):
    im = list(range(NB))
    for _ in range(k):
        im = [pi[i] for i in im]
    fixed_counts.append(sum(1 for i in range(NB) if im[i] == i))
check("Burnside_no_fixed_classes_k=1..6_so_9_orbits",
      fixed_counts == [0] * 6 and NB % 7 == 0,
      f"fixed counts {fixed_counts}; orbits = (63 + 0)/7 = 9")

frob_orbs = frobenius_orbits_on_B(pi)
check("nine_Frobenius_orbits_on_B", len(frob_orbs) == 9,
      f"orbit sizes {sorted(len(o) for o in frob_orbs)}")

# gcd route (polynomial-independent): fixed classes of phi^k need
# r^(2^k-1)=1 or r^(2^k+1)=1 with r != 1 in F_128^*.
from math import gcd
gcd_route_ok = all(gcd(2**k - 1, 127) == 1 and gcd(2**k + 1, 127) == 1
                   for k in range(1, 7))
check("gcd_route_confirms_free_action_on_B", gcd_route_ok)

# =================================================================== MODELS
Phi = perm_matrix(pi)

A_sub, T_sub = action_on_sub_model(pi)
A_quot = action_on_quot_model(pi)

# verify Phi*T = T*A for the sub model (embedding equivariance)
lhs = mat_mul(Phi, T_sub)
rhs = mat_mul(T_sub, A_sub)
check("sub_model_equivariance_PhiT=TA", lhs == rhs)

# both actions have order 7
def mat_order(A, maxo=60):
    n = len(A)
    I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    P = [row[:] for row in I]
    for k in range(1, maxo + 1):
        P = mat_mul(P, A)
        if P == I:
            return k
    return None

check("A_sub_order_7", mat_order(A_sub) == 7)
check("A_quot_order_7", mat_order(A_quot) == 7)

# =================================================================== CLAIM 1
print("-" * 72)
print("CLAIM 1: H^1(C_7; M^Sigma) — exact SNF of periodic-resolution differentials")
print("-" * 72)

coh_sub = group_cohomology_cyclic(A_sub, 7)
coh_quot = group_cohomology_cyclic(A_quot, 7)

check("H1_sub_model_is_Z/7_single",
      coh_sub["H1_torsion"] == [7] and coh_sub["H1_free_rank"] == 0,
      f"torsion {coh_sub['H1_torsion']}, free rank {coh_sub['H1_free_rank']}")
check("H1_quot_model_is_Z/7_single",
      coh_quot["H1_torsion"] == [7] and coh_quot["H1_free_rank"] == 0,
      f"torsion {coh_quot['H1_torsion']}, free rank {coh_quot['H1_free_rank']}")
check("H0hat_sub_model_trivial",
      coh_sub["H0hat_torsion"] == [] and coh_sub["H0hat_free_rank"] == 0,
      f"torsion {coh_sub['H0hat_torsion']}, free {coh_sub['H0hat_free_rank']}")
check("H0hat_quot_model_trivial",
      coh_quot["H0hat_torsion"] == [] and coh_quot["H0hat_free_rank"] == 0)
check("kerN_rank_54_sub", coh_sub["kerN_rank"] == 54,
      f"rank ker(norm) = {coh_sub['kerN_rank']} (= 62 - 8)")

# ---- freeness structure, DIRECT: explicit unimodular basis exhibiting
#      M^Sigma = Z[C_7]^8 (+) I_{C_7}
# order B along Frobenius orbits: b[i][k] = pi^k(base_i)
bases = [min(o) for o in frob_orbs]
b = []
for i in range(9):
    row = [bases[i]]
    for _ in range(6):
        row.append(pi[row[-1]])
    b.append(row)
check("orbit_rows_are_permutation_of_B",
      sorted(x for row in b for x in row) == list(range(63)))

# columns of E in Z[B] (63-dim): 56 free-part vectors then 6 ideal vectors
E_cols = []
for i in range(8):
    for k in range(7):
        col = [0] * 63
        col[b[i][k]] += 1
        col[b[8][k]] -= 1
        E_cols.append(col)
for j in range(6):
    col = [0] * 63
    col[b[8][j]] += 1
    col[b[8][j + 1]] -= 1
    E_cols.append(col)

E = [[E_cols[j][i] for j in range(62)] for i in range(63)]  # 63 x 62

aug_zero = all(sum(c) == 0 for c in E_cols)
check("E_columns_in_ker_aug", aug_zero)

D_E, U_E, V_E, inv_E = snf_transforms(E)
check("E_is_saturated_rank62_basis_of_ker_aug",
      len(inv_E) == 62 and all(v == 1 for v in inv_E),
      f"SNF invariants of E: all 1 ({len(inv_E)} of them) -> "
      "saturated rank-62 = ker(aug) exactly")

# action in E-basis: solve E * A_E = Phi * E  column by column
solverE = IntSolver(E)
PhiE = mat_mul(Phi, E)
A_E_cols = []
integer_ok = True
for j in range(62):
    colj = [PhiE[i][j] for i in range(63)]
    y = solverE.solve(colj)
    if y is None:
        integer_ok = False
        break
    A_E_cols.append(y)
check("action_integral_in_E_basis", integer_ok)

A_E = [[A_E_cols[j][i] for j in range(62)] for i in range(62)]

# expected block structure: 8 x (7x7 cyclic C) then 6x6 companion of Phi_7
expected = [[0] * 62 for _ in range(62)]
for i in range(8):
    for k in range(7):
        src = 7 * i + k
        dst = 7 * i + ((k + 1) % 7)
        expected[dst][src] = 1
for j in range(6):
    src = 56 + j
    if j < 5:
        expected[56 + j + 1][src] = 1
    else:
        for t in range(6):
            expected[56 + t][src] = -1
check("freeness_structure_direct_ZC7^8_plus_IC7",
      A_E == expected,
      "action in explicit unimodular basis is exactly 8 cyclic blocks "
      "(+) the I_{C_7} companion block")

# independent additivity cross-check of H^1 from the block pieces
C7block = [[expected[56 * 0 + i][j] for j in range(7)] for i in range(7)]
C7block = [[expected[i][j] for j in range(7)] for i in range(7)]
Iblock = [[expected[56 + i][56 + j] for j in range(6)] for i in range(6)]
coh_free = group_cohomology_cyclic(C7block, 7)
coh_ideal = group_cohomology_cyclic(Iblock, 7)
check("H1_of_free_block_trivial",
      coh_free["H1_torsion"] == [] and coh_free["H1_free_rank"] == 0
      and coh_free["H0hat_torsion"] == [] and coh_free["H0hat_free_rank"] == 0
      and coh_free["fixed_rank"] == 1)
check("H1_of_ideal_block_Z/7",
      coh_ideal["H1_torsion"] == [7] and coh_ideal["H1_free_rank"] == 0
      and coh_ideal["fixed_rank"] == 0,
      "H^1(C_7; I_{C_7}) = Z/7, fixed part 0 "
      "-> additivity gives H^1(M) = Z/7 independent of the 62-dim SNF")

# =================================================================== CLAIM 2
print("-" * 72)
print("CLAIM 2: rank of the N(Sigma)-fixed part, two independent ways")
print("-" * 72)

# --- way 1: direct saturated fixed-kernel rank on M^Sigma
check("way1_sub_model_fixed_rank_8", coh_sub["fixed_rank"] == 8,
      f"rank ker(A-I) = {coh_sub['fixed_rank']} (saturated: SNF-kernel basis)")
check("way1_quot_model_fixed_rank_8", coh_quot["fixed_rank"] == 8)

# nonzero: exhibit an explicit nonzero fixed vector, push to Z[B], verify
fx = coh_sub["fixed_basis"][0]
fx_B = [sum(T_sub[i][j] * fx[j] for j in range(62)) for i in range(63)]
Phi_fx = [fx_B[j] for j in range(63)]
Phi_fx = [sum(Phi[i][j] * fx_B[j] for j in range(63)) for i in range(63)]
check("explicit_fixed_vector_nonzero_and_Phi_invariant",
      any(v != 0 for v in fx_B) and Phi_fx == fx_B and sum(fx_B) == 0,
      f"example fixed vector (Z[B] coords, first 12): {fx_B[:12]}...")

# --- way 2: ambient counting lemma. Enumerate N(Sigma)-orbits on the 8001
# 2-subsets directly with the two matrix generators (never mentioning B).
pts = list(range(1, 128))
def act_mul_x(p):  # Singer generator on points (field mult by x)
    return F.mul(p, 2)
def act_frob(p):
    return F.sq(p)

all_pairs = [(p, r) for p in pts for r in pts if p < r]
pair_index = {pr: i for i, pr in enumerate(all_pairs)}
seen = [False] * len(all_pairs)
n_orbits_N = 0
orbit_sizes_N = []
for start in range(len(all_pairs)):
    if seen[start]:
        continue
    n_orbits_N += 1
    stack = [all_pairs[start]]
    seen[start] = True
    size = 0
    while stack:
        (p, r) = stack.pop()
        size += 1
        for f in (act_mul_x, act_frob):
            a, c = f(p), f(r)
            k = (min(a, c), max(a, c))
            ki = pair_index[k]
            if not seen[ki]:
                seen[ki] = True
                stack.append(k)
    orbit_sizes_N.append(size)
check("way2_ambient_N(Sigma)_orbits_on_pairs_is_9", n_orbits_N == 9,
      f"orbit sizes {sorted(orbit_sizes_N)} (sum {sum(orbit_sizes_N)})")
check("way2_counting_lemma_rank_9_minus_1_is_8", n_orbits_N - 1 == 8,
      "lemma: rank (Z[X]_0)^H = #orbits - 1 (norm correction = 1); "
      "derivation in NOTES.md")
check("claim2_nonzero", coh_sub["fixed_rank"] > 0)
check("ways_1_and_2_agree", coh_sub["fixed_rank"] == n_orbits_N - 1 == 8)

# =================================================================== VERDICT
print("=" * 72)
fails = [n for n, ok in CHECKS if not ok]
print(f"checks: {sum(1 for _, ok in CHECKS if ok)}/{len(CHECKS)} passed")
if not fails:
    print("ALL_CHECKS_PASSED")
else:
    print("FAILED:", fails)
    sys.exit(1)
