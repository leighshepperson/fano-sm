"""
the parity suite twin -- Part 3: duality on St^Sigma = Z[zeta_3].

Claims under test:
  (3a) The C7-fixed sublattice St^Sigma (Sigma = <s> Singer) has rank 2, is
       Z[zeta_3]-free of rank 1 with Frobenius phi acting as multiplication by
       zeta_3 (i.e. phi has no fixed vectors, phi^2+phi+1 = 0 on St^Sigma, and
       a Z-basis of the form (v, phi v) exists).
  (3b) Every Singer-normalizing correlation c acts on St^Sigma
       Z[zeta_3]-LINEARLY (commutes with the zeta_3-action; NOT conjugate-
       semilinearly), as multiplication by a UNIT of Z[zeta_3].
  (3c) The unit lies in -zeta_3^Z (the MINUS coset); claim '-zeta_3 in the
       natural basis'.  Choice of transport c among the 21 moves the unit by
       zeta_3^Z only, so the +-coset is canonical; we report the multiset.
Consistency: H^1(N;St) = Z/3 for N = F21 and the transported duality acts on it
by the same sign as the unit mod (1-zeta_3)  (Lyndon: H^1(N;St) ~ H^1(C3;St^Sigma)).
"""

import sys
from independent_lattice_parity_common import *

PASS, FAIL = [], []
def check(name, ok, detail=""):
    tag = "[PASS]" if ok else "[FAIL]"
    print(f"{tag} {name}" + (f"  -- {detail}" if detail else ""))
    (PASS if ok else FAIL).append(name)

st = Steinberg()
G_list, G_dict = build_G()
d = polarity_d()
ident = Elt(tuple(range(21)), tuple(range(14)), +1)

s = elt_of_matrix(S_MAT)
phi = elt_of_matrix(PHI_MAT)

def pw(e, n):
    x = ident
    for _ in range(n):
        x = compose(x, e)
    return x

Rs = st.rho(s)
Rphi = st.rho(phi)

# ---------------- St^Sigma: saturated fixed lattice of rho(s)
rows = [[Rs[i][j] - (1 if i == j else 0) for j in range(8)] for i in range(8)]
Wcols = kernel_int(rows, 8)
check("St_Sigma_rank2", len(Wcols) == 2, f"rank {len(Wcols)}")
W = [[c[i] for c in Wcols] for i in range(8)]          # 8 x 2
LW = left_inverse_saturated(W)

# phi acts on St^Sigma
PhiW = mat_mul(Rphi, W)
Z2 = mat_mul(LW, PhiW)                                  # 2 x 2
check("phi_preserves_St_Sigma", mat_eq(mat_mul(W, Z2), PhiW))
Z2sq = mat_mul(Z2, Z2)
check("phi_cubic_relation", mat_eq(mat_add(mat_add(Z2sq, Z2), eye(2)), zeros(2, 2)),
      f"zeta^2+zeta+1 = 0 on St^Sigma; zeta matrix = {Z2}")
# no phi-fixed vectors (St^N = 0)
rows_phi = [[Z2[i][j] - (1 if i == j else 0) for j in range(2)] for i in range(2)]
check("St_N_invariants_zero", len(kernel_int(rows_phi, 2)) == 0,
      "Frobenius acts on St^Sigma without fixed vectors: true zeta_3 action")

# ---------------- find Z[zeta]-generator: v with (v, phi v) a Z-basis
gen = None
for aa in range(-3, 4):
    for bb in range(-3, 4):
        col1 = [aa, bb]
        col2 = mat_vec(Z2, col1)
        det = col1[0] * col2[1] - col1[1] * col2[0]
        if det in (1, -1):
            gen = (col1, col2)
            break
    if gen:
        break
check("Z_zeta3_free_generator_exists", gen is not None,
      f"generator coords (in fixed-lattice basis): v = {gen[0]}, phi v = {gen[1]}" if gen else "")
C = [[gen[0][0], gen[1][0]], [gen[0][1], gen[1][1]]]    # basis change to (v, phi v)
Cinv = mat_inv_unimodular(C)
Znat = mat_mul(Cinv, mat_mul(Z2, C))
check("phi_is_zeta_in_natural_basis", mat_eq(Znat, [[0, -1], [1, -1]]),
      "in basis (v, phi v): phi = [[0,-1],[1,-1]] = multiplication by zeta_3")

ZETA = [[0, -1], [1, -1]]
UNITS = {}
Ucur = eye(2)
for j in range(3):
    UNITS[f"+zeta^{j}"] = Ucur
    UNITS[f"-zeta^{j}"] = mat_scal(-1, Ucur)
    Ucur = mat_mul(Ucur, ZETA)

def unit_name(M):
    for name, Um in UNITS.items():
        if mat_eq(M, Um):
            return name
    return None

# ---------------- the 21 transports and their units
C7 = {pw(s, k).key() for k in range(7)}
def normalizes(c):
    return compose(compose(c, s), inverse(c)).key() in C7

transports = [compose(g, d) for g in G_list if normalizes(compose(g, d))]
check("transport_count_21", len(transports) == 21)

units = []
all_linear = True
all_units = True
preserve = True
semilinear_cases = 0
for c in transports:
    Dc = st.rho(c)
    DcW = mat_mul(Dc, W)
    Ac = mat_mul(LW, DcW)
    if not mat_eq(mat_mul(W, Ac), DcW):
        preserve = False
        continue
    lin = mat_eq(mat_mul(Ac, Z2), mat_mul(Z2, Ac))
    semi = mat_eq(mat_mul(Ac, Z2), mat_mul(mat_mul(Z2, Z2), Ac))  # A zeta = zeta^2 A
    if not lin:
        all_linear = False
        if semi:
            semilinear_cases += 1
    Anat = mat_mul(Cinv, mat_mul(Ac, C))
    nm = unit_name(Anat)
    if nm is None:
        all_units = False
    units.append(nm)

check("transports_preserve_St_Sigma", preserve)
check("transports_act_Z_zeta_linearly", all_linear,
      f"all 21 commute with zeta_3 (semilinear cases: {semilinear_cases})")
check("transports_act_by_units", all_units)

from collections import Counter
cnt = Counter(units)
print(f"        unit multiset over the 21 transports: {dict(cnt)}")
minus_coset = all(u is not None and u.startswith("-") for u in units)
check("units_all_in_MINUS_zeta_coset", minus_coset,
      "the essential sign claim: unit in -zeta_3^Z for every transport")
check("minus_zeta1_realized", cnt.get("-zeta^1", 0) > 0,
      "-zeta_3 itself occurs (claimed value in 'the natural basis')")
check("unit_coset_structure", cnt.get("-zeta^0", 0) == 7 and cnt.get("-zeta^1", 0) == 7
      and cnt.get("-zeta^2", 0) == 7,
      "N-translates sweep the zeta-coset uniformly: {-1,-zeta,-zeta^2} x 7")

# ---------------- consistency with H^1(N; St), N = F21
coh_N = cohomology_H1(st, [s, phi])
invN = [x for x in coh_N["invariants"] if x != 1]
check("H1_N_St_is_Z3", invN == [3], f"invariants {coh_N['invariants']}")

K1, LK1, X, U = coh_N["K1"], coh_N["LK1"], coh_N["X"], coh_N["U"]
D_snf = coh_N["D"]
rk = len(K1[0])
# class map from SNF of X (rk x 8): find the row with invariant 3
Uinv = mat_inv_unimodular(U)
i3 = [i for i in range(min(rk, 8)) if D_snf[i][i] == 3][0]
def h1N_class(z):
    return mat_vec(U, z)[i3] % 3
z0 = [Uinv[i][i3] for i in range(rk)]

def duality_action_H1N(c):
    Dc = st.rho(c)
    cinv = inverse(c)
    blocks = []
    for gen_e in (s, phi):
        g = compose(compose(cinv, gen_e), c)
        assert g.key() in coh_N["L"]
        blocks.extend(mat_mul(Dc, coh_N["L"][g.key()]))
    TK1 = mat_mul(blocks, K1)
    Y = mat_mul(LK1, TK1)
    assert mat_eq(mat_mul(K1, Y), TK1)
    YX = mat_mul(Y, X)
    assert all(h1N_class([YX[i][j] for i in range(rk)]) == 0 for j in range(8))
    return h1N_class(mat_vec(Y, z0))

lamsN = {duality_action_H1N(c) for c in transports}
check("duality_on_H1_N_is_minus1", lamsN == {2},
      f"every transport acts on H^1(F21;St)=Z/3 by {sorted(lamsN)} (2 = -1)")
check("sign_consistency_unit_vs_H1N", minus_coset and lamsN == {2},
      "unit = -zeta^j == -1 mod (1-zeta) matches the -1 on H^1(N;St) (Lyndon consistency)")

print()
print(f"checks passed: {len(PASS)}, failed: {len(FAIL)}")
if not FAIL:
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED:", FAIL)
    sys.exit(1)
