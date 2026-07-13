#!/usr/bin/env python3
"""the selector unit / T1 — H^3(C_5; M^Sigma) = Z/5 for PG(4,2): LES hand proof + exact
periodic-resolution SNF.

SETUP.  M = cycle lattice of the PG(4,2) point-hyperplane incidence graph
(rank 404); Sigma = Singer C_31; M^Sigma = the Sigma-fixed sublattice.
Integrally M^Sigma = { a in Z^15 : sum a_i = 0 } inside the orbit-sum
lattice Z^15 = (Z^465)^Sigma (each Singer edge-orbit sum has boundary
H - P, so a Z-combination lies in ker(boundary) iff the coefficients sum
to zero — an exact integral statement, no transfer needed).  Gal = C_5
(Frobenius) permutes the 15 Singer edge-orbits.

HAND PROOF (LES; recorded per registration).  The Frobenius cycle type on
the 15 edge-orbits is [5,5,5] (computed below), so the permutation module
Z^15 is Z[C_5]^3 and M^Sigma = ker(aug: Z[C_5]^3 -> Z) — the short exact
sequence of C_5-modules

    0 -> M^Sigma -> Z[C_5]^3 --aug--> Z -> 0 .

Z[C_5]^3 is free, hence cohomologically trivial in positive degrees, and
the long exact sequence gives, for k >= 1,

    H^k(C_5; M^Sigma) ~= H^k(C_5; ... ) via
    0 = H^k(C_5; Z[C_5]^3) -> H^k(C_5; Z) -> H^{k+1}(C_5; M^Sigma)
        -> H^{k+1}(C_5; Z[C_5]^3) = 0,

so H^{k+1}(C_5; M^Sigma) ~= H^k(C_5; Z):
    H^1(M^Sigma) ~= coker(H^0(Z[C_5]^3) -> H^0(Z)) = Z/5
        (the fixed part Z^3 of Z[C_5]^3 maps by aug onto 5Z),
    H^2(M^Sigma) ~= H^1(C_5; Z) = 0,
    H^3(M^Sigma) ~= H^2(C_5; Z) = Z/5,
    H^4(M^Sigma) ~= H^3(C_5; Z) = 0.

COMPUTATION.  All four groups are recomputed from the actual 14 x 14
integer Frobenius matrix A on M^Sigma via the 2-periodic resolution of
C_5 (H^odd = ker N / im (A-1), H^even = ker(A-1) / im N, N = 1+A+...+A^4),
with exact SNF; the invariant factors of the same presentations are
cross-checked against sympy's smith_normal_form.  An explicit generator z
of H^3 with 5z a coboundary is extracted (consumed by step 4).

The optional fresh bar-degree-3 SNF (C^3 has 5^3 * 14 = 1750 columns,
C^4 has 8750 rows) is DESCOPED as registered-optional; in its place the
LES prediction is verified against the periodic SNF in all four degrees
1..4, including the two zero groups — a statement that would fail for a
generic rank-14 module with rank-2 fixed part.
"""
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp  # noqa: E402
from sympy.matrices.normalforms import smith_normal_form  # noqa: E402
import lib_family_selector as L  # noqa: E402


def main():
    checks = {}
    checks["snf_selftest_vs_sympy"] = L.snf_selftest(trials=10)

    pts, hyp, edges, S, Frb, orbits, perm, A = L.family_package(5)
    m = len(orbits)
    checks["fifteen_singer_edge_orbits"] = m == 15
    ct = L.perm_cycle_type(perm)
    checks["cycle_type_5_5_5"] = ct == [5, 5, 5]

    # explicit Z[C_5]^3 structure: three free Gal-orbits of orbit-indices
    seen = set()
    reps = []
    for i in range(m):
        if i in seen:
            continue
        orb = [i]
        j = perm[i]
        while j != i:
            orb.append(j)
            j = perm[j]
        seen |= set(orb)
        reps.append(orb)
    checks["perm_module_is_ZC5_cubed"] = (
        len(reps) == 3 and all(len(o) == 5 for o in reps)
        and sorted(sum(reps, [])) == list(range(15)))

    # M^Sigma = ker(aug) integrally: each orbit-sum has boundary H - P
    pidx = {v: i for i, v in enumerate(pts)}
    hidx = {h: 31 + i for i, h in enumerate(hyp)}
    HP = [0] * 62
    for v in pts:
        HP[pidx[v]] -= 1
    for h in hyp:
        HP[hidx[h]] += 1
    ok = True
    for o in orbits:
        col = [0] * 62
        for (v, h) in o:
            col[pidx[v]] -= 1
            col[hidx[h]] += 1
        ok = ok and col == HP
    checks["every_orbit_sum_boundary_H_minus_P"] = ok

    # A is the Frobenius matrix on M^Sigma in the basis b_i = e_i - e_14
    As = sp.Matrix(A)
    checks["A_order_5"] = As ** 5 == sp.eye(14)
    N = L.norm_matrix(A, 5)
    AmI = L.int_sub(A, L.int_id(14))
    checks["norm_times_AmI_zero"] = L.is_zero_mat(L.int_mul(N, AmI)) and \
        L.is_zero_mat(L.int_mul(AmI, N))

    # periodic-resolution SNF, degrees 1..4
    H = {k: L.periodic_H(A, 5, k) for k in (1, 2, 3, 4)}
    sig = {k: H[k].signature() for k in H}
    print("periodic SNF: H^1 = %s, H^2 = %s, H^3 = %s, H^4 = %s"
          % (sig[1], sig[2], sig[3], sig[4]))
    checks["H1_is_Z5"] = sig[1] == (0, (5,))
    checks["H2_is_0"] = sig[2] == (0, ())
    checks["H3_is_Z5"] = sig[3] == (0, (5,))
    checks["H4_is_0"] = sig[4] == (0, ())
    checks["H1_equals_H3_statement"] = sig[1] == sig[3] == (0, (5,))

    # LES prediction vs periodic SNF (the hand proof, cross-checked)
    # H^k(C_5; Z) trivial module: odd = 0, even>=2 = Z/5 (periodic on 1x1)
    Az = [[1]]
    Hz = {k: L.periodic_H(Az, 5, k).signature() for k in (1, 2, 3)}
    checks["trivial_module_H1_0_H2_Z5_H3_0"] = (
        Hz[1] == (0, ()) and Hz[2] == (0, (5,)) and Hz[3] == (0, ()))
    # free module Z[C_5]: all positive-degree cohomology 0 (periodic model
    # on the regular representation permutation matrix)
    P5 = [[int(j == (i + 1) % 5) for j in range(5)] for i in range(5)]
    Hf = {k: L.periodic_H(P5, 5, k).signature() for k in (1, 2, 3, 4)}
    checks["free_module_H1_to_H4_zero"] = all(
        Hf[k] == (0, ()) for k in Hf)
    checks["LES_prediction_matches_SNF"] = (
        sig[3] == Hz[2] and sig[2] == Hz[1] and sig[4] == Hz[3])

    # sympy cross-check of the same presentations' invariant factors
    # H^3 presentation: X = coordinates of (A-1)-image in ker(N) basis
    K3 = L.saturated_kernel_cols(N)
    # on M^Sigma = ker(aug: Z[C_5]^3 -> Z), N maps onto differences of
    # block-orbit sums (rank 2), so ker N has rank 12 = rank of im(A-1)
    checks["kerN_rank_12"] = len(K3) == 12
    Xcols = []
    for c in L.int_cols(AmI):
        x = L.solve_exact(K3, c)
        Xcols.append([int(f) for f in x])
    Xmat = [[Xcols[j][i] for j in range(len(Xcols))]
            for i in range(len(K3))]
    Ssym = smith_normal_form(sp.Matrix(Xmat))
    dd = [abs(int(Ssym[i, i])) for i in range(min(Ssym.shape))]
    nontriv = [d for d in dd if d not in (0, 1)]
    free_rk = len(K3) - sum(1 for d in dd if d != 0)
    checks["sympy_SNF_crosscheck_H3"] = nontriv == [5] and free_rk == 0

    # explicit generator z of H^3, order exactly 5
    z, idx3 = H[3].torsion_generator(5)
    checks["z_in_ker_N"] = all(
        v == 0 for v in
        [sum(N[i][j] * z[j] for j in range(14)) for i in range(14)])
    cls = H[3].class_coord(z, idx3)
    checks["z_nonzero_class"] = cls is not None and cls % 5 != 0
    # z has order exactly 5: z not in im(A-1), but 5z in im(A-1)
    checks["z_not_coboundary"] = not L.in_image(AmI, z)
    checks["5z_is_coboundary"] = L.in_image(AmI, [5 * v for v in z])
    print("generator z =", z)
    print("class coordinate of z:", cls, "mod 5")

    return L.print_checks("B5 / step1: H^3(C_5; M^Sigma) = Z/5 "
                          "(LES + periodic SNF)", checks)


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
