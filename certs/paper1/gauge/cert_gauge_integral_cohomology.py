#!/usr/bin/env python3
"""Certificate for Thm 3.4 (integral cohomology; colour is Galois).

FROZEN STATEMENT (THEOREMS.md, Thm 3.4): H^0 = 0, H^1 = Pi ~= Z^4 (+) Z/3,
H^2 = 0, H^3 ~= Z/3; all torsion is 3-primary (no intrinsic Z/2: G simple =>
no sign character; dim H^1(C; St_{F_2}) = 4).  The torsion of Pi is carried
by the Galois component: restriction is an isomorphism
tors Pi -> H^1(Gal(F_8/F_2); Z[zeta_3]) = Z[zeta_3]/(1-zeta_3) ~= Z/3, with
an integral cocycle representative supported on the Singer block.

PROOF STATUS: hand-proved-in-paper (Galois part: H^1(C_3; Z[zeta_3]) = Z/3 by
norm-zero/Eisenstein; no-Z/2 by simplicity) + CERT-ESSENTIAL (rank d^1 = 144;
torsion-freeness of the 7-object component's H^1; the localising gauge).

Merged from: v2d_integral_torsion.py (coker d^0), v2e_cap_torsion.py
(H^1 = Z^4 (+) Z/3), v2f_dual_check.py (independent 8-dim rho realisation,
St and its contragredient dual), v9_galois.py (localising gauge + restriction
isomorphism onto the Galois component).  New in this suite: the 7-object
component H^1 computed directly (torsion-free Z^4); dim H^1(C; St_{F_2}) = 4;
integral H^2 = 0 and the H^3 torsion certificates (degree 2/3 determinantal
divisors), which the legacy 16 modules did not cover.

DEBT FIX (PLAN.md section 3): the localising gauge is found with a PROPER
SNF-based integer solver (intlinalg.solve_integer) instead of the legacy
gauss_jordan_solve + free-parameters-to-zero pattern.

Reduction-vs-fixed-points note (R4 fix round, R4-M1): new checks certify the
corrected Sec 3.2 parenthetical (and Lem 3.7(vi)): the saturation inclusion
St^A (x) F_p -> (St (x) F_p)^A is an equality at p = 2 on all eight objects
and strict at p = 3 exactly on the objects of order divisible by 3
(C3: 3 > 2, S3: 2 > 1).  The R2-fix-round claim that the two functors
coincide object-by-object at EVERY p was false at p = 3 and is retired.

H^3 rigour note (R1 fix round, F2): the nonzero Smith invariant factors of
d^2 are now computed EXACTLY, by unimodular unit-pivot reduction of the
sparse matrix to a small residual block finished with a dense Smith normal
form (intlinalg.sparse_invariant_factors); the list is (1^1055, 3), so
tors(coker d^2) = Z/3 with no residual hypothesis at any prime.  The
previous evidence (rank drops at scanned primes + one 3-adic valuation-1
minor) did not by itself exclude torsion at primes beyond the scanned set
dividing the minor; it is retained below as corroboration only.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402
from sympy.matrices.normalforms import smith_normal_form  # noqa: E402

from category import build, d2_columns, d3_columns  # noqa: E402
from group import (G, ID, INV, PERM, NAMES, matmul,  # noqa: E402
                   fixed_sector_subgroups, integer_boundary, perm_mat, EDGES)
from intlinalg import (saturated_kernel, smith_torsion, snf_with_transforms,  # noqa: E402
                       solve_integer, to_int_rows, rank_mod, sparse_rank_modp,
                       sparse_compose_is_zero, bareiss_det, padic_det_valuation,
                       dense_to_sparse_cols, sparse_invariant_factors)

# exact invariant-factor list of d^2, filled by run() and printed by main()
D2_INVARIANT_FACTOR_REPORT = None

P = 1000003
SCAN_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
               53, 59, 61, 67, 71, 73, 79, 83, 89, 97)


# ---------------------------------------------------------------------------
# v2f cross-check: independent 8-dim rho realisation of St and its dual
# ---------------------------------------------------------------------------

def _rho_matrices():
    """8x8 integer matrices rho(g) of G acting on the Steinberg lattice."""
    St = saturated_kernel(integer_boundary())      # 21 x 8
    rho = {}
    for g in G:
        col = perm_mat(g) * St
        R, _ = St.gauss_jordan_solve(col)
        rho[g] = R
    return rho


def _cap_torsion(rep):
    """H^1 presentation torsion for coefficient functor F(A) = fixed lattice
    of rep|_A; restriction F([g]) = rep(g^{-1}).  Independent of build()'s
    21-dim realisation (own bases, own differentials)."""
    sub = fixed_sector_subgroups()
    n = rep[ID].shape[0]

    def fixed_basis(A):
        blocks = [rep[g] - sp.eye(n) for g in (A - {ID})]
        return saturated_kernel(sp.Matrix.vstack(*blocks))

    basis = {nm: fixed_basis(sub[nm]) for nm in NAMES}
    dim = {nm: basis[nm].shape[1] for nm in NAMES}

    def transporter(A, B):
        return [g for g in G
                if frozenset(matmul(matmul(g, a), INV[g]) for a in A) <= B]

    def reps(A, B):
        seen, out = set(), []
        for g in transporter(A, B):
            key = frozenset(matmul(b, g) for b in B)
            if key not in seen:
                seen.add(key)
                out.append(g)
        return out

    morph = {(a, b): reps(sub[a], sub[b]) for a in NAMES for b in NAMES}

    def restriction(g, a, b):
        Ba, Bb = basis[a], basis[b]
        R = rep[INV[g]]
        cols = []
        for k in range(dim[b]):
            sol, _ = Ba.gauss_jordan_solve(R * Bb[:, k])
            cols.append(sol)
        return sp.Matrix.hstack(*cols) if cols else sp.zeros(dim[a], 0)

    Fmat = {(a, b, g): restriction(g, a, b)
            for a in NAMES for b in NAMES for g in morph[(a, b)]}

    C0 = [(a, i) for a in NAMES for i in range(dim[a])]
    C0i = {t: k for k, t in enumerate(C0)}
    mor1 = [(a, b, g) for a in NAMES for b in NAMES for g in morph[(a, b)]]
    C1 = [(m, i) for m in mor1 for i in range(dim[m[0]])]
    C1i = {t: k for k, t in enumerate(C1)}
    mor2 = [((a, b, g1), (b, c, g2))
            for (a, b, g1) in mor1 for (b2, c, g2) in mor1 if b2 == b]
    C2 = [(pair, i) for pair in mor2 for i in range(dim[pair[0][0]])]
    C2i = {t: k for k, t in enumerate(C2)}

    def compose(a, g1, b, g2, c):
        gc = matmul(g2, g1)
        key = frozenset(matmul(x, gc) for x in sub[c])
        for g in morph[(a, c)]:
            if frozenset(matmul(x, g) for x in sub[c]) == key:
                return g
        raise RuntimeError

    d0 = sp.zeros(len(C1), len(C0))
    for (a, b, g) in mor1:
        Fm = Fmat[(a, b, g)]
        for i in range(dim[a]):
            r = C1i[((a, b, g), i)]
            for j in range(dim[b]):
                d0[r, C0i[(b, j)]] += Fm[i, j]
            d0[r, C0i[(a, i)]] += -1

    d1 = sp.zeros(len(C2), len(C1))
    for ((a, b, g1), (b, c, g2)) in mor2:
        Fm1 = Fmat[(a, b, g1)]
        gc = compose(a, g1, b, g2, c)
        for i in range(dim[a]):
            r = C2i[(((a, b, g1), (b, c, g2)), i)]
            for j in range(dim[b]):
                d1[r, C1i[((b, c, g2), j)]] += Fm1[i, j]
            d1[r, C1i[((a, c, gc), i)]] += -1
            d1[r, C1i[((a, b, g1), i)]] += 1

    assert (sp.Matrix(d1) * sp.Matrix(d0)).is_zero_matrix
    K = saturated_kernel(d1)
    M = sp.Matrix.hstack(*[K.gauss_jordan_solve(d0[:, j])[0]
                           for j in range(d0.shape[1])])
    S = smith_normal_form(M, domain=sp.ZZ)
    facs = [abs(int(S[i, i])) for i in range(min(S.shape)) if S[i, i] != 0]
    return [f for f in facs if f > 1], K.shape[1] - len(facs), len(C0)


def run():
    checks = {}
    data = build()
    d0, d1, K, M = data["d0"], data["d1"], data["K"], data["M"]
    dim = data["dim"]
    C0i, C1i, C2i = data["C0i"], data["C1i"], data["C2i"]
    mor1, mor2 = data["mor1"], data["mor2"]

    # ---- (v2d) intrinsic torsion of coker_Z(d^0) ----
    checks["integral_fixed_dims_4_2_2_2_2_1_2_1"] = (
        [dim[n] for n in NAMES] == [4, 2, 2, 2, 2, 1, 2, 1])
    checks["d0_rank_16"] = d0.rank() == 16
    checks["coker_d0_torsion_is_Z3_not_Z6"] = sorted(smith_torsion(d0)) == [3]

    # ---- (v2e) H^1 = ker(d^1)/im(d^0) = Z^4 (+) Z/3 ----
    checks["ker_d1_rank_20"] = K.shape[1] == 20
    checks["M_shape_20x16"] = M.shape == (20, 16)
    checks["M_rank_16"] = M.rank() == 16
    SM = smith_normal_form(M, domain=sp.ZZ)
    facs = [abs(int(SM[i, i])) for i in range(min(SM.shape)) if SM[i, i] != 0]
    checks["smith_is_15_ones_and_3"] = facs == [1] * 15 + [3]
    checks["H1_free_rank_4"] = M.rows - len(facs) == 4
    checks["H1_torsion_Z3_not_Z6"] = [f for f in facs if f > 1] == [3]

    # ---- no intrinsic Z/2: dim H^1 of the mod-2 complex is 4 ----
    d0_rows = to_int_rows(d0)
    d1_rows = to_int_rows(d1)
    r0_2 = rank_mod(d0_rows, 2)
    r1_2 = rank_mod(d1_rows, 2)
    checks["H1_F2_dim_4"] = (r0_2 == 16 and r1_2 == 144
                             and 164 - r0_2 - r1_2 == 4)

    # ---- the 7-object component's H^1 is torsion-free Z^4 (cert-essential) --
    sing0 = [C0i[("C7 Singer", i)] for i in range(2)]
    sing1 = [C1i[(m, i)] for m in mor1
             if m[0] == "C7 Singer" and m[1] == "C7 Singer" for i in range(2)]
    sing2 = [C2i[(pair, i)] for pair in mor2
             if pair[0][0] == pair[0][1] == pair[1][1] == "C7 Singer"
             for i in range(2)]
    oth0 = [j for j in range(len(data["C0"])) if j not in sing0]
    oth1 = [j for j in range(len(data["C1"])) if j not in sing1]
    oth2 = [j for j in range(len(data["C2"])) if j not in sing2]
    # block-diagonality (isolation) in degrees 0-1 and 1-2
    checks["complex_splits_deg01"] = (
        all(d0[r, j] == 0 for r in sing1 for j in oth0)
        and all(d0[r, j] == 0 for r in oth1 for j in sing0))
    checks["complex_splits_deg12"] = (
        all(d1[r, j] == 0 for r in sing2 for j in oth1)
        and all(d1[r, j] == 0 for r in oth2 for j in sing1))
    d0_7 = d0.extract(oth1, oth0)
    d1_7 = d1.extract(oth2, oth1)
    K7 = saturated_kernel(d1_7)
    M7 = sp.Matrix.hstack(*[K7.gauss_jordan_solve(d0_7[:, j])[0]
                            for j in range(d0_7.cols)])
    S7 = smith_normal_form(M7, domain=sp.ZZ)
    facs7 = [abs(int(S7[i, i])) for i in range(min(S7.shape)) if S7[i, i] != 0]
    checks["seven_object_H1_is_Z4_torsion_free"] = (
        [f for f in facs7 if f > 1] == [] and K7.shape[1] - len(facs7) == 4)

    # ---- (v2f) independent 8-dim rho cross-check: St and its dual ----
    rho = _rho_matrices()
    rho_dual = {g: rho[INV[g]].T for g in G}
    tors_st, free_st, c0_st = _cap_torsion(rho)
    tors_dual, free_dual, c0_dual = _cap_torsion(rho_dual)
    checks["rho_realisation_H1_Z4_plus_Z3"] = (
        tors_st == [3] and free_st == 4 and c0_st == 16)
    checks["dual_realisation_H1_torsion_Z3"] = (
        tors_dual == [3] and free_dual == 4 and c0_dual == 16)

    # ---- (R4 fix round; Lem 3.7(vi)) reduction vs fixed-point coefficients --
    # Saturation gives St^A (x) F_p -> (St (x) F_p)^A injective object by
    # object; the paper states (Sec 3.2 parenthetical) that this is an
    # EQUALITY at p = 2 on all eight objects, and at p = 3 is strict exactly
    # on the two objects of order divisible by 3 (C3: 3 > 2, S3: 2 > 1).
    # dim_Fp (St (x) F_p)^A is computed on the 8-dim integral realisation as
    # 8 - rank_p of the stacked (rho(a) - I), a in A \ {1}; the reduction
    # side has dim rank_Z St^A = dim[A] (saturated fixed lattice).
    sub_fs = fixed_sector_subgroups()
    fixdim = {}
    for nm in NAMES:
        stack = sp.Matrix.vstack(
            *[rho[g] - sp.eye(8) for g in (sub_fs[nm] - {ID})])
        rows_int = to_int_rows(stack)
        fixdim[nm] = {p: 8 - rank_mod(rows_int, p) for p in (2, 3)}
    checks["fixedpoint_functor_equals_reduction_mod2_all_8_objects"] = all(
        fixdim[nm][2] == dim[nm] for nm in NAMES)
    checks["fixedpoint_mod3_strict_exactly_where_3_divides_order"] = all(
        (fixdim[nm][3] > dim[nm]) == (len(sub_fs[nm]) % 3 == 0)
        for nm in NAMES)
    checks["fixedpoint_mod3_dims_C3_3_gt_2_and_S3_2_gt_1"] = (
        fixdim["C3 cyclic"][3] == 3 and dim["C3 cyclic"] == 2
        and fixdim["S3 flag"][3] == 2 and dim["S3 flag"] == 1)

    # ---- (v9) localising gauge and restriction isomorphism ----
    U_, S_, _V_ = snf_with_transforms(M)
    dfac = [int(S_[i, i]) for i in range(min(S_.shape))]
    checks["big_smith_1_15_3"] = dfac == [1] * 15 + [3]
    tor_idx = next(i for i, f in enumerate(dfac) if f == 3)
    t_k = U_.inv()[:, tor_idx]                    # torsion generator, K coords
    t_c1 = K * t_k                                # integral 1-cocycle in C^1
    checks["torsion_rep_is_cocycle"] = (d1 * t_c1).is_zero_matrix

    # integer gauge s with t_c1 - d0 s supported on the Singer block
    A_solve = d0.extract(oth1, list(range(d0.cols)))
    b_solve = t_c1.extract(oth1, [0])
    s = solve_integer(A_solve, b_solve)
    checks["localising_gauge_integer_solve"] = s is not None
    if s is not None:
        checks["gauge_is_integral"] = all(sp.Rational(x).q == 1 for x in s)
        t_loc = t_c1 - d0 * s
        checks["localised_rep_supported_on_singer"] = all(
            t_loc[j, 0] == 0 for j in oth1)
        # image in the Singer subcomplex H^1 is a generator (order 3)
        d0s = d0.extract(sing1, sing0)
        d1s = d1.extract(sing2, sing1)
        Ks = saturated_kernel(d1s)
        Ms = sp.Matrix.hstack(*[Ks.gauss_jordan_solve(d0s[:, j])[0]
                                for j in range(d0s.cols)])
        t_sub = t_loc.extract(sing1, [0])
        sol2, params2 = Ks.gauss_jordan_solve(t_sub)
        if params2.rows > 0:
            sol2 = sol2.subs({p_: 0 for p_ in params2})
        U2, S2, _V2 = snf_with_transforms(Ms)
        y = U2 * sol2
        d2fac = [int(S2[i, i]) for i in range(min(S2.shape))]
        tor_idx_s = next(i for i, f in enumerate(d2fac) if f == 3)
        checks["restriction_hits_generator_mod3"] = int(y[tor_idx_s]) % 3 != 0
        checks["RESTRICTION_ISO_COLOUR_TO_GALOIS_H1"] = (
            checks["restriction_hits_generator_mod3"])
    else:
        checks["gauge_is_integral"] = False
        checks["localised_rep_supported_on_singer"] = False
        checks["restriction_hits_generator_mod3"] = False
        checks["RESTRICTION_ISO_COLOUR_TO_GALOIS_H1"] = False

    # ---- integral H^2 = 0 ----
    # torsion(H^2) = torsion(coker d^1) since ker d^2 is saturated in C^2.
    # gcd of two full-rank 144-minors bounds the top determinantal divisor;
    # rank_F2(d^1) = 144 excludes the remaining 2-power.
    d1_sparse = dense_to_sparse_cols(d1_rows, 164)
    _r, pc, pr = sparse_rank_modp(d1_sparse, P)
    minor1 = bareiss_det([[d1_rows[i][j] for j in pc] for i in pr])
    rev = list(reversed(d1_sparse))
    _r2, pc2, pr2 = sparse_rank_modp(rev, P)
    pc2 = [163 - j for j in pc2]
    minor2 = bareiss_det([[d1_rows[i][j] for j in pc2] for i in pr2])
    g12 = sp.igcd(minor1, minor2)
    checks["coker_d1_torsion_free"] = (
        g12 != 0 and (g12 & (g12 - 1) == 0 or g12 == 1)  # gcd is a 2-power
        and r1_2 == 144)                                  # and 2 is excluded
    d2cols, _n3, _n2, _m3 = d2_columns()
    r2P, pc_d2, pr_d2 = sparse_rank_modp(d2cols, P)
    checks["H2_integral_zero"] = (
        checks["coker_d1_torsion_free"]
        and r2P == 1056 and 1200 - 144 - 1056 == 0)   # free part rank-nullity

    # ---- H^3 ~= Z/3 ----
    # free part: rank d^3 = 6964 => dim ker d^3 = 1056 = rank d^2
    d3cols, _n4, _n3b, _m4 = d3_columns()
    checks["d3_d2_zero"] = sparse_compose_is_zero(d3cols, d2cols)
    r3P, _pc3, _pr3 = sparse_rank_modp(d3cols, P)
    checks["H3_free_rank_0"] = r3P == 6964 and 8020 - 1056 - 6964 == 0
    # torsion(H^3) = torsion(coker d^2), computed EXACTLY: the nonzero Smith
    # invariant factors of d^2 via unimodular unit-pivot reduction (this
    # closes the former gap at primes outside the scanned set: no residual
    # hypothesis remains at any prime)
    global D2_INVARIANT_FACTOR_REPORT
    d2_facs = sparse_invariant_factors(d2cols, 8020)
    n_ones = d2_facs.count(1)
    nontrivial = sorted(f for f in d2_facs if f > 1)
    D2_INVARIANT_FACTOR_REPORT = (
        f"d^2 nonzero Smith invariant factors (exact): 1^{n_ones}"
        + "".join(f" * {f}" for f in nontrivial)
        + f"   [{len(d2_facs)} nonzero factors]")
    checks["d2_invariant_factors_exact_1x1055_and_one_3"] = (
        len(d2_facs) == 1056 and n_ones == 1055 and nontrivial == [3])
    checks["H3_torsion_exactly_Z3_all_primes"] = nontrivial == [3]
    # corroboration of the exact computation by modular ranks and a 3-adic
    # minor valuation (retained from the pre-fix-round evidence)
    r2_3, _a, _b = sparse_rank_modp(d2cols, 3)
    checks["rank_d2_mod3_drop_exactly_1"] = r2_3 == 1055
    prow_index = {rr: i for i, rr in enumerate(pr_d2)}
    sub_rows = [[0] * len(pc_d2) for _ in range(len(pr_d2))]
    for cc, j in enumerate(pc_d2):
        for rr, v in d2cols[j].items():
            if rr in prow_index:
                sub_rows[prow_index[rr]][cc] = v
    v3 = padic_det_valuation(sub_rows, 3, K=13)
    checks["v3_of_full_rank_d2_minor_is_1"] = v3 == 1
    checks["H3_torsion_3_part_exactly_Z3"] = (r2_3 == 1055 and v3 == 1)
    # corroboration: no rank drop at the other scanned primes
    scan_ok = True
    for q in SCAN_PRIMES:
        if q == 3:
            continue
        rq, _x, _y = sparse_rank_modp(d2cols, q)
        if rq != 1056:
            scan_ok = False
    checks["no_H3_torsion_at_scanned_primes"] = scan_ok
    checks["exact_factors_consistent_with_modular_scan"] = (
        scan_ok and r2_3 == 1055 and nontrivial == [3])

    # structural: the Singer block also carries the degree-3 class Z/3
    sing_support = set()
    for j in sing2:
        sing_support |= set(d2cols[j])
    oth_support = set()
    for j in oth2:
        oth_support |= set(d2cols[j])
    checks["d2_splits_along_components"] = not (sing_support & oth_support)
    rows_sorted = sorted(sing_support)
    ri = {r: i for i, r in enumerate(rows_sorted)}
    d2s = sp.zeros(len(rows_sorted), len(sing2))
    for cc, j in enumerate(sing2):
        for rr, v in d2cols[j].items():
            d2s[ri[rr], cc] = v
    checks["singer_block_coker_d2_torsion_Z3"] = smith_torsion(d2s) == [3]
    return checks


def main():
    checks = run()
    print("=== cert_gauge_integral_cohomology: Thm 3.4 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    if D2_INVARIANT_FACTOR_REPORT:
        print(f"  {D2_INVARIANT_FACTOR_REPORT}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
