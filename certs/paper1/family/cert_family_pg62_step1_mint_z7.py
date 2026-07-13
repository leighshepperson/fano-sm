#!/usr/bin/env python3
"""the PG(6,2) suite / step 1 — prediction (i): the PG(6,2) Singer-sector mint is Z/7.

REGISTERED TEXT (certs/lib/data/status_board.md, the PG(6,2) suite(i), BINDING):
  "the Singer-sector module M^Sigma has H^1(C_7; M^Sigma) ~= Z/7
   (single copy, SNF collapse) — the mint is Z/7"
REFUTE: any prediction fails -> program-level alarm on the PROVEN family
results; escalate, do not paper over.

WHAT THIS SCRIPT DOES (fresh code, exact arithmetic, no floats):
  * builds PG(6,2): 127 points, 127 hyperplanes, 127*63 = 8001 flags;
    Singer C_127 = companion of the minimal irreducible degree-7
    polynomial over F_2 (automatically primitive: 2^7 - 1 = 127 is
    prime, so x has order exactly 127 in F_128^x); Frobenius C_7;
  * certifies the 63 Singer edge-orbits (size 127 each, covering every
    point and every hyperplane exactly once; every orbit-sum has
    boundary H - P exactly), so M^Sigma = {a in Z^63 : sum a_i = 0}
    integrally — no transfer;
  * Frobenius cycle type on the 63 orbits = [7]*9, certified TWICE:
    by BFS on the actual flags AND by the trace-label model (Singer
    flag-orbits are labelled by t = b*v in F_128^x with Tr(t) = 0,
    Frobenius acts by t -> t^2; hand argument: a fixed label needs
    t in F_2^x = {1}, but Tr(1) = 7 mod 2 = 1 != 0, and 7 is prime, so
    ALL nine orbits are free — this is where n = 7 differs from n = 4,
    whose fixed label t = 1 killed the mint);
  * H^1(C_7; M^Sigma) via the exact 2-periodic resolution + SNF with
    transforms (self-tested vs sympy): signature must be
    (free rank 0, torsion (7,)) — a SINGLE Z/7 (SNF collapse of the
    nine Z[C_7] blocks);
  * LES hand-proof cross-check in degrees 1..4 (Z/7, 0, Z/7, 0):
    cycle type [7]*9 gives the SES 0 -> M^Sigma -> Z[C_7]^9 -> Z -> 0
    (augmentation), Z[C_7]^9 is cohomologically trivial in positive
    degrees, so H^1(M^Sigma) = coker(Z^9 -aug-> Z) = Z/7 (each orbit-sum
    maps to 7) and H^{k+1}(M^Sigma) ~= H^k(C_7; Z) for k >= 1;
  * explicit generator z = b_0 - b_{perm(0)} (difference of two Singer
    edge-orbits one Frobenius step apart in the same block): z in ker N,
    z NOT in im(A-1), 7z in im(A-1) — order exactly 7;
  * sympy smith_normal_form cross-check of the same H^1 presentation;
  * choice-independence: the full pipeline re-run with the second
    smallest irreducible degree-7 polynomial (same invariants);
  * cross-implementation check: the PROVEN the selector unit machinery
    (certs/paper1/family/lib_family_selector.py, imported READ-ONLY with
    FAMILY_POLY extended in memory only) rebuilds the package; orbit
    count and cycle type must agree, and H^1 on ITS Frobenius matrix,
    computed with THIS investigation's SNF machinery, must be Z/7.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sympy as sp                                      # noqa: E402
from sympy.matrices.normalforms import smith_normal_form  # noqa: E402
import lib_family_pg62 as L                                      # noqa: E402

N7 = 7
Q = 2 ** N7 - 1          # 127
DEG = 2 ** (N7 - 1) - 1  # 63


def frobenius_blocks(perm):
    seen = set()
    blocks = []
    for i in range(len(perm)):
        if i in seen:
            continue
        blk = [i]
        j = perm[i]
        while j != i:
            blk.append(j)
            j = perm[j]
        seen |= set(blk)
        blocks.append(blk)
    return blocks


def pipeline(poly, checks, tag, full=True):
    """Build PG(6,2) for the given Singer polynomial and certify the
    orbit structure + H^1; heavy cross-checks only when full=True."""
    pts, hyp, edges, S, Frb, orbits, perm, A = L.singer_package(N7, poly)

    checks["%s_singer_order_127" % tag] = L.order_of(S) == Q
    checks["%s_frobenius_order_7" % tag] = L.order_of(Frb) == N7
    Fi = L.gf2_inv(Frb)
    checks["%s_frobenius_conjugates_S_to_S2_all_powers" % tag] = all(
        L.gf2_mul(L.gf2_mul(Frb, L.gf2_pow(S, t)), Fi)
        == L.gf2_pow(S, (2 * t) % Q) for t in range(1, Q))
    checks["%s_graph_sizes_127_127_8001" % tag] = (
        len(pts) == Q and len(hyp) == Q and len(edges) == Q * DEG)
    checks["%s_63_orbits_of_size_127" % tag] = (
        len(orbits) == DEG and all(len(o) == Q for o in orbits))
    checks["%s_orbits_cover_points_and_hypers_once" % tag] = all(
        sorted(v for v, _ in o) == pts and sorted(h for _, h in o) == hyp
        for o in orbits)

    # every Singer orbit-sum has boundary H - P (exact, in Z^254)
    pidx = {v: i for i, v in enumerate(pts)}
    hidx = {h: Q + i for i, h in enumerate(hyp)}
    HP = [0] * (2 * Q)
    for v in pts:
        HP[pidx[v]] -= 1
    for h in hyp:
        HP[hidx[h]] += 1
    ok = True
    for o in orbits:
        col = [0] * (2 * Q)
        for (v, h) in o:
            col[pidx[v]] -= 1
            col[hidx[h]] += 1
        ok = ok and col == HP
    checks["%s_every_orbit_sum_boundary_H_minus_P" % tag] = ok

    ct = L.perm_cycle_type(perm)
    print("%s: Frobenius cycle type on the 63 Singer edge-orbits: %s"
          % (tag, ct))
    checks["%s_cycle_type_7x9" % tag] = ct == [7] * 9

    # ---- trace-label model (independent derivation of the cycle type) ----
    Tm = L.trace_matrix(poly)
    Tin = L.gf2_inv(Tm)
    checks["%s_trace_form_nondegenerate" % tag] = Tin is not None
    b_of = {h: L.gf2_matvec(Tin, h) for h in hyp}
    # covector semantics: parity(h & v) = Tr(b_of[h] * v) for all v
    ok = all(L.ftrace(L.fmul(b_of[h], v, poly), poly) == 0
             for (v, h) in edges)
    checks["%s_labels_trace_zero_on_all_flags" % tag] = ok
    labels = []
    ok = True
    for o in orbits:
        vals = {L.fmul(b_of[h], v, poly) for (v, h) in o}
        ok = ok and len(vals) == 1
        labels.append(vals.pop())
    checks["%s_label_constant_on_each_orbit" % tag] = ok
    tz = sorted(t for t in range(1, 1 << N7) if L.ftrace(t, poly) == 0)
    checks["%s_labels_biject_trace_zero_63" % tag] = (
        sorted(labels) == tz and len(tz) == DEG)
    checks["%s_frobenius_is_squaring_on_labels" % tag] = all(
        labels[perm[i]] == L.fmul(labels[i], labels[i], poly)
        for i in range(DEG))
    checks["%s_Tr1_is_1_so_no_fixed_label" % tag] = (
        L.ftrace(1, poly) == 1 and all(perm[i] != i for i in range(DEG)))

    # ---- H^1 by the exact periodic resolution ----
    m = len(orbits)
    checks["%s_A_size_62" % tag] = len(A) == m - 1 == 62
    As = sp.Matrix(A)
    checks["%s_A_order_7" % tag] = As ** 7 == sp.eye(62)
    Nm = L.norm_matrix(A, 7)
    AmI = L.int_sub(A, L.int_id(62))
    checks["%s_N_AmI_annihilate" % tag] = (
        L.is_zero_mat(L.int_mul(Nm, AmI))
        and L.is_zero_mat(L.int_mul(AmI, Nm)))

    sig1, K1, X1 = L.periodic_presentation(A, 7, 1)
    print("%s: H^1(C_7; M^Sigma) signature = %s" % (tag, sig1))
    checks["%s_H1_is_single_Z7" % tag] = sig1 == (0, (7,))

    if not full:
        return None

    # remaining degrees + LES cross-check
    sig = {1: sig1}
    for k in (2, 3, 4):
        sig[k], _, _ = L.periodic_presentation(A, 7, k)
    print("%s: periodic SNF: H^1 = %s, H^2 = %s, H^3 = %s, H^4 = %s"
          % (tag, sig[1], sig[2], sig[3], sig[4]))
    checks["%s_H2_zero" % tag] = sig[2] == (0, ())
    checks["%s_H3_single_Z7" % tag] = sig[3] == (0, (7,))
    checks["%s_H4_zero" % tag] = sig[4] == (0, ())

    # trivial module H^k(C_7; Z) and free module Z[C_7] reference values
    Hz = {k: L.periodic_presentation([[1]], 7, k)[0] for k in (1, 2, 3)}
    checks["%s_trivial_module_0_Z7_0" % tag] = (
        Hz[1] == (0, ()) and Hz[2] == (0, (7,)) and Hz[3] == (0, ()))
    P7 = [[int(j == (i + 1) % 7) for j in range(7)] for i in range(7)]
    Hf = {k: L.periodic_presentation(P7, 7, k)[0] for k in (1, 2, 3, 4)}
    checks["%s_free_module_acyclic" % tag] = all(
        Hf[k] == (0, ()) for k in Hf)
    checks["%s_LES_prediction_matches_SNF" % tag] = (
        sig[2] == Hz[1] and sig[3] == Hz[2] and sig[4] == Hz[3])
    # H^1 = coker(H^0(Z[C_7]^9) -aug-> H^0(Z)): each orbit-sum maps to 7
    blocks = frobenius_blocks(perm)
    checks["%s_nine_free_blocks" % tag] = (
        len(blocks) == 9 and all(len(b) == 7 for b in blocks))
    checks["%s_aug_image_is_7Z" % tag] = (
        sorted({len(b) for b in blocks}) == [7])

    # explicit generator of order exactly 7:
    # z = b_0 - b_{perm(0)}  (same Frobenius block, one step apart)
    r = perm[0]
    z = [0] * 62
    z[0] += 1
    if r != 62:
        z[r] -= 1
    checks["%s_z_in_ker_N" % tag] = all(
        v == 0 for v in L.int_matvec(Nm, z))
    checks["%s_z_not_coboundary" % tag] = not L.in_image(AmI, z)
    checks["%s_7z_is_coboundary" % tag] = L.in_image(
        AmI, [7 * v for v in z])

    # sympy cross-check of the SAME H^1 presentation
    Ssym = smith_normal_form(sp.Matrix(X1))
    dd = [abs(int(Ssym[i, i])) for i in range(min(Ssym.shape))]
    nontriv = [d for d in dd if d not in (0, 1)]
    free_rk = len(K1) - sum(1 for d in dd if d != 0)
    checks["%s_sympy_SNF_crosscheck_H1" % tag] = (
        nontriv == [7] and free_rk == 0)
    checks["%s_kerN_rank_54" % tag] = len(K1) == 54
    return None


def main():
    checks = {}
    checks["snf_selftest_vs_sympy"] = L.snf_selftest()

    polys = L.smallest_irreducibles(7, 2)
    print("two smallest irreducible degree-7 polynomials over F_2: %s"
          % [bin(p) for p in polys])
    checks["primary_poly_is_smallest_irreducible"] = (
        len(polys) == 2 and polys[0] == min(polys)
        and L.poly_irreducible(polys[0]))
    # 127 prime => every irreducible degree-7 polynomial is primitive
    checks["127_prime_so_irreducible_implies_primitive"] = sp.isprime(Q)

    pipeline(polys[0], checks, "p1", full=True)

    # choice-independence: second polynomial, full construction re-run
    pipeline(polys[1], checks, "p2", full=False)

    # cross-implementation check against the PROVEN the selector unit machinery
    b5dir = os.path.abspath(os.path.join(
        HERE, "..", "..", "lib", "selector_core"))
    sys.path.insert(0, b5dir)
    import selector_lib as B5                                 # noqa: E402
    B5.FAMILY_POLY[7] = polys[0]     # in-memory only; nothing written
    _, _, _, _, _, orb5, perm5, A5 = B5.family_package(7)
    checks["selector_lib_63_orbits"] = len(orb5) == 63
    checks["b5lib_cycle_type_7x9"] = B5.perm_cycle_type(perm5) == [7] * 9
    sig5, _, _ = L.periodic_presentation(A5, 7, 1)
    checks["b5lib_H1_single_Z7_via_fresh_SNF"] = sig5 == (0, (7,))

    return L.print_checks(
        "P5 / step1: PG(6,2) Singer-sector mint H^1(C_7; M^Sigma) = Z/7",
        checks)


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
