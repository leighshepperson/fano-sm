#!/usr/bin/env python3
"""the selector unit / T6 — negative controls at PG(3,2) (n = 4): the C_5-into-C_15
conjugator refreshed with fresh code, and the n = 4 T0 value recorded.

WHY THIS IS THE CONTROL.  The uniqueness selector says the anomaly
functor's isolated B(Gal) domain exists ONLY at Fano.  At n = 4 isolation
fails in TWO independent ways, and both must be reproducible or the
selector's mechanism (prime rigidity + the orbit-count lemma) would be
hollow:
  (i)  the composite Singer order 15 = 3 * 5 admits proper subgroups that
       are conjugate into C_15 from the bulk — refreshed here as an
       explicit conjugator g with g <companion(Phi_5)> g^{-1} <= C_15,
       where <companion(Phi_5)> is built with no reference to the Singer
       chain (T(C_5, C_15) nonempty; the same failure mode that F155
       realises at n = 5 through its C_5 complement);
  (ii) the Singer normaliser N = C_15 : C_4 (order 60) IS a fixed sector:
       the n = 4 T0 value dim M^{N} = (#Gal-orbits on the 7 Singer
       edge-orbits) - 1 is recorded (>= 1; family-generic isolation
       failure), cross-checked as the saturated Frobenius-fixed rank.

BONUS CROSS-CHECK (prime rigidity, claim 3.1): H^1(C_4; M^Sigma) = 0 for the
composite n = 4 — matching Phi_15(1) = 1 and investigation 3's confirmed
H^1(C_4; M^Sigma) = 0.  If this were nonzero the functor would mint
torsion without prime rigidity, refuting the uniqueness mechanism (the
registered T6 failure mode).
"""
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp  # noqa: E402
import lib_family_selector as L  # noqa: E402


def main():
    checks = {}
    p4 = L.FAMILY_POLY[4]                       # x^4 + x + 1, primitive
    S = L.companion(p4)
    Frb = L.frobenius_matrix(p4)
    checks["singer15_order"] = L.order_of(S) == 15
    checks["frobenius_order_4"] = L.order_of(Frb) == 4
    C15set = {L.gf2_pow(S, k) for k in range(15)}

    # ---- (i) the C_5 -> C_15 conjugator, fresh ----
    Phi5 = 0b11111                              # x^4+x^3+x^2+x+1
    checks["Phi5_irreducible_over_F2"] = L.poly_irreducible(Phi5)
    B = L.companion(Phi5)                       # independent C_5
    checks["B_order_5"] = L.order_of(B) == 5
    T = L.gf2_pow(S, 3)                         # order-5 element of C_15
    checks["S_cubed_order_5"] = L.order_of(T) == 5
    checks["same_charpoly_Phi5"] = (
        L.charpoly_mod2(B) == L.charpoly_mod2(T) == Phi5)

    # Krylov (cyclic-vector) bases: irreducible charpoly -> any nonzero
    # vector is cyclic; in the Krylov basis both act as companion(Phi_5)
    def krylov(M):
        for v0 in range(1, 16):
            cols = [v0]
            for _ in range(3):
                cols.append(L.gf2_matvec(M, cols[-1]))
            rows = tuple(sum(((cols[j] >> i) & 1) << j for j in range(4))
                         for i in range(4))
            if L.gf2_inv(rows) is not None:
                return rows
        raise RuntimeError("no cyclic vector")

    KT, KB = krylov(T), krylov(B)
    g = L.gf2_mul(KT, L.gf2_inv(KB))
    conj = L.gf2_mul(L.gf2_mul(g, B), L.gf2_inv(g))
    checks["conjugator_exact_gBginv_eq_S3"] = conj == T
    checks["whole_C5_lands_in_C15"] = all(
        L.gf2_mul(L.gf2_mul(g, L.gf2_pow(B, k)), L.gf2_inv(g)) in C15set
        for k in range(5))
    checks["pg32_isolation_failure_confirmed"] = (
        checks["conjugator_exact_gBginv_eq_S3"]
        and checks["whole_C5_lands_in_C15"])
    print("explicit conjugator g (rows as bitmask ints):", g)

    # ---- (ii) the n = 4 T0 value ----
    pts, hyp, edges, S4, Frb4, orbits, perm, A = L.family_package(4)
    ct = L.perm_cycle_type(perm)
    k_gal = len(ct)
    dim_orbit = k_gal - 1
    AmI = L.int_sub(A, L.int_id(len(A)))
    dim_sat = len(L.saturated_kernel_cols(AmI))
    print("n=4: Frobenius cycle type on the 7 Singer edge-orbits:", ct)
    print("n=4 T0 value: dim M^{N(Sigma)} =", dim_orbit,
          "(orbit count) =", dim_sat, "(saturated fixed rank)")
    checks["n4_T0_methods_agree"] = dim_orbit == dim_sat
    checks["n4_normaliser_IS_fixed_sector"] = dim_orbit >= 1
    checks["n4_T0_value_recorded"] = True

    # ---- bonus: prime rigidity control H^1(C_4; M^Sigma) = 0 ----
    H1 = L.periodic_H(A, 4, 1)
    print("H^1(C_4; M^Sigma) signature:", H1.signature())
    checks["h1_C4_MSigma_0_prime_rigidity_crosscheck"] = (
        H1.signature() == (0, ()))
    # Phi_15(1) = 1 (the claim 3.1 mechanism), fresh
    x = sp.Symbol("x")
    checks["Phi15_at_1_is_unit"] = int(
        sp.cyclotomic_poly(15, x).subs(x, 1)) == 1

    return L.print_checks("B5 / step6: PG(3,2) negative controls "
                          "(conjugator refresh + n=4 T0 value)", checks)


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
