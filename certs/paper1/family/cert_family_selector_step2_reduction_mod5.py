#!/usr/bin/env python3
"""the selector unit / T2 — the reduction arrow at p = 5, ported from claim 4.2's arrow (b),
with the two pre-registered forcedness DOWNGRADES recorded.

RING FACTS (exact cyclotomics, sympy).
  * Phi_5 = x^4+x^3+x^2+x+1; N(1 - zeta_5) = Phi_5(1) = 5.
  * (5) = (1 - zeta_5)^4 up to a unit: u = 5 / (1-zeta_5)^4 lies in
    Z[zeta_5] and N(u) = 1.  Total ramification e = 4 = [Q(zeta_5):Q]
    forces a UNIQUE prime p_5 over 5 (residue degree 1).
  * Ring-level uniqueness restated mod 5: Phi_5(t) == (t-1)^4 (mod 5), so
    Z[zeta_5]/5 = F_5[t]/((t-1)^4) is LOCAL with maximal ideal (t-1) —
    the image of p_5 is the unique prime of the mod-5 fibre.
  * zeta_5 == 1 (mod p_5) by definition of p_5 = (1 - zeta_5): the Galois
    action becomes trivial on the residue field — this is what makes the
    reduction C_5-equivariant into a TRIVIAL module (verified as exact
    matrix identities on the actual module below).

MODULE FACTS (the Frobenius matrix A on M^Sigma, rank 14).
  * minpoly(A) = (x-1) * Phi_5 — NOT Phi_5.  DOWNGRADE 1 (recorded):
    M^Sigma is NOT a free (or even torsion-free-of-full-support)
    Z[zeta_5]-module, unlike the Fano case St^Sigma = Z[zeta_3]; the fixed
    part has rank 2.  The reduction arrow therefore goes through the
    Phi_5-ISOTYPIC QUOTIENT Q = M^Sigma / sat(ker(A - 1)) (rank 12,
    torsion-free, Phi_5(A_bar) = 0) — a documented design decision, and a
    canonicity loss relative to p = 3 (the quotient is canonical, but the
    verbatim 'reduce the coefficient module itself at p' does not exist).
  * SNF(A_bar - 1) = (1^9, 5, 5, 5): the residue R = Q / p_5 Q is F_5^3
    (Z[zeta_5]-rank 3 of Q), NOT a line.  The reduction map
    pi : M^Sigma -> Q -> R is C_5-equivariant with TRIVIAL action on R:
    pi o A^k == pi (mod 5) for all k — the zeta_5 == 1 (mod p_5) statement
    as an exact matrix identity.
  * DOWNGRADE 2 (recorded): residue-generator ambiguity.  The units of
    Z[zeta_5] surject onto F_5^x = C_4 (witness: 1 + zeta_5 is a unit,
    N(1+zeta_5) = Phi_5(-1) = 1, with residue 2 mod p_5, and 2 generates
    F_5^x) — so a residue-line normalisation is canonical only up to
    F_5^x = C_4, NOT up to {+-1} as at p = 3.

CANONICAL GENERATOR x cup beta(x) OF H^3(C_5; F_5) (arrow (c) input).
  u(a,b,c) = a * carry(b,c) is a 3-cocycle generating H^3(C_5;F_5) = F_5.
  At p = 3 the class was INDEPENDENT of the choice of x (t^2 = 1 for
  t in F_3^x).  At p = 5: replacing x by t x multiplies the class by t^2,
  and {t^2 : t in F_5^x} = {1, 4} = {+-1} — the canonical-generator recipe
  itself now carries a +-1, and combined with the residue F_5^x the net
  identification of the target Z/5 is canonical only up to F_5^x.
  Verified below by exact mod-5 cocycle/coboundary computations.
"""
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp  # noqa: E402
import lib_family_selector as L  # noqa: E402

x = sp.Symbol("x")


def ring_facts(checks):
    Phi5 = sp.cyclotomic_poly(5, x)
    checks["Phi5_correct"] = sp.expand(
        Phi5 - (x ** 4 + x ** 3 + x ** 2 + x + 1)) == 0
    checks["norm_1_minus_zeta5_is_5"] = sp.expand(Phi5.subs(x, 1)) == 5

    # multiplication-by-(1 - zeta_5) on the power basis of Z[zeta_5]
    def mult_matrix(poly_expr):
        cols = []
        for j in range(4):
            prod = sp.rem(sp.expand(poly_expr * x ** j), Phi5, x)
            p = sp.Poly(prod, x)
            col = [int(p.coeff_monomial(x ** i)) for i in range(4)]
            cols.append(col)
        return [[cols[j][i] for j in range(4)] for i in range(4)]

    Mm = mult_matrix(1 - x)
    U, S, V = L.snf_with_transforms(Mm)
    checks["SNF_mult_1_minus_zeta5_is_1_1_1_5"] = L.diag_of(S) == [1, 1, 1, 5]

    # u = 5 / (1-zeta_5)^4 is a unit of Z[zeta_5]
    den = sp.rem(sp.expand((1 - x) ** 4), Phi5, x)
    # invert den mod Phi5: extended gcd in Q[x]: s*den + t*Phi5 = h
    s_, t_, h_ = sp.gcdex(den, Phi5, x)
    checks["one_minus_zeta5_pow4_invertible_mod_Phi5"] = sp.expand(h_) == 1
    uexpr = sp.rem(sp.expand(5 * s_), Phi5, x)
    up = sp.Poly(uexpr, x)
    coeffs = [sp.Rational(up.coeff_monomial(x ** i)) for i in range(4)]
    checks["u_is_integral"] = all(c.q == 1 for c in coeffs)
    # norm of u = resultant(u(x), Phi5)/lc — use resultant(Phi5, u)
    Nu = sp.resultant(Phi5, uexpr, x)
    checks["u_is_unit_norm_1"] = abs(int(Nu)) == 1
    checks["five_totally_ramified_unique_prime"] = (
        checks["SNF_mult_1_minus_zeta5_is_1_1_1_5"]
        and checks["u_is_unit_norm_1"])

    # mod-5 fibre is local: Phi_5(t) == (t-1)^4 mod 5
    diff = sp.expand(Phi5 - (x - 1) ** 4)
    checks["Phi5_cong_t_minus_1_pow4_mod5"] = all(
        int(c) % 5 == 0 for c in sp.Poly(diff, x).all_coeffs())

    # unit 1 + zeta_5: norm Phi_5(-1) = 1; residue mod p_5 is 2
    checks["norm_1_plus_zeta5_is_1"] = int(sp.expand(Phi5.subs(x, -1))) == 1
    # residue: zeta_5 == 1, so 1 + zeta_5 == 2 (mod p_5); 2 generates F_5^x
    checks["unit_1_plus_zeta5_residue_2_generates_F5x"] = (
        sorted({pow(2, k, 5) for k in range(1, 5)}) == [1, 2, 3, 4])
    return Phi5


def module_facts(checks):
    pts, hyp, edges, S, Frb, orbits, perm, A = L.family_package(5)
    m = 14
    As = sp.Matrix(A)
    I = sp.eye(m)
    Phi5A = As ** 4 + As ** 3 + As ** 2 + As + I
    checks["minpoly_is_x_minus_1_times_Phi5"] = (
        (As - I) * Phi5A == sp.zeros(m, m)
        and Phi5A != sp.zeros(m, m) and (As - I) != sp.zeros(m, m))

    AmI = L.int_sub(A, L.int_id(m))
    Fx = L.saturated_kernel_cols(AmI)          # fixed part, saturated
    checks["fixed_rank_2"] = len(Fx) == 2
    phipart = L.saturated_kernel_cols(
        [[int(Phi5A[i, j]) for j in range(m)] for i in range(m)])
    checks["Phi5_part_rank_12"] = len(phipart) == 12
    checks["DOWNGRADE1_not_Zzeta5_free_recorded"] = len(Fx) > 0

    # Phi_5-isotypic quotient Q = M^Sigma / sat(fix):
    # complete Fx to a basis of Z^14 via SNF transforms
    Fmat = [[Fx[j][i] for j in range(len(Fx))] for i in range(m)]  # 14 x 2
    U, Sd, V = L.snf_with_transforms(Fmat)
    checks["fixed_part_saturated"] = L.diag_of(Sd) == [1, 1]
    # in coordinates y = U x, the fixed lattice is spanned by e_1, e_2
    # (U Fmat V = diag(1,1); columns of Fmat map to +-e_1, e_2 modulo V)
    # quotient projection = last 12 coordinates of U x
    Uint = U
    A_new = L.int_mul(L.int_mul(Uint, A), invert_unimodular(Uint))
    # A fixes the fixed lattice pointwise -> in new coordinates the first
    # two columns are e_1, e_2
    col_ok = all(A_new[i][j] == int(i == j) for j in range(2)
                 for i in range(m))
    checks["A_fixes_fixed_lattice_pointwise"] = col_ok
    Abar = [[A_new[i][j] for j in range(2, m)] for i in range(2, m)]
    Abs = sp.Matrix(Abar)
    checks["Phi5_annihilates_Q"] = (
        Abs ** 4 + Abs ** 3 + Abs ** 2 + Abs + sp.eye(12)
        == sp.zeros(12, 12))

    # residue R = Q / (Abar - 1) Q
    AbmI = L.int_sub(Abar, L.int_id(12))
    Uq, Sq, Vq = L.snf_with_transforms(AbmI)
    dq = L.diag_of(Sq)
    checks["SNF_Abar_minus_I_1x9_5x3"] = dq == [1] * 9 + [5, 5, 5]
    # reduction rows: the three rows of Uq at the 5-slots, taken mod 5
    qrows = [Uq[i] for i in range(9, 12)]
    # q kills (Abar - 1) Q mod 5
    prod = L.int_mul(qrows, AbmI)
    checks["q_kills_image_mod5"] = all(v % 5 == 0 for row in prod
                                       for v in row)
    # q is onto F_5^3
    checks["q_onto_F5_cubed"] = L.rank_mod(qrows, 5) == 3

    # equivariance: q o Abar == q (mod 5)  <=>  zeta_5 == 1 mod p_5
    qA = L.int_mul(qrows, Abar)
    checks["q_equivariant_action_trivial_mod_p5"] = all(
        (qA[i][j] - qrows[i][j]) % 5 == 0
        for i in range(3) for j in range(12))

    # composite pi : M^Sigma -> R, and equivariance for ALL powers of A
    proj12 = [Uint[i] for i in range(2, m)]     # 12 x 14
    Pi = L.int_mul(qrows, proj12)               # 3 x 14
    ok = True
    Ak = L.int_id(m)
    for k in range(5):
        PiAk = L.int_mul(Pi, Ak)
        if k > 0:
            ok = ok and all((PiAk[i][j] - Pi[i][j]) % 5 == 0
                            for i in range(3) for j in range(m))
        Ak = L.int_mul(A, Ak)
    checks["pi_equivariant_all_powers_exact"] = ok
    checks["pi_onto_F5_cubed"] = L.rank_mod(Pi, 5) == 3
    return Pi


def invert_unimodular(U):
    """Exact inverse of a unimodular integer matrix."""
    n = len(U)
    Us = sp.Matrix(U)
    Ui = Us.inv()
    out = [[sp.Rational(Ui[i, j]) for j in range(n)] for i in range(n)]
    assert all(v.q == 1 for row in out for v in row)
    return [[int(v) for v in row] for row in out]


def cup_generator(checks):
    m = 5
    D2 = L.bar_D_trivial(m, 2)   # C^2 -> C^3 (rows 125 x cols 25)
    D3 = L.bar_D_trivial(m, 3)   # C^3 -> C^4 (rows 625 x cols 125)
    dom3 = list(__import__("itertools").product(range(m), repeat=3))
    d3i = {t: i for i, t in enumerate(dom3)}

    def carry(b, c):
        return 1 if b + c >= m else 0

    u = [0] * 125
    for (a, b, c) in dom3:
        u[d3i[(a, b, c)]] = (a * carry(b, c)) % m
    Du = [sum(D3[r][j] * u[j] for j in range(125)) for r in range(len(D3))]
    checks["u_is_3cocycle_mod5"] = all(v % 5 == 0 for v in Du)
    r2 = L.rank_mod(D2, 5)
    r3 = L.rank_mod(D3, 5)
    dimH3 = 125 - r3 - r2
    checks["H3_C5_F5_dim_1"] = dimH3 == 1
    aug = [D2[i] + [u[i]] for i in range(125)]
    checks["u_not_coboundary_generates"] = L.rank_mod(aug, 5) == r2 + 1

    # x -> t x: class multiplies by t^2 (only +-1 for t in {1,4}!)
    def u_scaled(t):
        w = [0] * 125
        for (a, b, c) in dom3:
            tb, tc = (t * b) % m, (t * c) % m
            tbc = (t * ((b + c) % m)) % m
            beta = (tb + tc - tbc) // m
            w[d3i[(a, b, c)]] = (((t * a) % m) * beta) % m
        return w

    ratios = {}
    for t in range(1, 5):
        w = u_scaled(t)
        Dw = [sum(D3[r][j] * w[j] for j in range(125))
              for r in range(len(D3))]
        assert all(v % 5 == 0 for v in Dw)
        ratios[t] = L.cocycle_class_ratio(D3, D2, w, u, 5)
    print("class of (t x) cup beta(t x) relative to x cup beta(x):", ratios)
    checks["x_scaling_acts_by_t_squared"] = all(
        ratios[t] == (t * t) % 5 for t in ratios)
    checks["DOWNGRADE2_generator_ambiguity_pm1_not_trivial"] = (
        sorted({(t * t) % 5 for t in range(1, 5)}) == [1, 4])
    return None


def main():
    checks = {}
    ring_facts(checks)
    module_facts(checks)
    cup_generator(checks)
    return L.print_checks("B5 / step2: reduction at p_5 through the "
                          "Phi_5-isotypic quotient (+ downgrades)", checks)


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
