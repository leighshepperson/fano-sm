#!/usr/bin/env python3
"""the Clifford unit twin - claims 1-3: Gram form, even Clifford order, spin lift.

CLAIM 1: C_ij = Tr_{L/Q}(gamma* lam^{i-1} sigma(lam^{j-1})) is the integer
  Toeplitz form with first row (2,-2,1,-1); even; det -3; signature (3,1);
  multiplication by lambda is M in SO(C) with charpoly f.

CLAIM 2: even Clifford Z-order C0(C): centre over Q is Q(sqrt(-3)); the
  integral centre is the maximal order Z[zeta_3] (a generator has minimal
  polynomial u^2 - u + 1), not Z[sqrt(-3)].  (Both quadratic-form
  conventions are tested; the claim's parenthetical "16-dim over Z" is also
  adjudicated: the even order has Z-rank 8, the full order rank 16.)

CLAIM 3: spinor norm of M is +1; M lifts to gamma in the even Clifford
  group with N(gamma) = 1; minpoly(trd(gamma)^2) = Phi_3;
  trd(gamma^2) = zeta_3 - 2 up to conjugation, of norm 7.

All arithmetic exact (Fraction / sympy Rational).  Fresh code, no imports
from the primary, the paper certs, or the investigation scripts.
"""
from __future__ import annotations

import os
import random
import sys
from fractions import Fraction

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_lattice_clifford_twin import (Cliff, F_POLY, LAM, LAM_INV, Linv, Lmul, Lred,  # noqa: E402
                     check, int_kernel, mul_matrix, sigma, t, trace_LQ)

x = sp.symbols("x")
CHECKS = {}


# ===========================================================================
print("--- claim 1: the Gram form and the rotation M ---")
# ===========================================================================

# field sanity: lambda * (1/lambda) = 1; sigma is an involution fixing z
CHECKS_ = CHECKS
check(CHECKS, "lambda_inverse_correct", Lmul(LAM, LAM_INV) == Lred(1))
check(CHECKS, "sigma_is_involution", sigma(sigma(LAM)) == LAM)
z_elt = Lred(LAM.as_expr() + LAM_INV.as_expr())
check(CHECKS, "z_satisfies_z2_eq_z_plus_5",
      Lred(z_elt**2 - z_elt - 5) == Lred(0))
check(CHECKS, "sigma_fixes_z", sigma(z_elt) == z_elt)
check(CHECKS, "sigma_nontrivial", sigma(LAM) != LAM)

# real embedding choice z = (1+sqrt(21))/2 (largest root of f pairs with the
# larger root of s^2-s-5): consistency display only, identities are abstract.
gamma_star = Lred(sp.Rational(13, 21) - sp.Rational(5, 21) * z_elt.as_expr())
check(CHECKS, "gamma_star_sigma_invariant", sigma(gamma_star) == gamma_star)

# Gram matrix
pow_basis = [Lred(1), LAM, Lred(LAM**2), Lred(LAM**3)]
C = sp.zeros(4, 4)
for i in range(4):
    for j in range(4):
        val = trace_LQ(Lmul(Lmul(gamma_star, pow_basis[i]),
                            sigma(pow_basis[j])))
        C[i, j] = val

TOEPLITZ = sp.Matrix([[2, -2, 1, -1],
                      [-2, 2, -2, 1],
                      [1, -2, 2, -2],
                      [-1, 1, -2, 2]])
check(CHECKS, "C_integer_entries",
      all(sp.Rational(C[i, j]).q == 1 for i in range(4) for j in range(4)))
check(CHECKS, "C_is_toeplitz_2_m2_1_m1", C == TOEPLITZ)
check(CHECKS, "C_symmetric", C == C.T)
check(CHECKS, "C_even_diagonal", all(int(C[i, i]) % 2 == 0 for i in range(4)))
check(CHECKS, "C_det_minus3", int(C.det()) == -3)

charC = sp.Poly(C.charpoly(x).as_expr(), x)
n_pos = charC.count_roots(0, sp.oo)
n_neg = charC.count_roots(-sp.oo, 0)
check(CHECKS, "C_signature_3_1", (n_pos, n_neg) == (3, 1) and charC.count_roots(0, 0) == 0)

# M = multiplication by lambda in the power basis
M = mul_matrix(LAM)
check(CHECKS, "M_is_companion_integer",
      all(sp.Rational(M[i, j]).q == 1 for i in range(4) for j in range(4)))
check(CHECKS, "M_preserves_C", (M.T * C * M - C).is_zero_matrix)
check(CHECKS, "M_det_plus1_so_in_SO", int(M.det()) == 1)
check(CHECKS, "M_charpoly_is_f",
      sp.Poly(M.charpoly(t).as_expr(), t, domain=sp.QQ) == F_POLY)
check(CHECKS, "f_irreducible_over_Q",
      len(sp.factor_list(F_POLY.as_expr())[1]) == 1
      and sp.factor_list(F_POLY.as_expr())[1][0][1] == 1)


# ===========================================================================
print("--- claim 2: even Clifford order and its centre (both conventions) ---")
# ===========================================================================

def centre_data(A):
    """Return (rank_full_order, even_rank, dim_centre_Q, w2_squareclass,
    integral centre ring data) for a Cliff algebra A."""
    even = A.even_basis
    ne = len(even)
    # closure of the even part (structure constants stay even) - verify
    closed = all(len(S) % 2 == 0
                 for a in even for b in even
                 for S in A.mul({a: Fraction(1)}, {b: Fraction(1)}))
    # commutation of a generic even element with all even basis elements
    rows = []
    for g in even:
        ge = {g: Fraction(1)}
        for k in range(ne):
            com = A.commutator(A, {even[k]: Fraction(1)}, ge)
            col_k = com
            # build rows lazily below
            rows.append((g, k, col_k))
    # matrix: for each (g, output monomial T): sum_k c_k * coeff
    eqs = {}
    for (g, k, com) in rows:
        for T, v in com.items():
            eqs.setdefault((g, T), [Fraction(0)] * ne)[k] += v
    Amat = []
    for key, row in eqs.items():
        den = 1
        for c in row:
            den = sp.ilcm(den, c.denominator)
        Amat.append([int(c * den) for c in row])
    ker = int_kernel(Amat) if Amat else [[1 if i == k else 0 for i in range(ne)]
                                         for k in range(ne)]
    return closed, even, ker


def analyse_convention(tag, conv):
    A = Cliff(C, convention=conv)
    closed, even, ker = centre_data(A)
    check(CHECKS, f"even_part_closed[{tag}]", closed)
    check(CHECKS, f"full_order_rank_16[{tag}]", len(A.basis) == 16)
    check(CHECKS, f"even_order_rank_8[{tag}]", len(even) == 8)
    check(CHECKS, f"centre_of_C0_rank_2[{tag}]", len(ker) == 2)

    # canonical Z-basis of the integral centre via HNF-style reduction:
    # the identity () = even[0] is central; reduce second generator mod it.
    ident_idx = even.index(())
    # bring to basis {1, u}: find combo with coefficient structure
    import itertools as _it
    B = sp.Matrix(ker)
    # ensure 1 is in the lattice
    one_vec = sp.zeros(1, len(even))
    one_vec[0, ident_idx] = 1
    aug = sp.Matrix.vstack(B, one_vec)
    _, S3, _ = __import__("lib_lattice_clifford_twin").snf_with_transforms(aug)
    in_lat = all(int(S3[i, i]) == 1 for i in range(2)) and (
        S3.rows < 3 or all(S3[2, j] == 0 for j in range(S3.cols)))
    check(CHECKS, f"identity_in_integral_centre[{tag}]", in_lat)

    # pick u = second generator independent of 1 (reduce ker basis)
    # find v in ker not proportional to 1:
    cands = []
    for v in ker:
        w = list(v)
        if any(w[i] != 0 for i in range(len(even)) if i != ident_idx):
            cands.append(w)
    assert cands
    # make the lattice basis {1, u0}: u0 = v - (v_1)*1 has some content; take
    # primitive u0 in (centre lattice mod Z*1)
    # centre lattice L = Z-span(ker); compute L / Z*1 generator exactly:
    gens = [list(v) for v in ker]
    # subtract identity component
    red = []
    for v in gens:
        w = list(v)
        red.append([w[i] for i in range(len(even)) if i != ident_idx])
    g_all = 0
    for w in red:
        for c in w:
            g_all = sp.igcd(g_all, c)
    # find element of L whose non-identity part is primitive (content 1 after
    # dividing by g_all is automatic for some combo): search small combos
    u_vec = None
    for a in range(-3, 4):
        for b in range(-3, 4):
            w = [a * gens[0][i] + b * gens[1][i] for i in range(len(even))]
            nonid = [w[i] for i in range(len(even)) if i != ident_idx]
            g = 0
            for c in nonid:
                g = sp.igcd(g, c)
            if g == g_all and any(nonid):
                u_vec = w
                break
        if u_vec:
            break
    assert u_vec is not None
    u_elt = {even[i]: Fraction(u_vec[i]) for i in range(len(even)) if u_vec[i]}
    u2 = A.mul(u_elt, u_elt)
    # u^2 = alpha*1 + beta*u  (solve in the centre lattice coordinates)
    beta_num = None
    for S, c in u2.items():
        if S != ():
            beta_num = c / u_elt.get(S, Fraction(0)) if u_elt.get(S) else None
            break
    if beta_num is None:
        beta = Fraction(0)
    else:
        beta = beta_num
    resid = A.add(u2, A.scal(-beta, u_elt))
    is_scalar = all(S == () for S in resid)
    alpha = resid.get((), Fraction(0))
    check(CHECKS, f"u_squared_in_Z_1_u[{tag}]",
          is_scalar and beta.denominator == 1 and alpha.denominator == 1)
    disc = int(beta) ** 2 + 4 * int(alpha)
    print(f"      [{tag}] integral centre: u^2 = {alpha} + {beta}*u, "
          f"ring discriminant = {disc}")
    # centre over Q: w = 2u - beta has w^2 = disc
    sqfree = sp.factorint(-disc)
    sf = 1
    for p, e in sp.factorint(disc).items():
        if e % 2 == 1:
            sf *= p
    if disc < 0:
        sf = -sf if sf > 0 else sf
        # recompute sign properly:
    sf = sp.core.numbers.Integer(disc) / sp.Integer(1)
    # squarefree part of disc:
    sqp = 1
    dd = disc
    sgn = -1 if dd < 0 else 1
    dd = abs(dd)
    for p, e in sp.factorint(dd).items():
        if e % 2 == 1:
            sqp *= p
    sqp *= sgn
    check(CHECKS, f"centre_over_Q_is_Q_sqrt_minus3[{tag}]", sqp == -3)
    return disc


disc_half = analyse_convention("half-conv q=xCx/2", "half")
disc_full = analyse_convention("full-conv q=xCx", "full")

check(CHECKS, "MAIN_half_convention_gives_maximal_Zzeta3_disc_minus3",
      disc_half == -3)
check(CHECKS, "contrast_full_convention_gives_nonmaximal_disc_minus12",
      disc_full == -12)
# generator with minimal polynomial u^2 - u + 1 exists in the half-conv
# integral centre iff disc == -3 (then zeta_6 = (1+w)/2 with w^2=-3 is there;
# explicit exhibition below).
A_half = Cliff(C, convention="half")
_, even_h, ker_h = centre_data(A_half)
found_zeta6 = None
for a in range(-6, 7):
    for b in range(-6, 7):
        v = [a * ker_h[0][i] + b * ker_h[1][i] for i in range(len(even_h))]
        u_elt = {even_h[i]: Fraction(v[i]) for i in range(len(even_h)) if v[i]}
        if not u_elt:
            continue
        u2 = A_half.mul(u_elt, u_elt)
        # check u^2 - u + 1 == 0
        expr = A_half.add(A_half.add(u2, A_half.scal(-1, u_elt)),
                          {(): Fraction(1)})
        if not expr:
            found_zeta6 = u_elt
            break
    if found_zeta6:
        break
check(CHECKS, "explicit_generator_minpoly_u2_minus_u_plus_1_in_integral_centre",
      found_zeta6 is not None)
if found_zeta6:
    print(f"      zeta_6 generator (even-basis coords "
          f"{[str(S) for S in even_h]}): "
          f"{[str(found_zeta6.get(S, 0)) for S in even_h]}")

# centre of the FULL 16-dim order is just Z (adjudicates the '16-dim' gloss)
rows_full = []
ne16 = len(A_half.basis)
eqs = {}
for gS in A_half.basis:
    ge = {gS: Fraction(1)}
    for k, bS in enumerate(A_half.basis):
        com = A_half.commutator(A_half, {bS: Fraction(1)}, ge)
        for T, v in com.items():
            eqs.setdefault((gS, T), [Fraction(0)] * ne16)[k] += v
Amat = []
for key, row in eqs.items():
    den = 1
    for c in row:
        den = sp.ilcm(den, c.denominator)
    Amat.append([int(c * den) for c in row])
ker16 = int_kernel(Amat)
check(CHECKS, "centre_of_FULL_16dim_order_is_rank_1_only_Q",
      len(ker16) == 1)


# ===========================================================================
print("--- claim 3: spinor norm, spin lift, reduced trace ---")
# ===========================================================================

A = Cliff(C, convention="half")
EV = [[1 if i == k else 0 for i in range(4)] for k in range(4)]

# --- lift gamma: solve gamma e_j = (M e_j) gamma over the even part -------
even = A.even_basis
ne = len(even)
eqs = {}
for j in range(4):
    Mej = A.vec([M[i, j] for i in range(4)])
    for k, S in enumerate(even):
        xS = {S: Fraction(1)}
        lhs = A.elem_times_gen(xS, j)           # e_S * e_j
        rhs = A.mul(Mej, xS)                    # (M e_j) * e_S
        dif = A.add(lhs, A.scal(-1, rhs))
        for T, v in dif.items():
            eqs.setdefault((j, T), [Fraction(0)] * ne)[k] += v
Amat = []
for key, row in eqs.items():
    den = 1
    for c in row:
        den = sp.ilcm(den, c.denominator)
    Amat.append([int(c * den) for c in row])
ker = int_kernel(Amat)
check(CHECKS, "lift_solution_space_dim_1", len(ker) == 1)
g0 = {even[i]: Fraction(ker[0][i]) for i in range(ne) if ker[0][i]}
print(f"      gamma_0 (integral primitive lift) coords "
      f"{[str(S) for S in even]}: {[str(g0.get(S, 0)) for S in even]}")

# verify the lift property explicitly
ok = True
for j in range(4):
    Mej = A.vec([M[i, j] for i in range(4)])
    lhs = A.elem_times_gen(g0, j)
    rhs = A.mul(Mej, g0)
    if A.add(lhs, A.scal(-1, rhs)):
        ok = False
check(CHECKS, "gamma0_intertwines_M", ok)

# Clifford / reduced norm of gamma0
rev_g0 = A.rev(g0)
N0_elt = A.mul(rev_g0, g0)
is_scalar = all(S == () for S in N0_elt)
N0 = N0_elt.get((), Fraction(0))
check(CHECKS, "N_gamma0_is_rational_scalar", is_scalar)
N0_other = A.mul(g0, rev_g0)
check(CHECKS, "N_gamma0_two_sided",
      all(S == () for S in N0_other) and N0_other.get((), 0) == N0)
print(f"      N(gamma_0) = {N0}")
sq_class = 1
sgn = -1 if N0 < 0 else 1
for p, e in sp.factorint(int(N0.numerator * N0.denominator)).items():
    if e % 2 == 1:
        sq_class *= p
sq_class *= sgn
check(CHECKS, "SPINOR_NORM_OF_M_IS_PLUS1", sq_class == 1 and N0 > 0)
# hence gamma = gamma0 / sqrt(N0) is a rational even-Clifford element with
# reduced norm exactly 1:
n0_sqrt = sp.sqrt(sp.Rational(N0.numerator, N0.denominator))
check(CHECKS, "M_lifts_with_reduced_norm_exactly_1",
      sp.Rational(n0_sqrt**2) == sp.Rational(N0.numerator, N0.denominator)
      and n0_sqrt.is_rational)

# --- independent spinor norm via Cartan-Dieudonne reflections -------------
def bq(u, v):
    return sum(u[i] * C[i, j] * v[j] for i in range(4) for j in range(4))


def qform(u):
    return bq(u, u) / 2


def reflect_mat(v):
    R = sp.zeros(4, 4)
    qv = qform(v)
    for j in range(4):
        ej = [1 if i == j else 0 for i in range(4)]
        col = [ej[i] - sp.Rational(bq(ej, v), qv) * v[i] for i in range(4)]
        for i in range(4):
            R[i, j] = col[i]
    return R


def decompose_reflections(T):
    """Greedy Cartan-Dieudonne: T as product of reflections; returns list of
    reflection vectors v (q(v) != 0)."""
    T = sp.Matrix(T)
    vs = []
    for step in range(10):
        if (T - sp.eye(4)).is_zero_matrix:
            return vs
        # find basis vector moved by T
        moved = None
        for j in range(4):
            ej = sp.Matrix([1 if i == j else 0 for i in range(4)])
            if (T * ej - ej).norm() != 0:
                moved = ej
                break
        u = moved
        Tu = T * u
        d = [sp.Rational(Tu[i] - u[i]) for i in range(4)]
        if qform(d) != 0:
            v = d
            R = reflect_mat(v)
            vs.append(v)
            T = R * T
        else:
            # q(Tu - u) = 0: reflect in Tu + u direction trick
            s = [sp.Rational(Tu[i] + u[i]) for i in range(4)]
            uu = [sp.Rational(u[i]) for i in range(4)]
            if qform(s) != 0:
                # tau_s maps Tu -> -u, then tau_u maps -u -> u... use pair
                R = reflect_mat(s)
                vs.append(s)
                T = R * T
            else:
                # fall back: reflect in u itself if q(u) != 0
                assert qform(uu) != 0
                R = reflect_mat(uu)
                vs.append(uu)
                T = R * T
    raise RuntimeError("decomposition failed")


vs = decompose_reflections(M)
prod = sp.eye(4)
for v in vs:
    prod = prod * reflect_mat(v)
# careful with order: decompose built R_k...R_1 T = I => T = R_1...R_k
prod = sp.eye(4)
for v in vs:
    prod = reflect_mat(v) * prod
# try both orders, one must equal M
prod_l = sp.eye(4)
for v in vs:
    prod_l = prod_l * reflect_mat(v)
match = (prod - M).is_zero_matrix or (prod_l - M).is_zero_matrix
check(CHECKS, "cartan_dieudonne_reproduces_M", match)
check(CHECKS, "even_number_of_reflections", len(vs) % 2 == 0)
spin = sp.Rational(1)
for v in vs:
    spin *= qform(v)
sq = 1
sgn = -1 if spin < 0 else 1
for p, e in sp.factorint(int(sp.Rational(spin).p * sp.Rational(spin).q)).items():
    if e % 2 == 1:
        sq *= p
sq *= sgn
check(CHECKS, "spinor_norm_by_reflections_also_plus1", sq == 1)

# --- centre coordinates and reduced trace ----------------------------------
# integral centre basis {1, u_zeta6} from claim 2; w = 2*zeta6 - 1, w^2 = -3
zeta6 = found_zeta6
w_elt = A.add(A.scal(2, zeta6), {(): Fraction(-1)})
w2 = A.mul(w_elt, w_elt)
check(CHECKS, "w_squared_is_minus3",
      all(S == () for S in w2) and w2.get((), 0) == Fraction(-3))


def in_centre_coords(elt):
    """Write a central element as p + q*w; returns (p, q) Fractions or None."""
    # solve elt = p*1 + q*w over the two coordinate vectors
    keys = set(elt) | set(w_elt) | {()}
    rowsK = sorted(keys)
    import sympy as _sp
    Amat = _sp.Matrix([[Fraction(1) if S == () else Fraction(0),
                        w_elt.get(S, Fraction(0))] for S in rowsK])
    bvec = _sp.Matrix([elt.get(S, Fraction(0)) for S in rowsK])
    Amat = Amat.applyfunc(lambda c: _sp.Rational(c.numerator, c.denominator)
                          if isinstance(c, Fraction) else c)
    bvec = bvec.applyfunc(lambda c: _sp.Rational(c.numerator, c.denominator)
                          if isinstance(c, Fraction) else c)
    sol, params = Amat.gauss_jordan_solve(bvec)
    if len(params) != 0:
        return None
    resid = Amat * sol - bvec
    if not resid.is_zero_matrix:
        return None
    return sp.Rational(sol[0]), sp.Rational(sol[1])


trd_g0 = A.add(g0, rev_g0)
cc = in_centre_coords(trd_g0)
check(CHECKS, "trd_gamma0_lies_in_centre", cc is not None)
p0, q0 = cc
print(f"      trd(gamma_0) = {p0} + ({q0})*w   [w = sqrt(-3)]")

# t = trd(gamma) with gamma = gamma0/sqrt(N0);  t^2 = trd(gamma0)^2 / N0
N0r = sp.Rational(N0.numerator, N0.denominator)
# (p0 + q0 w)^2 = p0^2 - 3 q0^2 + 2 p0 q0 w
t2_p = (p0**2 - 3 * q0**2) / N0r
t2_q = (2 * p0 * q0) / N0r
# minpoly of t2 = t2_p + t2_q*w over Q: x^2 - 2 t2_p x + (t2_p^2 + 3 t2_q^2)
mp_t2 = sp.Poly(x**2 - 2 * t2_p * x + (t2_p**2 + 3 * t2_q**2), x)
PHI3 = sp.Poly(x**2 + x + 1, x)
check(CHECKS, "MINPOLY_trd_gamma_SQUARED_IS_PHI3", mp_t2 == PHI3)
print(f"      trd(gamma)^2 = {t2_p} + ({t2_q})*w ;  minpoly = {mp_t2.as_expr()}")

# t itself: minpoly x^2 - Tr(t) x + N(t); Tr(t) = 2 p0/sqrt(N0) rational iff
# N0 square (it is); N(t) = (p0^2+3q0^2)/N0
t_p = p0 / n0_sqrt
t_q = q0 / n0_sqrt
N_t = sp.Rational(t_p**2 + 3 * t_q**2)
Tr_t = sp.Rational(2 * t_p)
mp_t = sp.Poly(x**2 - Tr_t * x + N_t, x)
print(f"      trd(gamma) = {t_p} + ({t_q})*w ;  minpoly = {mp_t.as_expr()}")
check(CHECKS, "N_of_trd_gamma_is_1_equals_traceM", N_t == 1 and sp.trace(M) == 1)
check(CHECKS, "trd_gamma_is_root_of_unity_in_mu6",
      mp_t in (sp.Poly(x**2 - x + 1, x), sp.Poly(x**2 + x + 1, x)))

# trd(gamma^2) directly in the algebra
g0sq = A.mul(g0, g0)
trd_g0sq = A.add(g0sq, A.rev(g0sq))
cc2 = in_centre_coords(trd_g0sq)
check(CHECKS, "trd_gamma0_squared_in_centre", cc2 is not None)
s_p, s_q = sp.Rational(cc2[0]) / N0r, sp.Rational(cc2[1]) / N0r
# identity trd(gamma^2) = trd(gamma)^2 - 2 nrd(gamma) = t^2 - 2
check(CHECKS, "identity_trd_gamma2_eq_t2_minus_2",
      s_p == t2_p - 2 and s_q == t2_q)
mp_s = sp.Poly(x**2 - 2 * s_p * x + (s_p**2 + 3 * s_q**2), x)
MP_ZETA3_MINUS_2 = sp.Poly(x**2 + 5 * x + 7, x)
check(CHECKS, "trd_gamma2_equals_zeta3_minus_2_up_to_conjugation",
      mp_s == MP_ZETA3_MINUS_2)
check(CHECKS, "NORM_of_trd_gamma2_is_7", s_p**2 + 3 * s_q**2 == 7)
check(CHECKS, "cross_check_trace_M2_is_7", sp.trace(M * M) == 7)
print(f"      trd(gamma^2) = {s_p} + ({s_q})*w ;  minpoly = {mp_s.as_expr()}")

# --- grounding of the (a, b) <-> (N(t), Tr(t^2)) dictionary on random -------
# rotations R = tau_v tau_w in SO(C): lift is e_v e_w with nrd = q(v)q(w);
# check   a(R)*q(v)q(w) = N_K/Q(trd(e_v e_w))
#         (b(R)+2)*q(v)q(w) = Tr_K/Q(trd(e_v e_w)^2)
random.seed(20260711)
n_tested = 0
dict_ok = True
while n_tested < 8:
    v = [random.randint(-3, 3) for _ in range(4)]
    w = [random.randint(-3, 3) for _ in range(4)]
    if qform(v) == 0 or qform(w) == 0:
        continue
    R = reflect_mat(v) * reflect_mat(w)
    cp = sp.Poly(R.charpoly(x).as_expr(), x)
    coeffs = cp.all_coeffs()  # [1, -a, b, -a', 1']
    if coeffs[0] != 1:
        continue
    a_R = -coeffs[1]
    b_R = coeffs[2]
    if coeffs[3] != -a_R or coeffs[4] != 1:
        dict_ok = False
        break
    ev = A.vec(v)
    ew = A.vec(w)
    gvw = A.mul(ev, ew)
    nr = A.mul(A.rev(gvw), gvw)
    if not all(S == () for S in nr):
        dict_ok = False
        break
    nrd_vw = sp.Rational(nr.get((), Fraction(0)).numerator,
                         nr.get((), Fraction(0)).denominator)
    if nrd_vw != qform(v) * qform(w):
        dict_ok = False
        break
    tr_elt = A.add(gvw, A.rev(gvw))
    ccr = in_centre_coords(tr_elt)
    if ccr is None:
        dict_ok = False
        break
    pp, qq = ccr
    if pp**2 + 3 * qq**2 != a_R * nrd_vw:
        dict_ok = False
        break
    if 2 * (pp**2 - 3 * qq**2) != (b_R + 2) * nrd_vw:
        dict_ok = False
        break
    n_tested += 1
check(CHECKS, "dictionary_a_eq_N_trd_and_b_plus2_eq_Tr_trd2_on_8_random_rotations",
      dict_ok and n_tested == 8)

# --- adversarial probe: the OTHER Salem quartic f(-t) is realized by -M ----
Mneg = -M
check(CHECKS, "minus_M_in_SO_C",
      (Mneg.T * C * Mneg - C).is_zero_matrix and int(Mneg.det()) == 1)
cpn = sp.Poly(Mneg.charpoly(t).as_expr(), t, domain=sp.QQ)
F_NEG = sp.Poly((F_POLY.as_expr()).subs(t, -t), t, domain=sp.QQ)
check(CHECKS, "minus_M_charpoly_is_f_of_minus_t", cpn == F_NEG)
# lift of -M:
eqs = {}
for j in range(4):
    Mej = A.vec([Mneg[i, j] for i in range(4)])
    for k, S in enumerate(even):
        xS = {S: Fraction(1)}
        lhs = A.elem_times_gen(xS, j)
        rhs = A.mul(Mej, xS)
        dif = A.add(lhs, A.scal(-1, rhs))
        for T, v in dif.items():
            eqs.setdefault((j, T), [Fraction(0)] * ne)[k] += v
Amat = []
for key, row in eqs.items():
    den = 1
    for c in row:
        den = sp.ilcm(den, c.denominator)
    Amat.append([int(c * den) for c in row])
kerN = int_kernel(Amat)
check(CHECKS, "minus_M_lift_space_dim_1", len(kerN) == 1)
g0n = {even[i]: Fraction(kerN[0][i]) for i in range(ne) if kerN[0][i]}
NN = A.mul(A.rev(g0n), g0n)
NNv = NN.get((), Fraction(0))
sqN = 1
sgn = -1 if NNv < 0 else 1
val = abs(int(NNv.numerator * NNv.denominator))
for p, e in sp.factorint(val).items():
    if e % 2 == 1:
        sqN *= p
sqN *= sgn
print(f"      N(gamma_0') for -M: {NNv}  (square class {sqN})")
check(CHECKS, "minus_M_spinor_norm_NONTRIVIAL_no_norm1_lift", sqN != 1)

print()
ok = all(CHECKS.values())
print(f"ALL_CHECKS_PASSED = {ok}")
sys.exit(0 if ok else 1)
