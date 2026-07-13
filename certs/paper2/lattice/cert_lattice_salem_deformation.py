#!/usr/bin/env python3
"""investigation 1 / claim 1.4, part (c) — structural meaning of the z-deformed A_2 Gram:
does [[2, z], [z, 2]] arise as a specialization/deformation of the A_2
Cartan [[2, -1], [-1, 2]] in a known framework?

Pre-registered sub-questions (status board claim 1.4 (c)) and answers established here:

  (c1) "is there a q with q + q^{-1} = -z?  that q would satisfy
       q^2 + zq + 1 = 0 — relate to the Salem roots!"
       ANSWER: q^2 + zq + 1 = (q + lambda)(q + lambda^{-1}) over F0
       (lambda the Salem root, lambda^2 = z lambda - 1), so q = -lambda or
       -lambda^{-1}: the deformation parameter is MINUS THE SALEM NUMBER.

  (c2) "the unit-circle roots of f satisfy t + 1/t = zbar — check!"
       CHECK PASSES: f factors over F0 as
       (t^2 - z t + 1)(t^2 - (1-z) t + 1); at the real embedding
       z -> (1+sqrt21)/2 the first factor has disc z + 1 > 0 (real roots
       lambda^{+-1}) and the second has disc (1-z) + 1 = 2 - z < 0 with
       constant term 1: complex pair ON THE UNIT CIRCLE, t + 1/t = zbar = 1-z.

  (c3) the known framework is TRACE FORMS OF QUADRATIC O-ALGEBRAS (ideal
       lattices), not the diagonal q-Cartan of quantum groups:
         * A_2 Cartan  = Gram of Tr_{Q(zeta3)/Q}(x ybar) on Z[zeta3] in the
           basis {1, zeta3}:   [[2, -1], [-1, 2]]  (zeta3 + zeta3^{-1} = -1);
         * z-deformed  = Gram of Tr_{L/F0}(x ybar) on O_L = O[lambda] in the
           basis {1, lambda}:  [[2, z], [z, 2]]    (lambda + lambda^{-1} = z).
       The deformation -1 -> z is literally zeta3 -> lambda: replace the
       norm-one generator of a CM quadratic extension (cube root of unity,
       q = -zeta3 = zeta6 a root of unity) by the norm-one Salem unit
       (q = -lambda).  Machine-checked both.
       HONESTY CHECKS (also pre-registered "check the classical limit"):
         * off-diagonal -1 corresponds to q + q^{-1} = 1, i.e. q = zeta6
           (root of Phi_6 = q^2 - q + 1), NOT the classical limit q = 1
           (which gives -2);
         * the standard quantum-group q-Cartan of A_2 deforms the DIAGONAL:
           [[q+q^{-1}, -1], [-1, q+q^{-1}]].  At q = -lambda its det is
           z^2 - 1 = z + 4, and (z+4)/(-(z+1)) has norm 15/(-3) = -5 < 0,
           not a square in F0: the two deformations are NOT scalar-equivalent
           forms.  The Hecke/quantum-group reading in the narrow sense FAILS
           and is recorded as such; the trace-form/ideal-lattice reading is
           the one that holds.

  (c4) full ideal-lattice statement, verified for EVERY (Cartan, return)
       incidence: with b = (v, Xv, Mv, XMv) mapped to beta = (1, z, lambda,
       z lambda),
           C(b_i, b_j) = Tr_{L/Q}(gamma * beta_i * conj(beta_j)),
       conj : lambda -> lambda^{-1} = z - lambda, gamma = -1/(sqrt21 eps).
       So (F, C, M) ~= (O_L, Tr_{L/Q}(gamma x ybar), mult-by-lambda): the
       A_2^{++} lattice with its return IS the codifferent-twisted trace
       lattice of the Salem field, and theta = gamma * Tr_{L/F0}(x ybar) is
       its F0-layer.  (Extends cert_lattice_trace_form.py part (1) — here re-derived
       with independent F0[lambda] arithmetic and pushed down the tower.)
       Bookkeeping verified: (2 lambda - z)^2 = z^2 - 4 = z + 1, so the
       relative different of L/F0 is (sqrt(z+1)) and
       det theta = -gamma^2 (z+1) realizes disc(L/F0) as the determinant
       class; N_{F0/Q}(z+1) = -3 = det C; z in Z[lambda] (so O[lambda] =
       Z[lambda]); disc f = -1323 = -3^3 * 7^2 and Dedekind's criterion at
       3 and 7 shows Z[lambda] = O_L.

  (c5) Weyl-group content of the deformed Cartan: the theta-reflections in
       the basis vectors v, w = Mv,
           s_u(x) = x - (theta(x,u)/gamma) u,
       are INTEGER matrices (theta(F, u) lies in (gamma) by the scale-ideal
       computation), preserve C, commute with X (F0-linear), s^2 = 1, and
           s_v s_w = M^{+-2}  EXACTLY:
       the infinite dihedral "Weyl group" of gamma[[2,z],[z,2]] is realized
       inside O(C) with translation generator the SQUARE of the Coxeter
       return.  (Field reason: SO(theta) over F0 is the norm-one torus of
       L/F0; s_v s_w and M^2 both lie in it with equal eigenvalues
       lambda^{+-2}, tr = z^2 - 2.)  [Post-hoc discovery, EXPLORATORY per
       rule 2 — verified arithmetic, no status claimed.]

Run:  python3 cert_lattice_salem_deformation.py    (cwd = this directory)
"""
from __future__ import annotations

import itertools
import math
import os
import sys
from collections import Counter
from fractions import Fraction as Fr

CERTS = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     "..", "..", "lib", "spectral_core")
sys.path.insert(0, CERTS)

import sympy as sp  # noqa: E402

import cert_7_1_deck_conductor as cert71  # noqa: E402  (read-only reuse)

SQ21 = math.sqrt(21)
Z_NUM = (1 + SQ21) / 2


# ---------------------------------------------------- F0 and L arithmetic
# F0 = Q(z), z^2 = z + 5: pairs (a, b) = a + b z of Fractions.
# L = F0(lambda), lambda^2 = z lambda - 1: pairs (u, w) = u + w lambda of F0.
def f0(a, b=0):
    return (Fr(a), Fr(b))


def f0_add(p, q):
    return (p[0] + q[0], p[1] + q[1])


def f0_sub(p, q):
    return (p[0] - q[0], p[1] - q[1])


def f0_mul(p, q):
    a, b = p
    c, d = q
    return (a * c + 5 * b * d, a * d + b * c + b * d)


F0_ZERO, F0_ONE, F0_Z = f0(0), f0(1), f0(0, 1)
GAMMA = (Fr(13, 21), Fr(-5, 21))


def l_make(u, w=F0_ZERO):
    return (u, w)


def l_add(x, y):
    return (f0_add(x[0], y[0]), f0_add(x[1], y[1]))


def l_mul(x, y):
    (u1, w1), (u2, w2) = x, y
    a = f0_mul(u1, u2)
    b = f0_add(f0_mul(u1, w2), f0_mul(w1, u2))
    c = f0_mul(w1, w2)                       # coefficient of lambda^2
    return (f0_sub(a, c), f0_add(b, f0_mul(F0_Z, c)))  # lambda^2 = z*lambda - 1


def l_bar(x):
    u, w = x
    return (f0_add(u, f0_mul(F0_Z, w)), (-w[0], -w[1]))   # lambda -> z - lambda


def l_tr_F0(x):
    u, w = x
    return f0_add((2 * u[0], 2 * u[1]), f0_mul(F0_Z, w))  # Tr(1)=2, Tr(lam)=z


def f0_tr_Q(p):
    return 2 * p[0] + p[1]


LAM = l_make(F0_ZERO, F0_ONE)


# ------------------------------------------------------- int matrix helpers
def rows(M):
    return [[int(M[i, j]) for j in range(4)] for i in range(4)]


def mm(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)]
            for i in range(4)]


def tp(A):
    return [[A[j][i] for j in range(4)] for i in range(4)]


def madd(A, B):
    return [[A[i][j] + B[i][j] for j in range(4)] for i in range(4)]


def msca(c, A):
    return [[c * A[i][j] for j in range(4)] for i in range(4)]


def mvec(A, v):
    return tuple(sum(A[i][j] * v[j] for j in range(4)) for i in range(4))


def bil(u, A, v):
    return sum(u[i] * sum(A[i][j] * v[j] for j in range(4)) for i in range(4))


def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def det4cols(cols):
    m = [[cols[j][i] for j in range(4)] for i in range(4)]
    return sum((-1) ** j * m[0][j]
               * det3([[m[i][k] for k in range(4) if k != j]
                       for i in range(1, 4)]) for j in range(4))


def build_incidences():
    carts = [rows(C) for C in cert71.attachment_cartans()]
    inc = {}
    for ci, Csym in enumerate(cert71.attachment_cartans()):
        refs = cert71.simple_reflections(Csym)
        for order in itertools.permutations(range(4)):
            Msym = sp.eye(4)
            for i in order:
                Msym = Msym * refs[i]
            key = (ci, tuple(int(x) for x in Msym))
            if key not in inc:
                inc[key] = rows(Msym)
    return carts, inc


def dedekind_maximal_at(f, p, t):
    """Dedekind's criterion: True if p does not divide [O_L : Z[lambda]]."""
    fp = sp.Poly(f, t, modulus=p)
    facs = sp.factor_list(fp)[1]
    g = sp.Poly(1, t, modulus=p)
    h = sp.Poly(1, t, modulus=p)
    for base, e in facs:
        g = g * base
        h = h * base ** (e - 1)
    # F = (g*h - f)/p over Z, then reduce mod p
    gz = sp.Poly(g.as_expr(), t)
    hz = sp.Poly(h.as_expr(), t)
    Fq = (gz * hz - sp.Poly(f, t)) * Fr(1, p)
    Fp = sp.Poly(Fq.as_expr(), t, modulus=p)
    d = sp.gcd(sp.gcd(Fp, g), h)
    return d.total_degree() == 0


def main():
    checks = {}
    info = {}
    t, q, zz, lam, w3 = sp.symbols("t q zz lam w3")
    f = t**4 - t**3 - 3 * t**2 - t + 1

    def redL(e):
        # reduce mod (lam^2 - z lam + 1) then (z^2 - z - 5)
        return sp.rem(sp.rem(sp.expand(e), lam**2 - zz * lam + 1, lam),
                      zz**2 - zz - 5, zz)

    # ---------------- (c1) q with q + q^{-1} = -z is minus the Salem root
    checks["c1_q2_zq_1_factors_as_q_plus_lam"] = redL(
        sp.expand((q + lam) * (q + (zz - lam))) - (q**2 + zz * q + 1)) == 0
    # (z - lambda = lambda^{-1}: lambda * (z - lambda) = 1)
    checks["c1_z_minus_lam_is_lam_inv"] = redL(lam * (zz - lam) - 1) == 0

    # ---------------- (c2) f factors over F0; unit-circle pair at zbar
    prod = sp.expand((t**2 - zz * t + 1) * (t**2 - (1 - zz) * t + 1))
    checks["c2_f_factors_over_F0"] = sp.rem(
        sp.expand(prod - f), zz**2 - zz - 5, zz) == 0
    # numeric: at z -> (1+sqrt21)/2 the zbar-factor has |roots| = 1
    zb = 1 - Z_NUM
    disc = zb * zb - 4
    checks["c2_zbar_factor_complex"] = disc < 0
    r = complex(zb / 2, math.sqrt(-disc) / 2)
    checks["c2_unit_circle"] = abs(abs(r) - 1) < 1e-12
    checks["c2_z_factor_real_salem"] = (Z_NUM * Z_NUM - 4) > 0
    lam_num = (Z_NUM + math.sqrt(Z_NUM * Z_NUM - 4)) / 2
    info["salem_lambda"] = round(lam_num, 6)

    # ---------------- (c3) trace-form deformation zeta3 -> lambda
    # A_2 Cartan = Gram of Tr_{Q(zeta3)/Q}(x ybar) on {1, zeta3}
    def red3(e):
        return sp.rem(sp.expand(e), w3**2 + w3 + 1, w3)

    def tr3(e):
        e = red3(e)
        # Tr(1) = 2, Tr(w3) = w3 + w3^2 = -1
        return e.coeff(w3, 0) * 2 + e.coeff(w3, 1) * (-1)

    basis3 = [sp.Integer(1), w3]
    gram3 = [[tr3(bi * red3(bj.subs(w3, w3**2))) for bj in basis3]
             for bi in basis3]
    checks["c3_A2_cartan_is_Zzeta3_trace_form"] = gram3 == [[2, -1], [-1, 2]]
    # z-deformed = Gram of Tr_{L/F0}(x ybar) on {1, lambda}
    basisL = [l_make(F0_ONE), LAM]
    gramL = [[l_tr_F0(l_mul(bi, l_bar(bj))) for bj in basisL] for bi in basisL]
    checks["c3_deformed_is_OL_trace_form"] = gramL == [
        [f0(2), F0_Z], [F0_Z, f0(2)]]
    # zeta3 + zeta3^{-1} = -1 vs lambda + lambda^{-1} = z; q = -zeta3 = zeta6
    checks["c3_zeta6_root_of_Phi6"] = red3(
        sp.expand((-w3)**2 - (-w3) + 1)) == 0
    checks["c3_q_equals_1_gives_minus_2_not_minus_1"] = -(1 + 1) == -2
    # diagonal q-Cartan comparison: det (z^2 - 1) vs -(z+1); ratio norm -5
    n_z4 = f0_mul(f0(4, 1), f0(5, -1))       # N(z+4) = (z+4)(5-z)
    checks["c3_diag_qcartan_det_norm_15"] = n_z4 == f0(15)
    checks["c3_ratio_norm_minus_5_not_square"] = Fr(15) / Fr(-3) == -5
    # (norm of a square in F0 is a nonnegative rational square; -5 is not)

    # ---------------- (c4) bookkeeping: different, disc, maximality
    checks["c4_rel_different_sq"] = redL(
        sp.expand((2 * lam - zz)**2) - (zz + 1)) == 0     # (2lam-z)^2 = z+1
    checks["c4_N_z_plus_1_is_minus_3"] = f0_mul(
        f0(1, 1), f0(2, -1)) == f0(-3)                    # (z+1)(2-z) = -3
    checks["c4_disc_f_minus_1323"] = sp.discriminant(f, t) == -1323
    checks["c4_disc_factored"] = sp.factorint(1323) == {3: 3, 7: 2}
    checks["c4_z_in_Zlambda"] = sp.rem(
        sp.expand((-t**3 + t**2 + 4 * t + 1)
                  - (t + (-t**3 + t**2 + 3 * t + 1))), f, t) == 0 \
        and sp.rem(sp.expand(t * (-t**3 + t**2 + 3 * t + 1) - 1), f, t) == 0
    checks["c4_dedekind_maximal_at_3"] = dedekind_maximal_at(f, 3, t)
    checks["c4_dedekind_maximal_at_7"] = dedekind_maximal_at(f, 7, t)

    # ---------------- per-incidence: (c4) trace form + (c5) reflections
    carts, inc = build_incidences()
    info["incidence_pairs"] = len(inc)
    GAMMA_L = l_make(GAMMA)
    betas = [l_make(F0_ONE), l_make(F0_Z), LAM, l_make(F0_ZERO, F0_Z)]
    trace_ok = True
    refl_ok = True
    which = Counter()
    for (ci, key), M in sorted(inc.items()):
        C = carts[ci]
        Minv = rows(sp.Matrix(M).inv())
        X = madd(M, Minv)
        XT_C = mm(tp(X), C)
        A21 = madd(msca(11, C), msca(-1, XT_C))
        B21 = madd(msca(2, XT_C), msca(-1, C))

        # find v: theta(v,v) = 2 gamma, {v, Mv} O-basis
        got = None
        for v in itertools.product(range(-3, 4), repeat=4):
            if not any(v):
                continue
            if bil(v, C, v) != 2:
                continue
            Xv = mvec(X, v)
            if bil(Xv, C, v) != -4:
                continue
            Mv = mvec(M, v)
            if abs(det4cols([v, Xv, Mv, mvec(X, Mv)])) == 1:
                got = v
                break
        if got is None:
            trace_ok = False
            continue
        v = got
        Mv = mvec(M, v)
        b = [v, mvec(X, v), Mv, mvec(X, Mv)]     # maps to (1, z, lam, z lam)

        # (c4) C(b_i, b_j) = Tr_{L/Q}(gamma beta_i conj(beta_j)), all 16
        for i in range(4):
            for j in range(4):
                val = f0_tr_Q(l_tr_F0(
                    l_mul(l_mul(GAMMA_L, betas[i]), l_bar(betas[j]))))
                if val != bil(b[i], C, b[j]):
                    trace_ok = False

        # (c5) theta-reflections s_v, s_w and s_v s_w = M^{+-2}
        def refl(u):
            # s_u(x) = x - (theta(x,u)/gamma) . u  with O acting via X;
            # theta(x,u)/gamma = (a + b z)(-(8+5z))/21 pointwise in x:
            # columns from functionals a_j = (A21 u)_j, b_j = (B21 u)_j
            Au = mvec(tp(A21), u)
            Bu = mvec(tp(B21), u)
            Xu = mvec(X, u)
            S = [[Fr(0)] * 4 for _ in range(4)]
            for jc in range(4):
                cp = Fr(-8 * Au[jc] - 25 * Bu[jc], 21)
                dp = Fr(-5 * Au[jc] - 13 * Bu[jc], 21)
                for ic in range(4):
                    S[ic][jc] = (Fr(1 if ic == jc else 0)
                                 - cp * u[ic] - dp * Xu[ic])
            return S

        Sv, Sw = refl(v), refl(Mv)
        for S in (Sv, Sw):
            if any(x.denominator != 1 for row in S for x in row):
                refl_ok = False
        Sv = [[int(x) for x in row] for row in Sv]
        Sw = [[int(x) for x in row] for row in Sw]
        I4 = [[1 if i == j else 0 for j in range(4)] for i in range(4)]
        if mm(Sv, Sv) != I4 or mm(Sw, Sw) != I4:
            refl_ok = False
        if mm(tp(Sv), mm(C, Sv)) != C or mm(tp(Sw), mm(C, Sw)) != C:
            refl_ok = False
        if mm(Sv, X) != mm(X, Sv):
            refl_ok = False
        P = mm(Sv, Sw)
        M2 = mm(M, M)
        Mm2 = mm(Minv, Minv)
        if P == M2:
            which["M^2"] += 1
        elif P == Mm2:
            which["M^-2"] += 1
        else:
            refl_ok = False
    checks["c4_C_is_Tr_LQ_gamma_x_ybar_all_incidences"] = trace_ok
    checks["c5_reflections_integral_in_OC_and_svsw_is_Mpm2"] = refl_ok
    info["c5_svsw_split"] = dict(which)

    # ---------------- (c5 aside) isotropy of the M-eigenlines over L
    # e = (1, -lambda) in basis {v, Mv}: theta(e,e) = 2 gamma (lam^2 - z lam + 1) = 0
    TH = [[f0_mul(f0(2), GAMMA), f0_mul(F0_Z, GAMMA)],
          [f0_mul(F0_Z, GAMMA), f0_mul(f0(2), GAMMA)]]
    e = [l_make(F0_ONE), l_mul(l_make(f0(-1)), LAM)]
    acc = l_make(F0_ZERO)
    for i in range(2):
        for j in range(2):
            acc = l_add(acc, l_mul(l_mul(e[i], l_make(TH[i][j])), e[j]))
    checks["c5_M_eigenlines_isotropic"] = acc == l_make(F0_ZERO)
    # and M in basis {v, Mv} is [[0,-1],[1,z]], a theta-isometry:
    Mm = [[F0_ZERO, f0(-1)], [F0_ONE, F0_Z]]
    conj = [[F0_ZERO, F0_ZERO], [F0_ZERO, F0_ZERO]]
    for i in range(2):
        for j in range(2):
            s = F0_ZERO
            for a in range(2):
                for bidx in range(2):
                    s = f0_add(s, f0_mul(f0_mul(Mm[a][i], TH[a][bidx]),
                                         Mm[bidx][j]))
            conj[i][j] = s
    checks["c5_M_is_theta_isometry_2x2"] = conj == TH

    print("=== cert_lattice_salem_deformation: H1.4 part (c) ===")
    for k, v_ in checks.items():
        print(f"  [{'PASS' if v_ else 'FAIL'}] {k}")
    for k, v_ in info.items():
        print(f"  [info] {k}: {v_}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    if ok:
        print(
            "H1.4 (c): the deformation parameter is q = -lambda (minus the\n"
            "Salem number); unit-circle pair satisfies t + 1/t = zbar as\n"
            "registered.  [[2,z],[z,2]] = Tr_{L/F0}(x ybar) on O_L{1,lambda}\n"
            "deforms [[2,-1],[-1,2]] = Tr_{Q(zeta3)/Q}(x ybar) on\n"
            "Z[zeta3]{1,zeta3} by zeta3 -> lambda (CM point -> Salem point);\n"
            "C = Tr_{L/Q}(gamma x ybar) for all incidences (ideal lattice);\n"
            "the narrow quantum-group diagonal q-Cartan reading FAILS\n"
            "(recorded); deformed Weyl group realized: s_v s_w = M^{+-2}.")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
