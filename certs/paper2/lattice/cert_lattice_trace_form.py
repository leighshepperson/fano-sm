#!/usr/bin/env python3
"""investigation 1 / claim 1.3 — is (Z^4, X-action, A2++ form) a twisted trace form?
Plus the status board-claim 1.2 tail: is (F, A2++ form, M-action) an ideal lattice
for O_L?  Plus the CM-compositum obstruction that decides claim 1.3.

Pre-registered decisive test (task sheet): for the rank-2 O-lattices
(O = Z[(1+sqrt21)/2]; h = 1 by claim 1.1, so FREE is the only class) and small
twists alpha in O (coefficients |a|,|b| <= 20 in alpha = a + b*omega),
compare the Gram of the twisted trace form against the A2++ Gram
(signature (3,1), det -3).  Decisive either way.

What this script establishes, exactly:

  (0) every distinct return M preserves its attachment Cartan C and
      X = M + M^{-1} is SELF-ADJOINT for C:  X^T C = C X.  Consequence:
      the F0/Q-conjugation-twisted ("hermitian") trace forms
      B(x,y) = Tr_{F0/Q}(alpha * x * ybar) are incompatible for EVERY
      alpha != 0: they satisfy B(omega x, y) = B(x, omegabar y), and
      equality with self-adjointness would force 2X = I, impossible over Z.
      So in the literal "x ybar" reading there is NO alpha at all.
  (1) F IS an ideal lattice for O_L (status board claim 1.2 tail), constructively:
      for each of the 36 returns there is a cyclic vector v
      (det[v, Mv, M^2v, M^3v] = +-1), giving F ~= Z[lambda] = O_L
      (disc f = disc L = -1323, checked in claim 1.2), and a UNIQUE
      gamma in L with
          B(x, y) = Tr_{L/Q}(gamma * x * ybar),   bar : lambda -> 1/lambda,
      gamma = gammabar in F0, verified on the full basis.  Moreover
      u := sqrt(21)*gamma is a UNIT of O (norm +-1): the twist is
      exactly "unit / sqrt(disc F0)", i.e. B is the (codifferent-
      normalised) twisted trace form of the ideal lattice O_L.
  (2) in the O-basis {v, Mv} the F0-bilinear Gram is
          theta = gamma * [[2, z], [z, 2]],   z = (1+sqrt21)/2,
      det theta = -gamma^2 (z+1);  the 4x4 Z-Gram has det -3 = det C and
      N(det theta) = -1/147 (consistency identity det = disc(F0)^2 * N).
  (3) UNTWISTED diagonal comparison (the compatible F0-bilinear reading):
      candidates theta_cand = diag(alpha, beta)/sqrt(21) on O^2 have
      integral Gram automatically and det(4x4 Gram) = N(alpha)N(beta);
      matching det C = -3 forces {N(alpha), N(beta)} = {+-1, -+3}.
      OBSTRUCTION (proved + machine-checked): theta(u, u) =
      2*gamma*(x1^2 + z x1 x2 + x2^2) for every u in O^2, so
      sqrt21*theta(u,u) lies in 2*O and its norm is divisible by 4;
      a diagonalising basis would need norm +-1 or +-3 (odd).  Hence NO
      alpha (of ANY size, not just <= 20) realises the A2++ lattice as a
      diagonal twisted trace form diag(alpha,beta)/sqrt21 on O^2.
      The <=20 enumeration is still run and reported as pre-registered.
  (4) CM-compositum obstruction (the actual claim 1.3 content): the commutant
      of M in M_4(Q) is Q[M] ~= L (f irreducible; nullity check gives
      dim 4); L has a REAL embedding, while Q(zeta3), Q(sqrt-3), Q(sqrt-7)
      have none; a subfield of L inherits a real embedding; hence NO
      Z[zeta3]- or O_{-7}-action on F (x) Q commutes with the Coxeter
      return.  Any candidate "compositum module" map is therefore not
      M-equivariant.  (X-only equivariance is unconstrained -- the
      commutant of X is M_2(F0), which contains Y with Y^2 = -3 e.g.
      [[0,1],[-3,0]] in any O-basis -- but that Y is a CHOICE, not
      canonical, and does not commute with M; exhibited and checked.)

Exit nonzero on any failed check.
"""
from __future__ import annotations

import itertools
import os
import sys
from fractions import Fraction

CERTS = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     "..", "..", "lib", "spectral_core")
sys.path.insert(0, CERTS)

import sympy as sp  # noqa: E402

import cert_7_1_deck_conductor as cert71  # noqa: E402

t = sp.symbols("t")
F_EXPR = t**4 - t**3 - 3*t**2 - t + 1
FPOLY = sp.Poly(F_EXPR, t)

# ---------------------------------------------------------------- F0 = Q(sqrt21)
# elements as (A, B) := A + B*sqrt(21), A, B rational (sympy Rational)
R = sp.Rational
SQ21 = (R(0), R(1))
OMEGA = (R(1, 2), R(1, 2))          # z = (1+sqrt21)/2


def f0_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def f0_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def f0_mul(x, y):
    return (x[0]*y[0] + 21*x[1]*y[1], x[0]*y[1] + x[1]*y[0])


def f0_smul(c, x):
    return (c*x[0], c*x[1])


def f0_conj(x):
    return (x[0], -x[1])


def f0_norm(x):
    return x[0]**2 - 21*x[1]**2


def f0_trace(x):
    return 2*x[0]


def in_O(x):
    """x in O = Z[(1+sqrt21)/2]  <=>  x = (c + d sqrt21)/2, c = d mod 2."""
    c, d = 2*x[0], 2*x[1]
    return c.is_integer and d.is_integer and (int(c) - int(d)) % 2 == 0


def o_coords(x):
    """x = a + b*omega with omega = (1+sqrt21)/2:  b = 2*x[1], a = x[0]-x[1]."""
    assert in_O(x)
    return (int(x[0] - x[1]), int(2*x[1]))


def from_o(a, b):
    return (R(a) + R(b, 2), R(b, 2))


# ---------------------------------------------------------------- L = Q[t]/(f)
def lred(p):
    return sp.rem(sp.Poly(p, t), FPOLY, t)


def lmul(p, q):
    return lred(p * q)


LAM = sp.Poly(t, t)
LAMBAR = lred(sp.Poly(-t**3 + t**2 + 3*t + 1, t))   # 1/lambda mod f

# power traces Tr(lambda^n) via companion matrix
_A = sp.Matrix([[0, 0, 0, -1], [1, 0, 0, 1], [0, 1, 0, 3], [0, 0, 1, 1]])
_PT = []
_P = sp.eye(4)
for _n in range(9):
    _PT.append(int(_P.trace()))
    _P = _P * _A


def ltrace(p):
    p = lred(p)
    cs = p.all_coeffs()[::-1]  # ascending
    return sum(R(cs[n]) * _PT[n] for n in range(len(cs)))


def lbar(p):
    """the involution lambda -> 1/lambda applied to p(lambda)."""
    p = lred(p)
    cs = p.all_coeffs()[::-1]
    out = sp.Poly(0, t)
    pw = sp.Poly(1, t)
    for c in cs:
        out = out + c * pw
        pw = lmul(pw, LAMBAR)
    return lred(out)


def build_returns():
    carts = cert71.attachment_cartans()
    distinct = {}
    for ci, C in enumerate(carts):
        refs = cert71.simple_reflections(C)
        for order in itertools.permutations(range(4)):
            M = sp.eye(4)
            for i in order:
                M = M * refs[i]
            key = tuple(int(v) for v in M)
            if key not in distinct:
                distinct[key] = [M, set()]
            distinct[key][1].add(ci)
    return distinct, carts


def main():
    checks = {}
    distinct, carts = build_returns()
    checks["36_distinct"] = len(distinct) == 36

    # ---------------- (0) self-adjointness; hermitian reading dead ----------
    ok_sa = True
    ok_not_herm = True
    for key, (M, cs) in distinct.items():
        X = M + M.inv()
        for ci in cs:
            C = carts[ci]
            if not (X.T*C - C*X).is_zero_matrix:
                ok_sa = False
            # conjugate-adjointness would need X^T C = C(I - X), i.e. 2X = I
            if (X.T*C - C*(sp.eye(4) - X)).is_zero_matrix:
                ok_not_herm = False
    checks["X_self_adjoint_for_C_all_36"] = ok_sa
    checks["X_not_conjugate_adjoint"] = ok_not_herm
    print("  [info] (0) X^T C = C X for all 36 (self-adjoint).  A form "
          "Tr_{F0/Q}(alpha x ybar) obeys B(om x,y)=B(x,ombar y); combining "
          "with self-adjointness forces 2X = I: impossible over Z.  Hence "
          "NO alpha != 0 in the hermitian reading (alpha count: 0).")

    # ---------------- (1) ideal lattice for O_L + the twist gamma ----------
    ebasis = [sp.Matrix([1 if i == k else 0 for i in range(4)])
              for k in range(4)]
    gammas = {}
    ok_cyc = ok_gamma = ok_bar = ok_unit = ok_theta = True
    theta_by_key = {}
    for key, (M, cs) in distinct.items():
        C = carts[sorted(cs)[0]]
        X = M + M.inv()
        # cyclic vector
        v = None
        for cand in ebasis:
            P = sp.Matrix.hstack(cand, M*cand, M*M*cand, M*M*M*cand)
            if abs(int(P.det())) == 1:
                v = cand
                break
        if v is None:
            ok_cyc = False
            continue
        # solve Tr(gamma * lambda^k) = (M^k v)^T C v   for k = 0..3
        rhs = []
        Mk = sp.eye(4)
        for k in range(4):
            rhs.append(R(((Mk*v).T * C * v)[0, 0]))
            Mk = M * Mk
        Tm = sp.Matrix(4, 4, lambda k, m: _PT[k + m])
        g = Tm.solve(sp.Matrix(rhs))
        gamma = sp.Poly([R(g[3]), R(g[2]), R(g[1]), R(g[0])], t)  # desc coeffs
        # full verification: B(M^i v, M^j v) = Tr(gamma lambda^i lambdabar^j)
        pows = [lred(sp.Poly(t**i, t)) for i in range(4)]
        bpows = [lred(lbar(sp.Poly(t**j, t))) for j in range(4)]
        Mi = [sp.eye(4)]
        for _ in range(3):
            Mi.append(M * Mi[-1])
        good = True
        for i in range(4):
            for j in range(4):
                lhs = ltrace(lmul(lmul(gamma, pows[i]), bpows[j]))
                rr = R(((Mi[i]*v).T * C * (Mi[j]*v))[0, 0])
                if lhs != rr:
                    good = False
        if not good:
            ok_gamma = False
        if lbar(gamma) != lred(gamma):
            ok_bar = False
        # gamma in F0: gamma = A + B*(2z-1)... solve gamma = A + B*sqrt21,
        # sqrt21 = 2(lambda + 1/lambda) - 1
        s21 = lred(2*(LAM + LAMBAR) - sp.Poly(1, t))
        # write gamma = A*1 + B*s21: compare coefficient vectors
        one = sp.Poly(1, t)
        AB = sp.symbols("A B")
        eqs = (lred(gamma - AB[0]*one - AB[1]*s21)).all_coeffs()
        sol = sp.solve(eqs, AB, dict=True)
        if not sol:
            ok_bar = False
            continue
        gA, gB = R(sol[0][AB[0]]), R(sol[0][AB[1]])
        gam_f0 = (gA, gB)
        u_unit = f0_mul(gam_f0, SQ21)           # sqrt21 * gamma
        if not (in_O(u_unit) and abs(f0_norm(u_unit)) == 1):
            ok_unit = False
        gammas[key] = (gA, gB, o_coords(u_unit), int(f0_norm(u_unit)))
        # theta in O-basis {v, Mv} extracted from the Z-form directly:
        w = [v, M*v]
        th = {}
        for i in range(2):
            for j in range(2):
                bij = R((w[i].T * C * w[j])[0, 0])
                bxij = R(((X*w[i]).T * C * w[j])[0, 0])
                Aij = bij / 2
                Bij = (bxij - Aij) / 21
                th[(i, j)] = (Aij, Bij)
        theta_by_key[key] = th
        # claimed shape gamma*[[2, z],[z, 2]]:
        two_gam = f0_smul(R(2), gam_f0)
        gz = f0_mul(gam_f0, OMEGA)
        if not (th[(0, 0)] == two_gam and th[(1, 1)] == two_gam
                and th[(0, 1)] == gz and th[(1, 0)] == gz):
            ok_theta = False
    checks["cyclic_vector_all_36"] = ok_cyc
    checks["B_equals_Tr_gamma_x_ybar_all_36"] = ok_gamma
    checks["gamma_fixed_by_involution_in_F0"] = ok_bar
    checks["sqrt21_gamma_is_unit_of_O"] = ok_unit
    checks["theta_equals_gamma_2z_z2"] = ok_theta
    uset = sorted({(g[2], g[3]) for g in gammas.values()})
    print(f"  [info] (1) cyclic vector + twist gamma found for all 36; "
          f"distinct units u = sqrt21*gamma (o-coords (a,b) of a+b*omega, "
          f"norm): {uset}")
    ex = sorted(gammas)[0]
    print(f"  [info] example gamma = {gammas[ex][0]} + {gammas[ex][1]}*sqrt21 "
          f"(first return); B(x,y) = Tr_L/Q(gamma x ybar) verified on the "
          f"full 4x4 basis.")

    # ---------------- (2) determinant identities --------------------------
    ok_det = True
    for key, (M, cs) in distinct.items():
        C = carts[sorted(cs)[0]]
        X = M + M.inv()
        th = theta_by_key[key]
        det_th = f0_sub(f0_mul(th[(0, 0)], th[(1, 1)]),
                        f0_mul(th[(0, 1)], th[(1, 0)]))
        if f0_norm(det_th) != R(-1, 147):
            ok_det = False
        gA, gB = gammas[key][0], gammas[key][1]
        gam = (gA, gB)
        pred = f0_smul(R(-1), f0_mul(f0_mul(gam, gam),
                                     f0_add(OMEGA, (R(1), R(0)))))
        if det_th != pred:
            ok_det = False
        # 4x4 Gram in Z-basis {v,Xv,w2,Xw2}? equivalently det C = -3 directly:
        if int(C.det()) != -3:
            ok_det = False
    checks["det_theta_minus_gamma2_z_plus_1__norm_-1/147"] = ok_det
    print("  [info] (2) det theta = -gamma^2 (z+1); N(det theta) = -1/147 = "
          "det(C)/disc(F0)^2 = -3/441 for all 36.")

    # ---------------- (3) pre-registered diagonal enumeration -------------
    # norms available in the coefficient box |a|,|b| <= 20:
    box = range(-20, 21)
    byn = {1: [], -1: [], 3: [], -3: []}
    for a in box:
        for b in box:
            if a == 0 and b == 0:
                continue
            n = a*a + a*b - 5*b*b
            if n in byn:
                byn[n].append((a, b))
    print(f"  [info] (3) elements of O with |a|,|b|<=20: "
          f"#N=+1: {len(byn[1])}, #N=-1: {len(byn[-1])}, "
          f"#N=+3: {len(byn[3])}, #N=-3: {len(byn[-3])}")
    checks["no_norm_minus1_units"] = len(byn[-1]) == 0
    checks["no_norm_plus3_elements"] = len(byn[3]) == 0
    # candidate pairs diag(alpha,beta)/sqrt21: det Gram = N(alpha)N(beta)=-3
    # => {N(alpha),N(beta)} = {1,-3}; signature (3,1) => the norm-1 unit must
    # be totally positive (block (2,0)); the norm -3 block is (1,1).
    import math
    s21f = math.sqrt(21)

    def totpos(ab):
        a, b = ab
        e1 = a + b*(1 + s21f)/2
        e2 = a + b*(1 - s21f)/2
        return e1 > 0 and e2 > 0

    units_tp = [uu for uu in byn[1] if totpos(uu)]
    n_cand = 2 * len(units_tp) * len(byn[-3])   # both diagonal orders
    print(f"  [info] totally positive units in box: {len(units_tp)} "
          f"({sorted(units_tp)}); norm -3 elements: {len(byn[-3])}; "
          f"field-level candidate pairs (det+signature pass): {n_cand}")
    checks["candidate_pairs_exist_at_field_level"] = n_cand > 0
    # Gram integrality of diag candidates (identity: Tr((a+b*omega)/sqrt21
    # * omega^k) is an integer -- codifferent normalisation):
    ok_int = True
    for (a, b) in [(1, 0), (2, 1), (-3, 5)]:
        al = from_o(a, b)
        for k in range(3):
            wk = (R(1), R(0))
            for _ in range(k):
                wk = f0_mul(wk, OMEGA)
            val = f0_trace(f0_mul(f0_mul(al, wk),
                                  (R(0), R(1, 21))))   # 1/sqrt21 = sqrt21/21
            if not val.is_integer:
                ok_int = False
    checks["diag_candidates_integral_gram"] = ok_int

    # THE OBSTRUCTION: for u = (x1,x2) in O^2, sqrt21*theta_L(u,u)
    # = 2 * (sqrt21 gamma) * (x1^2 + z x1 x2 + x2^2) in 2*O, so its norm is
    # in 4Z; a diagonalising basis vector would need norm +-1 or +-3.
    ex_th = theta_by_key[ex]
    found_admissible = 0
    scanned = 0
    ok_even = True
    rng = range(-4, 5)
    for a1, b1, a2, b2 in itertools.product(rng, repeat=4):
        if a1 == b1 == a2 == b2 == 0:
            continue
        x1, x2 = from_o(a1, b1), from_o(a2, b2)
        val = f0_add(
            f0_add(f0_mul(f0_mul(x1, x1), ex_th[(0, 0)]),
                   f0_mul(f0_mul(x2, x2), ex_th[(1, 1)])),
            f0_smul(R(2), f0_mul(f0_mul(x1, x2), ex_th[(0, 1)])))
        alpha = f0_mul(SQ21, val)          # candidate alpha = sqrt21*theta(u,u)
        scanned += 1
        if not in_O(alpha):
            ok_even = False
            continue
        n = f0_norm(alpha)
        if n % 4 != 0:
            ok_even = False
        if abs(n) in (1, 3):
            found_admissible += 1
    checks["theta_values_in_2O_norms_div_by_4"] = ok_even
    checks["no_diagonalising_vector_exists"] = found_admissible == 0
    print(f"  [info] scanned {scanned} vectors u in O^2 (coeff box <=4): "
          f"every sqrt21*theta(u,u) lies in 2O with norm divisible by 4; "
          f"admissible diagonal vectors found: {found_admissible}.  "
          f"Proof for ALL alpha: theta(u,u) = 2 gamma (x1^2+z x1x2+x2^2), "
          f"so N(sqrt21 theta(u,u)) = 4*N(u_unit)*N(x1^2+z x1x2+x2^2) in 4Z, "
          f"while diag(alpha,beta)/sqrt21 with N(alpha)N(beta) = -3 needs "
          f"N(alpha) in {{+-1, +-3}} (odd).  NO alpha of any size works.")

    # ---------------- (4) CM-compositum obstruction ------------------------
    M0 = distinct[ex][0]
    # commutant of M0 has Q-dimension 4 (=> = Q[M0] ~= L): nullity of the
    # 16x16 matrix of T |-> M0 T - T M0, i.e. kron(M0, I) - kron(I, M0^T):
    I4 = sp.eye(4)
    K16 = sp.Matrix(sp.kronecker_product(M0, I4) -
                    sp.kronecker_product(I4, M0.T))
    nullity = 16 - K16.rank()
    checks["commutant_of_M_dimension_4"] = nullity == 4
    checks["f_irreducible"] = FPOLY.is_irreducible
    # L has a real embedding; x^2+x+1, x^2+3, x^2+7 have no real roots:
    nreal = len(sp.real_roots(F_EXPR, t))
    checks["L_has_real_embedding"] = nreal == 2
    x = sp.symbols("x")
    checks["cm_polys_no_real_roots"] = all(
        sp.discriminant(p, x) < 0
        for p in (x**2 + x + 1, x**2 + 3, x**2 + 7))
    print("  [info] (4) commutant(M) = Q[M] ~= L (dim 4, f irreducible); "
          "L has a real embedding; zeta3, sqrt-3, sqrt-7 do not exist in "
          "any field with a real embedding => NO Z[zeta3]- or O_{-7}-action "
          "on F(x)Q commutes with the Coxeter return M.")
    # X-only equivariance is NOT constraining: exhibit Y^2 = -3 commuting
    # with X but not with M (a choice, not canonical):
    X0 = M0 + M0.inv()
    # O-basis {v1, X v1, v2, X v2} from claim 1.1-style search:
    v1 = v2 = None
    for c1, c2 in itertools.combinations(ebasis, 2):
        P = sp.Matrix.hstack(c1, X0*c1, c2, X0*c2)
        if abs(int(P.det())) == 1:
            v1, v2, Pm = c1, c2, P
            break
    # Y acts on O-coords (y1,y2) -> (y2, -3 y1):
    # basis order: v1, Xv1, v2, Xv2 -> images: v2, Xv2, -3v1, -3Xv1
    Yc = sp.Matrix([[0, 0, -3, 0], [0, 0, 0, -3],
                    [1, 0, 0, 0], [0, 1, 0, 0]])
    Y = Pm * Yc * Pm.inv()
    checks["exhibited_Y_squared_minus3"] = (Y*Y + 3*sp.eye(4)).is_zero_matrix
    checks["Y_commutes_with_X"] = (Y*X0 - X0*Y).is_zero_matrix
    checks["Y_not_commuting_with_M"] = not (Y*M0 - M0*Y).is_zero_matrix
    checks["Y_integral"] = all(sp.Rational(vv).q == 1 for vv in Y)
    print("  [info] Y with Y^2 = -3, integral, commutes with X but NOT "
          "with M: K-structures exist on the X-level but only as arbitrary "
          "choices; M-equivariance excludes them.")

    print("=== cert_lattice_trace_form: H1.3 (and H1.2 ideal-lattice tail) ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    if ok:
        print(
            "H1.3 VERDICT: recommend NUMEROLOGICAL (registered fallback).\n"
            "  - hermitian reading Tr_F0(alpha x ybar): NO alpha (rigorous, "
            "self-adjointness);\n"
            "  - diagonal twisted trace diag(alpha,beta)/sqrt21 on O^2: NO "
            "alpha of any size (rigorous parity/norm obstruction; the "
            "pre-registered <=20 box is confirmed empty);\n"
            "  - CM compositum: no Z[zeta3]/O_{-7} action commutes with M "
            "(real-embedding obstruction) — no structural map exists on "
            "(F, M);\n"
            "  - what IS true (H1.2 tail, constructed): F ~= O_L as "
            "Z[lambda]-module and B(x,y) = Tr_{L/Q}(gamma x ybar) with "
            "sqrt21*gamma a UNIT — the A2++ lattice is the twisted trace "
            "form of the SALEM field L, not of the CM compositum K.  The "
            "sqrt21 coincidence reduces to disc(z^2-z-5) = 21.")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
