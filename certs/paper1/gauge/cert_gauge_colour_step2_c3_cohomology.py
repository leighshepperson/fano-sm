"""the colour unit step 2 — Phase B: H^*(C3; St), the t-action, and the fusion dichotomy.

Registered content (slate the colour unit):
  * H^1(C3; St) by exact integer SNF — pre-registered sharp outcome
    b = 1 copy of Z/3 (any other b => REFUTED-as-stated);
  * t-action via a sigma-semilinear chain self-map of the periodic
    resolution, with the chain identities d.tau = tau.sigma(d)
    MACHINE-VERIFIED in Z[C3] BEFORE use (a sign error silently swaps
    kill/keep); pre-registered t = -1 on H^1;
  * H^3 computed TWICE — (route 1) by the y-twist sign flip
    u_3 = 2*u_1 with 2 = -1 mod 3, (route 2) directly from degree-3
    cocycles with an INDEPENDENT verified chain map u_3' = (1+g)^2 —
    the two must agree;
  * conclusion H^n(G; St)_(3) = t-invariants of H^n(C3; St) by the
    prime-order stable-elements paragraph (Cartan-Eilenberg XII.10.1 /
    Brown III.10.3; hypotheses C_G(P) = P, N/C = <t> verified in-run):
    predicted H^1(G;St)_(3) = 0 (fusion KILLS colour),
    H^3(G;St)_(3) = Z/3 (anomaly SURVIVES).

This is an expected-refutation record: the registered sign predictions are
kept as named failing checks, while the computed mirror outcome is printed
explicitly below.  The suite runner verifies the pinned failure signature.

Periodic resolution of Z over Z[C3] (left modules):
  ... -> Z[C3] --N--> Z[C3] --(g-1)--> Z[C3] --eps--> Z -> 0,
  d_odd = (g-1)*, d_even = N*.  Cochains C^n(C3; M) ~ M via f -> f(1);
  delta^n = f o d_{n+1}:  delta^even = (A - I), delta^odd = I + A + A^2.
  H^1 = H^3 = ker(N_A)/im(A - I).

t-action on H^n: for sigma: g -> tgt^{-1} = g^2 (k = 2), a sigma-semilinear
chain self-map tau_n(x) = u_n * sigma(x) with
  u_0 = 1, u_1 = 1+g, u_2 = 2, u_3 = 2(1+g), u_4 = 4          (family A)
  u_0 = 1, u_1 = 1+g, u_2' = 1+g, u_3' = (1+g)^2, u_4' = 4    (family B)
covering sigma; the identities d_n tau_n = tau_{n-1} d_n are verified as
3x3 integer matrix identities in Z[C3] below, BEFORE any cohomology use.
Induced action on C^n ~ M: m -> rho(t) . rho(u_n) . m.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_gauge_colour import (build, Checker, mat_mul, mat_eq, mat_id, mat_add,
                       mat_scal, kernel_saturated, cols_to_mat,
                       sublattice_coords, LatticeSolver, QuotientGroup)


# ---------------- Z[C3] group-algebra machinery (basis 1, g, g^2) --------

def za_mul(a, b):
    """(a0 + a1 g + a2 g^2)(b0 + b1 g + b2 g^2) mod g^3 = 1."""
    c = [0, 0, 0]
    for i in range(3):
        for j in range(3):
            c[(i + j) % 3] += a[i] * b[j]
    return c


def za_sigma(a):
    """sigma(g) = g^2:  (a0, a1, a2) -> (a0, a2, a1)."""
    return [a[0], a[2], a[1]]


def L(a):
    """3x3 matrix of left multiplication by a on Z[C3] (column vectors
    in basis 1, g, g^2)."""
    cols = [za_mul(a, e) for e in ([1, 0, 0], [0, 1, 0], [0, 0, 1])]
    return cols_to_mat(cols)


SIG = cols_to_mat([za_sigma(e) for e in ([1, 0, 0], [0, 1, 0], [0, 0, 1])])

ONE = [1, 0, 0]
G = [0, 1, 0]
GM1 = [-1, 1, 0]
N = [1, 1, 1]
U1 = [1, 1, 0]          # 1 + g


def tau_mat(u):
    """Additive matrix of x -> u * sigma(x) on Z[C3]."""
    return mat_mul(L(u), SIG)


def main():
    ck = Checker()

    # ---------- machine-verify the chain identities BEFORE use ----------
    D_odd = L(GM1)               # d_1 = d_3 = d_5 = (g-1)*
    D_even = L(N)                # d_2 = d_4 = N*

    # family A: u = (1, 1+g, 2, 2(1+g), 4)
    uA = [ONE, U1, [2, 0, 0], [2, 2, 0], [4, 0, 0]]
    # family B: u' = (1, 1+g, 1+g, (1+g)^2, 4)
    u3B = za_mul(U1, U1)         # (1+g)^2 = 1 + 2g + g^2
    uB = [ONE, U1, U1, u3B, [4, 0, 0]]

    for name, u in (("A", uA), ("B", uB)):
        T = [tau_mat(x) for x in u]
        d = [None, D_odd, D_even, D_odd, D_even]
        ok = True
        for n in (1, 2, 3, 4):
            lhs = mat_mul(d[n], T[n])
            rhs = mat_mul(T[n - 1], d[n])
            ok = ok and mat_eq(lhs, rhs)
        ck.check("chain_identities_d_tau_eq_tau_d_family_%s_n1..4" % name, ok)
        # sigma-semilinearity: tau_n . L(g) == L(g^2) . tau_n
        semi = all(mat_eq(mat_mul(T[n], L(G)),
                          mat_mul(L(za_sigma(G)), T[n])) for n in range(5))
        ck.check("tau_sigma_semilinear_family_%s" % name, semi)
    # augmentation compatibility: eps(tau_0(x)) = eps(x)
    T0 = tau_mat(ONE)
    eps = [[1, 1, 1]]
    ck.check("tau0_covers_identity_on_Z",
             mat_eq(mat_mul(eps, T0), eps))
    # sigma is an algebra automorphism of order 2 (sanity for the setup)
    ck.check("sigma_squared_identity", mat_eq(mat_mul(SIG, SIG), mat_id(3)))
    ck.check("sigma_multiplicative_spotcheck",
             za_sigma(za_mul(U1, G)) == za_mul(za_sigma(U1), za_sigma(G)))

    # ---------------- module-level setup ----------------
    D = build()
    g_idx, t_idx = D["g_idx"], D["t_idx"]
    A = D["rho"][g_idx]
    Tt = D["rho"][t_idx]
    I8 = mat_id(8)

    A2 = mat_mul(A, A)
    ck.check("A_cubed_identity", mat_eq(mat_mul(A2, A), I8))
    ck.check("A_nontrivial", not mat_eq(A, I8))
    ck.check("Tt_squared_identity", mat_eq(mat_mul(Tt, Tt), I8))
    # t g t^{-1} = g^2 at matrix level: Tt A = A^2 Tt
    ck.check("module_level_conjugation_TtA_eq_A2Tt",
             mat_eq(mat_mul(Tt, A), mat_mul(A2, Tt)))

    NA = mat_add(mat_add(I8, A), A2)             # I + A + A^2
    Dm = mat_add(A, mat_scal(-1, I8))            # A - I
    # cochain complex sanity: delta^{odd} o delta^{even} = 0 both ways
    ck.check("NA_times_D_zero", all(all(x == 0 for x in r)
                                    for r in mat_mul(NA, Dm)))
    ck.check("D_times_NA_zero", all(all(x == 0 for x in r)
                                    for r in mat_mul(Dm, NA)))

    # H^0 = St^{C3}: rank (sanity vs character: trivial multiplicity 2)
    fix, _ = kernel_saturated(Dm)
    ck.check("H0_rank_St_C3_eq_2", len(fix) == 2)

    # ---------------- H^1(C3; St) by exact SNF ----------------
    K1cols, rankNA = kernel_saturated(NA)
    ck.check("ker_NA_rank_6", len(K1cols) == 6 and rankNA == 2)
    Dcols = [[Dm[i][j] for i in range(8)] for j in range(8)]  # columns of D
    Y1 = sublattice_coords(K1cols, Dcols)        # 6 x 8 integer coords
    Q1 = QuotientGroup(Y1)
    ck.check("H1_no_free_part", Q1.free_rank == 0)
    print("H1 invariant factors:", Q1.inv_factors)
    ck.check("H1_C3_St_is_Z3__b_eq_1",
             Q1.free_rank == 0 and
             [d for d in Q1.inv_factors if d > 1] == [3])

    K1 = cols_to_mat(K1cols)
    solver1 = LatticeSolver(K1)

    def cls1(x8):
        """Class of a degree-1 cocycle (ambient 8-vector in ker NA)."""
        return Q1.project(solver1.solve(x8))

    # generator of H^1 (ambient vector)
    v0 = Q1.generator_vector()
    w0 = [sum(K1[i][k] * v0[k] for k in range(6)) for i in range(8)]
    ck.check("H1_generator_class_is_1", cls1(w0) == (1,))
    ck.check("H1_generator_is_cocycle",
             all(sum(NA[i][k] * w0[k] for k in range(8)) == 0
                 for i in range(8)))

    # ---------------- t-action on H^1 (family A, u_1 = 1+g) -------------
    # induced cochain map: m -> rho(t) rho(u_1) m = Tt (I + A) m
    T1M = mat_mul(Tt, mat_add(I8, A))

    def apply(M, x):
        return [sum(M[i][k] * x[k] for k in range(len(x)))
                for i in range(len(M))]

    # well-definedness: maps cocycles to cocycles, coboundaries to
    # coboundaries (exact matrix identities)
    ck.check("T1M_preserves_cocycles_NA.T1M.K1_eq_0",
             all(all(x == 0 for x in r)
                 for r in mat_mul(NA, mat_mul(T1M, K1))))
    TD = mat_mul(T1M, Dm)
    cob_ok = all(cls1([TD[i][j] for i in range(8)]) == (0,) for j in range(8))
    ck.check("T1M_preserves_coboundaries", cob_ok)

    eps1 = cls1(apply(T1M, w0))[0]
    print("t-action on H^1(C3;St) = Z/3: eps1 =", eps1,
          "(2 means -1 mod 3)")
    # linearity of the induced action on all kernel basis classes
    lin_ok = all(
        cls1(apply(T1M, [K1[i][j] for i in range(8)]))
        == ((eps1 * cls1([K1[i][j] for i in range(8)])[0]) % 3,)
        for j in range(6))
    ck.check("t_action_linear_on_H1", lin_ok)
    ck.check("t_action_squares_to_identity_on_H1",
             cls1(apply(T1M, apply(T1M, w0))) == (1,))
    ck.check("PREREGISTERED_t_eq_minus1_on_H1", eps1 == 2)
    inv1 = "0" if eps1 == 2 else ("Z/3" if eps1 == 1 else "?")
    ck.check("degree1_t_invariants_ZERO", inv1 == "0")

    # ---------------- H^3: route 1 (y-twist sign flip) -------------------
    # u_3 = 2 u_1 in Z[C3] (machine identity), so the degree-3 action on
    # the SAME cocycle group is 2x the degree-1 action; 2 = -1 mod 3.
    ck.check("u3_equals_2_u1_in_ZC3", uA[3] == [2 * c for c in uA[1]])
    eps3_twist = (2 * eps1) % 3
    print("route 1 (y-twist): eps3 =", eps3_twist)

    # ---------------- H^3: route 2 (direct, degree-3 cocycles) ----------
    # Independent recomputation of the degree-3 cocycle quotient
    # ker(delta^3 = NA)/im(delta^2 = Dm), with t acting through the two
    # verified chain maps u_3 (family A) and u_3' (family B).
    K3cols, _ = kernel_saturated(NA)
    Y3 = sublattice_coords(K3cols, Dcols)
    Q3 = QuotientGroup(Y3)
    print("H3 invariant factors:", Q3.inv_factors)
    ck.check("H3_C3_St_is_Z3",
             Q3.free_rank == 0 and
             [d for d in Q3.inv_factors if d > 1] == [3])
    K3 = cols_to_mat(K3cols)
    solver3 = LatticeSolver(K3)

    def cls3(x8):
        return Q3.project(solver3.solve(x8))

    v3 = Q3.generator_vector()
    w3 = [sum(K3[i][k] * v3[k] for k in range(6)) for i in range(8)]

    T3M_A = mat_mul(Tt, mat_scal(2, mat_add(I8, A)))       # rho(t)rho(2(1+g))
    u3b_mat = mat_add(mat_add(I8, mat_scal(2, A)), A2)     # rho((1+g)^2)
    T3M_B = mat_mul(Tt, u3b_mat)

    for nm, T3M in (("A_2(1+g)", T3M_A), ("B_(1+g)^2", T3M_B)):
        ck.check("T3M_%s_preserves_cocycles" % nm,
                 all(all(x == 0 for x in r)
                     for r in mat_mul(NA, mat_mul(T3M, K3))))
        TD3 = mat_mul(T3M, Dm)
        ck.check("T3M_%s_preserves_coboundaries" % nm,
                 all(cls3([TD3[i][j] for i in range(8)]) == (0,)
                     for j in range(8)))
    eps3_A = cls3(apply(T3M_A, w3))[0]
    eps3_B = cls3(apply(T3M_B, w3))[0]
    print("route 2 (direct): eps3 via u3 =", eps3_A, "; via u3' =", eps3_B)
    ck.check("H3_routes_agree_u3_vs_u3prime", eps3_A == eps3_B)
    ck.check("H3_route1_eq_route2", eps3_A == eps3_twist)
    ck.check("degree3_t_action_is_plus1", eps3_A == 1)
    inv3 = "Z/3" if eps3_A == 1 else "0"
    ck.check("degree3_t_invariants_exactly_Z3", inv3 == "Z/3")

    # ---------------- stable-elements hypotheses (verified in-run) ------
    # P = <g> is Sylow-3 (|G| = 168 = 8*3*7), prime order, C_G(P) = P,
    # N_G(P)/C_G(P) = <t> of order 2.  Conclusion (CITED: Cartan-Eilenberg
    # XII.10.1 / Brown III.10.3 + the P cap gPg^{-1} in {1, P} dichotomy):
    #   H^n(G; St)_(3) = H^n(C3; St)^{t}.
    ck.check("stable_hyp_P_sylow3_prime_order",
             len(D["Cg"]) == 3 and 168 % 9 != 0)
    ck.check("stable_hyp_CGP_eq_P", set(D["cent_g"]) == D["Cg"])
    ck.check("stable_hyp_NmodC_order_2", len(D["N3"]) // len(D["Cg"]) == 2)

    print()
    print("REFUTATION RECORD (stable elements, cited; expected nonzero exit):")
    print("  preregistered outcome (REFUTED): H^1=0 (fusion kills colour), "
          "H^3=Z/3 (anomaly survives)")
    print("  computed mirror: H^1(G; St)_(3) = (Z/3)^{t=+1} = Z/3; "
          "H^3(G; St)_(3) = (Z/3)^{t=-1} = 0")

    ok = ck.finish()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
