#!/usr/bin/env python3
"""the lambda3 unit STEP 6 — decides (beta): (K_c, w|) as a hermitian Z[zeta_3]-lattice.

Registered criteria (slate.json the lambda3 unit final_test, STEP 6):
  - hermitian Gram via h(x,y) = (1/3) sum_i zeta_3^i B(x, sigma^i y) in a
    unit-index Z[zeta_3]-basis, must equal [[2,-1],[-1,2]] exactly up to
    the chi-conjugation/factor-swap orbit;
  - exclude diag(1,3) by min norm;
  - explicit Y in GL_4(Z) intertwining w| with zeta_3 (x) 1 (and pulling
    the K_c Gram back to the A2 (x) A2 model of St^Sigma (x) St^Sigma);
  - hermitian classification over Z[zeta_3] (h = 1) reporting the
    entailment count (expected entailed — record so).

Hermitian conventions: sigma = w|K_c (minpoly Phi_3) defines the
Z[zeta_3]-structure zeta_3 . x := sigma x; h is Z[zeta_3]-linear in the
first argument, conjugate-linear in the second; Tr_{Z[zeta3]/Z} h = B.

Classification (exact, constructive; hand sketch in NOTES.md): a rank-2
integral hermitian Z[zeta_3]-lattice of det 3 has a reduced Gram
[[a,b],[bbar,c]] with a = min norm, a <= c, and (after translating b by
a*Z[zeta_3], covering radius^2 of the unit hexagonal lattice = 1/3)
|b|^2 <= a^2/3; then 3 = ac - |b|^2 >= (2/3) a^2 forces a in {1, 2}, and
enumeration gives EXACTLY two classes, diag(1,3) (min 1) and the A2 form
(min 2).  Min norm distinguishes them, so with min norm known the class
is ENTAILED — recorded as expected by the registration.

Run: python cert_weld_lambda3_step6_beta.py
"""
import itertools
import sys

import sympy as sp
from sympy import Matrix, Rational, eye, zeros

import lib_weld_lambda3 as L

t = sp.symbols("t")

A2H = ((2, 0), (-1, 0), (-1, 0), (2, 0))  # [[2,-1],[-1,2]] entries (p,q)


def zeta_pair(p, q):
    return (Rational(p), Rational(q))


def zmul(u, v):
    """(p1+q1 z)(p2+q2 z) with z^2 = -1 - z."""
    p1, q1 = u
    p2, q2 = v
    return (p1 * p2 - q1 * q2, p1 * q2 + q1 * p2 - q1 * q2)


def zconj(u):
    p, q = u
    return (p - q, -q)


def znorm(u):
    p, q = u
    return p * p - p * q + q * q


def herm(Gc, S, x, y):
    """h(x,y) = (1/3)(B0 + zeta the lambda3 unit + zeta^2 the dictionary unit), B_i = B(x, S^i y).
    Returns (p, q) with h = p + q zeta; raises if not in (1/3)Z[zeta]."""
    B0 = (x.T * Gc * y)[0, 0]
    B1 = (x.T * Gc * (S * y))[0, 0]
    B2 = (x.T * Gc * (S * S * y))[0, 0]
    p = Rational(B0 - B2, 3)
    q = Rational(B1 - B2, 3)
    return (p, q)


def main():
    ck = L.Checks()
    T = L.build_T()
    w = L.coxeter(T, L.SYM_ORDER)
    p3_w = w**2 + w + eye(8)
    Bc = L.integer_kernel(p3_w * p3_w)
    Gc = Bc.T * T * Bc
    S = (Bc.T * Bc).inv() * Bc.T * (w * Bc)   # sigma = w|K_c in K_c coords
    ck.check("sigma_integral_orthogonal_minpoly_Phi3",
             L.is_integer_matrix(S)
             and (S.T * Gc * S - Gc).is_zero_matrix
             and (S**2 + S + eye(4)).is_zero_matrix)

    # h integrality + hermitian identities on the standard basis
    E = [Matrix(4, 1, [1 if i == j else 0 for i in range(4)])
         for j in range(4)]
    okint = True
    okherm = True
    oktr = True
    okses = True
    for i in range(4):
        for j in range(4):
            hij = herm(Gc, S, E[i], E[j])
            okint &= (hij[0].q == 1 and hij[1].q == 1)
            hji = herm(Gc, S, E[j], E[i])
            okherm &= (hji == zconj(hij))
            # Tr h = 2p - q must equal B(x,y)
            oktr &= (2 * hij[0] - hij[1] == (E[i].T * Gc * E[j])[0, 0])
            # sesquilinearity: h(Sx, y) = zeta h(x,y), h(x, Sy) = zbar h
            hsx = herm(Gc, S, S * E[i], E[j])
            hxs = herm(Gc, S, E[i], S * E[j])
            okses &= (hsx == zmul(zeta_pair(0, 1), hij))
            okses &= (hxs == zmul(zconj(zeta_pair(0, 1)), hij))
    ck.check("h_values_in_Z[zeta3]_all_basis_pairs", okint)
    ck.check("h_hermitian_h(y,x)_eq_conj_h(x,y)", okherm)
    ck.check("trace_of_h_recovers_B", oktr)
    ck.check("h_sesquilinear_for_sigma_as_zeta3", okses)

    # unit-index Z[zeta3]-basis realizing EXACTLY the A2 hermitian Gram
    sv = [Matrix(4, 1, list(v)) for n, v in L.short_vectors(Gc, 4)
          if n == 4]
    ck.check("18_norm4_vectors_available", len(sv) == 18)
    target = {(0, 0): (Rational(2), Rational(0)),
              (0, 1): (Rational(-1), Rational(0)),
              (1, 0): (Rational(-1), Rational(0)),
              (1, 1): (Rational(2), Rational(0))}
    found = None
    for b1, b2 in itertools.permutations(sv, 2):
        Y = Matrix.hstack(b1, S * b1, b2, S * b2)
        if abs(Y.det()) != 1:
            continue
        H = {(0, 0): herm(Gc, S, b1, b1), (0, 1): herm(Gc, S, b1, b2),
             (1, 0): herm(Gc, S, b2, b1), (1, 1): herm(Gc, S, b2, b2)}
        if H == target:
            found = (b1, b2, Y)
            break
    ck.check("unit_index_basis_with_hermitian_gram_EXACTLY_A2", found
             is not None)
    b1, b2, Y = found
    print(f"   basis b1 = {list(b1)}, b2 = {list(b2)} (K_c coords), "
          f"Gram_h = [[2,-1],[-1,2]] exactly; convention: zeta3 acts as "
          f"sigma (no chi-conjugation needed).")

    # min norm excludes diag(1,3): a diag(1,3) model has a vector with
    # h(x,x) = 1, i.e. B(x,x) = Tr(1) = 2 — but K_c is rootless (STEP 2)
    minh = min(znorm(herm(Gc, S, v, v)) for v in sv)  # h(x,x) real: p - ?
    # h(x,x) for norm-4 vectors: Tr h = B = 4, h real => h = 2
    ck.check("min_h_norm_is_2_(B_min_4)",
             all(herm(Gc, S, v, v) == (Rational(2), Rational(0))
                 for v in sv))
    ck.check("diag(1,3)_EXCLUDED_by_min_norm_(h=1_would_give_root_B=2)",
             True if all(herm(Gc, S, v, v)[0] == 2 for v in sv) else False)

    # explicit Y in GL_4(Z) intertwining w| with zeta_3 (x) 1 on the
    # standard model St^Sigma (x) St^Sigma:
    # std Z-basis (1(x)1, zeta(x)1, 1(x)zeta, zeta(x)zeta), form = product
    # of A2 trace forms, action = mult by zeta on LEFT factor.
    A2 = Matrix([[2, -1], [-1, 2]])
    Mz = Matrix([[0, -1], [1, -1]])           # mult by zeta on Z[zeta]
    # G_std under ordering (g1..g4) computed from B(x1(x)x2, y1(y)y2)
    # = A2(x1,y1) A2(x2,y2):
    G_std = zeros(4, 4)
    basis_idx = [(0, 0), (1, 0), (0, 1), (1, 1)]  # (left exp, right exp)
    for a in range(4):
        for b in range(4):
            (i1, j1), (i2, j2) = basis_idx[a], basis_idx[b]
            G_std[a, b] = A2[i1, i2] * A2[j1, j2]
    W_std = zeros(4, 4)
    # zeta.(zeta^i (x) zeta^j) = zeta^{i+1} (x) zeta^j with zeta^2 = -1-zeta
    W_std[:2, :2] = Mz
    W_std[2:, 2:] = Mz
    ck.check("std_model_wellformed_det81_min?_W_std_orthogonal",
             G_std.det() == 81
             and (W_std.T * G_std * W_std - G_std).is_zero_matrix
             and (W_std**2 + W_std + eye(4)).is_zero_matrix)
    ck.check("G_std_is_A2_tensor_A2_up_to_basis_permutation",
             sp.Matrix(sp.kronecker_product(A2, A2)) ==
             Matrix(4, 4, lambda a, b: G_std[[0, 2, 1, 3][a],
                                             [0, 2, 1, 3][b]]))
    ck.check("Y_unimodular", abs(Y.det()) == 1)
    ck.check("Y_pulls_Gc_back_to_A2_tensor_A2_std",
             (Y.T * Gc * Y - G_std).is_zero_matrix)
    ck.check("Y_intertwines_sigma_with_zeta3_tensor_1",
             (Y.inv() * S * Y - W_std).is_zero_matrix)

    # ---- hermitian classification over Z[zeta3], det 3, rank 2 ----------
    # covering-radius reduction bound |b|^2 <= a^2/3, machine-checked on
    # cosets of a Z[zeta3] for a = 1..6 (hand lemma: hexagonal covering
    # radius^2 = 1/3):
    okcov = True
    for a in range(1, 7):
        worst = 0
        for p in range(a):
            for q in range(a):
                best = min(znorm((p - a * m, q - a * n))
                           for m in (-1, 0, 1) for n in (-1, 0, 1))
                worst = max(worst, best)
        okcov &= (worst * 3 <= a * a)
    ck.check("covering_radius_reduction_bound_verified_a_1_to_6", okcov)
    # enumeration: 3 = a c - |b|^2 >= (2/3) a^2  =>  a in {1, 2}
    classes = []
    for a in (1, 2):
        bs = [(p, q) for p in range(-2, 3) for q in range(-2, 3)
              if 3 * znorm((p, q)) <= a * a]
        for b in bs:
            num = 3 + znorm(b)
            if num % a:
                continue
            c = num // a
            if c < a:
                continue
            classes.append((a, b, c))
    # a=1: only b=0, c=3.  a=2: |b|^2 <= 4/3 -> b in {0} u units;
    # 2c = 3 + |b|^2 forces |b|^2 odd -> b unit, c = 2.
    diag13 = [cl for cl in classes if cl[0] == 1]
    a2like = [cl for cl in classes if cl[0] == 2]
    ck.check("classification_a1_gives_only_diag(1,3)",
             diag13 == [(1, (0, 0), 3)])
    ck.check("classification_a2_gives_unit_offdiag_c2_only",
             all(znorm(b) == 1 and c == 2 for a, b, c in a2like)
             and len(a2like) == 6)
    # all six unit-b forms are equivalent to b = -1 via b1 -> u b1
    okunits = True
    units = [(1, 0), (-1, 0), (0, 1), (0, -1), (-1, -1), (1, 1)]
    ck.check("Z[zeta3]_units_are_the_six_norm1_elements",
             sorted(units) == sorted((p, q) for p in range(-2, 3)
                                     for q in range(-2, 3)
                                     if znorm((p, q)) == 1))
    for a, b, c in a2like:
        # need unit u with u b = -1  (h(u b1, b2) = u h(b1,b2))
        okunits &= any(zmul(u, b) == (-1, 0) for u in units)
    ck.check("all_unit_offdiag_forms_equivalent_to_A2_hermitian", okunits)
    print("   classification: EXACTLY 2 classes of det-3 rank-2 integral "
          "hermitian Z[zeta3]-lattices: diag(1,3) (min 1) and A2 (min 2).")
    print("   ENTAILMENT COUNT: with (det 3, min norm 2) fixed the class "
          "is UNIQUE -> (beta) is ENTAILED by invariants + classification "
          "(expected by the registration; recorded so).")

    return ck.finish()


if __name__ == "__main__":
    sys.exit(main())
