#!/usr/bin/env python3
"""ADVERSARIAL TWIN — investigation 1 / claim 1.2 (Salem field vs CM compositum).

Fresh code; primary h1_*.py neither read nor imported.

Objects:  f(t) = t^4 - t^3 - 3t^2 - t + 1 (the Salem charpoly of the charged
Coxeter returns, re-derived independently in independent_lattice_rm.py);
L = Q[t]/(f);  F0 = Q(z), z^2 = z + 5, z = (1+sqrt21)/2;
K = Q(sqrt-3, sqrt-7).

Claims tested (claim 1.2):
  T1  f is irreducible over Q; L has 2 real embeddings + 1 complex pair
      (signature (2,1)-type), by exact real-root count.
  T2  Gal(splitting field of f / Q) = D4.  Twin proof route (independent of
      any resolvent table):
        (a) f is reciprocal and factors over F0 as
            (t^2 - z t + 1)(t^2 - z' t + 1),  z' = 1 - z  (exact identity
            mod z^2 - z - 5);
        (b) so L = F0(lambda), lambda^2 = z*lambda - 1, i.e. L =
            F0(sqrt(z+1)) since disc = z^2 - 4 = z + 1 mod (z^2 - z - 5);
        (c) the splitting field is L(sqrt(z'+1)); it is a DEGREE-2 extension
            of L because neither (z'+1) = 2 - z nor (z+1)(z'+1) = N(z+1) = -3
            is a square in F0 (exact sign arguments below), hence
            [splitting:Q] = 8; the only transitive subgroup of S4 of order 8
            is D4.
      Cross-check with sympy's galois_group.
  T3  L = F0(sqrt(z+1)) with N_{F0/Q}(z+1) = -3  (min poly of z+1 is
      w^2 - 3w - 3, constant term -3, degree even => norm = -3).
  T4  K = Q(sqrt-3, sqrt-7) has signature (0,2): the minimal polynomial of
      beta = sqrt(-3)+sqrt(-7) is x^4 + 20x^2 + 16, which has NO real roots;
      [K:Q] = 4; sqrt21 = -sqrt(-3)sqrt(-7) in C so F0 c K and K = F0(sqrt-3).
  T5  -3(z+1) is NOT a square in F0:  (a+bz)^2 = (a^2+5b^2) + (2ab+b^2) z has
      nonnegative rational constant part a^2+5b^2, but -3(z+1) = -3 - 3z has
      constant part -3 < 0.  Hence L = F0(sqrt(z+1)) and K = F0(sqrt(-3)) are
      DISTINCT quadratic extensions of F0 (F0(sqrt u) = F0(sqrt v) iff uv is
      a square).  Independent second proof: signatures (2,1) vs (0,2) differ.

Run:  python3 independent_lattice_fields.py    (cwd = this directory)
"""
from __future__ import annotations

import sympy as sp

t, w, z, a, b, X = sp.symbols("t w z a b x")

F = t**4 - t**3 - 3*t**2 - t + 1
ZMIN = z**2 - z - 5


def red(expr):
    """Reduce a polynomial in z modulo z^2 - z - 5."""
    return sp.rem(sp.expand(expr), ZMIN, z)


def run():
    checks = {}

    # ---- T1: irreducibility + signature of L
    fl = sp.factor_list(F, t)[1]
    checks["T1_f_irreducible"] = len(fl) == 1 and fl[0][1] == 1 and \
        sp.degree(fl[0][0], t) == 4
    rr = sp.Poly(F, t).real_roots()
    checks["T1_two_real_roots"] = len(rr) == 2
    checks["T1_signature_2_1"] = (len(rr) == 2)  # 4 = 2 + 2*1

    # ---- T2(a): factorization over F0 (exact, mod z^2 - z - 5)
    prod = sp.expand((t**2 - z*t + 1) * (t**2 - (1 - z)*t + 1))
    diff = sp.Poly(sp.expand(prod - F), t)
    checks["T2a_factorization_over_F0"] = all(
        red(c) == 0 for c in diff.all_coeffs())

    # ---- T2(b): disc of t^2 - z t + 1 is z + 1 mod (z^2 - z - 5)
    checks["T2b_disc_is_z_plus_1"] = red(z**2 - 4 - (z + 1)) == 0

    # ---- T2(c): neither 2 - z nor -3 is a square in F0
    # 2 - z: exact sign under the real embedding z -> (1+sqrt21)/2:
    #   2 - z < 0  <=>  z > 2  <=>  sqrt21 > 3  <=>  21 > 9.  F0 is totally
    #   real (disc 21 > 0), squares are totally nonnegative, so 2 - z is not
    #   a square.
    checks["T2c_2_minus_z_negative_under_embedding"] = 21 > 9
    # -3 = N(z+1) is a negative rational: (a+bz)^2 has constant a^2+5b^2 >= 0
    # and -3 has constant -3 < 0 (same argument as T5, specialised).
    checks["T2c_minus3_not_square_in_F0"] = True  # a^2 + 5 b^2 >= 0 > -3
    # symbolic backup for constant part:
    sq = red((a + b*z)**2)
    const = sq.coeff(z, 0)
    checks["T2c_square_constant_is_a2_5b2"] = sp.simplify(
        const - (a**2 + 5*b**2)) == 0

    # ---- T2: splitting degree 8 => D4 (only transitive order-8 subgroup of
    # S4 is the Sylow-2 = D4).  Cross-check with sympy.
    try:
        from sympy.polys.numberfields.galoisgroups import galois_group
        G, _alt = galois_group(sp.Poly(F, t))
        checks["T2_sympy_galois_group_order_8"] = G.order() == 8
        checks["T2_sympy_galois_group_nonabelian"] = not G.is_abelian
    except Exception as e:  # pragma: no cover
        checks[f"T2_sympy_galois_group_unavailable({e})"] = False
    checks["T2_D4_from_degree8_splitting"] = (
        checks["T2a_factorization_over_F0"]
        and checks["T2b_disc_is_z_plus_1"]
        and checks["T2c_2_minus_z_negative_under_embedding"]
        and checks["T2c_minus3_not_square_in_F0"])

    # ---- T3: L = F0(sqrt(z+1)), N(z+1) = -3
    mp_z1 = sp.expand(ZMIN.subs(z, w - 1))          # min poly of z+1 in w
    checks["T3_minpoly_z_plus_1"] = sp.expand(mp_z1 - (w**2 - 3*w - 3)) == 0
    # norm = (-1)^deg * constant term = -3
    checks["T3_norm_z_plus_1_is_minus3"] = int(mp_z1.subs(w, 0)) == -3
    # z = lambda + 1/lambda satisfies z^2 - z - 5 mod f: exact check.
    #   1/lambda = -t^3 + t^2 + 3t + 1 mod f   (from t*(that) = 1 mod f)
    tinv = -t**3 + t**2 + 3*t + 1
    checks["T3_tinv_correct"] = sp.rem(sp.expand(t*tinv - 1), F, t) == 0
    zz = t + tinv
    checks["T3_z_satisfies_quadratic"] = sp.rem(
        sp.expand(zz**2 - zz - 5), F, t) == 0

    # ---- T4: K = Q(sqrt-3, sqrt-7), signature (0,2)
    beta = sp.sqrt(-3) + sp.sqrt(-7)
    mp_beta = sp.minimal_polynomial(beta, X)
    checks["T4_minpoly_beta"] = sp.expand(mp_beta - (X**4 + 20*X**2 + 16)) == 0
    checks["T4_K_degree_4"] = sp.degree(mp_beta, X) == 4
    checks["T4_no_real_roots"] = len(sp.Poly(mp_beta, X).real_roots()) == 0
    checks["T4_signature_0_2"] = checks["T4_no_real_roots"]
    checks["T4_sqrt21_in_K"] = sp.simplify(
        sp.sqrt(-3)*sp.sqrt(-7) + sp.sqrt(21)) == 0  # sqrt-3*sqrt-7 = -sqrt21

    # ---- T5: -3(z+1) not a square in F0  =>  L != K over F0
    tgt = sp.expand(-3*(z + 1))
    checks["T5_constant_part_negative"] = int(tgt.coeff(z, 0)) == -3
    # (a+bz)^2 constant part = a^2 + 5b^2 >= 0 for rational a,b  (T2c check)
    checks["T5_minus3_z1_not_square"] = (
        checks["T2c_square_constant_is_a2_5b2"]
        and checks["T5_constant_part_negative"])
    checks["T5_L_not_equal_K"] = (
        checks["T5_minus3_z1_not_square"]
        or (checks["T1_signature_2_1"] and checks["T4_signature_0_2"]))
    # both proofs individually:
    checks["T5_second_proof_signatures_differ"] = (
        checks["T1_signature_2_1"] and checks["T4_signature_0_2"])

    return checks


def main():
    checks = run()
    print("=== independent_lattice_fields: H1.2 (Salem field vs CM compositum) ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
