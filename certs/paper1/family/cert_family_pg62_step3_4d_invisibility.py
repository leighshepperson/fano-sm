#!/usr/bin/env python3
"""the PG(6,2) suite / step 3 — prediction (iii): 4d-invisibility of the PG(6,2) centre.

REGISTERED TEXT (certs/lib/data/status_board.md, the PG(6,2) suite(iii), BINDING):
  "4d-invisibility: C(7,3) = 35 == 0 mod 7 and the centre-detection
   degree is 2*7 = 14 != 6 (instance checks on explicit weight systems)"
REFUTE: any prediction fails -> program-level alarm.

SETUP (the selector unit-T5 / the dictionary unit-D3 calibration, PROVEN, recomputed here):
  * H^*(B Z/p; Z) = Z[y]/(p y), |y| = 2.
  * The centre mu_p of SU(p) acts on any irrep by a single scalar
    character chi^c (c = the p-ality); for a representation with weight
    multiset W the restriction of the total Chern class to B mu_p is
        res c(R) = prod_{w in W} (1 + q(w) y)   in Z[y]/(p y),
    where q(w) = the centre charge of w.  So res c_k = e_k(charges) y^k,
    and the degree-6 class a (3+1)d matter dictionary needs is
        res c_3 = e_3(charges) y^3 .
  * For the standard rep of SU(7): all seven charges are 1, so
    res c_3 = C(7,3) y^3 = 35 y^3 == 0 (mod 7): 4d-INVISIBLE; and the
    first k with e_k != 0 mod 7 is k = 7, i.e. the centre-detection
    degree is 2*7 = 14 != 6 (it is 6 exactly at the Fano prime p = 3).

EXPLICIT WEIGHT SYSTEMS (the registered instance checks).  Weights are
represented honestly as vectors in Z^7 (the eps-basis of the SU(7)
weight conventions, weights defined modulo the all-ones vector); the
centre charge of a weight is its coordinate sum mod 7 — well-defined
because the all-ones vector has sum 7 == 0 (mod 7).  Instances:
    std      : eps_i                    (7 weights,  charge 1)
    Lambda^2 : eps_i + eps_j, i<j       (21 weights, charge 2)
    Lambda^3 : eps_i+eps_j+eps_k, i<j<k (35 weights, charge 3)
    Sym^2    : eps_i + eps_j, i<=j      (28 weights, charge 2)
    adjoint  : eps_i - eps_j (i != j) plus 6 zero weights
                                        (48 weights, charge 0)
For EVERY instance e_3(charges) == 0 (mod 7) — the degree-6 dictionary
cannot see the PG(6,2) centre Z/7 — and for every instance with nonzero
p-ality the first nonvanishing e_k is exactly k = 7 (degree 14).

CROSS-CHECKS: e_k(c,...,c) = c^k C(N,k) (Whitney) recomputed from the
explicit product polynomial; Lucas' theorem hand argument (all charged
instances here have dimension N == 0 mod 7 with N < 49, so
C(N,k) == C(N/7,0)*C(0,k) == 0 mod 7 for 1 <= k <= 6) verified
numerically; and the selector unit-T5 family calibration table C(p,3) mod p for
p = 3,5,7,11,13 (visible iff p = 3) reproduced exactly.

All arithmetic exact (Python ints / sympy); floats nowhere.
"""
import os
import sys
from itertools import combinations, combinations_with_replacement

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sympy as sp                                      # noqa: E402
import lib_family_pg62 as L                                      # noqa: E402

P = 7


def eps(i):
    v = [0] * 7
    v[i] = 1
    return tuple(v)


def vadd(*vs):
    return tuple(sum(x) for x in zip(*vs))


def vsub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def charge(w):
    return sum(w) % P


def elem_sym_coeffs(charges, upto):
    """[e_0, e_1, ..., e_upto] of the charge multiset, exact ints."""
    poly = [1]
    for q in charges:
        new = [0] * (len(poly) + 1)
        for k, c in enumerate(poly):
            new[k] += c
            new[k + 1] += c * q
        poly = new
    poly += [0] * max(0, upto + 1 - len(poly))
    return poly[:upto + 1]


def main():
    checks = {}

    # ---- the two binding arithmetic clauses -----------------------------
    c73 = int(sp.binomial(7, 3))
    checks["C_7_3_equals_35"] = c73 == 35
    checks["C_7_3_zero_mod_7"] = c73 % 7 == 0
    checks["centre_detection_degree_14_ne_6"] = (2 * P == 14 and 14 != 6)

    # Whitney on the standard rep: res c(std) = (1+y)^7
    y = sp.Symbol("y")
    poly = sp.Poly(sp.expand((1 + y) ** P), y)
    co = {k: int(poly.coeff_monomial(y ** k)) for k in range(P + 1)}
    checks["whitney_std_coeffs_are_binomials"] = all(
        co[k] == sp.binomial(P, k) for k in range(P + 1))
    checks["std_c1_to_c6_all_zero_mod_7"] = all(
        co[k] % P == 0 for k in range(1, P))
    checks["std_first_visible_is_c7_y7_degree_14"] = co[P] % P == 1

    # ---- explicit weight systems ----------------------------------------
    E = [eps(i) for i in range(7)]
    std = list(E)
    lam2 = [vadd(E[i], E[j]) for i, j in combinations(range(7), 2)]
    lam3 = [vadd(E[i], E[j], E[k])
            for i, j, k in combinations(range(7), 3)]
    sym2 = [vadd(E[i], E[j])
            for i, j in combinations_with_replacement(range(7), 2)]
    adj = ([vsub(E[i], E[j]) for i in range(7) for j in range(7)
            if i != j] + [tuple([0] * 7)] * 6)

    systems = [("std", std, 7, 1), ("Lambda2", lam2, 21, 2),
               ("Lambda3", lam3, 35, 3), ("Sym2", sym2, 28, 2),
               ("adjoint", adj, 48, 0)]

    print("instance checks on explicit SU(7) weight systems "
          "(e_k of the centre charges, mod 7):")
    for name, ws, dim, c in systems:
        checks["%s_dimension_%d" % (name, dim)] = len(ws) == dim
        qs = [charge(w) for w in ws]
        checks["%s_all_charges_equal_%d" % (name, c)] = all(
            q == c % P for q in qs)
        ek = elem_sym_coeffs(qs, P)
        ek_mod = [e % P for e in ek]
        print("  %-8s dim %2d charge %d : e_1..e_7 mod 7 = %s"
              % (name, dim, c, ek_mod[1:]))
        # THE 4d-invisibility instance check: e_3 == 0 mod 7
        checks["%s_e3_zero_mod_7_4d_invisible" % name] = ek_mod[3] == 0
        # Whitney/formula cross-check: e_k = c^k C(N,k) exactly
        checks["%s_matches_ck_CNk_formula" % name] = all(
            ek[k] == (c ** k) * int(sp.binomial(dim, k))
            for k in range(P + 1))
        if c % P != 0:
            # detection degree exactly 2*7 = 14 for charged instances
            checks["%s_e1_to_e6_zero_first_visible_e7" % name] = (
                all(ek_mod[k] == 0 for k in range(1, P))
                and ek_mod[P] != 0)
            # Lucas hand argument: N == 0 mod 7, N < 49
            checks["%s_lucas_N_multiple_of_7_below_49" % name] = (
                dim % 7 == 0 and dim < 49 and all(
                    int(sp.binomial(dim, k)) % P == 0
                    for k in range(1, P)))
        else:
            checks["%s_charge_zero_centre_blind" % name] = all(
                ek_mod[k] == 0 for k in range(1, P + 1))

    # ---- family calibration table (the selector unit-T5, recomputed) -------------------
    primes = [3, 5, 7, 11, 13]
    vals = {p: int(sp.binomial(p, 3)) for p in primes}
    checks["calibration_C_p_3_exact_values"] = vals == {
        3: 1, 5: 10, 7: 35, 11: 165, 13: 286}
    checks["calibration_c3_visible_iff_p_eq_3"] = all(
        (vals[p] % p != 0) == (p == 3) for p in primes)
    print("C(p,3) mod p for p = 3,5,7,11,13: %s  (visible iff p = 3: "
          "the Fano/colour prime)" % {p: vals[p] % p for p in primes})
    # the dictionary unit-D3 centre-detection degree statement, p = 7 instance:
    # degree 2p lands in the 4d anomaly degree 6 iff p = 3
    checks["degree_2p_equals_6_iff_p3_instance_p7"] = (
        (2 * 3 == 6) and (2 * 7 != 6))

    return L.print_checks(
        "P5 / step3: 4d-invisibility of the PG(6,2) centre "
        "(C(7,3) = 35 == 0 mod 7; detection degree 14 != 6)", checks)


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
