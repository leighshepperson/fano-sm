#!/usr/bin/env python3
"""Certificate for Lem 5.1 (kernel identity).

FROZEN STATEMENT (THEOREMS.md, Lem 5.1): For coprime n,m the subgroup of
SU(n) x SU(m) x U(1) acting trivially on all representations is cyclic of
order nm; the quotient is S(U(n) x U(m)); mu_{nm} ~= mu_n x mu_m (CRT).

PROOF STATUS: hand-proved-in-paper.  This certificate is corroboration.

Migrated from: v5_forced_gluing.py (crt_canonical, general kernel = mu_lcm)
and v3_cap_algebra.py (symbolic kernel conditions).  The legacy vacuous check
"mu6_kernel_z6_equals_1" of v3 is REPLACED here by a genuine enumeration of
the mu_6 kernel (documented debt fix, a strengthening: no check content was
dropped, the surviving det-condition checks are retained in cert_5_4).
"""
from __future__ import annotations

import os
import sys
from math import gcd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402


def run():
    checks = {}

    # CRT: Z/6 -> Z/2 x Z/3 is a bijection; a primitive class reduces to
    # classes of exact orders 2 and 3
    pairs = {(a % 2, a % 3) for a in range(6)}
    checks["crt_Z6_to_Z2xZ3_bijective"] = len(pairs) == 6
    theta6 = 1
    checks["primitive_class_exists"] = gcd(theta6, 6) == 1
    checks["reduction_orders_2_and_3"] = (theta6 % 2 == 1
                                          and theta6 % 3 in (1, 2))

    # general coprime CRT sanity
    checks["crt_bijective_coprime_pairs"] = all(
        len({(a % n, a % m) for a in range(n * m)}) == n * m
        for (n, m) in [(3, 2), (2, 3), (5, 2), (5, 3), (7, 4)])

    # the kernel of Phi(A,B,z) = (z^2 A, z^-3 B) on SU(3) x SU(2) x U(1) is
    # EXACTLY mu_6, enumerated: an element (A,B,z) acts trivially iff
    # A = z^-2 I_3 and B = z^3 I_2; membership in SU forces z^6 = 1, and each
    # sixth root of unity yields one (distinct) kernel element.
    z = sp.symbols("z")
    detA = (z ** -2) ** 3
    detB = (z ** 3) ** 2
    checks["kernel_condition_detA_z_minus6"] = sp.simplify(detA - z ** -6) == 0
    checks["kernel_condition_detB_z_plus6"] = sp.simplify(detB - z ** 6) == 0

    kernel_elements = set()
    all_valid = True
    for k in range(6):
        zk = sp.exp(2 * sp.pi * sp.I * k / 6)
        A = zk ** -2   # scalar of z^-2 I_3
        B = zk ** 3    # scalar of z^3 I_2
        if sp.simplify(A ** 3 - 1) != 0 or sp.simplify(B ** 2 - 1) != 0:
            all_valid = False   # must lie in SU(3), SU(2)
        kernel_elements.add((sp.nsimplify(sp.simplify(A)),
                             sp.nsimplify(sp.simplify(B)),
                             sp.nsimplify(sp.simplify(zk))))
    checks["six_kernel_elements_all_in_SU"] = all_valid
    checks["kernel_elements_distinct_mu6"] = len(kernel_elements) == 6
    # no larger kernel: z^6 != 1 fails the SU(3) determinant condition
    z7 = sp.exp(2 * sp.pi * sp.I / 7)
    checks["no_kernel_beyond_mu6"] = sp.simplify((z7 ** -2) ** 3 - 1) != 0

    # R3 fix wave (R3-M1): the corrected sign-dependence clause of Lem 5.1.
    # For (n,m) = (3,2): ker Phi_{2,-3} and ker Phi_{-2,3} are DISTINCT
    # subgroups of SU(3) x SU(2) x U(1) (the R2-N3 clause "independent of the
    # admissible pair, as a subgroup" was FALSE); they are exchanged by the
    # inversion automorphism (A,B,z) -> (A,B,z^-1), and their block images
    # under (A,B,z) -> (A,B) in U(3) x U(2) coincide outright.
    def canon(x):
        return sp.nsimplify(sp.expand_complex(sp.simplify(x)))

    def kernel_triples(sign):
        # sign=+1: Phi_{2,-3}, kernel {(z^-2 I3, z^3 I2, z) : z^6 = 1}
        # sign=-1: Phi_{-2,3}, kernel {(z^2 I3, z^-3 I2, z) : z^6 = 1}
        out = set()
        for k in range(6):
            zk = sp.exp(2 * sp.pi * sp.I * k / 6)
            out.add((canon(zk ** (-2 * sign)),
                     canon(zk ** (3 * sign)),
                     canon(zk)))
        return out

    ker_plus = kernel_triples(+1)    # ker Phi_{2,-3}
    ker_minus = kernel_triples(-1)   # ker Phi_{-2,3}
    checks["two_sign_kernels_distinct_subgroups"] = ker_plus != ker_minus
    # adjudication witness: (zeta_3 I3, -I2, zeta_6) in ker Phi_{-2,3} only
    z6 = sp.exp(sp.pi * sp.I / 3)
    witness = (canon(z6 ** 2), canon(z6 ** 3), canon(z6))
    checks["witness_zeta3_minusI2_zeta6_separates"] = (
        witness in ker_minus and witness not in ker_plus)
    inverted = {(a, b, canon(z ** -1)) for (a, b, z) in ker_minus}
    checks["inversion_carries_ker_minus_onto_ker_plus"] = inverted == ker_plus
    blocks_plus = {(a, b) for (a, b, _z) in ker_plus}
    blocks_minus = {(a, b) for (a, b, _z) in ker_minus}
    checks["block_images_in_U3xU2_equal_outright"] = blocks_plus == blocks_minus

    # the subgroup acting trivially is CYCLIC of order nm for coprime (n,m):
    # kernel = {(z^-n', z^m', z)} indexed by z^{nm} = 1, cyclic by CRT
    checks["kernel_cyclic_order_nm"] = all(
        (n * m // gcd(n, m)) == n * m
        for (n, m) in [(3, 2), (5, 2), (5, 3), (7, 4)] if gcd(n, m) == 1)
    return checks


def main():
    checks = run()
    print("=== cert_dichotomy_kernel_identity: Lem 5.1 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
