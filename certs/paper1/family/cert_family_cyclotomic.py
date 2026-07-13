#!/usr/bin/env python3
"""claim 3.1 — mechanism arithmetic: H^1(C_n; Z[zeta_n]) = Z[zeta_n]/(1-zeta_n).

Claim: Z[zeta_n]/(1-zeta_n) is Z/p if n = p^k is a prime power (p prime,
k >= 1) and trivial if n has >= 2 distinct prime factors.

Computed evidence for n = 2..12:
  (i)   N(1-zeta_n) = Phi_n(1) (norm = resultant; det(I - Z) where Z is the
        companion matrix of Phi_n, i.e. multiplication by zeta_n);
  (ii)  the abelian-group structure of Z[zeta_n]/(1-zeta_n) by Smith normal
        form of the multiplication-by-(1-zeta_n) matrix on Z^{phi(n)};
  (iii) the norm operator 1 + Z + ... + Z^{n-1} is the ZERO matrix (so
        ker(Norm) is everything and H^1(C_n; Z[zeta_n]) = coker(Z - I),
        the very quotient in (ii)).

The one-paragraph hand proof is in NOTES.md.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp
from lib_family import smith_torsion

x = sp.Symbol("x")


def prime_power(n):
    f = sp.factorint(n)
    if len(f) == 1:
        (p, k), = f.items()
        return p, k
    return None


def main():
    print("H3.1: Z[zeta_n]/(1-zeta_n) and H^1(C_n; Z[zeta_n]) for n = 2..12")
    print("=" * 74)
    header = ("n", "Phi_n(1)=N(1-zeta)", "SNF of (I-Z)", "quotient",
              "prediction", "match")
    print("%3s %20s %18s %10s %12s %6s" % header)
    all_ok = True
    for n in range(2, 13):
        phi = sp.totient(n)
        Phi = sp.Poly(sp.cyclotomic_poly(n, x), x)
        norm_val = int(Phi.eval(1))

        # multiplication-by-zeta matrix Z on basis 1, zeta, ..., zeta^{phi-1}
        coeffs = Phi.all_coeffs()  # leading first
        top = [-c for c in coeffs[1:]][::-1]  # zeta^phi = sum top[i] zeta^i
        Z = sp.zeros(phi, phi)
        for j in range(phi - 1):
            Z[j + 1, j] = 1
        for i in range(phi):
            Z[i, phi - 1] = top[i]

        # (iii) norm operator vanishes
        Nrm = sp.zeros(phi, phi)
        P = sp.eye(phi)
        for _ in range(n):
            Nrm += P
            P = P * Z
        assert Nrm.is_zero_matrix, "norm operator nonzero for n=%d" % n
        assert P == sp.eye(phi), "zeta^n != 1 for n=%d" % n

        # (i) det(I - Z) = Phi_n(1)
        M = sp.eye(phi) - Z
        assert int(M.det()) == norm_val

        # (ii) SNF of I - Z: quotient structure
        tors = smith_torsion(M)
        free = phi - M.rank()
        assert free == 0 or norm_val == 0
        quotient = "0" if not tors else " x ".join("Z/%d" % t for t in tors)

        pp = prime_power(n)
        pred = ("Z/%d" % pp[0]) if pp else "0"
        got = quotient
        ok = (got == pred)
        all_ok &= ok
        print("%3d %20d %18s %10s %12s %6s"
              % (n, norm_val, str(tors), got, pred, "OK" if ok else "FAIL"))
    print("=" * 74)
    print("norm operator == 0 for every n (so H^1(C_n;Z[zeta_n]) = "
          "Z[zeta_n]/(1-zeta_n) exactly)")
    print("ALL MATCH: %s" % all_ok)
    assert all_ok
    print("H3.1 PASS")


if __name__ == "__main__":
    main()
