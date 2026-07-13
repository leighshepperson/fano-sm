"""ADVERSARIAL TWIN task 5 -- claim 3.1 mechanism arithmetic, independent recompute.

Statement under test: H^1(C_n; Z[zeta_n]) = Z[zeta_n]/(1 - zeta_n) equals
Z/p if n = p^k is a prime power, and 0 if n has >= 2 distinct prime factors,
for n = 2..12.

Independent computation (fresh code):
  * Phi_n computed by exact integer polynomial division of x^n - 1 by all
    proper cyclotomic factors (recursive, no library).
  * Z[zeta_n] realised as Z^phi(n) in the power basis of Z[x]/(Phi_n).
  * T = multiplication-by-zeta matrix.  Checked: norm operator
    N = I + T + ... + T^{n-1} is IDENTICALLY ZERO for every n >= 2
    (so H^1 = ker N / im(T - 1) = Z^phi(n) / im(T - 1)).
  * Quotient by im(T - 1) (the ideal (zeta - 1) = (1 - zeta) as a lattice)
    computed by exact integer Smith normal form; cross-checked against the
    multiplication matrix of (1 - zeta) directly, and against Phi_n(1).
"""

from independent_family_intlinalg import (
    int_identity, int_matmul, int_matadd, int_matsub, int_matpow,
    smith_normal_form, snf_diagonal, invariant_factors, cokernel_structure,
)


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def poly_divexact(a, b):
    """Exact division of integer polys (little-endian, b monic-up-to-sign)."""
    a = a[:]
    q = [0] * (len(a) - len(b) + 1)
    for i in range(len(q) - 1, -1, -1):
        c, r = divmod(a[i + len(b) - 1], b[-1])
        assert r == 0
        q[i] = c
        for j, y in enumerate(b):
            a[i + j] -= c * y
    assert all(x == 0 for x in a), "division not exact"
    return q


_cyclo = {}


def cyclotomic(n):
    if n in _cyclo:
        return _cyclo[n]
    p = [0] * n + [1]
    p[0] = -1  # x^n - 1
    for d in range(1, n):
        if n % d == 0:
            p = poly_divexact(p, cyclotomic(d))
    _cyclo[n] = p
    return p


def mult_matrix(g, phi_n, red):
    """Matrix of multiplication by g(zeta) on Z[x]/(Phi_n) in power basis.
    red[j] = coefficient list of x^j mod Phi_n for j up to enough degree."""
    cols = []
    for j in range(phi_n):
        # g(x) * x^j mod Phi_n
        col = [0] * phi_n
        for i, c in enumerate(g):
            if c:
                for t, v in enumerate(red[i + j]):
                    col[t] += c * v
        cols.append(col)
    return [[cols[j][i] for j in range(phi_n)] for i in range(phi_n)]


def group_str(tors, free):
    parts = [f"Z/{t}" for t in tors] + ([f"Z^{free}"] if free else [])
    return " x ".join(parts) if parts else "0"


def main():
    print(f"{'n':>3} {'Phi_n(1)':>9} {'norm op':>8} "
          f"{'Z[z]/(1-z) [SNF]':>18} {'H^1=coker(T-1)':>15}")
    results = {}
    for n in range(2, 13):
        Phi = cyclotomic(n)
        phi_n = len(Phi) - 1
        # x^j mod Phi for j = 0 .. 2*phi_n
        red = []
        for j in range(2 * phi_n + 1):
            if j < phi_n:
                v = [0] * phi_n
                v[j] = 1
            else:
                # x^j = x * x^{j-1} mod Phi
                prev = red[j - 1]
                v = [0] * (phi_n + 1)
                for i, c in enumerate(prev):
                    v[i + 1] += c
                lead = v[phi_n]
                v = [a - lead * b for a, b in zip(v[:phi_n], Phi[:phi_n])]
            red.append(v)
        T = mult_matrix([0, 1], phi_n, red)          # mult by zeta
        Ident = int_identity(phi_n)
        # norm operator identically zero for n >= 2
        N = [[0] * phi_n for _ in range(phi_n)]
        for e in range(n):
            N = int_matadd(N, int_matpow(T, e))
        norm_zero = all(all(v == 0 for v in row) for row in N)
        assert norm_zero, f"norm operator nonzero for n={n}"
        # quotient Z[zeta]/(1 - zeta) via multiplication matrix of 1 - x
        M1z = mult_matrix([1, -1], phi_n, red)
        D, _, _ = smith_normal_form(M1z)
        tors1 = [t for t in invariant_factors(snf_diagonal(D)) if t > 1]
        free1 = phi_n - sum(1 for t in snf_diagonal(D) if t != 0)
        # H^1 = Z^phi(n) / im(T - I)
        TmI = int_matsub(T, Ident)
        D2, _, _ = smith_normal_form(TmI)
        tors2 = [t for t in invariant_factors(snf_diagonal(D2)) if t > 1]
        free2 = phi_n - sum(1 for t in snf_diagonal(D2) if t != 0)
        assert (tors1, free1) == (tors2, free2), "two computations disagree"
        # Phi_n(1) cross-check: |quotient| = |Phi_n(1)| (norm of 1 - zeta)
        phin1 = sum(Phi)
        order = 1
        for t in tors1:
            order *= t
        assert free1 == 0 and order == abs(phin1)
        results[n] = (tors1, free1)
        print(f"{n:>3} {phin1:>9} {'== 0':>8} "
              f"{group_str(tors1, free1):>18} {group_str(tors2, free2):>15}")

    # the registered dichotomy
    def expected(n):
        f = {}
        m = n
        for p in (2, 3, 5, 7, 11):
            while m % p == 0:
                f[p] = f.get(p, 0) + 1
                m //= p
        if m > 1:
            f[m] = 1
        return [min(f)] if len(f) == 1 else []

    for n in range(2, 13):
        assert results[n][0] == expected(n) and results[n][1] == 0, \
            f"dichotomy fails at n={n}"
    print("\nZ[zeta_n]/(1-zeta_n) = Z/p iff n = p^k; = 0 for multi-prime n; "
          "norm operator = 0 identically (n = 2..12)")
    print("\nTWIN VERDICT task 5 (H3.1 algebra): CONFIRMED")


if __name__ == "__main__":
    main()
