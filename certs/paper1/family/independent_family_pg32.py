"""ADVERSARIAL TWIN task 3 -- composite degradation: PG(3,2).

Statements under test (fresh code, identical pipeline):
  (a) PG(3,2) pipeline (GL(4,F_2), Singer C_15 from F_16 = F_2[x]/(x^4+x+1),
      Frobenius C_4) gives H^1(C_4; M^Sigma) = 0.
  (b) C_15 isolation FAILS: exhibit one explicit g in GL(4,2) conjugating an
      independent C_5 (a C_5 meeting the Singer trivially) into C_15.

Construction for (b): A = companion matrix of Phi_5(x) = x^4+x^3+x^2+x+1
(order 5, minpoly Phi_5, irreducible since ord_5(2) = 4).  B = s^3 is the
unique C_5 inside the Singer C_15 = <s>; g^3 in F_16 has order 5, lies in no
proper subfield (F_2, F_4 have no order-5 elements), hence also has minpoly
Phi_5.  Equal irreducible minimal polynomial of full degree => similar; an
explicit conjugator is built from cyclic bases: g.(A^i e1) = B^i e1 gives
g A g^{-1} = B in <s>.  Since <A> is not inside <s> and |<A>| = 5 is prime,
<A> meets <s> trivially: an INDEPENDENT C_5 conjugated into C_15.
"""

from independent_family_intlinalg import (
    g2_identity, g2_mul, g2_pow, g2_inv, g2_apply, g2_minpoly,
)
from lib_family_singer_pipeline import field_matrices, run_pg

D = 4
FPOLY = 0b10011  # x^4 + x + 1, irreducible and primitive over F_2 (checked)


def companion(minpoly_mask, n):
    """Companion matrix of a monic degree-n poly over F_2 (rows-as-bitmask)."""
    cols = [1 << (j + 1) for j in range(n - 1)]  # e_{j+1} -> e_{j+2}
    cols.append(minpoly_mask & ((1 << n) - 1))   # x^n = lower coeffs
    rows = [0] * n
    for j, col in enumerate(cols):
        for i in range(n):
            if (col >> i) & 1:
                rows[i] |= 1 << j
    return tuple(rows)


def mat_str(M, n):
    return " / ".join("".join(str((r >> j) & 1) for j in range(n)) for r in M)


def main():
    # --- (a) H^1(C_4; M^Sigma) = 0 -------------------------------------
    res = run_pg(D, FPOLY)
    assert res["E"] == 105 and res["V"] == 30 and res["betti"] == 76
    assert res["n_orbits"] == 7 and res["rank_fixed"] == 6
    assert res["h1_torsion"] == [] and res["h1_free"] == 0, \
        f"H^1 = {res['h1_torsion']} + Z^{res['h1_free']} != 0"
    print("H^1(C_4; M^Sigma) = 0 (no Z/2, no Z/4)   [(a) HOLDS]")

    # --- (b) explicit conjugation of an independent C_5 into C_15 ------
    s, phi = field_matrices(D, FPOLY)
    Ident = g2_identity(D)
    n = D
    PHI5 = 0b11111  # x^4+x^3+x^2+x+1

    A = companion(PHI5, n)
    assert g2_pow(A, 5) == Ident and A != Ident
    assert g2_minpoly(A) == PHI5

    powers_s = [g2_pow(s, k) for k in range(15)]
    assert g2_pow(s, 15) == Ident and all(
        powers_s[k] != Ident for k in range(1, 15)), "s does not have order 15"
    # independence: no nontrivial power of A lies in <s>
    for j in range(1, 5):
        assert g2_pow(A, j) not in powers_s, "<A> meets the Singer C_15"
    print("<A> (A = companion of Phi_5, order 5) meets <s> = C_15 trivially")

    B = powers_s[3]  # s^3, the unique C_5 inside C_15
    assert g2_pow(B, 5) == Ident and B != Ident
    assert g2_minpoly(B) == PHI5

    # conjugator from cyclic bases: columns V_j = A^j e1, W_j = B^j e1
    e1 = 1
    VA = [g2_apply(g2_pow(A, j), e1) for j in range(n)]
    WB = [g2_apply(g2_pow(B, j), e1) for j in range(n)]

    def cols_to_rows(cols):
        rows = [0] * n
        for j, col in enumerate(cols):
            for i in range(n):
                if (col >> i) & 1:
                    rows[i] |= 1 << j
        return tuple(rows)

    Vm, Wm = cols_to_rows(VA), cols_to_rows(WB)
    Vin = g2_inv(Vm)
    assert Vin is not None and g2_inv(Wm) is not None, "cyclic bases degenerate"
    g = g2_mul(Wm, Vin)          # g maps A^j e1 -> B^j e1
    assert g2_inv(g) is not None
    conj = g2_mul(g2_mul(g, A), g2_inv(g))
    assert conj == B, "g A g^-1 != s^3"
    assert conj in powers_s
    print(f"explicit conjugation: g A g^-1 = s^3 in C_15, with")
    print(f"  A = {mat_str(A, n)}")
    print(f"  g = {mat_str(g, n)}")
    print(f"  s^3 = {mat_str(B, n)}")
    print("=> C_15 isolation FAILS (an independent C_5 is conjugated into "
          "C_15)   [(b) HOLDS]")

    print("\nTWIN VERDICT task 3 (PG(3,2) composite degradation): CONFIRMED")


if __name__ == "__main__":
    main()
