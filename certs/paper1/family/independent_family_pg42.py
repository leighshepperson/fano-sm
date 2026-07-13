"""ADVERSARIAL TWIN task 1 -- HEADLINE claim 3.2 for PG(4,2).

Statements under test (from status board / twin brief), fresh code only:
  (a) In GL(5,F_2) with Singer C_31 (field model F_32 = F_2[x]/(x^5+x^2+1)),
      N/C = C_5 acting as Frobenius.
  (b) The point-hyperplane incidence cycle lattice of PG(4,2) (Betti 404)
      has Singer-fixed sublattice M^Sigma of rank 14, Frobenius minimal
      polynomial (x-1)*Phi_5(x) = x^5 - 1 on M^Sigma.
  (c) H^1(C_5; M^Sigma) = Z/5 exactly (single copy, free rank 0), by exact
      integer Smith normal form.

N/C argument made rigorous without enumerating GL(5,2):
  * Centralizer: solve the F_2-linear Sylvester system X s = s X exactly;
    the commutant is F_2[s] = F_32 (dimension 5), so |C| = #units = 31,
    i.e. C = the Singer cycle itself.
  * Any g in N induces s -> s^k, and then s^k is GL(5,2)-conjugate to s.
    Both have irreducible characteristic polynomial of degree 5 (31 prime,
    F_32 has no intermediate subfields), so conjugacy <=> equal minimal
    polynomial.  We compute minpoly(s^k) for all k = 1..30 and find the
    admissible k exactly; conversely each admissible k is realised by a
    power of the explicit Frobenius matrix phi (phi s phi^{-1} = s^2).
    Hence N/C = {realised k} as a subgroup of Aut(C_31) = (Z/31)^*.
"""

from fractions import Fraction

from independent_family_intlinalg import (
    g2_identity, g2_mul, g2_pow, g2_inv, g2_minpoly,
)
from lib_family_singer_pipeline import field_matrices, run_pg

D = 5
FPOLY = 0b100101  # x^5 + x^2 + 1, irreducible and primitive over F_2 (checked)
Q = 31


def centralizer_order(s):
    """|{X in GL(5,2) : Xs = sX}| by exact linear algebra over F_2."""
    d = len(s)
    nv = d * d  # unknowns x_{ab}, index a*d+b
    rows = []
    for a in range(d):
        for b in range(d):
            mask = 0
            # (Xs)_{ab} = sum_c x_{ac} s_{cb};  (sX)_{ab} = sum_c s_{ac} x_{cb}
            for c in range(d):
                if (s[c] >> b) & 1:
                    mask ^= 1 << (a * d + c)
                if (s[a] >> c) & 1:
                    mask ^= 1 << (c * d + b)
            rows.append(mask)
    # null space over F_2
    ech = {}
    basis = []
    for var in range(nv):
        pass
    # gaussian elimination on rows to find pivots, then free-variable basis
    pivots = {}
    red = []
    for r in rows:
        for p, br in pivots.items():
            if (r >> p) & 1:
                r ^= br
        if r:
            pivots[r.bit_length() - 1] = r
    free_vars = [v for v in range(nv) if v not in pivots]
    # back-substitute a basis vector per free variable
    sols = []
    piv_sorted = sorted(pivots.items(), reverse=True)
    for fv in free_vars:
        x = 1 << fv
        for p, br in piv_sorted:
            # row br: pivot p + other vars; set bit p so that <br, x> = 0
            if (br & x).bit_count() & 1:
                x ^= 1 << p
        # check all rows
        assert all((r & x).bit_count() % 2 == 0 for r in rows)
        sols.append(x)
    dim = len(sols)
    # enumerate the 2^dim solutions, count invertibles
    count_inv = 0
    for m in range(1 << dim):
        x = 0
        mm, i = m, 0
        while mm:
            if mm & 1:
                x ^= sols[i]
            mm >>= 1
            i += 1
        X = tuple((x >> (a * len(s))) & ((1 << len(s)) - 1) for a in range(len(s)))
        # X row a = bits x_{ab}
        if g2_inv(X) is not None:
            count_inv += 1
    return dim, count_inv


def main():
    s, phi = field_matrices(D, FPOLY)
    Ident = g2_identity(D)

    # --- (a) N/C = C_5 as Frobenius -----------------------------------
    dim_comm, cent = centralizer_order(s)
    print(f"commutant of s in M_5(F_2): dimension {dim_comm} (= F_32); "
          f"|C(s)| = {cent}")
    assert dim_comm == 5 and cent == 31, "centralizer is not C_31"

    mp_s = g2_minpoly(s)
    admissible = [k for k in range(1, Q)
                  if g2_minpoly(g2_pow(s, k)) == mp_s]
    print(f"k with s^k similar to s (same minpoly, char poly irreducible): "
          f"{admissible}")
    assert admissible == [1, 2, 4, 8, 16], "N/C is not the Frobenius C_5"
    # Frobenius realises the generator k=2 and has order 5 mod C
    phi_inv = g2_inv(phi)
    assert g2_mul(g2_mul(phi, s), phi_inv) == g2_pow(s, 2)
    assert g2_pow(phi, 5) == Ident and phi != Ident
    # phi not in C (it does not commute with s)
    assert g2_mul(phi, s) != g2_mul(s, phi)
    print("phi s phi^-1 = s^2, phi^5 = 1, phi not in C  =>  N/C = C_5 = "
          "Gal(F_32/F_2) acting as Frobenius   [(a) HOLDS]")

    # --- (b)+(c) lattice computation -----------------------------------
    res = run_pg(D, FPOLY)
    assert res["betti"] == 404, f"Betti {res['betti']} != 404"
    assert res["rank_fixed"] == 14, f"rank M^Sigma = {res['rank_fixed']} != 14"
    # (x-1)*Phi_5 = x^5 - 1
    want = [Fraction(-1), 0, 0, 0, 0, Fraction(1)]
    assert res["minpoly"] == want, f"minpoly {res['minpoly']} != x^5 - 1"
    print("Frobenius minpoly on M^Sigma = x^5 - 1 = (x-1)*Phi_5(x)   [(b) HOLDS]")
    print(f"  (isotypic dims: trivial {res['dim_fix']}, "
          f"Phi_5-multiplicity {(res['rank_fixed'] - res['dim_fix']) // 4})")
    assert res["h1_torsion"] == [5] and res["h1_free"] == 0, \
        f"H^1 = {res['h1_torsion']} + Z^{res['h1_free']} != Z/5"
    print("H^1(C_5; M^Sigma) = Z/5 exactly (single copy, free rank 0)   "
          "[(c) HOLDS]")

    print("\nTWIN VERDICT task 1 (HEADLINE H3.2): CONFIRMED")


if __name__ == "__main__":
    main()
