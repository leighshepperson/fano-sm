"""ADVERSARIAL TWIN task 2 -- control: identical pipeline for PG(2,2).

Statement under test: the SAME pipeline (lib_family_singer_pipeline.run_pg), run on
PG(2,2) (Fano plane, F_8 = F_2[x]/(x^3+x+1), Singer C_7, Frobenius C_3),
gives H^1(C_3; M^Sigma) = Z/3.
"""

from lib_family_singer_pipeline import run_pg

D = 3
FPOLY = 0b1011  # x^3 + x + 1, irreducible and primitive over F_2 (checked)


def main():
    res = run_pg(D, FPOLY)
    # Heawood graph: 7+7 vertices, 21 edges, Betti 8
    assert res["E"] == 21 and res["V"] == 14 and res["betti"] == 8
    assert res["n_orbits"] == 3 and res["rank_fixed"] == 2
    assert res["h1_torsion"] == [3] and res["h1_free"] == 0, \
        f"H^1 = {res['h1_torsion']} + Z^{res['h1_free']} != Z/3"
    print("H^1(C_3; M^Sigma) = Z/3 exactly (single copy, free rank 0)")
    print("\nTWIN VERDICT task 2 (PG(2,2) control): CONFIRMED")


if __name__ == "__main__":
    main()
