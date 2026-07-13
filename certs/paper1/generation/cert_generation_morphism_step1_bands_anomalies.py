#!/usr/bin/env python3
"""the morphism suite Step 1 — band-completeness lemma + cubic anomalies by three routes.

C-Z' infrastructure:
  (1) Band-completeness lemma (hand + cert): the SU(5) irreps with
      dim <= 15 are exactly {1, 5, 5bar, 10, 10bar, 15, 15bar}.
      Cert = exhaustive box {0..2}^4 + Weyl-monotonicity instances on
      {0..3}^4 + the four boundary labels 3e_i (hand proof in NOTES).
  (2) Cubic anomalies by THREE independent routes with asserts:
      (i) weight-system cube sums (three independent traceless directions);
      (ii) Okubo closed form dim*S3 normalised to A(5)=1;
      (iii) bilinearity on small tensor decompositions
            A(R (x) S) = dim(S) A(R) + dim(R) A(S), plus the classical
            Lambda^2/Sym^2 shifts (d -/+ 4) as instances.
  (3) Conjugation antisymmetry A(Rbar) = -A(R) on the sample box.
"""
import itertools
import sys

from lib_generation_morphism import (ADJ24, ANTIFUND, FIFTEEN, FIFTEENBAR, FUND, Harness,
                     TEN, TENBAR, TRIV, anomaly, anomaly_okubo,
                     anomaly_weight_route, conj_su5, dim_su5, tensor_su5)


def main():
    h = Harness("cert_generation_morphism_step1_bands_anomalies")

    # ---- (1) band-completeness -------------------------------------------
    box = [tuple(a) for a in itertools.product(range(3), repeat=4)]
    small = sorted([a for a in box if dim_su5(a) <= 15],
                   key=lambda a: (dim_su5(a), a))
    expected = [TRIV, FUND, ANTIFUND, TEN, TENBAR, FIFTEEN, FIFTEENBAR]
    h.check("band_box_0..2_dim<=15_is_exactly_{1,5,5b,10,10b,15,15b}",
            sorted(small) == sorted(expected))
    h.check("band_dims_are_1_5_5_10_10_15_15",
            sorted(dim_su5(a) for a in small) == [1, 5, 5, 10, 10, 15, 15])

    # monotonicity instances: dim strictly increases in each Dynkin label
    mono = True
    for a in itertools.product(range(4), repeat=4):
        d = dim_su5(a)
        for i in range(4):
            ap = list(a)
            ap[i] += 1
            if dim_su5(tuple(ap)) <= d:
                mono = False
    h.check("weyl_monotonicity_instances_box_0..3_all_strict", mono)

    # boundary: any label with some a_i >= 3 dominates 3e_i, dim >= 35 > 15
    bdry = []
    for i in range(4):
        e = [0, 0, 0, 0]
        e[i] = 3
        bdry.append(dim_su5(tuple(e)))
    h.check("boundary_dims_3e_i_all_>15_(35,105',...)",
            all(d > 15 for d in bdry) and min(bdry) == 35)
    # next-smallest irreps beyond the band (for the record)
    nxt = sorted(set(dim_su5(a) for a in box) - {1, 5, 10, 15})
    h.check("next_smallest_dim_beyond_band_is_24", nxt[0] == 24)

    # ---- (2) anomalies, three routes -------------------------------------
    band = [FUND, ANTIFUND, TEN, TENBAR, FIFTEEN, FIFTEENBAR, TRIV, ADJ24]
    expected_A = {FUND: 1, ANTIFUND: -1, TEN: 1, TENBAR: -1,
                  FIFTEEN: 9, FIFTEENBAR: -9, TRIV: 0, ADJ24: 0}

    # route (i): three independent traceless directions agree
    ok = all(anomaly_weight_route(a, 0) == anomaly_weight_route(a, 1)
             == anomaly_weight_route(a, 2) for a in band)
    h.check("route1_weight_cube_sums_3_directions_agree_on_band", ok)

    # route (ii): Okubo closed form agrees with route (i)
    ok = all(anomaly_okubo(a) == anomaly_weight_route(a, 0) for a in band)
    h.check("route2_okubo_closed_form_equals_route1_on_band", ok)

    # expected values
    ok = all(anomaly(a) == expected_A[a] for a in band)
    h.check("anomaly_values_band_(1,-1,1,-1,9,-9,0,0)", ok)

    # sample box beyond the band: routes agree + conjugation antisymmetry
    sample = [a for a in itertools.product(range(3), repeat=4)
              if dim_su5(a) <= 300]
    ok = all(anomaly_okubo(a) == anomaly_weight_route(a, 0)
             == anomaly_weight_route(a, 1) == anomaly_weight_route(a, 2)
             for a in sample)
    h.check(f"routes_agree_on_all_{len(sample)}_irreps_dim<=300_in_box_0..2",
            ok)
    ok = all(anomaly(conj_su5(a)) == -anomaly(a) for a in sample)
    h.check("conjugation_antisymmetry_A(Rbar)=-A(R)_on_sample", ok)

    # route (iii): bilinearity on small tensors, exact decompositions
    def a_of_decomp(dec):
        return sum(m * anomaly(d) for d, m in dec.items())

    pairs = [(FUND, FUND), (FUND, ANTIFUND), (FUND, TEN), (FUND, TENBAR),
             (FUND, FIFTEEN), (TEN, TEN), (TEN, TENBAR)]
    ok = True
    for r, s in pairs:
        dec = tensor_su5(r, s)
        lhs = a_of_decomp(dec)
        rhs = dim_su5(s) * anomaly(r) + dim_su5(r) * anomaly(s)
        if lhs != rhs:
            ok = False
    h.check("route3_bilinearity_A(RxS)=dimS*A(R)+dimR*A(S)_7_products", ok)

    # named small decompositions (exact):
    dec = tensor_su5(FUND, FUND)
    h.check("5x5_=_15_+_10", dec == {FIFTEEN: 1, TEN: 1})
    h.check("A(10)=A(5x5)-A(15)=10-9=1",
            anomaly(TEN) == 2 * 5 * 1 - anomaly(FIFTEEN))
    dec = tensor_su5(FUND, ANTIFUND)
    h.check("5x5bar_=_24_+_1", dec == {ADJ24: 1, TRIV: 1})
    h.check("A(24)=0_adjoint_real", anomaly(ADJ24) == 0)
    # classical Lambda^2/Sym^2 index shifts as instances
    h.check("A(Lambda2_5)=(5-4)A(5)", anomaly(TEN) == (5 - 4) * anomaly(FUND))
    h.check("A(Sym2_5)=(5+4)A(5)",
            anomaly(FIFTEEN) == (5 + 4) * anomaly(FUND))

    sys.exit(h.finish())


if __name__ == "__main__":
    main()
