#!/usr/bin/env python3
"""claim 4.3 (stretch) — what anomaly matching would demand, and where it blocks.

claim 4.2 produced a genuine natural map: Phi : H^3(C; St_Z) -~-> H^3(B Gal; U(1))
(canonical up to the +-1 the paper already declares), landing in the
group-cohomology classification of (2+1)d bosonic Z/3 SPT phases /
't Hooft anomalies of a (1+1)d on-site Z/3 symmetry.  So per registration
we (a) state the matching demand IN THE DIMENSION THE MAP LANDS IN, and
(b) locate exactly why the 4d colour reading is blocked.

(a) is prose (NOTES.md): a nontrivial class in H^3(BZ/3;U(1)) obstructs a
symmetric trivially-gapped realization — any (1+1)d system on which
Gal(F_8/F_2) acts with this anomaly must be gapless or carry degenerate
vacua (anomaly-enforced non-triviality).

(b) computable bookkeeping, verified here from the 2-periodic resolution
(same engine as claim 4.1, trivial module Z, so the input is just the integers
(T - I) = 0 and Nrm = 3):

  H^n(C_3; Z) for n = 0..6  =  Z, 0, Z/3, 0, Z/3, 0, Z/3
  and hence (U(1) = Q/Z shift, H^n(-;U(1)) ~= H^{n+1}(-;Z) for finite groups)
  H^n(C_3; U(1)) for n = 1..5  =  Z/3, 0, Z/3, 0, Z/3.

  In particular the (3+1)d group-cohomology anomaly/SPT group for a 0-form
  Z/3 symmetry, H^4(BZ/3;U(1)) ~= H^5(BZ/3;Z), is ZERO: there is NO
  four-dimensional 0-form group-cohomology target for our class at all.
  Any 4d reading must therefore pass through the ONE-form classification
  for mu_3 = Z(SU(3)) — 4d Z_N 1-form 't Hooft anomalies are labelled by
  p in Z_N via the Pontryagin square of the background 2-form (Hsin-Lam-
  Seiberg 1812.04716), i.e. live on H^5(B^2 Z_3; U(1)), cohomology of the
  Eilenberg-MacLane space K(Z_3, 2), NOT of BZ_3.  The canonical map
  between the two settings (loop-space transgression) goes the WRONG way:
  looping gives H^{n+1}(B^2 A) -> H^n(BA), and it has no natural section.

VERDICT ENCODED HERE: BLOCKED for the 4d/colour form.  Missing ingredient:
a canonical (functorial in A) degree-raising map
H^3(BA; U(1)) -> H^5(B^2 A; U(1)) that de-transgresses our class, or an
independent derivation tying the degree-3 St-cohomology class to a
(1+1)d subsector of the geometry.  Neither exists in the present data;
constructing either is new input, not computation on what we have.
"""
from __future__ import annotations

import os
import sys

_PC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "spectral_core")
sys.path.insert(0, _PC)
sys.path.insert(0, os.path.join(_PC, "core"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp  # noqa: E402

from cert_anomaly_localisation import periodic_cohomology  # noqa: E402


def run():
    checks = {}
    T = sp.eye(1)  # trivial Z coefficients: T - I = 0, Nrm = 3
    H = periodic_cohomology(T, degmax=6)
    expect = [([], 1), ([], 0), ([3], 0), ([], 0), ([3], 0), ([], 0), ([3], 0)]
    checks["H_C3_Z_degrees_0_to_6"] = H == expect
    # U(1) shift: H^n(-;U(1)) ~= H^{n+1}(-;Z) for finite groups
    checks["H3_BZ3_U1_is_Z3_target_of_H4_2"] = H[4] == ([3], 0)
    checks["H4_BZ3_U1_is_ZERO_no_4d_0form_target"] = H[5] == ([], 0)
    checks["H1_BZ3_U1_is_Z3"] = H[2] == ([3], 0)
    return checks


def main():
    checks = run()
    print("=== inv4 / H4.3: matching bookkeeping; 4d colour form BLOCKED ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
