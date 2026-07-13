#!/usr/bin/env python3
"""The legacy 20x16 integral cap-gauge matrix G_Z and cokernel-order helpers.

G_Z is transcribed directly from the human-readable cap-row table of the old
draft's Definition 4.1 (rows c0..c19, columns x0..x15), NOT from any bundled
JSON.  It presents the legacy hand reduction of the cap complex; the intrinsic
H^1 presentation (20x16 relation matrix in the ker(d1) basis) is unimodularly
equivalent to it up to the documented Z/6-vs-Z/3 refinement (the weak Z/2
lives in the spin cover, not in the Steinberg lattice; see cert_3_4 and
cert_5_4).  Shared by cert_5_4, cert_7_1 and the adversarial v8 twin.
"""
from __future__ import annotations

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

ROWS = {
    0:  {0: -1, 12: 2},
    1:  {1: -1, 12: -2},
    2:  {2: -1},
    3:  {3: -1},
    4:  {0: -1, 15: 4},
    5:  {1: -1, 15: -2},
    6:  {2: -1, 15: 1},
    7:  {3: -1, 15: -2},
    8:  {4: -1, 12: -2},
    9:  {5: -1, 12: 1},
    10: {6: -1, 15: 1},
    11: {7: -1, 15: -2},
    12: {8: -1, 15: -2},
    13: {8: -1, 15: 1},
    14: {9: -1, 15: -2},
    15: {11: -1, 15: -2},
    16: {10: -1, 15: 4},
    17: {11: -1, 15: 1},
    18: {13: -2, 14: -1},
    19: {13: 1, 14: -1},
}

NCAP, NDOM = 20, 16

G_Z = sp.zeros(NCAP, NDOM)
for _i, _row in ROWS.items():
    for _j, _coeff in _row.items():
        G_Z[_i, _j] = _coeff

# legacy alias used by the adversarial twins
G = G_Z


def lattice_covolume(M):
    """Product of nonzero invariant factors of M (covolume of its column
    lattice inside the Q-span it generates)."""
    S = smith_normal_form(sp.Matrix(M), domain=sp.ZZ)
    fac = [abs(int(S[i, i])) for i in range(min(S.rows, S.cols)) if S[i, i] != 0]
    prod = 1
    for f in fac:
        prod *= f
    return prod, len(fac)


def order_in_cokernel(Gm, vec):
    """Order of [vec] in Z^m / im_Z(Gm); None if vec adds a free direction."""
    Gm = sp.Matrix(Gm)
    v = sp.Matrix(vec)
    aug = Gm.row_join(v)
    if aug.rank() != Gm.rank():
        return None
    covG, kG = lattice_covolume(Gm)
    covA, kA = lattice_covolume(aug)
    assert kA == kG
    return covG // covA
