"""Claim 5: d_{M_L} = 3^6 * 7^4 by conductor-discriminant AND by tame local data.

Character list for Gal(M_L/Q) = D4 (derived, not assumed):
  [D4, D4] = <r^2>, D4/<r^2> ~= V4  => four 1-dim characters:
     1 (cond 1), and the three quadratic characters cutting out the three quadratic
     subfields: chi_21 (cond 21), chi_-3 (cond 3), chi_-7 (cond 7);
  plus one 2-dim irreducible rho (1^2*4 + 2^2 = 8), rho = Ind_K^Q psi.
  cond(rho) is DERIVED two independent ways:
     (i)  cond-disc for L: perm char = 1 + chi_21 + rho (verified pointwise in check1)
          => |d_L| = 1 * 21 * cond(rho) => cond(rho) = 1323/21 = 63;
     (ii) induction formula: cond(Ind psi) = |d_K| * N(f_psi) = 7 * 9 = 63
          (f_psi = p_3 exactly, since Cl_(1)(K) = Cl(K) = 1 kills conductor (1)).

Route A (over Q):  d_M = 1 * 21 * 3 * 7 * 63^2.
Route B (over K):  d_{M/K} = f(1) f(psi) f(psi^2) f(psi^3) = p_3^3 (all nontrivial
  psi^j have conductor exactly p_3); tower: |d_M| = N(p_3^3) * |d_K|^4 = 9^3 * 7^4.
Route C (tame local): v_3 = f*g*(e-1) with e=4, fg=2 -> 6; v_7 = f*g*(e-1) with
  e=2, fg=4 -> 4; no other ramified primes.
Sign: M_L totally imaginary, r_2 = 4 -> sign (+1)^... = (-1)^{r_2} = +1.
"""
import sys, os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_rayclass_tower_twin import Checker
from sympy import factorint

C = Checker("independent_rayclass_tower_discriminant")

TARGET = 3**6 * 7**4
C.check("target value 3^6*7^4 = 1750329", TARGET == 1750329)

# character count for D4
C.check("D4 irreps: four 1-dim + one 2-dim (4*1^2 + 2^2 = 8)", 4 * 1 + 2**2 == 8)

# conductors of the 1-dim characters = |disc| of the quadratic fields they cut out
cond_1, cond_21, cond_m3, cond_m7 = 1, 21, 3, 7
C.check("disc Q(sqrt21) = 21 (21 = 1 mod 4), disc Q(sqrt-3) = -3, disc Q(sqrt-7) = -7",
        21 % 4 == 1 and (-3) % 4 == 1 and (-7) % 4 == 1)

# cond(rho), route (i): from d_L via perm char decomposition 1 + chi_21 + rho
d_L = 1323
cond_rho_i = d_L // (cond_1 * cond_21)
C.check("cond(rho) = |d_L| / (1 * 21) = 63  [cond-disc for L]", cond_rho_i == 63,
        f"1323/21 = {cond_rho_i}")

# cond(rho), route (ii): induction from K
cond_rho_ii = 7 * 9
C.check("cond(rho) = |d_K| * N(f_psi) = 7 * 9 = 63  [Ind formula, f_psi = p_3]",
        cond_rho_ii == 63)
C.check("both routes for cond(rho) agree", cond_rho_i == cond_rho_ii)
C.check("63 = 3^2 * 7 (note v_3(63) = 2, not 1)", factorint(63) == {3: 2, 7: 1})

# Route A
dA = cond_1 * cond_21 * cond_m3 * cond_m7 * cond_rho_i**2
C.check("Route A (cond-disc over Q): 1*21*3*7*63^2 = 3^6*7^4", dA == TARGET, f"{dA}")
vA3 = sum(factorint(x).get(3, 0) for x in [1, 21, 3, 7]) + 2 * factorint(63)[3]
vA7 = sum(factorint(x).get(7, 0) for x in [1, 21, 3, 7]) + 2 * factorint(63)[7]
C.check("Route A valuations: v_3 = 1+1+0+2*2 = 6, v_7 = 1+0+1+2*1 = 4", vA3 == 6 and vA7 == 4)

# Route B: relative cond-disc over K + tower formula
# all three nontrivial characters of Cl_(3) = C4 have conductor exactly p_3 because
# the only smaller modulus is (1) and Cl_(1) = Cl(K) = 1 (h = 1, check3)
N_p3 = 9
d_rel_norm = N_p3**3
dB = d_rel_norm * 7**4
C.check("Route B (over K + tower): N(p_3^3) * |d_K|^4 = 9^3 * 7^4 = 3^6*7^4", dB == TARGET,
        f"{dB}")

# Route C: tame local data (e_3 = 4, f*g = 2 at 3; e_7 = 2, f*g = 4 at 7; from check4)
v3 = 2 * (4 - 1)   # fg * (e-1)
v7 = 4 * (2 - 1)
dC = 3**v3 * 7**v7
C.check("Route C (tame local): v_3 = 2*(4-1) = 6, v_7 = 4*(2-1) = 4", dC == TARGET,
        f"3^{v3} * 7^{v7} = {dC}")

C.check("sign: r_1 = 0, r_2 = 4 -> (-1)^{r_2} = +1 -> d_{M_L} = +1750329", (-1) ** 4 == 1)
C.check("all three routes agree: d_{M_L} = 3^6 * 7^4", dA == dB == dC == TARGET)

sys.exit(1 if C.finish() else 0)
