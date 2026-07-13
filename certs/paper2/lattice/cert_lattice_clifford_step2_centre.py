#!/usr/bin/env python3
"""the Clifford unit STEP 2 — centre of the even Clifford order via the 64x8 commutant
system, in the registered models:

  * ideal-lattice model: the STEP-0 Toeplitz Gram C;
  * investigation 1 basis: the three registered attachment Cartans J*C_att*J
    (rebuilt inline, det -3, even, sig (3,1));
  * three pseudorandom SL_4(Z) conjugates S^T C S (logged seeds).

Registered success gates per model:
  * Q-centre is 2-dimensional;
  * traceless generator has minimal polynomial u^2 + 3 after rational
    rescaling (i.e. Q-centre = Q(sqrt-3));
  * integral centre (saturated intersection with the Z-order, saturation
    certified by gcd of 2x2 minors = 1) contains a generator with minimal
    polynomial u^2 - u + 1  =>  maximal order Z[zeta_3].  disc = -3.
    (u^2 + 3 only, disc -12, = REFUTED.)
  * identical outputs across ALL models.

Also recorded: this instantiates the discriminant-algebra theorem for even
lattices (centre of the even Clifford order = the quadratic Z-order of
discriminant d(L); here d = -3 is fundamental, so the maximal Z[zeta_3]) --
see NOTES.md for the citation; the computation is an independent
verification, not an appeal to the theorem.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F

from lib_lattice_clifford import (CliffordOrder, toeplitz_gram, attachment_cartans,
                            centre_of_C0, det, signature_sym, mat_mul,
                            transpose, random_sl4, is_integer_mat)

checks = {}
SEEDS = [20260711, 20260712, 20260713]

K, C0gram = toeplitz_gram()

models = [("ideal-lattice(Toeplitz)", C0gram)]
for i, A in enumerate(attachment_cartans()):
    models.append((f"INV-1-attachment[{i}]", A))
for s in SEEDS:
    S = random_sl4(s)
    Cc = mat_mul(transpose(S), mat_mul(C0gram, S))
    assert is_integer_mat(Cc) and det(Cc) == -3
    models.append((f"SL4Z-conjugate[seed={s}]", Cc))
print(f"  [info] SL4(Z) conjugate seeds = {SEEDS}")

outputs = []
for name, G in models:
    cl = CliffordOrder(G)
    res = centre_of_C0(cl)
    out = (res.get("centre_dim"),
           res.get("rational_minpoly_u2_plus_3"),
           res.get("saturated"),
           res.get("disc"),
           res.get("omega_zeta6_witness") is not None)
    outputs.append(out)
    print(f"  [info] {name}: centre_dim={out[0]}, Q-centre=Q(sqrt-3): {out[1]}, "
          f"saturated: {out[2]}, disc={out[3]}, zeta6-witness: {out[4]}")
    checks[f"centre_dim_2[{name}]"] = res.get("centre_dim") == 2
    checks[f"rational_minpoly_u2_plus_3[{name}]"] = bool(
        res.get("rational_minpoly_u2_plus_3"))
    checks[f"w_sq_scalar[{name}]"] = bool(res.get("w_sq_scalar"))
    checks[f"integral_centre_saturated[{name}]"] = bool(res.get("saturated"))
    checks[f"u2_central[{name}]"] = bool(res.get("u2_central"))
    checks[f"centre_order_disc_minus3[{name}]"] = res.get("disc") == -3
    checks[f"omega_minpoly_u2_minus_u_plus_1_exists[{name}]"] = (
        res.get("omega_zeta6_witness") is not None)
    checks[f"MAXIMAL_Zzeta3[{name}]"] = bool(res.get("maximal_Zzeta3"))

checks["identical_outputs_across_models"] = len(set(outputs)) == 1
checks["output_is_maximal_Zzeta3"] = outputs[0] == (2, True, True, -3, True)

# display the ideal-lattice model's data explicitly
cl = CliffordOrder(C0gram)
res = centre_of_C0(cl)
mm, kk, omega = res["omega_zeta6_witness"]
print(f"  [info] ideal-lattice model: w^2 = {res['w_sq_value']} (scalar), "
      f"u2 = {res['u2']}, u2^2 = {res['alpha']} + {res['beta']} u2, "
      f"disc = {res['disc']}")
print(f"  [info] omega = {mm}*1 + {kk}*u2 satisfies omega^2 - omega + 1 = 0 "
      f"(zeta_6 generator; zeta_3 = omega - 1)")

print("=== cert_lattice_clifford_step2_centre: STEP 2 ===")
for k, v in checks.items():
    print(f"  [{'PASS' if v else 'FAIL'}] {k}")
ok = all(checks.values())
print(f"ALL_CHECKS_PASSED = {ok}")
raise SystemExit(0 if ok else 1)
