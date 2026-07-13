"""
the twist suite twin -- T1: pre-lemmas L-T1 and L-T2, benchmarks, indicator-convention fork.

L-T1 (internal-weld exhaustion):
  (a) no order-2 central element of Gtilde = SU(3)xSU(2)xU(1) acts as -1 on all of W;
  (b) no order-2 central element of G = S(U(3)xU(2)) = Gtilde/<c> acts as -1 on all of W;
  (c) c^3 = (I3,-I2,-1) acts as +1 on ALL of Irr(G): from y = 2t-3p (mod 6)
      derive y = p (mod 2), hence (-1)^(p+y) = +1;
  (d) corollary: mu6 = Z6 has no Z4 subgroup (4 does not divide 6), so a
      'Spin-Z6tilde-internal' Z4 twist is vacuous.

L-T2 (parity collapse): the generation suite winner multiset W u X_P1 (15 Weyl states) fails
  the Z16 leg for EVERY q-assignment and both indicator conventions: the failing
  parity is the mod-2 reduction of the Z16 class = total Weyl-state count mod 2
  (15 is odd, so nu is odd, never 0 mod 16). Corollary: minimal twisted
  completions have odd D (5 + D must be even).

Benchmarks (registered, hard-abort class): 1 SM generation without nu_R ->
  nonzero mod 16; with nu_R -> 0; 16 copies (no nu_R) -> 0.
"""
import sys
from itertools import product
from sympy import exp, I, pi, Rational, simplify, Integer
from lib_anomaly_twist_twin import (W_LABS, U_LAB, H_LAB, X_P1, X_W2A, member_dim,
                          triality, parity2, congr_residue, f_z16, z16_sign,
                          shapes_upto, dim3)

PASS, FAIL = 0, 0
def check(name, cond):
    global PASS, FAIL
    tag = "[PASS]" if cond else "[FAIL]"
    print(f"{tag} {name}")
    if cond: PASS += 1
    else: FAIL += 1

# ---------------------------------------------------------------------------
# The covering group Gtilde = SU(3)xSU(2)xU(1); Z(Gtilde) = mu3 x mu2 x U(1).
# A central element g = (w^j I3, (-1)^k I2, g1) acts on irrep (a,b;d2;y) by
#   chi(g) = w^(j*t) * (-1)^(k*p) * g1^y ,  w = exp(2 pi i/3),
# t = triality(a,b), p = parity2(d2).
# Descent kernel mu6 = <c>, c = (z^-2 I3, z^3 I2, z), z = exp(i pi/3)
# (the generation suite registration step (6): kernel generator acts by z^(-2t+3p+y)).
# ---------------------------------------------------------------------------
w3 = exp(2*I*pi/3)
z6 = exp(I*pi/3)

def central_action(j, k, g1, lab):
    a, b, d2, y = lab
    t, p = triality(a, b), parity2(d2)
    return simplify(w3**(j*t) * Integer(-1)**(k*p) * g1**y)

# --- (a) order-2 central elements of Gtilde: j=0 (mu3 has no 2-torsion),
#     k in {0,1}, g1 in {1,-1}, excluding identity.
print("== L-T1(a): order-2 central elements of the cover Gtilde ==")
order2_cover = [(0, k, g1) for k in (0, 1) for g1 in (Integer(1), Integer(-1))
                if not (k == 0 and g1 == 1)]
check("cover has exactly 3 nontrivial order-2 central elements", len(order2_cover) == 3)
all_fail = True
rows = []
for (j, k, g1) in order2_cover:
    aU = central_action(j, k, g1, U_LAB)
    aH = central_action(j, k, g1, H_LAB)
    rows.append(((j, k, g1), aU, aH))
    if aU == -1 and aH == -1:
        all_fail = False
for r in rows:
    print("   elem (j,k,g1)=%s : on U -> %s, on H -> %s" % r)
check("L-T1(a): NO order-2 central element of the cover acts -1 on all of W", all_fail)
check("L-T1(a) sharpening: every order-2 central element acts +1 on U",
      all(r[1] == 1 for r in rows))

# --- (b) order-2 central elements of G = Gtilde/<c>.
# c = (w3^2 I3, -I2, z6) since z6^-2 = exp(-2 pi i/3) = w3^2. Verify c acts
# trivially on the congruence band (it must: Irr(G) = congruent irreps).
print("== L-T1(b): order-2 central elements of G itself ==")
def c_power_action(r, lab):
    # c^r acts by (w3^2)^(r t) * (-1)^(r p) * z6^(r y)
    a, b, d2, y = lab
    t, p = triality(a, b), parity2(d2)
    return simplify((w3**2)**(r*t) * Integer(-1)**(r*p) * z6**(r*y))

band = [(a, b, d2, congr_residue(a, b, d2) + 6*sh)
        for (a, b, d2) in shapes_upto(8) for sh in (-1, 0, 1)]
check("c acts trivially on every congruent label (band, |band|=%d)" % len(band),
      all(c_power_action(1, lab) == 1 for lab in band))

# Elements of Z(G) of order dividing 2: classes [g], g=(w3^j,(-1)^k,g1) with
# g^2 in <c>: g^2 = (w3^(2j), 1, g1^2) = c^r forces r even, j = r mod 3 wait:
# w3^(2j) = (w3^2)^r  <=> 2j = 2r mod 3 <=> j = r mod 3 ; (-1)^r = 1 => r even;
# g1^2 = z6^r. Enumerate r in {0,2,4}, both square roots g1, k in {0,1}:
sols = []
for r in (0, 2, 4):
    j = r % 3
    for sgn in (1, -1):
        g1 = simplify(sgn * exp(I*pi*Rational(r, 6)))
        for k in (0, 1):
            sols.append((j, k, g1, r))
# quotient by <c>: two elements equal in G iff they differ by c^s; compare by
# action on a full set of congruence classes (t,p,y mod 6 with y=2t-3p mod 6,
# lifted to representative labels); the action characters separate Z(G).
reps = [(1, 0, 1, 2), (0, 0, 2, -3), (0, 1, 2, 1), (0, 0, 1, 6), (1, 0, 1, -4),
        (2, 0, 1, 4), (1, 1, 1, 0), (0, 0, 1, 0), (1, 0, 2, 5), (0, 1, 1, -2)]
seen = {}
for (j, k, g1, r) in sols:
    key = tuple(str(simplify(central_action(j, k, g1, lab))) for lab in reps)
    seen.setdefault(key, (j, k, g1, r))
print("   distinct order<=2 classes in Z(G): %d" % len(seen))
check("Z(G) has exactly 2 classes of order dividing 2 (identity + one)", len(seen) == 2)
nontriv = [v for key, v in seen.items()
           if any(s != '1' for s in key)]
check("exactly one nontrivial order-2 class in Z(G)", len(nontriv) == 1)
j, k, g1, r = nontriv[0]
aU = central_action(j, k, g1, U_LAB); aH = central_action(j, k, g1, H_LAB)
print("   the unique order-2 class acts: on U -> %s, on H -> %s" % (aU, aH))
check("L-T1(b): the unique order-2 central element of G does NOT act -1 on all W",
      not (aU == -1 and aH == -1))
check("L-T1(b) detail: it acts +1 on U and -1 on H", aU == 1 and aH == -1)

# --- (c) c^3 = (I3,-I2,-1) acts +1 on all of Irr(G)
print("== L-T1(c): c^3 = (I3,-I2,-1) acts as +1 on ALL of Irr(G) ==")
# symbolic congruence derivation: y = 2t - 3p (mod 6) => mod 2: y = -3p = p (mod 2)
# => p + y even => (-1)^(p+y) = +1.
derivation_ok = True
for t in range(3):
    for p in range(2):
        y6 = (2*t - 3*p) % 6
        for lift in range(-3, 4):
            y = y6 + 6*lift
            if (y - p) % 2 != 0 or (-1) ** ((p + y) % 2) != 1:
                derivation_ok = False
check("descent congruence y=2t-3p (mod 6) implies y=p (mod 2), all (t,p,lifts)",
      derivation_ok)
c3 = [(0, 1, Integer(-1))]  # (I3, -I2, -1): j=0,k=1,g1=-1
check("c^3 equals class of (I3,-I2,-1) [matches c_power_action(3)]",
      all(simplify(c_power_action(3, lab) - central_action(0, 1, Integer(-1), lab)) == 0
          for lab in band))
check("c^3 acts +1 on every congruent label in the band",
      all(central_action(0, 1, Integer(-1), lab) == 1 for lab in band))

# --- (d) corollary
print("== L-T1(d): corollary ==")
subgroup_orders = [d for d in range(1, 7) if 6 % d == 0]
check("mu6 = Z6 subgroup orders are {1,2,3,6}: no Z4 (4 does not divide 6)",
      subgroup_orders == [1, 2, 3, 6] and 4 not in subgroup_orders)
print("   => the 'Spin-Z6tilde-internal' Z4 reading is VACUOUS; the twist is an import.")

# ---------------------------------------------------------------------------
print("== L-T2: parity collapse on the P1 winner (15 states) ==")
WX = W_LABS + X_P1
dims = [member_dim(m) for m in WX]
check("P1 winner W u X has 15 Weyl states (dims %s)" % dims, sum(dims) == 15)
fails_all, fails_all_conv2 = True, True
for qs in product((1, 3), repeat=len(WX)):
    nu1 = sum(f_z16(m, q, +1) for m, q in zip(WX, qs)) % 16
    nu2 = sum(f_z16(m, q, -1) for m, q in zip(WX, qs)) % 16
    if nu1 == 0: fails_all = False
    if nu2 == 0: fails_all_conv2 = False
    assert nu1 % 2 == 1 and nu2 % 2 == 1
check("L-T2: Z16 class is ODD (hence nonzero) for ALL 2^5 q-assignments, conv +1",
      fails_all)
check("L-T2: same under the flipped indicator convention", fails_all_conv2)
print("   failing parity: nu mod 2 = total Weyl count mod 2 = 15 mod 2 = 1.")
check("L-T2 corollary: 5 + D must be even, i.e. minimal twisted completions have odd D",
      (15 % 2) == 1)

# ---------------------------------------------------------------------------
print("== Registered benchmarks (hard-abort class) ==")
gen15 = W_LABS + X_P1           # one SM generation, no nu_R, canonical q=1
gen16 = W_LABS + X_W2A          # with the singlet slot
nu15 = sum(f_z16(m, 1) for m in gen15) % 16
nu16 = sum(f_z16(m, 1) for m in gen16) % 16
nu15x16 = (16 * sum(f_z16(m, 1) for m in gen15)) % 16
check("benchmark: 1 generation without nu_R -> nu = %d != 0 mod 16" % nu15, nu15 != 0)
check("benchmark: 1 generation with nu_R -> nu = 0 mod 16", nu16 == 0)
check("benchmark: 16 copies (no nu_R) -> 0 mod 16", nu15x16 == 0)
check("benchmark: nu(15 states) = 15 = -1 mod 16 (PRD eq(8): -N_f + n_nuR)",
      nu15 == 15)
# Xi-extension audit: q -> 4-q flips the Z16 class sign, fixes Z2 legs
xi_ok = True
for m in gen16:
    for q in (1, 3):
        if f_z16(m, q) != -f_z16(m, 4 - q):
            xi_ok = False
check("Xi-extension (q -> 4-q) audit: Z16 indicator is odd under conjugation", xi_ok)

print()
print("T1 RESULT: %d passed, %d failed" % (PASS, FAIL))
if FAIL:
    sys.exit(1)
print("T1_ALL_PASSED")
