"""the gate suite step 6 — the character identity: Frobenius comparison at split p < 10^3.

Registration (status board the gate suite, binding): "identify the character by Frobenius
comparison at split primes p < 10^3 (Deuring: a_p(E) = phi(p) + phibar(p))
against the tower unit psi tables (../certs/paper2/rayclass/ap_table.json is allowed
input)".

Conventions (documented orbits, matching the tower unit exactly):
  * O = Z[omega], omega = (1+sqrt(-7))/2, N(x + y omega) = x^2 + xy + 2y^2;
  * F_9 = O/3 = F_3[w]/(w^2 - w - 1); g = omega generates F_9^x (order 8);
  * psi = i^dlog_g on F_9^x (the tower unit's conductor-(3) quartic ray class character);
    psi(-1) = i^4 = 1, so psi is generator-sign-independent and factors
    through Cl_(3) = F_9^x/{+-1} iso C4 (faithfully);
  * chi/chibar bit: pi vs pibar (the B-sign of 4p = A^2 + 7B^2) swaps psi
    with psibar; all reported quantities are checked invariant under it;
  * Deuring normalization: THE generator pi of a split p with
    pi + pibar = a_p(E) (point-counted!) satisfies pi = A/2 = 4A mod
    sqrt(-7), i.e. a_p(E) mod 7 in {1,2,4} (squares).  This SIGN LAW is a
    checked output, not an input: exactly one of +-A is a QR mod 7
    (since -1 is a nonsquare mod 7), and point counting must pick the QR
    branch at every split prime for the Grossencharacter normalization of
    the CM curve X_0(49) to hold.

Checks per split prime p < 10^3, p coprime to 21 (aggregated):
  (C1) 4p = A^2 + 7B^2 has a solution, unique up to signs; |a_p(E)| = |A|;
       sign law a_p(E) mod 7 in {1,2,4}.
  (C2) table match: psi(pi) + psi(pibar) == ap_table.json[p] (the tower unit's theta_psi
       coefficient), pi = (a_p + B sqrt(-7))/2 the DEURING-normalized
       generator; also equal to an independent inline recompute.
  (C3) mod-3 congruence a_p^the tower unit == a_p(E)^2 + p (mod 3)  [psi is congruent to
       the square map under either embedding F_9 -> Z[i]/3; trace kills the
       embedding choice].
  (C4) k_p: the common degree of the irreducible factors of q mod p (all
       degrees equal; valid Frobenius data since p coprime to disc q =
       -3^9 7^6) equals the exact order of psi(pi) in mu_4 = the order of
       the ray class [pi] in Cl_(3): the tower unit's psi READ OFF E's own 3-division
       polynomial.
  (C5) C8-refinement (full K(E[3]), beyond M_L): 3 | #E(F_p) iff
       dlog_g(pi mod 3) == 0 (i.e. pi == +1 mod 3, not merely +-1); and
       in that case 9 | #E(F_p), p == 1 mod 3, q splits into linear factors
       mod p, and every root x_i has psi2sq(x_i) a square mod p (the full
       E[3] is F_p-rational).
  Coverage: the split Frobenii hit all 8 classes of (O/3)^x and hence all
  4 classes of Cl_(3) — the character is identified on the whole group, not
  on a subset.
  Inert primes: a_p(E) = 0 (Deuring supersingular clause), matching
  ap_table's a_p = 0.
"""
import json
import math
import os
from sympy import primerange, Poly, symbols, GF, Integer

w = symbols('w')
checks = {}

# ---------------------------------------------------------------- E and a_p
def ap_count(p):
    if p == 2:
        cnt = 1
        for X in range(2):
            for Y in range(2):
                if (Y*Y + X*Y - (X**3 - X**2 - 2*X - 1)) % 2 == 0:
                    cnt += 1
        return 2 + 1 - cnt
    s = 0
    for X in range(p):
        D_ = (4*X**3 - 3*X**2 - 8*X - 4) % p
        if D_ == 0:
            continue
        s += 1 if pow(D_, (p - 1)//2, p) == 1 else -1
    return -s

# ------------------------------------------------------------- F_9 machinery
def mul(u, v):
    a, b = u; c, d = v
    return ((a*c + b*d) % 3, (a*d + b*c + b*d) % 3)
gw = (0, 1)                                   # omega
powers = [(1, 0)]
for _ in range(7):
    powers.append(mul(powers[-1], gw))
DLOG = {powers[k]: k for k in range(8)}
checks["dlog_table_complete_order8"] = (len(DLOG) == 8 and powers[4] == (2, 0))

I4 = [(1, 0), (0, 1), (-1, 0), (0, -1)]       # i^k as (re, im), exact

def psi_val(xx, yy):
    """psi(x + y omega) = i^dlog, exact Gaussian pair; KeyError if not unit."""
    return DLOG[(xx % 3, yy % 3)]

# --------------------------------------------------------- quadratic form rep
def rep_4p(p):
    """all (A, B), A,B != 0 allowed sign, 4p = A^2 + 7 B^2; isqrt only."""
    sols = []
    Bmax = math.isqrt(4*p//7)
    for B in range(-Bmax, Bmax + 1):
        rem = 4*p - 7*B*B
        if rem < 0:
            continue
        A = math.isqrt(rem)
        if A*A == rem:
            for sA in {A, -A}:
                sols.append((sA, B))
    return sorted(set(sols))

def kron_m7(p):
    if p == 2:
        return 1 if (-7) % 8 == 1 else -1
    e = pow((-7) % p, (p - 1)//2, p)
    return 1 if e == 1 else -1

# --------------------------------------------------------------- the tower unit table
B8 = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                  "..", "..", "lib", "data",
                  "ap_table.json")
with open(B8) as fh:
    ap_b8 = {int(k): v for k, v in json.load(fh).items()}

# --------------------------------------------------------------------- sweep
qpoly = Poly(w**4 - 3*w**3 - 36*w**2 - 108*w - 27, w)

primes = [p for p in primerange(2, 1000) if p % 3 != 0 and p % 7 != 0]
split_primes, inert_primes = [], []
c1_unique, c1_mag, c1_sign = True, True, True
c2_table, c2_recompute, c2_trace_inv = True, True, True
c3_cong = True
c4_equal_degs, c4_order = True, True
c5_iff, c5_full = True, True
inert_ok = True
dlog_seen = set()

for p in primes:
    a_p = ap_count(p)
    sols = rep_4p(p)
    if kron_m7(p) == -1:
        inert_primes.append(p)
        inert_ok = inert_ok and (a_p == 0) and (sols == []) and (ap_b8[p] == 0)
        continue
    split_primes.append(p)
    # (C1) representation exists, unique up to signs, magnitude, sign law
    c1_unique = c1_unique and (len(sols) == 4) and \
        (len({abs(A) for A, B in sols}) == 1) and \
        (len({abs(B) for A, B in sols}) == 1)
    A0 = abs(sols[0][0]); B0 = abs(sols[0][1])
    c1_mag = c1_mag and (abs(a_p) == A0) and (4*p == a_p*a_p + 7*B0*B0)
    c1_sign = c1_sign and (a_p % 7 in (1, 2, 4)) and ((-a_p) % 7 not in (1, 2, 4))
    # Deuring pi = (a_p + B sqrt(-7))/2 = x + y omega: y = B, x = (a_p - B)/2
    # (both B-signs = pi, pibar: the chi/chibar orbit)
    vals = []
    for B in (B0, -B0):
        xx = (a_p - B)//2
        assert (a_p - B) % 2 == 0 and xx*xx + xx*B + 2*B*B == p
        vals.append(psi_val(xx, B))
    d1, d2 = vals
    dlog_seen.add(d1); dlog_seen.add(d2)
    # conjugation consistency: dlog(pibar) = 3*dlog(pi) mod 8 (Frobenius x->x^3)
    c2_trace_inv = c2_trace_inv and ((3*d1 - d2) % 8 == 0 or (3*d2 - d1) % 8 == 0)
    # a_p^psi = i^d1 + i^d2, exact: real part must carry all of it
    re_ = I4[d1 % 4][0] + I4[d2 % 4][0]
    im_ = I4[d1 % 4][1] + I4[d2 % 4][1]
    c2_recompute = c2_recompute and (im_ == 0)
    apsi = re_
    # (C2) table match
    c2_table = c2_table and (ap_b8[p] == apsi)
    # (C3) congruence
    c3_cong = c3_cong and ((apsi - (a_p*a_p + p)) % 3 == 0)
    # (C4) factor q mod p
    degs = sorted(Poly(qpoly.as_expr(), w, domain=GF(p)).factor_list()[1],
                  key=lambda t_: Poly(t_[0], w).degree())
    dlist = [Poly(f_, w).degree() for f_, _ in degs]
    c4_equal_degs = c4_equal_degs and (len(set(dlist)) == 1) and \
        (sum(Poly(f_, w).degree()*m for f_, m in degs) == 4)
    k_p = dlist[0]
    # order of psi(pi) in mu_4 = order of dlog mod 4 in Z/4
    o = 1
    while (d1*o) % 4 != 0:
        o += 1
    c4_order = c4_order and (k_p == o) and (o == [1, 4, 2, 4][d1 % 4])
    # (C5) C8-refinement
    nE = p + 1 - a_p
    c5_iff = c5_iff and ((nE % 3 == 0) == (d1 % 8 == 0) == (d2 % 8 == 0))
    if nE % 3 == 0:
        full = (nE % 9 == 0) and (p % 3 == 1) and (set(dlist) == {1})
        # all roots of q mod p have psi2sq(x_i) = QR mod p (x_i = root/3)
        inv3 = pow(3, p - 2, p)
        for f_, _ in degs:
            cs = Poly(f_, w).all_coeffs()
            root = (-cs[1]*pow(cs[0], p - 2, p)) % p
            x0 = (root*inv3) % p
            Dv = (4*x0**3 - 3*x0**2 - 8*x0 - 4) % p
            full = full and (Dv != 0) and (pow(Dv, (p - 1)//2, p) == 1)
        c5_full = c5_full and full
checks["split_count_positive"] = (len(split_primes) > 0)
print(f"# split primes p<1000 coprime to 21: {len(split_primes)}; "
      f"inert: {len(inert_primes)}")

checks["C1_representation_unique_up_to_signs"] = c1_unique
checks["C1_deuring_magnitude_ap_eq_A"] = c1_mag
checks["C1_deuring_sign_law_ap_QR_mod7"] = c1_sign
checks["C2_psi_matches_B8_table_every_split_p"] = c2_table
checks["C2_trace_integral_and_conj_orbit"] = (c2_recompute and c2_trace_inv)
checks["C3_congruence_apB8_eq_apE_sq_plus_p_mod3"] = c3_cong
checks["C4_qmodp_equal_factor_degrees"] = c4_equal_degs
checks["C4_kp_equals_order_of_psi_pi"] = c4_order
checks["C5_3_divides_nE_iff_pi_is_1_mod3"] = c5_iff
checks["C5_full_E3_rational_when_9_divides"] = c5_full
checks["inert_ap_zero_and_table_zero"] = inert_ok
checks["coverage_all_8_classes_of_O3_units"] = (dlog_seen == set(range(8)))
checks["coverage_all_4_ray_classes"] = ({d % 4 for d in dlog_seen} == set(range(4)))

# character identified:
print("# character identity: psi_E := psi o (CM action) on Gal(K(E[3])/K)")
print("#   = inflation of B8's ray class character psi of Cl_(3) (up to the")
print("#   single chi/chibar convention bit), certified at all split p<10^3.")

ok = True
for name, val in checks.items():
    print(f"[{'PASS' if val else 'FAIL'}] {name}")
    ok = ok and bool(val)
print("ALL_CHECKS_PASSED" if ok else "SOME_CHECKS_FAILED")
raise SystemExit(0 if ok else 1)
