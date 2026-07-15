#!/usr/bin/env python3
"""the Stark suite / D4 — Step 13: SECOND FROZEN ENUMERATION (period-side currency).

Registered spec (the Stark suite, D4): "generators: log of the four lambda-conjugates, log
of the named fundamental-unit candidates, L'(0,psi), Omega(49a1), the
Gamma(k/7)-quotient, pi, log 2, log 3, log 7; caps +-2 each; same windows".

FROZEN TRANSCRIPTION (committed here; NOTES.md records the reading):
  * "log" = real logarithm of the absolute value at the Salem embedding;
  * log of the four lambda-conjugates: {log lambda, -log lambda, log|w| = 0,
    log|wbar| = 0}: the zero entries are DEGENERATE as multiplicative
    generators and are dropped (recorded); -log lambda is redundant under the
    symmetric caps; the slot contributes  log lambda;
  * named fundamental-unit candidates {lambda, 1+lambda, 1+w} (D1):
    log lambda (duplicate), log(1+lambda), log|1+w| (NEGATIVE real; words with
    odd exponent on it are negative and fall outside the positive windows);
  * L'(0,psi): NOTE -- proven EQUAL to log lambda (steps 11-12), so as a VALUE
    it duplicates the log-lambda generator; both are enumerated as registered
    (their exponents collapse into a single [-4,4] slot by dedup-by-value);
  * generator list (10 slots, 9 distinct values):
      g1 = log lambda, g2 = log(1+lambda), g3 = log|1+w|, g4 = L'(0,psi) = g1,
      g5 = Omega(49a1), g6 = GammaQuotient(7), g7 = pi, g8 = log2, g9 = log3,
      g10 = log7;
  * words = prod g_i^{e_i}, e_i in [-2,2]; windows CLOSED [1,10^3], [10,100],
    [25,45]; dedup by value (stability-checked at two precisions).
"""
import os
import sys, math, json
from bisect import bisect_left, bisect_right
import mpmath as mp

CHECKS = []
def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")

mp.mp.dps = 50
lam = mp.findroot(lambda v: v**4 - v**3 - 3*v**2 - v + 1, mp.mpf('2.369205'))
z = lam + 1/lam
abs1pw = mp.sqrt(3 - z)              # |1+w| = sqrt(3-z), exact identity (step 1)
lside = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "stark_lside.json")))
Lp = mp.mpf(lside["Lprime_psi"])
# Omega and the Gamma-quotient recomputed as in step 9 (frozen constants)
QG = (mp.gamma(mp.mpf(1)/7)*mp.gamma(mp.mpf(2)/7)*mp.gamma(mp.mpf(4)/7) /
      (mp.gamma(mp.mpf(3)/7)*mp.gamma(mp.mpf(5)/7)*mp.gamma(mp.mpf(6)/7)))
Omega = mp.sqrt(2*mp.pi) * mp.mpf(7)**mp.mpf('-0.75') * mp.sqrt(QG)

check("L'(0,psi) = log(lambda) to 45+ digits (steps 10-12): the two registered "
      "generator slots carry ONE value (recorded)", abs(Lp - mp.log(lam)) < mp.mpf(10)**(-45))
check("|1+w| = sqrt(3-z) = sqrt(1/eps) (exact unit identity, step 1)",
      abs(abs1pw**2 - 2/(5 + mp.sqrt(21))) < mp.mpf(10)**(-45))

GENS = [mp.log(lam), mp.log(1 + lam), mp.log(abs1pw), Lp, Omega, QG, mp.pi,
        mp.log(2), mp.log(3), mp.log(7)]
NAMES = ["log_lam", "log_1plam", "log_abs1pw", "Lprime", "Omega", "QGamma",
         "pi", "log2", "log3", "log7"]
print("   FROZEN CONSTANTS (50 digits):")
for n, g in zip(NAMES, GENS):
    print(f"     {n:11s} = {mp.nstr(g, 40)}")
neg = [g < 0 for g in GENS]
check("exactly one negative generator (log|1+w|)", sum(neg) == 1 and neg[2])

# collapse the duplicate pair (g1, g4) into a single exponent s in [-4,4]
# with multiplicity irrelevant to the distinct-value count
loglam_f = float(mp.log(lam))
logs_f = [float(mp.log(abs(g))) for g in GENS]
# half A: slots (s, e2, e3) ; half B: (e5, e6, e7, e8, e9, e10)
A = []
for s in range(-4, 5):
    for e2 in range(-2, 3):
        for e3 in range(-2, 3):
            A.append((s*loglam_f + e2*logs_f[1] + e3*logs_f[2], e3 % 2, (s, e2, e3)))
B = []
for e5 in range(-2, 3):
    for e6 in range(-2, 3):
        for e7 in range(-2, 3):
            for e8 in range(-2, 3):
                for e9 in range(-2, 3):
                    for e10 in range(-2, 3):
                        B.append((e5*logs_f[4] + e6*logs_f[5] + e7*logs_f[6]
                                  + e8*logs_f[7] + e9*logs_f[8] + e10*logs_f[9],
                                  (e5, e6, e7, e8, e9, e10)))
B.sort(key=lambda t: t[0])
Bvals = [t[0] for t in B]
check(f"exponent classes: {len(A)} x {len(B)} = {len(A)*len(B)} = 9*5^8 "
      "(duplicate slot collapsed)", len(A)*len(B) == 9 * 5**8)

LO, HI = 0.0, math.log(1000.0)
MARGIN = 1e-9
EXPECTED_COUNTS = {"1_1000": 906286, "10_100": 315706, "25_45": 80358}
hits = []       # (logvalue_float, class tuple)
for av, parity, akey in A:
    if parity == 1:
        continue     # negative word
    lo_i = bisect_left(Bvals, LO - av - MARGIN)
    hi_i = bisect_right(Bvals, HI - av + MARGIN)
    for j in range(lo_i, hi_i):
        hits.append((av + Bvals[j], akey + B[j][1]))
print(f"   raw window-[1,1000] candidates (sign +): {len(hits)}")

# distinct-value count with collision resolution at high precision
hits.sort(key=lambda t: t[0])
logs_hp = [mp.log(abs(g)) for g in GENS]
def hp_value(cls):
    s, e2, e3, e5, e6, e7, e8, e9, e10 = cls
    return (s*logs_hp[0] + e2*logs_hp[1] + e3*logs_hp[2] + e5*logs_hp[4]
            + e6*logs_hp[5] + e7*logs_hp[6] + e8*logs_hp[7] + e9*logs_hp[8]
            + e10*logs_hp[9])
# scan for float-level near-collisions and boundary-risk values
collisions = 0
exact_dups = 0
distinct = 0
i = 0
n = len(hits)
boundaries_log = [0.0, math.log(10), math.log(25), math.log(45), math.log(100),
                  math.log(1000)]
boundary_risk = []
counts = {"1_1000": 0, "10_100": 0, "25_45": 0}
prev_hp = None
group = []
def flush(group):
    """resolve a group of float-close values exactly; return #distinct reps"""
    global exact_dups
    if len(group) == 1:
        return [group[0][0]]
    vals = [(hp_value(c), c) for _, c in group]
    vals.sort(key=lambda t: t[0])
    reps = [vals[0][0]]
    for k in range(1, len(vals)):
        if abs(vals[k][0] - reps[-1]) > mp.mpf(10)**(-40):
            reps.append(vals[k][0])
        else:
            exact_dups += 1
    return [float(r) for r in reps]
while i < n:
    j = i + 1
    while j < n and hits[j][0] - hits[j-1][0] < 1e-9:
        j += 1
    reps = flush(hits[i:j])
    if j - i > 1:
        collisions += (j - i) - len(reps)
    for lv in reps:
        # boundary safety
        for b in boundaries_log:
            if abs(lv - b) < 1e-9:
                boundary_risk.append(lv)
        if LO <= lv <= HI:
            counts["1_1000"] += 1
        if math.log(10) <= lv <= math.log(100):
            counts["10_100"] += 1
        if math.log(25) <= lv <= math.log(45):
            counts["25_45"] += 1
    distinct += len(reps)
    i = j
print(f"   distinct values in [1,1000]: {counts['1_1000']} "
      f"(exact-duplicate collapses: {exact_dups})")
print(f"   counts: [1,1000] -> {counts['1_1000']}, [10,100] -> {counts['10_100']}, "
      f"[25,45] -> {counts['25_45']}")
check("no value within 1e-9 (log) of a window endpoint EXCEPT the trivial word "
      "1 = empty product (exactly on the closed [1,1000] endpoint, included -- "
      f"same as enum 1); risk list = {boundary_risk[:5]}",
      boundary_risk == [0.0])
check("second-enumeration frozen count contract (the period-side null constants): "
      f"{counts['1_1000']} / {counts['10_100']} / {counts['25_45']}",
      counts == EXPECTED_COUNTS)

# nearest word to 17+12sqrt2 among the window-[25,45] values (record only)
T1_log = float(mp.log(17 + 12*mp.sqrt(2)))
best = min((abs(h[0] - T1_log), h) for h in hits)
print(f"   nearest period-side word to 17+12sqrt2: rel log-distance "
      f"{best[0]:.6e} (class {best[1][1]})")
print("   [INFO] nearest-word distance is a recorded period-side diagnostic; "
      "the D5 route, not this enumeration, governs the no-match exclusion.")

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "enum2_constants.json"), "w") as fh:
    json.dump({"generators": {n: mp.nstr(g, 45) for n, g in zip(NAMES, GENS)},
               "counts": counts, "nearest_T1_logdist": best[0],
               "exact_duplicate_collapses": exact_dups}, fh, indent=1)
print("   [saved enum2_constants.json]")

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
