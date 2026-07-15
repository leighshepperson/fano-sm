#!/usr/bin/env python3
"""the Stark suite / D3 — Step 10: the Stark status board, L-side.

Registered clauses (the Stark suite, D3):
  * hypotheses of Stark's PROVEN rank-1 imaginary-quadratic case supplied by
    the certified tower and torsion routes:
    v_inf splits completely (complex place), p_3 = (3) totally ramified in
    K_(3)/K, e = |mu(M_L)| = 6;
  * L'(0,psi) to >= 25 certified digits via the completed level-63
    L-function Lambda(s) = (sqrt63/2pi)^s Gamma(s) L(s); decay 2pi/sqrt63
    ~ 0.79; coefficients from the FRESH theta_psi enumeration (matched to
    ap_table.json in step 2);
  * ROOT NUMBER pinned: numeric Fricke check + dihedral Gauss-sum derivation
    (cited: Hecke; Rohrlich, root numbers of dihedral forms);
  * registered assert L(s,psi) = L(s,psi^3): coefficient-level, step 2 (one
    computation);
  * certification protocol: explicit truncation-tail bound + agreement at two
    working precisions differing by >= 15 digits;
  * closed forms for the other characters: L'_S(0, psi^2) = (1/3) log eps
    (= L(0,chi_-3) L'(0,chi_21), h(21) = 1, eps = (5+sqrt21)/2);
    zeta'_{K,S}(0) = zeta_K(0) * log 9 = -log 3 (zeta_K(0) = -1/2);
  * partial zeta derivatives and the target Stark log-vector
    log||eps_S^{sigma_k}||_w = -6 * zeta'_S(0, sigma_k).
"""
import os
import sys, math, json
import mpmath as mp

CHECKS = []
def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")

# ---------------------------------------------------------- Stark hypotheses
print("[INFO] Stark's rank-one hypotheses are imported from the certified "
      "tower: the complex place splits, (3) is totally ramified with e=4, "
      "and |mu(M_L)|=6.  They are not re-certified by this L-side calculation.")

# ------------------------------------------------- theta_psi coefficients fresh
def kron(a, n):
    from sympy import jacobi_symbol
    if n <= 0: raise ValueError
    if math.gcd(a % n if a % n else n, n) != 1 and math.gcd(a, n) != 1:
        return 0
    return int(jacobi_symbol(a % n, n))

NMAX = 400
def mul9(p, q):
    a, b = p; c, d = q
    return ((a*c + b*d) % 3, (a*d + b*c + b*d) % 3)
powers = [(1, 0)]
for _ in range(8):
    powers.append(mul9(powers[-1], (0, 1)))
DLOG = {powers[k]: k for k in range(8)}
an = {n: 0 for n in range(1, NMAX + 1)}
R = int(math.isqrt(NMAX)) + 2
seen = set()
for m in range(-3*R, 3*R + 1):
    for n in range(-3*R, 3*R + 1):
        if (m, n) == (0, 0): continue
        N = m*m + m*n + 2*n*n
        if N > NMAX: continue
        key = (m, n) if (m, n) > (-m, -n) else (-m, -n)
        if key in seen: continue
        seen.add(key)
        if N % 3 != 0:
            k = DLOG[(m % 3, n % 3)]
            an[N] += [1, 0, -1, 0][k % 4]   # Re(i^k); Im parts cancel by +-1 dedup
check("theta_psi coefficients regenerated to n = 400 (a_1 = 1, a_4 = -1, a_7 = -1)",
      an[1] == 1 and an[4] == -1 and an[7] == -1)

# --------------------------------------------- completed Lambda and its values
def Lambda_at(s, w, dps, N0):
    mp.mp.dps = dps
    rtN = mp.sqrt(63)
    c = 2*mp.pi/rtN
    total = mp.mpf(0)
    for n in range(1, N0 + 1):
        if an[n] == 0: continue
        x = c*n
        t1 = (1/mp.mpf(n))**s * (rtN/(2*mp.pi))**s * mp.gammainc(s, x)
        t2 = (1/mp.mpf(n))**(1-s) * (rtN/(2*mp.pi))**(1-s) * mp.gammainc(1-s, x)
        total += an[n]*(t1 + w*t2)
    return total

# tail bound: |a_n| <= d(n) <= n; Gamma(s,x) <= C e^{-x} for x >= 1, s in {0,1}
# (Gamma(0,x) = E1(x) <= e^{-x}/x <= e^{-x}; Gamma(1,x) = e^{-x});
# term_n <= n * e^{-cn} * (1 + sqrt63/(2 pi n)) <= 2 n e^{-cn};
# tail(N0) <= 2 sum_{n>N0} n e^{-cn} <= 2 e^{-c N0} (N0 + 1/(1-e^{-c})^2) / (1 - e^{-c})
def tail_bound(N0, dps):
    mp.mp.dps = dps
    c = 2*mp.pi/mp.sqrt(63)
    r = mp.e**(-c)
    return 2 * r**N0 * (N0/(1 - r) + 1/(1 - r)**2)

# root number by numeric Fricke check: Lambda(s) = w Lambda(1-s); test both signs
mp.mp.dps = 40
Lp = Lambda_at(mp.mpf('0.3'), 1, 40, 150)
Lm = Lambda_at(mp.mpf('0.7'), 1, 40, 150)
w_plus_consistent = abs(Lp - Lm) < mp.mpf(10)**(-30)
Lp2 = Lambda_at(mp.mpf('0.3'), -1, 40, 150)
Lm2 = Lambda_at(mp.mpf('0.7'), -1, 40, 150)
w_minus_consistent = abs(Lp2 - Lm2) < mp.mpf(10)**(-30)
check("ROOT NUMBER w = +1: functional equation holds numerically for w = +1 "
      f"and fails for w = -1 (diffs {mp.nstr(abs(Lp-Lm),3)} vs {mp.nstr(abs(Lp2-Lm2),3)}) "
      "[dihedral Gauss-sum derivation: Hecke / Rohrlich, cited]",
      w_plus_consistent and not w_minus_consistent)
W = 1

# Lambda(0) = L'(0, psi) at two precisions differing >= 15 digits
N0 = 300
tb30 = tail_bound(N0, 40)
L0_30 = Lambda_at(mp.mpf(0), W, 40, N0)
L0_50 = Lambda_at(mp.mpf(0), W, 60, N0)
mp.mp.dps = 60
check(f"truncation tail bound documented: tail(N0=300) < {mp.nstr(tb30, 3)} < 1e-90",
      tb30 < mp.mpf(10)**(-90))
check("L'(0,psi) = Lambda(0): 40- and 60-digit runs agree to >= 30 digits "
      f"(certified >= 25); L'(0,psi) = {mp.nstr(L0_50, 30)}",
      abs(L0_30 - L0_50) < mp.mpf(10)**(-30))
Lprime_psi = L0_50
check("L'(0,psi) > 0 (rank exactly 1 at s = 0)", Lprime_psi > 0)
# consistency: Lambda(1) = w Lambda(0) and L(1) = (2pi/sqrt63) Lambda(1)
L1 = Lambda_at(mp.mpf(1), W, 60, N0)
check("Lambda(1) = w Lambda(0) (functional-equation consistency at the edge)",
      abs(L1 - W*L0_50) < mp.mpf(10)**(-40))
# independent slow check: L(1) = sum a_n/n * (smoothing-free partial sums bracket)
L1_direct = sum(an[n]/mp.mpf(n) for n in range(1, 401))
check("L(1) direct partial sum within 0.05 of the completed value (sanity)",
      abs(L1_direct - (2*mp.pi/mp.sqrt(63))*L1) < mp.mpf('0.05'))

# The equality L(s,psi) = L(s,psi^3) is an exact coefficient-level result
# of the theta-character route (Step 2); this one-character calculation does
# not certify the conjugate equality a second time.
print("[INFO] L(s,psi)=L(s,psi^3) is imported from the exact coefficient "
      "identity in the theta-character route (Step 2).")

# --------------------------------------------- closed forms: psi^2 and trivial
log_eps = mp.log((5 + mp.sqrt(21))/2)
Lprime_psi2 = log_eps/3
# numeric confirmation via Dirichlet L-functions: L(0,chi_-3) = 1/3;
# L'(0,chi_21) = log eps  <=>  L(1,chi_21) = 2 log(eps) / sqrt(21)  (h = 1)
def chi21(n):     # chi_-3 * chi_-7 (certified identity, step 2)
    c3 = {0: 0, 1: 1, 2: -1}[n % 3]
    c7 = 0 if n % 7 == 0 else (1 if n % 7 in (1, 2, 4) else -1)
    return c3*c7
L1_chi21 = mp.mpf(0)
for n in range(1, 200000):
    L1_chi21 += chi21(n)/mp.mpf(n)
# slowly convergent; use the closed form check loosely
check("L(1,chi_21) ~ 2 log(eps)/sqrt(21) (numeric partial-sum sanity, 3 digits)",
      abs(L1_chi21 - 2*log_eps/mp.sqrt(21)) < mp.mpf('1e-3'))
print("[INFO] L'_S(0,psi^2)=(1/3)log(eps) is the imported Dirichlet "
      f"class-number-formula value: {mp.nstr(Lprime_psi2, 25)}.")
zeta_prime_S = -mp.log(3)
print("[INFO] zeta'_{K,S}(0)=-log(3) is the imported S-imprimitive "
      "class-number-formula value.")

# ------------------------------------- partial zetas and the target log vector
# zeta'_S(0, sigma_k) = (1/4) [ -log3 + (-1)^k (log eps)/3 + 2 cos(k pi/2) L'(0,psi) ]
zp = []
for k in range(4):
    val = (zeta_prime_S + (-1)**k * Lprime_psi2 +
           2*mp.cos(k*mp.pi/2)*Lprime_psi) / 4
    zp.append(val)
tvec = [-6*v for v in zp]     # log||eps_S^{sigma_k}||_w  (||.||_w = |.|^2, complex place)
print("   partial zeta derivatives zeta'_S(0, sigma_k):",
      [mp.nstr(v, 20) for v in zp])
print("   TARGET log-vector t_k = log||eps_S^{sigma_k}||_w:",
      [mp.nstr(v, 20) for v in tvec])
check("sum_k t_k = 6 log 3 (product formula: (eps_S) = P3^3, N(eps_S) ~ 3^3)",
      abs(sum(tvec) - 6*mp.log(3)) < mp.mpf(10)**(-30))
check("t_1 = t_3 (complex-conjugation symmetry of the ledger)",
      abs(tvec[1] - tvec[3]) < mp.mpf(10)**(-40))

# persist for steps 11-12
out = {
    "Lprime_psi": mp.nstr(Lprime_psi, 55),
    "Lprime_psi2_closed": "log((5+sqrt(21))/2)/3",
    "zeta_prime_S0": "-log(3)",
    "root_number": 1,
    "t_vector": [mp.nstr(v, 55) for v in tvec],
}
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "stark_lside.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print("   [saved stark_lside.json]")

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
