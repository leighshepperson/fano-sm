"""the tower unit step 6 (T6): theta_psi, the weight-1 CM form of level 63 = 3^2 * 7,
nebentypus chi_{-63} (= chi_{-7} induced to modulus 63; pre-registered
clarification), attached to the conductor-(3) quartic ray class character psi
of K = Q(sqrt(-7)).

  theta_psi = sum_{a integral ideal} psi(a) q^{N(a)},  psi(a) = 0 unless
  a coprime to (3).

Exact coefficients a_n for n = N(a) <= 200 by h = 1 ideal enumeration
(every ideal = (alpha), alpha = x + y*omega, deduped by units {+-1};
psi((alpha)) well-defined because psi(-1) = 1). Checks:

  * enumeration sanity: #ideals of norm n = sum_{d | n} chi_{-7}(d) for all n;
  * a_1 = 1;
  * coprime multiplicativity a_{mn} = a_m a_n;
  * Euler recursion a_{p^k} = a_p a_{p^{k-1}} - eps(p) a_{p^{k-2}},
    eps = chi_{-7} at modulus 63 (eps(p) = 0 for p | 63)  [nebentypus cert];
  * psi restricted to Z is trivial => nebentypus = chi_{-7} mod 63 exactly
    (det rho = chi_{-7} forced by D4 group theory, step 2);
  * match against the independently computed T5 array (ap_table.json);
  * trace-invariance of every a_n under psi -> psi-bar;
  * cuspidality: psi != psi o sigma (sigma = conjugation; acts as Frobenius
    x -> x^3 on F_9), so theta_psi is cuspidal and, psi being primitive of
    conductor exactly (3), a NEWFORM of level |d_K| N(cond psi) = 63
    (Hecke's dihedral theorem, cited).

All arithmetic exact (sympy I-powers; integers).
"""
import math, json, os
from sympy import Integer, I as ii, simplify, primerange, factorint

checks = {}
HERE = os.path.dirname(os.path.abspath(__file__))
NMAX = 200

# ---- F_9 dlog table (omega^2 = omega + 1 mod 3), psi(g) = i, g = omega -----
def mul(u, v):
    a, b = u; c, d = v
    return ((a * c + b * d) % 3, (a * d + b * c + b * d) % 3)
g = (0, 1)
powers = [(1, 0)]
for _ in range(7):
    powers.append(mul(powers[-1], g))
DLOG = {powers[k]: k for k in range(8)}
I4 = [Integer(1), ii, Integer(-1), -ii]

def psi_val(x, y, bar=False):
    key = (x % 3, y % 3)
    if key == (0, 0):
        return None                       # not coprime to (3)
    k = DLOG[key]
    return I4[(-k) % 4] if bar else I4[k % 4]

# psi restricted to Z: (Z/3)^x = {1, 2}; 2 = -1 = g^4 -> psi = 1  (trivial)
checks["psi_restricted_to_Z_trivial"] = (psi_val(1, 0) == 1 and psi_val(2, 0) == 1)
# psi o sigma != psi (sigma = x -> x^3 Frobenius on F_9): compare on g
psi_g = psi_val(0, 1)
psi_sigma_g = I4[(3 * 1) % 4]            # psi(g^3)
checks["psi_neq_psi_conj_cuspidal"] = (simplify(psi_g - psi_sigma_g) != 0)
# psi has exact order 4 (faithful on C4 = Cl_(3))
checks["psi_order_4"] = (psi_g**2 == -1 and psi_g**4 == 1)

# ---- ideal enumeration, norms <= NMAX, dedupe by units {+-1} ----------------
ideals = {}                               # canonical rep (x,y) -> norm
ymax = math.isqrt(4 * NMAX // 7) + 1
xmax = math.isqrt(NMAX) + ymax + 2
for x in range(-xmax, xmax + 1):
    for y in range(-ymax, ymax + 1):
        n = x * x + x * y + 2 * y * y
        if 1 <= n <= NMAX:
            rep = (x, y) if (x, y) >= (-x, -y) else (-x, -y)
            ideals[rep] = n

# sanity: ideal counts match sum_{d|n} chi_{-7}(d) (Dedekind zeta of K)
def kron_m7(m):
    if m == 0:
        return 0
    r = 1
    for p, e in factorint(m).items():
        if p == 7:
            return 0 if e >= 1 else r
        if p == 2:
            s = 1 if (-7) % 8 in (1, 7) else -1
        else:
            s = 1 if pow((-7) % p, (p - 1) // 2, p) == 1 else -1
        r *= s**e
    return r

counts = {n: 0 for n in range(1, NMAX + 1)}
for rep, n in ideals.items():
    counts[n] += 1
ok_counts = all(counts[n] == sum(kron_m7(d) for d in range(1, n + 1) if n % d == 0)
                for n in range(1, NMAX + 1))
checks["ideal_counts_match_zeta_K"] = ok_counts

# ---- theta coefficients (both psi and psi-bar) ------------------------------
a = {n: Integer(0) for n in range(1, NMAX + 1)}
abar = {n: Integer(0) for n in range(1, NMAX + 1)}
for (x, y), n in ideals.items():
    v = psi_val(x, y)
    if v is None:
        continue
    a[n] += v
    abar[n] += psi_val(x, y, bar=True)

# every a_n is a rational integer, and invariant under psi -> psi-bar
int_ok = True
inv_ok = True
for n in range(1, NMAX + 1):
    re_, im_ = simplify(a[n]).as_real_imag()
    if im_ != 0 or not re_.is_Integer:
        int_ok = False
    if simplify(a[n] - abar[n]) != 0:
        inv_ok = False
    a[n] = re_
checks["a_n_rational_integers"] = int_ok
checks["a_n_trace_invariant_chi_vs_chibar"] = inv_ok

checks["a_1_equals_1"] = (a[1] == 1)

# ---- coprime multiplicativity ----------------------------------------------
mult_ok = True
for m in range(2, NMAX + 1):
    for n in range(2, NMAX // m + 1):
        if math.gcd(m, n) == 1 and a[m * n] != a[m] * a[n]:
            mult_ok = False
checks["coprime_multiplicativity"] = mult_ok

# ---- Euler recursion with nebentypus eps = chi_{-7} mod 63 ------------------
def eps(p):
    return 0 if p % 3 == 0 or p % 7 == 0 else kron_m7(p)

euler_ok = True
for p in primerange(2, NMAX + 1):
    k = 2
    while p**k <= NMAX:
        lhs = a[p**k]
        rhs = a[p] * a[p**(k - 1)] - eps(p) * a[p**(k - 2)]
        if lhs != rhs:
            euler_ok = False
        k += 1
checks["euler_recursion_nebentypus_chi_m63"] = euler_ok

# ---- ramified / inert primes directly ---------------------------------------
checks["a_3_zero"] = (a[3] == 0)                     # 3 inert, and psi(p_3) = 0
checks["a_7_is_minus_1"] = (a[7] == -1)              # p_7 = (sqrt(-7)) = (2w - 1)
checks["a_9_zero"] = (a[9] == 0)                     # (3) not coprime to cond

# ---- match against T5 array -------------------------------------------------
with open(os.path.join(HERE, "ap_table.json")) as fh:
    ap_T5 = {int(k): v for k, v in json.load(fh).items()}
match_ok = all(a[p] == ap_T5[p] for p in primerange(2, NMAX + 1)
               if p % 3 != 0 and p % 7 != 0)
checks["matches_T5_array_p_le_200"] = match_ok

# ---- q-expansion display (display only) -------------------------------------
qexp = " + ".join(f"{a[n]}q^{n}" for n in range(1, 30) if a[n] != 0)
print("# theta_psi =", qexp, "+ ...")
print("# level 63 = 3^2*7, weight 1, nebentypus chi_{-63} (= chi_{-7} mod 63)")
print("# cuspidal newform by Hecke's dihedral theorem (psi primitive, psi != psi^sigma); LMFDB anchor 63.1.d.a (optional)")

ok = True
for name, val in checks.items():
    print(f"[{'PASS' if val else 'FAIL'}] {name}")
    ok = ok and bool(val)
print("ALL_CHECKS_PASSED" if ok else "SOME_CHECKS_FAILED")
raise SystemExit(0 if ok else 1)
