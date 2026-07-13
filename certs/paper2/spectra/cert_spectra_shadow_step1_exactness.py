#!/usr/bin/env python3
"""the flavour-shadow suite / T1 — EXACTNESS: recompute the three words to 30+ digits, quote the
PDG/CODATA inputs with uncertainties, derive the ratio uncertainties and the
sigma_exp distances.

Registered claims to reproduce (verified in-session, per the registration):
  R1 = q^-6 (1-q^3)^-2  vs mu/e  = 206.76828299 : +74.839853 ppm
  R2 = q^-3 (1-q^3)^-3  vs tau/mu = 16.81769184 : -248.75684 ppm
  R1*R2                 vs tau/e = 3477.3652666 : -173.93589 ppm
Registered records to derive: mu/e known to ~2.3e-8 relative => the word is
definitively a NEAR-MISS (75 ppm ~ 3e3 sigma_exp); m_tau ~51 ppm relative =>
tau-words at ~3-5 sigma_exp. Exactness is thereby REFUTED; no identity claim
is admissible (pre-registered).
"""
import sys
import mpmath as mp

CHECKS = []
def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")

mp.mp.dps = 70

# ---------------------------------------------------------------- the words
# lambda = the Salem root of f = t^4 - t^3 - 3t^2 - t + 1 (unique root in (2,3))
f = lambda t: t**4 - t**3 - 3*t**2 - t + 1
lam = mp.findroot(f, mp.mpf('2.369205'))
check("lambda is a 70-dps root of f (|f(lam)| < 1e-60)", abs(f(lam)) < mp.mpf('1e-60'))
# sympy exact real-root isolation gives lambda = 2.369205407092466546286339431997...
# RECORDED FINDING: the 20-digit display string in f1/NOTES.md
# ("2.36920540709247725456") is a TYPO from the 13th significant digit on;
# the Stark suite's enumeration scripts used findroot from the 6-dp anchor 2.369205, so the
# frozen null constants are unaffected (the Stark suite's window anchor check was 6 dp).
check("lambda matches the exact root 2.3692054070924665462863394320 (28 s.f., "
      "sympy real_roots cross-check; f1/NOTES display string beyond digit 12 "
      "recorded as a typo, non-load-bearing)",
      abs(lam - mp.mpf('2.3692054070924665462863394320')) < mp.mpf('1e-27'))
check("lambda matches the F1 frozen window anchor 2.369205 (6 dp, the "
      "load-bearing anchor)", abs(lam - mp.mpf('2.369205')) < mp.mpf('5e-7'))
q = 1/lam
u3 = 1 - q**3
# closed algebraic forms: R1 = lam^12/(lam^3-1)^2, R2 = lam^12/(lam^3-1)^3,
# R1*R2 = lam^24/(lam^3-1)^5  (since q = 1/lam)
R1 = q**-6 * u3**-2
R2 = q**-3 * u3**-3
R12 = R1 * R2
R1_alg  = lam**12 / (lam**3 - 1)**2
R2_alg  = lam**12 / (lam**3 - 1)**3
R12_alg = lam**24 / (lam**3 - 1)**5
check("R1 two routes agree to 55 digits", abs(R1/R1_alg - 1) < mp.mpf('1e-55'))
check("R2 two routes agree to 55 digits", abs(R2/R2_alg - 1) < mp.mpf('1e-55'))
check("R1*R2 two routes agree to 55 digits", abs(R12/R12_alg - 1) < mp.mpf('1e-55'))
print(f"   lambda = {mp.nstr(lam, 40)}")
print(f"   q      = {mp.nstr(q, 40)}")
print(f"   1-q^3  = {mp.nstr(u3, 40)}")
print(f"   R1     = {mp.nstr(R1, 40)}")
print(f"   R2     = {mp.nstr(R2, 40)}")
print(f"   R1*R2  = {mp.nstr(R12, 40)}")

# ------------------------------------------------- PDG / CODATA inputs (quoted)
# Sources:
#  m_e  = 0.51099895069(16) MeV      -- PDG 2024 Summary Tables (= CODATA-2022)
#  m_e  = 0.51099895000(15) MeV      -- CODATA-2018 (= PDG 2022-era tables);
#                                       SOURCE FORENSICS below: the registered
#                                       targets were computed with THIS m_e
#  m_mu = 105.6583755(23) MeV        -- PDG 2024 Summary Tables (= CODATA-2022)
#  m_tau = 1776.93 +- 0.09 MeV       -- PDG 2024 world average (as quoted in the
#                                       registration text)
#  m_mu/m_e = 206.7682827(46)        -- CODATA-2022 direct ratio (cross-check)
m_e,   s_e   = mp.mpf('0.51099895069'), mp.mpf('0.00000000016')
m_e18        = mp.mpf('0.51099895000')
m_mu,  s_mu  = mp.mpf('105.6583755'),   mp.mpf('0.0000023')
m_tau, s_tau = mp.mpf('1776.93'),       mp.mpf('0.09')
codata_mue, s_codata = mp.mpf('206.7682827'), mp.mpf('0.0000046')

T1 = mp.mpf('206.76828299')     # registered targets (verbatim; BINDING window
T2 = mp.mpf('16.81769184')      # centres for T3 regardless of m_e vintage)
T3 = mp.mpf('3477.3652666')

# SOURCE FORENSICS (recorded): the registered targets are the PDG-mass
# quotients computed with the CODATA-2018 electron mass 0.51099895000 MeV:
mue18, taue18 = m_mu / m_e18, m_tau / m_e18
mue  = m_mu / m_e
taumu = m_tau / m_mu
taue  = m_tau / m_e
print(f"   PDG quotients (m_e CODATA-2022): mu/e = {mp.nstr(mue, 15)}, "
      f"tau/mu = {mp.nstr(taumu, 15)}, tau/e = {mp.nstr(taue, 15)}")
print(f"   PDG quotients (m_e CODATA-2018): mu/e = {mp.nstr(mue18, 15)}, "
      f"tau/e = {mp.nstr(taue18, 15)}")
check("registered T1 = m_mu/m_e with m_e(CODATA-2018) (|diff| < 5e-9 abs; "
      "matches to the quoted rounding)", abs(mue18 - T1) < mp.mpf('5e-9'))
check("registered T2 = m_tau/m_mu from PDG masses (|diff| < 5e-9 abs)",
      abs(taumu - T2) < mp.mpf('5e-9'))
check("registered T3 = m_tau/m_e with m_e(CODATA-2018) (|diff| < 5e-7 abs)",
      abs(taue18 - T3) < mp.mpf('5e-7'))
# vintage shift: CODATA-2022 m_e moves mu/e by -1.35e-9 relative = 0.06 sigma
# of the ratio uncertainty -- negligible against 75-249 ppm window widths.
check("m_e vintage shift on mu/e is 0.06 sigma_exp (negligible; windows keyed "
      "to the registered targets, which are binding)",
      abs(mue - mue18)/mue18 < mp.mpf('2e-9'))

# ---------------------------------------------- ratio uncertainties (derived)
rel_mue   = mp.sqrt((s_mu/m_mu)**2 + (s_e/m_e)**2)
rel_taumu = mp.sqrt((s_tau/m_tau)**2 + (s_mu/m_mu)**2)
rel_taue  = mp.sqrt((s_tau/m_tau)**2 + (s_e/m_e)**2)
rel_codata = s_codata / codata_mue
print(f"   rel. unc.: mu/e = {mp.nstr(rel_mue, 6)} (CODATA direct: "
      f"{mp.nstr(rel_codata, 6)}), tau/mu = {mp.nstr(rel_taumu, 6)}, "
      f"tau/e = {mp.nstr(rel_taue, 6)}")
check("mu/e relative uncertainty ~2.2e-8 (registration says ~2.3e-8; both "
      "propagated-mass and CODATA-direct routes in [2.0e-8, 2.4e-8])",
      mp.mpf('2.0e-8') < rel_mue < mp.mpf('2.4e-8') and
      mp.mpf('2.0e-8') < rel_codata < mp.mpf('2.4e-8'))
check("m_tau relative uncertainty = 50.65 ppm (~51 ppm as registered)",
      abs(s_tau/m_tau - mp.mpf('50.65e-6')) < mp.mpf('0.05e-6'))
check("CODATA-direct mu/e vs PDG-mass quotient: consistent within 0.1 sigma",
      abs(mue - codata_mue) / s_codata < mp.mpf('0.1'))

# ------------------------------------------------------------ ppm distances
ppm1 = (R1/T1 - 1) * mp.mpf(10)**6
ppm2 = (R2/T2 - 1) * mp.mpf(10)**6
ppm3 = (R12/T3 - 1) * mp.mpf(10)**6
print(f"   ppm distances: R1 vs mu/e = {mp.nstr(ppm1, 10)} ppm, "
      f"R2 vs tau/mu = {mp.nstr(ppm2, 10)} ppm, R1R2 vs tau/e = {mp.nstr(ppm3, 10)} ppm")
check("R1 vs mu/e = +74.839853 ppm (registered, 8 s.f.)",
      abs(ppm1 - mp.mpf('74.839853')) < mp.mpf('5e-6'))
check("R2 vs tau/mu = -248.75684 ppm (registered, 8 s.f.)",
      abs(ppm2 - mp.mpf('-248.75684')) < mp.mpf('5e-5'))
check("R1R2 vs tau/e = -173.93589 ppm (registered, 8 s.f.)",
      abs(ppm3 - mp.mpf('-173.93589')) < mp.mpf('5e-5'))
# second-order consistency: (1+x1)(1+x2) = 1+x3 exactly
lhs = (1 + ppm1*mp.mpf(10)**-6) * (1 + ppm2*mp.mpf(10)**-6)
consist = (lhs - 1) * mp.mpf(10)**6
# NOTE: this identity is exact only if T1*T2 = T3 exactly; the registered
# targets are rounded decimals, so agreement is to rounding level:
check("pairing consistency: (1+ppm1)(1+ppm2)-1 agrees with ppm3 to target-rounding "
      f"level (got {mp.nstr(consist, 9)} vs {mp.nstr(ppm3, 9)})",
      abs(consist - ppm3) < mp.mpf('0.01'))

# ---------------------------------------------------------- sigma_exp distances
sig1 = abs(R1/T1 - 1) / rel_mue
sig1_codata = abs(R1/codata_mue - 1) / rel_codata
sig2 = abs(R2/T2 - 1) / rel_taumu
sig3 = abs(R12/T3 - 1) / rel_taue
print(f"   sigma_exp: mu/e word at {mp.nstr(sig1, 6)} sigma (PDG-mass route) / "
      f"{mp.nstr(sig1_codata, 6)} sigma (CODATA direct)")
print(f"              tau/mu word at {mp.nstr(sig2, 5)} sigma; tau/e word at "
      f"{mp.nstr(sig3, 5)} sigma")
check("mu/e word is a DEFINITIVE NEAR-MISS: ~3.4e3 sigma_exp (registration: "
      "~3e3; check >1000)", sig1 > 1000 and sig1_codata > 1000)
check("tau/mu word at ~4.9 sigma_exp (registered band 3-5)",
      mp.mpf('4.5') < sig2 < mp.mpf('5.3'))
check("tau/e word at ~3.4 sigma_exp (registered band 3-5)",
      mp.mpf('3.0') < sig3 < mp.mpf('4.0'))
check("EXACTNESS REFUTED (pre-registered): all three words differ from their "
      "targets by >3 sigma_exp; no identity claim is admissible",
      sig1 > 3 and sig2 > 3 and sig3 > 3)
# correlation note (recorded): tau/mu and tau/e share the m_tau error almost
# fully; mu/e is independent of both at the 1e-8 level.

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
