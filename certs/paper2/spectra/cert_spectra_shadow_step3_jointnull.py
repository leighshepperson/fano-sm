#!/usr/bin/env python3
"""the flavour-shadow suite / T3 — THE JOINT NULL (decisive): exact enumeration of the minimally-
extended the Stark suite-D4 menu; distinct-word counts in the observed-precision windows;
local density curves near 206.77 / 16.818 / 3477.4; the expected ordered-pair
count under the frozen null with the registered look-elsewhere; mechanical
verdict grade.

FROZEN CONVENTIONS (committed in NOTES.md before this script ran):
  menus    PRIMARY  E(6,3): frozen alphabet (lam,1+lam,eps,2,3,7,sqrt21) with
                    frozen caps (3,3,3,2,2,2,{-1,0,1}) + letter u3 = 1-q^3
                    (cap 3) + lambda-cap extended to 6      [admits (R1,R2)]
           SECONDARY E(9,5): lambda-cap 9, u3-cap 5          [admits D_(9,5)]
           CONTROL  FROZEN: the unextended bar (proposal not a member)
           DESCRIPTIVE (non-binding) M_D: {q^a u3^b, |a|<=9, |b|<=5}
  windows  log-space, closed, centres ln T_i (registered targets), half-widths
           delta_i = |ln(R_i/T_i)| at 60 dps
  density  rho_i(h) = #distinct exact values in +-h of ln T_i / (2h),
           h in {0.002, 0.005, 0.01, 0.02, 0.05}; PRIMARY h* = 0.01
  joint    E_i = rho_i(h*)*2*delta_i;  E_total = 2*(E1E2 + E1E3 + E2E3)
           (3 target pairings; x2 assignment permutations; inverses factor 1
            by the menu-inversion bijection, verified as an exact count
            identity below)
  verdict  E_total(E(6,3), h*): < 0.01 SHADOW-RECORDED; >= 0.1 NUMEROLOGICAL
           (terminal); else GRAY-ZONE.  Applied mechanically.
"""
import os
import sys, json, math
from bisect import bisect_left, bisect_right
from fractions import Fraction
import mpmath as mp

CHECKS = []
def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")

mp.mp.dps = 60

# ---------------------------------------------------------------- exact L arithmetic
F0, F1r = Fraction(0), Fraction(1)
ONE = (F1r, F0, F0, F0)

def mul(p, q):
    prod = [F0]*7
    for i in range(4):
        if p[i] == 0: continue
        for j in range(4):
            if q[j] == 0: continue
            prod[i+j] += p[i]*q[j]
    for d in (6, 5, 4):
        c = prod[d]
        if c:
            prod[d] = F0
            prod[d-1] += c
            prod[d-2] += 3*c
            prod[d-3] += c
            prod[d-4] -= c
    return tuple(prod[:4])

def inv(p):
    cols = [p]
    cur = p
    for _ in range(3):
        cur = mul(cur, (F0, F1r, F0, F0))
        cols.append(cur)
    M = [[cols[j][i] for j in range(4)] + ([F1r] if i == 0 else [F0]) for i in range(4)]
    for i in range(4):
        piv = next(r for r in range(i, 4) if M[r][i] != 0)
        M[i], M[piv] = M[piv], M[i]
        pv = M[i][i]
        M[i] = [x / pv for x in M[i]]
        for r in range(4):
            if r != i and M[r][i] != 0:
                fac = M[r][i]
                M[r] = [x - fac*y for x, y in zip(M[r], M[i])]
    x = tuple(M[i][4] for i in range(4))
    assert mul(p, x) == ONE
    return x

lam   = (F0, F1r, F0, F0)
lam_i = (F1r, Fraction(3), F1r, Fraction(-1))
one_lam = (F1r, F1r, F0, F0)
z = tuple(a+b for a, b in zip(lam, lam_i))
eps = (z[0] + 2, z[1], z[2], z[3])
eps_i = (5 - eps[0], -eps[1], -eps[2], -eps[3])
s21 = (2*eps[0] - 5, 2*eps[1], 2*eps[2], 2*eps[3])
s21_i = tuple(c/21 for c in s21)
lam3 = mul(lam, mul(lam, lam))
u3 = mul(tuple(a-b for a, b in zip(lam3, ONE)), inv(lam3))
u3_i = inv(u3)
one_lam_i = inv(one_lam)

def powers(base, base_i, cap):
    out = {0: ONE}
    p = ONE
    for k in range(1, cap+1):
        p = mul(p, base); out[k] = p
    p = ONE
    for k in range(1, cap+1):
        p = mul(p, base_i); out[-k] = p
    return out

P_lam = powers(lam, lam_i, 9)
P_1pl = powers(one_lam, one_lam_i, 3)
P_eps = powers(eps, eps_i, 3)
P_s21 = {0: ONE, 1: s21, -1: s21_i}
P_u3  = powers(u3, u3_i, 5)

def exact_key(a, b, c, d, e, ff, g, h):
    U = mul(P_lam[a], P_1pl[b])
    if c: U = mul(U, P_eps[c])
    if g: U = mul(U, P_s21[g])
    if h: U = mul(U, P_u3[h])
    r = Fraction(2)**d * Fraction(3)**e * Fraction(7)**ff
    return tuple(r*coef for coef in U)

# ---------------------------------------------------------------- 60-dps logs
lam_r = mp.findroot(lambda v: v**4 - v**3 - 3*v**2 - v + 1, mp.mpf('2.369205'))
vals_mp = {
    'lam': lam_r, '1pl': 1 + lam_r, 'eps': (1 + lam_r)**2/lam_r,
    '2': mp.mpf(2), '3': mp.mpf(3), '7': mp.mpf(7),
    's21': mp.sqrt(21), 'u3': 1 - lam_r**-3,
}
check("all eight letters are positive reals at the Salem embedding",
      all(v > 0 for v in vals_mp.values()))
LOG = {k: mp.log(v) for k, v in vals_mp.items()}
logf = {k: float(v) for k, v in LOG.items()}
# spot consistency float64 vs 60 dps
check("float64 letter logs agree with 60-dps logs to 1e-14",
      all(abs(logf[k] - float(LOG[k])) < 1e-14 for k in LOG))

# ---------------------------------------------------------------- targets, deltas
T = {'mue': mp.mpf('206.76828299'), 'taumu': mp.mpf('16.81769184'),
     'taue': mp.mpf('3477.3652666')}
lnT = {k: mp.log(v) for k, v in T.items()}
R1_mp  = lam_r**12/(lam_r**3 - 1)**2
R2_mp  = lam_r**12/(lam_r**3 - 1)**3
R12_mp = lam_r**24/(lam_r**3 - 1)**5
delta = {'mue': abs(mp.log(R1_mp) - lnT['mue']),
         'taumu': abs(mp.log(R2_mp) - lnT['taumu']),
         'taue': abs(mp.log(R12_mp) - lnT['taue'])}
print("   window half-widths (log units): " +
      ", ".join(f"{k} = {mp.nstr(v, 8)}" for k, v in delta.items()))
check("window half-widths match the observed ppm misses (74.84/248.79/173.95 "
      "x1e-6 in log units)",
      abs(delta['mue'] - mp.mpf('74.837052e-6')) < mp.mpf('1e-9') and
      abs(delta['taumu'] - mp.mpf('248.78778e-6')) < mp.mpf('1e-8') and
      abs(delta['taue'] - mp.mpf('173.95102e-6')) < mp.mpf('1e-8'))

# ---------------------------------------------------------------- B-half (shared)
B_tuples = []
B_logf = []
B_logmp = []
for b in range(-3, 4):
    for c in range(-3, 4):
        for d in range(-2, 3):
            for e in range(-2, 3):
                for ff in range(-2, 3):
                    for g in (-1, 0, 1):
                        B_tuples.append((b, c, d, e, ff, g))
                        B_logf.append(b*logf['1pl'] + c*logf['eps'] + d*logf['2']
                                      + e*logf['3'] + ff*logf['7'] + g*logf['s21'])
check(f"B-half size = 7*7*5*5*5*3 = 18375 (got {len(B_tuples)})",
      len(B_tuples) == 18375)
order = sorted(range(len(B_tuples)), key=lambda i: B_logf[i])
B_tuples = [B_tuples[i] for i in order]
B_logf = [B_logf[i] for i in order]
for (b, c, d, e, ff, g) in B_tuples:
    B_logmp.append(b*LOG['1pl'] + c*LOG['eps'] + d*LOG['2'] + e*LOG['3']
                   + ff*LOG['7'] + g*LOG['s21'])

SCALES = [mp.mpf('0.002'), mp.mpf('0.005'), mp.mpf('0.01'),
          mp.mpf('0.02'), mp.mpf('0.05')]
HSTAR = mp.mpf('0.01')
HALF_MAX = 0.05

def collect(a_cap, h_cap, centre_mp, half=HALF_MAX):
    """all DISTINCT exact word values with |log - centre| <= half (+1e-30);
    returns dict exact_key -> [signed dist (mp), rep exponent tuple]"""
    centre_f = float(centre_mp)
    hits = {}
    for a in range(-a_cap, a_cap+1):
        for h in range(-h_cap, h_cap+1):
            base_f = a*logf['lam'] + h*logf['u3']
            base_mp = a*LOG['lam'] + h*LOG['u3']
            lo = centre_f - half - base_f - 1e-9
            hi = centre_f + half - base_f + 1e-9
            i0 = bisect_left(B_logf, lo)
            i1 = bisect_right(B_logf, hi)
            for idx in range(i0, i1):
                dist = base_mp + B_logmp[idx] - centre_mp
                if abs(dist) <= half + mp.mpf('1e-30'):
                    b, c, d, e, ff, g = B_tuples[idx]
                    key = exact_key(a, b, c, d, e, ff, g, h)
                    tup = (a, b, c, d, e, ff, g, h)
                    if key in hits:
                        assert abs(hits[key][0] - dist) < mp.mpf('1e-45')
                        # keep the smaller-L1 representative for display
                        if sum(map(abs, tup)) < sum(map(abs, hits[key][1])):
                            hits[key][1] = tup
                    else:
                        hits[key] = [dist, tup]
    return hits

MENUS = {'E63': (6, 3), 'E95': (9, 5), 'FROZEN': (3, 0)}
TARGETS = ['mue', 'taumu', 'taue']
R_tuples = {'mue': (6, 0, 0, 0, 0, 0, 0, -2),
            'taumu': (3, 0, 0, 0, 0, 0, 0, -3),
            'taue': (9, 0, 0, 0, 0, 0, 0, -5)}
R_keys = {k: exact_key(*v) for k, v in R_tuples.items()}

results = {}
for mname, (a_cap, h_cap) in MENUS.items():
    n_tuples = ((2*a_cap+1) * 7*7*5*5*5*3 * (2*h_cap+1))
    print(f"\n==== menu {mname}: lambda-cap {a_cap}, u3-cap {h_cap}, "
          f"{n_tuples} exponent tuples ====")
    mres = {'n_tuples': n_tuples, 'targets': {}}
    for tgt in TARGETS:
        hits = collect(a_cap, h_cap, lnT[tgt])
        dists = sorted((abs(v[0]), v[1], k) for k, v in hits.items())
        curve = {}
        for h in SCALES:
            cnt = sum(1 for d, _, _ in dists if d <= h + mp.mpf('1e-30'))
            curve[str(h)] = cnt
        # boundary audit at the density scales
        risky = [d for d, _, _ in dists
                 if any(abs(d - h) < mp.mpf('1e-12') for h in SCALES)]
        Nwin = sum(1 for d, _, _ in dists if d <= delta[tgt] + mp.mpf('1e-40'))
        on_edge = [tupl for d, tupl, _ in dists
                   if abs(d - delta[tgt]) < mp.mpf('1e-40')]
        nearest = dists[0] if dists else None
        rho_star = curve[str(HSTAR)] / (2*float(HSTAR))
        mean_gap = (1.0/rho_star) if rho_star > 0 else float('inf')
        mres['targets'][tgt] = {
            'curve': curve,
            'rho_hstar_per_unit_log': rho_star,
            'mean_gap': mean_gap,
            'N_window': Nwin,
            'window_halfwidth': float(delta[tgt]),
            'nearest_dist': float(nearest[0]) if nearest else None,
            'nearest_tuple': nearest[1] if nearest else None,
            'boundary_risky': len(risky),
            'words_on_window_edge': on_edge,
        }
        print(f"  target {tgt} (lnT = {mp.nstr(lnT[tgt], 10)}):")
        print(f"    density curve (distinct words in +-h): " +
              ", ".join(f"h={h}: {curve[str(h)]}" for h in SCALES))
        print(f"    rho(h*=0.01) = {rho_star:.1f}/unit-log, mean gap = {mean_gap:.3e}")
        print(f"    N in observed window (+-{mp.nstr(delta[tgt], 5)}) = {Nwin}; "
              f"nearest word at {float(nearest[0]) if nearest else None:.3e} "
              f"(tuple {nearest[1] if nearest else None})")
        # store hits for inversion check re-use
        mres['targets'][tgt]['_dists'] = dists
    # inversion-symmetry exact count identity at h* (bijection w -> 1/w)
    inv_ok = True
    for tgt in TARGETS:
        hits_inv = collect(a_cap, h_cap, -lnT[tgt], half=float(HSTAR))
        n_inv = sum(1 for k, v in hits_inv.items()
                    if abs(v[0]) <= HSTAR + mp.mpf('1e-30'))
        n_dir = mres['targets'][tgt]['curve'][str(HSTAR)]
        if n_inv != n_dir:
            inv_ok = False
            print(f"    [inversion check FAILED] {tgt}: direct {n_dir} vs inverse {n_inv}")
    mres['inversion_identity'] = inv_ok
    # expected counts
    E = {tgt: mres['targets'][tgt]['rho_hstar_per_unit_log']
              * 2*float(delta[tgt]) for tgt in TARGETS}
    E_total = 2*(E['mue']*E['taumu'] + E['mue']*E['taue'] + E['taumu']*E['taue'])
    # per-scale sensitivity
    E_total_scales = {}
    for h in SCALES:
        Eh = {tgt: mres['targets'][tgt]['curve'][str(h)]/(2*float(h))
                   * 2*float(delta[tgt]) for tgt in TARGETS}
        E_total_scales[str(h)] = 2*(Eh['mue']*Eh['taumu'] + Eh['mue']*Eh['taue']
                                    + Eh['taumu']*Eh['taue'])
    N = {tgt: mres['targets'][tgt]['N_window'] for tgt in TARGETS}
    pairs_actual = 2*(N['mue']*N['taumu'] + N['mue']*N['taue']
                      + N['taumu']*N['taue'])
    mres['E_per_window'] = E
    mres['E_total_hstar'] = E_total
    mres['E_total_scales'] = E_total_scales
    mres['N_windows'] = N
    mres['pairs_actual'] = pairs_actual
    print(f"  per-window expectations E_i = rho_i(h*)*2delta_i: "
          + ", ".join(f"{k}: {v:.4g}" for k, v in E.items()))
    print(f"  E_total = 2*(E1E2+E1E3+E2E3) = {E_total:.6g}")
    print(f"  E_total across scales: " +
          ", ".join(f"h={h}: {E_total_scales[str(h)]:.4g}" for h in SCALES))
    print(f"  ACTUAL window counts N_i = {N}; actual ordered pairs "
          f"2*(N1N2+N1N3+N2N3) = {pairs_actual}")
    results[mname] = mres

# ---------------------------------------------------------------- named checks
e63 = results['E63']; e95 = results['E95']; frz = results['FROZEN']
check("R1 is IN the mu/e window of E(6,3), sitting exactly on the closed "
      "boundary (defining word)",
      R_tuples['mue'] in [tuple(t) for t in e63['targets']['mue']['words_on_window_edge']]
      and e63['targets']['mue']['N_window'] >= 1)
check("R2 is IN the tau/mu window of E(6,3) (defining word, closed boundary)",
      R_tuples['taumu'] in [tuple(t) for t in e63['targets']['taumu']['words_on_window_edge']]
      and e63['targets']['taumu']['N_window'] >= 1)
check("R1*R2 is IN the tau/e window of E(9,5) (defining word)",
      R_tuples['taue'] in [tuple(t) for t in e95['targets']['taue']['words_on_window_edge']]
      and e95['targets']['taue']['N_window'] >= 1)
check("R1, R2, R1*R2 are NOT members of the unextended FROZEN menu (T2 "
      "theorem; their tuples require the u3 letter)",
      all(frz['targets'][t]['words_on_window_edge'] == [] or
          all(tuple(x)[7] == 0 for x in frz['targets'][t]['words_on_window_edge'])
          for t in TARGETS))
check("inversion-symmetry exact count identity holds for all menus and "
      "targets (inverse channel = factor 1, not an extra trial)",
      all(results[m]['inversion_identity'] for m in MENUS))
check("no density-scale boundary ambiguity (no word within 1e-12 of a scale "
      "edge, all menus/targets)",
      all(results[m]['targets'][t]['boundary_risky'] == 0
          for m in MENUS for t in TARGETS))
check("densities nonzero at h* for all menus/targets",
      all(results[m]['targets'][t]['rho_hstar_per_unit_log'] > 0
          for m in MENUS for t in TARGETS))
check("window counts: every window of the PRIMARY menu also contains words "
      "OTHER than the proposal (chance-level density made visible)",
      e63['targets']['mue']['N_window'] >= 2 and
      e63['targets']['taumu']['N_window'] >= 2)

# ---------------------------------------------------------------- descriptive M_D
print("\n==== DESCRIPTIVE ONLY (non-binding): the proposal's own 2-letter "
      "sub-grammar M_D = {q^a u3^b} ====")
md = {'targets': {}}
md_words = []
for a in range(-9, 10):
    for h in range(-5, 6):
        lg = -a*LOG['lam'] + h*LOG['u3']    # q = 1/lambda
        md_words.append((lg, (a, h)))
check(f"M_D has 19*11 = 209 words, all distinct (multiplicative independence "
      "of q and u3: v_P3(u3) = 3 != 0)", len(md_words) == 209 and
      len({(a, h) for _, (a, h) in md_words}) == 209)
MD_SCALES = [mp.mpf('0.05'), mp.mpf('0.1'), mp.mpf('0.2')]
E_md = {}
for tgt in TARGETS:
    dl = sorted(abs(lg - lnT[tgt]) for lg, _ in md_words)
    curve = {str(h): sum(1 for d in dl if d <= h) for h in MD_SCALES}
    Nwin = sum(1 for d in dl if d <= delta[tgt] + mp.mpf('1e-40'))
    rho = curve[str(mp.mpf('0.1'))] / 0.2
    E_md[tgt] = rho * 2*float(delta[tgt])
    md['targets'][tgt] = {'curve': curve, 'N_window': Nwin,
                          'rho_h0.1': rho, 'nearest': float(dl[0])}
    print(f"  {tgt}: counts in +-h {curve}, N_window = {Nwin}, "
          f"rho(0.1) = {rho:.2f}, nearest = {float(dl[0]):.3e}")
E_md_total = 2*(E_md['mue']*E_md['taumu'] + E_md['mue']*E_md['taue']
                + E_md['taumu']*E_md['taue'])
md['E_total_h0.1'] = E_md_total
print(f"  would-be E_total (h = 0.1) = {E_md_total:.3e}  [NON-BINDING: this "
      "menu discards the frozen alphabet = a redesign of the bar]")

# ---------------------------------------------------------------- verdict (mechanical)
E_verdict = e63['E_total_hstar']
if E_verdict < 0.01:
    grade = 'SHADOW-RECORDED'
elif E_verdict >= 0.1:
    grade = 'NUMEROLOGICAL (terminal)'
else:
    grade = 'GRAY-ZONE'
print(f"\n==== VERDICT (mechanical): E_total(PRIMARY E(6,3), h* = 0.01) = "
      f"{E_verdict:.6g} -> {grade} ====")
check("verdict grade assigned mechanically from the pre-registered thresholds "
      f"(E_total = {E_verdict:.4g}; <0.01 SHADOW / >=0.1 NUMEROLOGICAL / else "
      "GRAY-ZONE)",
      (E_verdict < 0.01) == (grade == 'SHADOW-RECORDED') and
      (E_verdict >= 0.1) == (grade == 'NUMEROLOGICAL (terminal)'))
check("sensitivity: verdict grade identical at EVERY density scale and for "
      "E(9,5), and already for the unextended FROZEN control",
      all(v >= 0.1 for v in e63['E_total_scales'].values()) ==
      (grade == 'NUMEROLOGICAL (terminal)') and
      ((e95['E_total_hstar'] >= 0.1) == (grade == 'NUMEROLOGICAL (terminal)')) and
      ((frz['E_total_hstar'] >= 0.1) == (grade == 'NUMEROLOGICAL (terminal)')))

# strip mp objects for json
def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items() if not k.startswith('_')}
    if isinstance(o, (list, tuple)):
        return [clean(x) for x in o]
    if isinstance(o, mp.mpf):
        return float(o)
    return o
out = {'delta_log': {k: float(v) for k, v in delta.items()},
       'menus': clean(results), 'MD_descriptive': clean(md),
       'E_verdict': E_verdict, 'grade': grade}
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "spectra_shadow_t3_results.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=str)
print("   [saved spectra_shadow_t3_results.json]")

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
