#!/usr/bin/env python
"""the Stark suite adversarial twin — script 3: the Stark unit eps_S and the EXACT identity chain.

Claims under test (all treated as suspect):
  * eps_S with minpoly g = x^8+36x^6+270x^4+4131x^2+729 lies in M_L = K_(3),
    (eps_S) = P_3^3 (norm 3^6), generates K_(3) over K;
  * Stark relation L'(0,psi^j) = -(1/e) sum_sigma psi^j(sigma) log||eps_S^sigma||_w
    holds for all four characters at >= 40 digits, e = |mu(M_L)| = 6,
    ||.||_w = NORMALIZED absolute value (square of complex modulus)  [convention
    fork tested both ways];
  * EXACT chain: N_{M_L/K}(eps_S) = +-27;  sigma^2(eps)/eps = zeta * (word in the
    Galois orbit of lambda) with ||.||_w = lambda^6;  sigma(that word) has
    ||.||_w = 1; hence t_1 - t_{sigma^2} = -6 log lambda and t_sigma = t_{sigma^3}
    EXACTLY, giving L'(0,psi) = log lambda exactly once eps_S is pinned to the
    true Stark unit by a unit-lattice height gap.
"""
import cypari2
import mpmath as mp
import sys
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import hermite_normal_form

pari = cypari2.Pari()
pari.allocatemem(2**31, silent=True)
PREC = 130
pari.default("realprecision", PREC)
mp.mp.dps = PREC

PASS, FAIL, RESULTS = [], [], {}
def check(name, ok, detail=""):
    ok = bool(ok)
    RESULTS[name] = ok
    tag = "[PASS]" if ok else "[FAIL]"
    (PASS if ok else FAIL).append(name)
    print(f"{tag} {name}" + (f"  -- {detail}" if detail else ""))

# ---------------------------------------------------------------- field and unit
pari('g = y^8 + 36*y^6 + 270*y^4 + 4131*y^2 + 729')
pari('M = bnfinit(g, 1)')
check("bnfcertify_M", int(pari('bnfcertify(M)')) == 1)
check("eps_minpoly_monic_irreducible_degree_8",
      int(pari('polisirreducible(g)')) == 1 and int(pari('poldegree(g)')) == 8)
check("h(M_L)=1", str(pari('M.cyc')) == "[]")
check("mu(M_L)=6", int(pari('M.tu[1]')) == 6)
pari('eps = Mod(y, g)')
pari('P3 = idealprimedec(M, 3)[1]')
check("(eps)=P3^3", int(pari('nfeltval(M, eps, P3)')) == 3 and int(pari('nfeltnorm(M, eps)')) == 729,
      f"v_P3(eps)={pari('nfeltval(M, eps, P3)')}, N(eps)={pari('nfeltnorm(M, eps)')} = 3^6")
# norm 3^6 = N(the glue suite)^3 and v=3 => ideal is exactly the glue suite^3 (no room for other primes)

# ---------------------------------------------------------------- Galois C4
pari('s7 = nfroots(M, x^2 + 7)[1]')
pari('gc = nfgaloisconj(M)')
check("s7_is_sqrt_minus7_in_M", str(pari('s7^2 + 7 == 0')) == '1')
fixers = [i for i in range(1, 9)
          if str(pari(f'nfgaloisapply(M, gc[{i}], s7) == s7')) == '1']
check("Gal(M/K)_has_order_4", len(fixers) == 4, f"fixers of sqrt(-7): {fixers}")
check("eps_generates_K3_over_K",
      RESULTS["eps_minpoly_monic_irreducible_degree_8"]
      and RESULTS["s7_is_sqrt_minus7_in_M"]
      and RESULTS["Gal(M/K)_has_order_4"],
      "[Q(eps):Q]=8, K=Q(sqrt(-7)) is contained in M_L, hence K(eps)=M_L")
# orders; pick a generator sigma (order 4)
sig = None
for i in fixers:
    pari(f'b1 = nfgaloisapply(M, gc[{i}], eps)')
    pari('b2 = nfgaloisapply(M, gc[%d], b1)' % i)
    o1 = str(pari('b1 == eps')) == '1'
    o2 = str(pari('b2 == eps')) == '1'
    if not o1 and not o2:
        sig = i  # order 4
check("C4_generator_found", sig is not None, f"sg = gc[{sig}]")
pari(f'sg = gc[{sig}]')
# orbit of eps under C4: eps, s(eps), s2(eps), s3(eps)
pari('e0 = eps')
pari('e1 = nfgaloisapply(M, sg, e0)')
pari('e2 = nfgaloisapply(M, sg, e1)')
pari('e3 = nfgaloisapply(M, sg, e2)')
check("sigma_order_4", str(pari('nfgaloisapply(M, sg, e3) == e0')) == '1')

# exact relative norm
pari('Nrel = e0 * e1 * e2 * e3')
nrel = pari('lift(Nrel)')
check("N_{M/K}(eps)=-27_exact", str(nrel) == "-27", f"N_rel = {nrel}")

# ---------------------------------------------------------------- roots of f in M
pari('lams = nfroots(M, x^4 - x^3 - 3*x^2 - x + 1)')
check("f_splits_in_M", int(str(pari('#lams'))) == 4)
# lambda-orbit exponent vectors in the full unit group (units: val_P3 = 0)
lam_exps = []
for i in range(1, 5):
    v = pari(f'bnfisunit(M, lams[{i}])')
    lam_exps.append([int(str(v[j])) for j in range(3)] + [int(str(pari(f'lift(bnfisunit(M, lams[{i}])[4])')))])
    check(f"lam{i}_is_unit", int(pari(f'nfeltval(M, lams[{i}], P3)')) == 0)
print("   lambda exponent vectors [u1,u2,u3 | zeta^k]:", lam_exps)

# ---------------------------------------------------------------- q = sigma^2(eps)/eps
pari('q = e2 / e0')
check("q_is_unit", int(pari('nfeltval(M, q, P3)')) == 0 and abs(int(pari('nfeltnorm(M, q)'))) == 1)
qv = pari('bnfisunit(M, q)')
q_free = [int(str(qv[j])) for j in range(3)]
q_tor = int(str(pari('lift(bnfisunit(M, q)[4])')))
print("   q exponents:", q_free, "| zeta^", q_tor)

# solve q_free = sum n_i * lam_free_i over Z
A = Matrix([[lam_exps[i][j] for i in range(4)] for j in range(3)])  # 3x4
b = Matrix(q_free)
sol = A.gauss_jordan_solve(b, freevar=True) if False else None
# brute integer solve via HNF: find particular solution
from sympy import symbols, linsolve
import itertools
part = None
for n in itertools.product(range(-6, 7), repeat=4):
    if A * Matrix(n) == b:
        part = list(n); break
check("q_in_lambda_orbit_lattice", part is not None, f"q_free = sum n_i lam_i with n = {part}")

# exact verification incl. torsion: q / prod lam_i^{n_i} must be exact power of zeta6
if part is not None:
    pari('qq = q')
    for i, n in enumerate(part):
        pari(f'qq = qq / lams[{i+1}]^({n})')
    # qq should be a root of unity: qq^6 == 1
    check("q_word_exact_up_to_mu6", str(pari('qq^6 == 1')) == '1',
          f"q = zeta6^k * prod lam_i^{part}")
    ztor = [k for k in range(6) if str(pari(f'qq == M.tu[2]^{k}')) == '1']
    print("   q = zeta6^%s * prod lam_i^%s  (exact)" % (ztor, part))
else:
    check("q_word_exact_up_to_mu6", False,
          "no integral expression of q in the lambda-orbit lattice was found")

# ---------------------------------------------------------------- embeddings
# distinguished place w := first complex root of g
rts = pari('polroots(g)')
w_root = mp.mpc(str(pari('polroots(g)[1]').real()), str(pari('polroots(g)[1]').imag()))
def embed(elt_name):
    lp = pari(f'lift({elt_name})')
    cs = [mp.mpf(str(pari(f'polcoeff(lift({elt_name}), {k})'))) for k in range(8)]
    return mp.fsum([cs[k] * w_root**k for k in range(8)])

# absolute values of the four lambda roots at w: exactly {lam, 1/lam, 1, 1}
lam_abs = []
for i in range(1, 5):
    a = abs(embed(f'lams[{i}]'))
    lam_abs.append(a)
lam_val = mp.mpf(str(pari('polroots(x^4-x^3-3*x^2-x+1)[2]').real()))  # real root >1? identify below
# recompute lambda>1 from mpmath for safety
lroots = mp.polyroots([1, -1, -3, -1, 1], maxsteps=200, extraprec=200)
lam_num = max(r.real for r in lroots if abs(r.imag) < mp.mpf(10)**-100)
# classify exponents e_i: |lam_i|_w = lam^{e_i}, e_i in {1,-1,0}
e_class = []
for a in lam_abs:
    if abs(a - lam_num) < mp.mpf(10)**-50: e_class.append(1)
    elif abs(a - 1/lam_num) < mp.mpf(10)**-50: e_class.append(-1)
    elif abs(a - 1) < mp.mpf(10)**-50: e_class.append(0)
    else: e_class.append(None)
check("lambda_orbit_abs_classification", sorted(x for x in e_class if x is not None) == [-1, 0, 0, 1]
      and None not in e_class, f"log_lam|lam_i|_w = {e_class}")

# ||q||_w = lam^{2m} with m = sum n_i e_i  (normalized abs = square)
m_exp = sum(n * e for n, e in zip(part, e_class))
check("q_abs_is_lambda^3", m_exp == 3, f"|q|_w = lambda^{m_exp} exactly (claim: 3)")

# sigma(q): permutation of lambda roots under sigma
pari('sq = nfgaloisapply(M, sg, q)')
perm = []
for i in range(1, 5):
    pari(f'sl{i} = nfgaloisapply(M, sg, lams[{i}])')
    for j in range(1, 5):
        if str(pari(f'sl{i} == lams[{j}]')) == '1':
            perm.append(j - 1); break
check("sigma_permutes_lambda_orbit", len(perm) == 4, f"perm = {perm}")
m_exp_sq = sum(n * e_class[perm[i]] for i, n in enumerate(part))
check("sigma_q_abs_is_1", m_exp_sq == 0, f"|sigma(q)|_w = lambda^{m_exp_sq} exactly (claim: 0)")

# ---------------------------------------------------------------- t_sigma and Stark relations
t = []
for nm in ('e0', 'e1', 'e2', 'e3'):
    t.append(2 * mp.log(abs(embed(nm))))   # normalized absolute value: |.|^2
print("   t_sigma (normalized):", [mp.nstr(x, 25) for x in t])

log3 = mp.log(3); loglam = mp.log(lam_num)
eps21 = (5 + mp.sqrt(21)) / 2

# anchors (exact classical values):
anchor0 = -log3                      # zeta'_{K,S}(0) = -(h_S R_S / w_S) = -log 3
anchor2 = mp.log(eps21) / 3          # L'(0,psi^2) = L(0,chi_-3) L'(0,chi_21) = (1/3) log eps21
# L'(0,psi) from pari (independent of script 2's theta route)
pari('Kb = bnfinit(w^2+7, 1); B = bnrinit(Kb, 3, 1)')
Lp1 = mp.mpf(str(pari('lfun(lfuncreate([B, [1]]), 0, 1)')))
Lp3 = mp.mpf(str(pari('lfun(lfuncreate([B, [3]]), 0, 1)')))
check("pari_L'_psi_eq_psibar", abs(Lp1 - Lp3) < mp.mpf(10)**-100)

# Stark relations, e = 6; psi(sigma) = i (fork A) or -i (fork B):
I = mp.mpc(0, 1)
def rel(j, fork):
    z = I if fork == 0 else -I
    return -(mp.fsum(z**(j * k) * t[k] for k in range(4))) / 6

res = {}
for fork in (0, 1):
    r0 = rel(0, fork) - anchor0
    r1 = rel(1, fork) - Lp1
    r2 = rel(2, fork) - anchor2
    r3 = rel(3, fork) - Lp3
    res[fork] = max(abs(r0), abs(r1), abs(r2), abs(r3))
    print(f"   fork {fork}: residuals = {[mp.nstr(abs(x),3) for x in (r0,r1,r2,r3)]}")
check("stark_relation_all_4_chars_>=40_digits", min(res.values()) < mp.mpf(10)**-40,
      f"max residual (best fork) = {mp.nstr(min(res.values()), 3)}")
check("stark_relation_>=100_digits", min(res.values()) < mp.mpf(10)**-100,
      f"(stronger) {mp.nstr(min(res.values()), 3)}")
check("chi_chibar_forks_both_work", max(res.values()) < mp.mpf(10)**-40,
      "t_sigma = t_sigma^3 makes the relation fork-invariant")

# convention fork: UNNORMALIZED absolute values (t' = t/2): j=0 anchor fails
r0_un = -(mp.fsum(t)) / 12 - anchor0
check("unnormalized_convention_fails_j0", abs(r0_un) > mp.mpf("0.1"),
      f"with |.|_C the j=0 relation misses by {mp.nstr(abs(r0_un), 5)} (= log sqrt 3)")

# exact identities recap as numbers
check("t1_minus_tsig2_=_-6loglam_numeric", abs((t[0] - t[2]) + 6 * loglam) < mp.mpf(10)**-100)
check("tsig_eq_tsig3_numeric", abs(t[1] - t[3]) < mp.mpf(10)**-100)
check("sum_t_=_6log3_numeric", abs(mp.fsum(t) - 6 * log3) < mp.mpf(10)**-100)

# ---------------------------------------------------------------- height-gap pinning
# fundamental unit log vectors (normalized) at the 4 places; minimal nonzero
# lattice vector => any unit with all |log| below gap/2 is torsion.
fu_logs = []
rts_all = [mp.mpc(str(pari(f'polroots(g)[{k}]').real()), str(pari(f'polroots(g)[{k}]').imag()))
           for k in range(1, 9)]
# take one representative per conjugate pair (4 places)
places = []
for r in rts_all:
    if not any(abs(r - p.conjugate()) < mp.mpf(10)**-50 for p in places):
        places.append(r)
check("four_complex_places", len(places) == 4)
for iu in range(1, 4):
    cs = [mp.mpf(str(pari(f'polcoeff(lift(nfbasistoalg(M, M.fu[{iu}])), {k})'))) for k in range(8)]
    vec = [2 * mp.log(abs(mp.fsum([cs[k] * p**k for k in range(8)]))) for p in places]
    fu_logs.append(vec)
# Shortest vector: brute force over |c_i| <= 8 plus an eigenvalue bound that
# certifies the brute-force radius covers the global minimum.
import itertools as it
def norm2(v): return mp.fsum(x * x for x in v)
minlen = None
for c in it.product(range(-8, 9), repeat=3):
    if c == (0, 0, 0): continue
    v = [mp.fsum(c[i] * fu_logs[i][k] for i in range(3)) for k in range(4)]
    n = norm2(v)
    if minlen is None or n < minlen: minlen = n
gram = mp.matrix(3, 3)
for i in range(3):
    for j in range(3):
        gram[i, j] = mp.fsum(fu_logs[i][k] * fu_logs[j][k] for k in range(4))
eigs = mp.eigsy(gram, eigvals_only=True)
lam_min_gram = min(e.real for e in eigs)
check("gram_positive_definite", lam_min_gram > mp.mpf("1e-3"),
      f"lambda_min(Gram) = {mp.nstr(lam_min_gram, 8)}")
# any c with ||c||^2 > minlen/lam_min has norm^2 >= lam_min*||c||^2 > minlen,
# and minlen/lam_min < 3*8^2 covers the brute-force box:
check("brute_radius_covers_min", minlen / lam_min_gram < 64,
      f"minlen/lam_min = {mp.nstr(minlen/lam_min_gram, 6)} < 64")
check("unit_lattice_gap", minlen > mp.mpf("0.05"),
      f"min |logvec|_2^2 over nonzero units = {mp.nstr(minlen, 10)}")
gap = mp.sqrt(minlen)
# pinning: |t_sigma - t*_sigma| <= (3/2)*4*max_resid  << gap/2
pin_bound = 6 * min(res.values())
check("pinning_bound_beats_gap", pin_bound < gap / 100,
      f"|delta t| <= {mp.nstr(pin_bound, 3)} << gap {mp.nstr(gap, 6)} => eps_S = zeta6^k * eps_Stark")

# ---------------------------------------------------------------- the exact conclusion
# L'(0,psi) = (1/2)[L'(0,psi)+L'(0,psibar)] = -(1/6)(t1 - t_sig2) = log lambda EXACTLY.
chain_prereqs = (
    "bnfcertify_M", "eps_minpoly_monic_irreducible_degree_8",
    "s7_is_sqrt_minus7_in_M", "Gal(M/K)_has_order_4",
    "eps_generates_K3_over_K", "(eps)=P3^3",
    "N_{M/K}(eps)=-27_exact", "sigma_order_4",
    "q_word_exact_up_to_mu6", "lambda_orbit_abs_classification",
    "q_abs_is_lambda^3", "sigma_q_abs_is_1",
    "stark_relation_all_4_chars_>=40_digits", "chi_chibar_forks_both_work",
    "t1_minus_tsig2_=_-6loglam_numeric", "tsig_eq_tsig3_numeric",
    "sum_t_=_6log3_numeric", "unit_lattice_gap",
    "pinning_bound_beats_gap",
)
check("EXACT_IDENTITY_CHAIN_COMPLETE",
      all(RESULTS.get(name, False) for name in chain_prereqs),
      "Stark theorem (im. quad., proven) + pinning + exact words: L'(0,psi) = log lambda")

print()
print(f"checks: {len(PASS)} passed, {len(FAIL)} failed")
print("ALL_CHECKS_PASSED" if not FAIL else "FAILURES: " + ", ".join(FAIL))
if FAIL:
    raise SystemExit(1)
