#!/usr/bin/env python
"""the Stark suite adversarial twin — script 4: float-free group structure of eps_S vs G0.

U_S = S-units of M_L, S = {P_3}: U_S = mu_6 x Z^4 (pari bnfunits basis
[pi, u1, u2, u3], certified bnf).  All statements below are exact integer
linear algebra on bnfisunit exponent vectors; membership/indices via HNF
(sympy, column convention), witnesses re-verified exactly in M_L.

"p_3-part" is ambiguous in the registration; five readings tested:
  A <pi>, B <3>, C Galois orbit of pi, D <lambda-1>, E Galois orbit of
  lambda-1.  (lambda-1 generates the prime of L over 3: N(lambda-1) =
  f(1) = -3, gate-minted currency.)  The claim holds under reading E.
"""
import sys
from functools import reduce
from math import gcd

import cypari2
from sympy import Matrix, Rational, factorint
from sympy.matrices.normalforms import hermite_normal_form as hnf

pari = cypari2.Pari()
pari.allocatemem(2**31, silent=True)
pari.default("realprecision", 60)

PASS, FAIL = [], []
def check(name, ok, detail=""):
    ok = bool(ok)
    tag = "[PASS]" if ok else "[FAIL]"
    (PASS if ok else FAIL).append(name)
    print(f"{tag} {name}" + (f"  -- {detail}" if detail else ""))

pari('g = y^8 + 36*y^6 + 270*y^4 + 4131*y^2 + 729')
pari('M = bnfinit(g, 1)')
pari('P3 = idealprimedec(M, 3)[1]')
pari('US = bnfunits(M, [P3])')
pari('eps = Mod(y, g)')
pari('lams = nfroots(M, x^4 - x^3 - 3*x^2 - x + 1)')
pari('gc = nfgaloisconj(M)')

def sexps(expr):
    v = pari(f'bnfisunit(M, {expr}, US)')
    return [int(str(v[j])) for j in range(4)], int(str(pari(f'lift(bnfisunit(M, {expr}, US)[5])')))

check("US_5_generators", int(str(pari('#US[1]'))) == 5)
check("(pi)=P3", int(pari('nfeltval(M, nffactorback(M, US[1][1]), P3)')) == 1)

lam_v, lam_t, pim_v, pim_t = [], [], [], []
for i in range(1, 5):
    v, t = sexps(f'lams[{i}]'); lam_v.append(v); lam_t.append(t)
    v2, t2 = sexps(f'lams[{i}] - 1'); pim_v.append(v2); pim_t.append(t2)
eps_v, eps_t = sexps('eps')
pi_v = sexps('nffactorback(M, US[1][1])')[0]
three_v = sexps('3')[0]
pigal = [sexps(f'nfgaloisapply(M, gc[{i}], nffactorback(M, US[1][1]))')[0] for i in range(1, 9)]
print("   eps      :", eps_v, "| zeta^", eps_t)
for i in range(4):
    print(f"   lam{i+1}     :", lam_v[i], "| zeta^", lam_t[i], "    lam{0}-1  :".format(i+1), pim_v[i], "| zeta^", pim_t[i])

# (lambda-1) generates the prime of L above 3
check("N_L/Q(lambda-1)=-3", int(pari('nfeltnorm(M, lams[1]-1)')) == 9,
      "N_{M/Q} = (N_{L/Q})^2 = 9; f(1) = -3")
check("v_P3(lambda-1)=1", int(pari('nfeltval(M, lams[1]-1, P3)')) == 1)
pari('Lb = bnfinit(z^4 - z^3 - 3*z^2 - z + 1, 1)')
check("3_in_L_totally_ramified_e4f1",
      str(pari('idealprimedec(Lb,3)[1].e')) == '4' and str(pari('idealprimedec(Lb,3)[1].f')) == '1')

def lat(cols): return hnf(Matrix(cols).T)
def memb(gens, tgt): return lat(gens) == lat(gens + [tgt])
def idx(small, big):
    A, B = lat(small), lat(big)
    if not (A.is_square and B.is_square): return None
    return abs(Rational(A.det(), B.det()))

readings = {
    'A_<pi>': lam_v + [pi_v],
    'B_<3>': lam_v + [three_v],
    'C_pi_Galois_orbit': lam_v + pigal,
    'D_<lambda-1>': lam_v + [pim_v[0]],
    'E_(lambda-1)_Galois_orbit': lam_v + pim_v,
}
results = {}
for name, G0 in readings.items():
    r = lat(G0).cols
    e_in = memb(G0, eps_v)
    e2_in = memb(G0, [2 * x for x in eps_v])
    i2 = idx(G0, G0 + [eps_v])
    results[name] = (r, e_in, e2_in, i2)
    print(f"   {name:28s} rank={r} eps_in={e_in} eps2_in={e2_in} [<G0,eps>:G0]={i2}")

check("eps_NOT_in_G0_all_readings", all(not v[1] for v in results.values()))
check("reading_E_reproduces_claim",
      results['E_(lambda-1)_Galois_orbit'] == (4, False, True, 2),
      "G0 = <mu, lam^Gal, (lam-1)^Gal>: eps not in, eps^2 in, index exactly 2")
check("readings_ABCD_fail_documented",
      all(not results[k][2] for k in ('A_<pi>', 'B_<3>', 'C_pi_Galois_orbit', 'D_<lambda-1>')),
      "convention fork: only the (lambda-1)-orbit reading gives the registered index 2")

# ---------------------------------------------------------------- reading E in detail
G0 = readings['E_(lambda-1)_Galois_orbit']
# parity functional phi(v) = v_pi + v_u1 mod 2
phi = lambda v: (v[0] + v[1]) % 2
check("parity_functional", all(phi(v) == 0 for v in G0) and phi(eps_v) == 1,
      "phi = e_pi + e_u1 mod 2 kills G0, phi(eps_S) = 1  => eps_S not in G0, 2|index")

# exact witness word for eps^2 over G0 generators (torsion absorbed by mu6 in G0)
A = Matrix(G0).T  # 4x8
b = Matrix([2 * x for x in eps_v])
pari_A = '[' + ';'.join(','.join(str(A[i, j]) for j in range(A.cols)) for i in range(4)) + ']'
sol = pari(f'matsolvemod(Mat({pari_A}), 0, {str([2*x for x in eps_v])}~)')
ns = [int(str(sol[j])) for j in range(8)]
check("eps2_witness_solved", list(A * Matrix(ns)) == list(b), f"exponents {ns} on (lam1..4, lam1-1..lam4-1)")
pari('wrd = 1')
for j in range(4):
    pari(f'wrd = wrd * lams[{j+1}]^({ns[j]})')
for j in range(4):
    pari(f'wrd = wrd * (lams[{j+1}]-1)^({ns[4+j]})')
check("eps2_word_exact_mod_mu6", str(pari('(eps^2/wrd)^6 == 1')) == '1')
kk = [k for k in range(6) if str(pari(f'eps^2/wrd == M.tu[2]^{k}')) == '1']
print(f"   eps^2 = zeta6^{kk} * prod lam_i^(n) * prod (lam_i - 1)^(n')   n|n' = {ns[:4]}|{ns[4:]}  (exact)")

# ---------------------------------------------------------------- lambda primitivity
G1 = G0 + [eps_v]
H1 = lat(G1)
check("G1_full_rank", H1.is_square and H1.cols == 4, f"[U_S : G1] = {abs(H1.det())}")
# the distinguished Salem root at w is lams[2] (script 3 classification); all four tested
def vector_content(v):
    return reduce(gcd, (abs(x) for x in v), 0)

for i in range(4):
    lv = lam_v[i]
    # If lv lies in p*G1 for a prime p, then p divides every free coordinate
    # of lv because G1 is a sublattice of Z^4.  Thus factor(content(lv)) is
    # an exhaustive candidate list for a nontrivial mu6-twisted power.
    content = vector_content(lv)
    candidate_primes = sorted(int(p) for p in factorint(content)) if content else []
    check(f"lam{i+1}_power_prime_candidates_exhaustive",
          content == 2 and candidate_primes == [2],
          f"free-coordinate content={content}, candidates={candidate_primes}")
    prim = True
    for p in candidate_primes:
        if memb([[x * p for x in row] for row in G1], lv):
            prim = False
            print(f"   lam{i+1} IS a mu-twisted {p}-th power in G1")
    check(f"lam{i+1}_primitive_in_G1_m_prim_1", content > 0 and prim)

# honest caveat: in the FULL unit group O_{M_L}^x, lambda IS mu6 x (square):
sq_id = None
for k in range(6):
    for s in (2, -2):
        for iu in range(1, 4):
            if str(pari(f'lams[2] == M.tu[2]^{k} * M.fu[{iu}]^({s})')) == '1':
                sq_id = (k, iu, s)
check("caveat_lambda_is_mu_square_in_full_unit_group", sq_id is not None,
      f"lams[2] = zeta6^{sq_id[0]} * u{sq_id[1]}^{sq_id[2]} EXACTLY -- so m_prim in U(M_L) "
      "under the mu-twisted definition would be 2; inside the registered group G1 it is 1")

print()
print(f"checks: {len(PASS)} passed, {len(FAIL)} failed")
print("ALL_CHECKS_PASSED" if not FAIL else "FAILURES: " + ", ".join(FAIL))
if FAIL:
    raise SystemExit(1)
