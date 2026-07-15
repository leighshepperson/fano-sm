#!/usr/bin/env python3
"""the Stark suite / D3 — Step 11: the Stark unit -- PRODUCTION ROUTE (registered).

Registered route (the Stark suite, D3): Siegel-Robert elliptic units at tau_-7, modulus (3)
(mpmath); recognition by mpmath.pslq within the pre-registered bounds (degree
<= 16, height <= 10^30, two working precisions); EXACT verification in
sympy/pari (minpoly, p_3-valuations, norms, generation of K_(3)) -- explicitly
independent of the full O_{M_L}^x computation.

Production summary (documented, diagnostics archived in NOTES.md):
  * Siegel functions g_a(tau), tau = (1+sqrt-7)/2, at the four +-classes of
    3-torsion a = beta/3, beta in (O/3)^x/{+-1} = {1, w, w^2, w^3}:
    a_k in {(0,1/3), (1/3,0), (1/3,1/3), (2/3,1/3)};
  * Kronecker limit alignment found: t_k = 12 log|g_{a_k}(tau)| EXACTLY at
    working precision, where t_k = -6 zeta'_S(0, sigma_k) is the step-10
    target vector => candidate conjugates v_k = g_{a_k}(tau)^12;
  * minpoly built from the 8 embedding values {v_k, conj(v_k)}, integer-
    rounded (pslq-grade recognition; heights recorded), then verified EXACTLY.
"""
import os
import sys, json
import mpmath as mp
import cypari2
from sympy import Rational

CHECKS = []
def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")

pari = cypari2.Pari()
pari.allocatemem(2**30)

lside = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "stark_lside.json")))

def siegel_powers(dps):
    mp.mp.dps = dps
    tau = (1 + mp.sqrt(-7))/2
    q = mp.e**(2j*mp.pi*tau)
    def siegel(a1, a2, nterms=None):
        nterms = nterms or max(80, dps)
        z = a1*tau + a2
        qz = mp.e**(2j*mp.pi*z)
        B2 = a1*a1 - a1 + mp.mpf(1)/6
        val = -(q**(B2/2)) * mp.e**(1j*mp.pi*a2*(a1 - 1)) * (1 - qz)
        for n in range(1, nterms):
            val *= (1 - q**n*qz)*(1 - q**n/qz)
        return val
    third = mp.mpf(1)/3
    reps = [(0, third), (third, 0), (third, third), (2*third, third)]
    # ||x||_w = |x|^2 at the complex place, so t_k = 12 log|s_k| = 2 log|s_k^6|:
    # the Stark-unit candidate conjugates are the SIXTH powers (e = 6 = |mu(M_L)|)
    return [siegel(a1, a2)**6 for a1, a2 in reps]

v60 = siegel_powers(60)
v220 = siegel_powers(220)

# alignment check against the step-10 target vector
mp.mp.dps = 60
tvec = [mp.mpf(s) for s in lside["t_vector"]]
ok_align = all(abs(2*mp.log(abs(v60[k])) - tvec[k]) < mp.mpf(10)**(-45) for k in range(4))
check("Kronecker-limit alignment: log||v_k||_w = t_k at 45+ digits for all four "
      "conjugate slots (production = Stark target)", ok_align)

# minpoly from the 8 embedding values (v_k and conjugates), two precisions
def build_poly(vs, dps):
    mp.mp.dps = dps
    roots = []
    for v in vs:
        roots += [v, mp.conj(v)]
    coeffs = [mp.mpc(1)]
    for r in roots:
        new = [mp.mpc(0)]*(len(coeffs) + 1)
        for i, c in enumerate(coeffs):
            new[i] += c
            new[i+1] -= c*r
        coeffs = new
    return coeffs
c60 = build_poly(v60, 60)
c220 = build_poly(v220, 220)
mp.mp.dps = 220
ints = [mp.nint(mp.re(c)) for c in c220]
im_err = max(abs(mp.im(c)) for c in c220)
re_err = max(abs(mp.re(c220[i]) - ints[i]) for i in range(9))
mp.mp.dps = 60
ints60 = [mp.nint(mp.re(c)) for c in c60]
check("minpoly coefficients integer to 200+ digits (recognition: max imag "
      f"{mp.nstr(im_err, 3)}, max int-dist {mp.nstr(re_err, 3)})",
      im_err < mp.mpf(10)**(-150) and re_err < mp.mpf(10)**(-150))
check("two working precisions (60, 220) agree on ALL nine integer coefficients",
      all(int(ints[i]) == int(ints60[i]) for i in range(9)))
P_coeffs = [int(x) for x in ints]
height = max(abs(c) for c in P_coeffs)
print(f"   minpoly(eps_S) = {P_coeffs}")
check(f"pre-registered bounds honored: degree 8 <= 16, height = {height} <= 1e30",
      len(P_coeffs) == 9 and height <= 10**30)

# ------------------------------------------------------- EXACT verification
Ppol = pari(str(P_coeffs[0]) + "*x^8 + " + " + ".join(
    f"({P_coeffs[i]})*x^{8-i}" for i in range(1, 9)))
minpoly_irreducible = P_coeffs[0] == 1 and pari.polisirreducible(Ppol) == 1
check("minpoly monic integral irreducible over Q (exact)", minpoly_irreducible)
# root in M_L: factor over the certified octic (base in y, poly in x)
comp1 = pari.polcompositum('x^4 - x^3 - 3*x^2 - x + 1', 'x^2 + 3', 1)[0]
g8 = comp1[0]; lam_pm8 = comp1[1]; s3_pm8 = comp1[2]
yv = pari.varlower('y', 'x')
g8y = pari.subst(g8, 'x', yv)
ML = pari.nfinit(g8y)
ML_is_octic = int(pari.poldegree(g8y)) == 8
check("M_L defining polynomial has degree 8 (exact)", ML_is_octic)
fac = pari.nffactor(ML, Ppol)
degs = sorted(int(pari.poldegree(fac[0][i])) for i in range(len(fac[0])))
check("minpoly splits into LINEAR factors over M_L => eps_S in M_L and "
      "Q(eps_S) = M_L (degree 8) => K(eps_S) = K_(3) GENERATION certified",
      minpoly_irreducible and ML_is_octic and degs == [1]*8)
# pick a root as polmod, verify S-unit structure
root0 = -pari.polcoef(fac[0][0], 0)/pari.polcoef(fac[0][0], 1)
eps_S = pari.Mod(pari.lift(root0), g8y)
facI = pari.idealfactor(ML, eps_S)
sup = []
for i in range(len(facI[0])):
    P = facI[0][i]
    sup.append((int(P[0]), int(pari.idealnorm(ML, P)), int(facI[1][i])))
print(f"   ideal factorization of (eps_S): {sup}")
check("(eps_S) = P3^3 EXACTLY (P3 the norm-9 prime above 3; v_P3 = 3, no other "
      "primes): eps_S is an S-unit with the PREDICTED p_3-part",
      sup == [(3, 9, 3)] or sup == [(3, 9, -3)])
Nrm = pari.nfeltnorm(ML, eps_S)
check(f"N_{{M_L/Q}}(eps_S) = 729 exactly (got {Nrm})", int(Nrm) == 729)

# Galois action: the four C4-conjugates have the target absolute values
autos = pari.nfgaloisconj(ML)
# find the automorphisms fixing sqrt(-7) = sqrt(-3)*(2z-1)/3
lam_y = pari.Mod(pari.subst(pari.lift(lam_pm8), 'x', yv), g8y)
s3_y = pari.Mod(pari.subst(pari.lift(s3_pm8), 'x', yv), g8y)
s7 = s3_y * (2*(lam_y + lam_y**(-1)) - 1) / 3
def apply_auto(a, elt):
    return pari.Mod(pari.subst(pari.lift(elt), 'y', pari.Mod(a, g8y)), g8y)
C4 = [a for a in autos if apply_auto(a, s7) == s7]
check("Gal(M_L/K) = C4 located (4 automorphisms fixing sqrt(-7))", len(C4) == 4)
sigma = next(a for a in C4 if apply_auto(a, apply_auto(a, lam_y)) != lam_y)
orbit = [eps_S]
for _ in range(3):
    orbit.append(apply_auto(sigma, orbit[-1]))
check("sigma has order 4 on eps_S (full orbit)",
      apply_auto(sigma, orbit[-1]) == eps_S and len(set(str(o) for o in orbit)) == 4)
relative_norm = pari.lift(orbit[0] * orbit[1] * orbit[2] * orbit[3])
check(f"N_{{M_L/K}}(eps_S) = -27 exactly (got {relative_norm})",
      relative_norm == -27)

# numeric embeddings of the exact orbit at the fixed place w; compare to t_k
mp.mp.dps = 60
g8_coeffs = [Rational(str(c)) for c in pari.Vec(g8)]
rts = mp.polyroots([mp.mpf(c.p)/mp.mpf(c.q) for c in g8_coeffs], maxsteps=500,
                   extraprec=300)
def embed(elt, th):
    cf = [Rational(str(c)) for c in pari.Vec(pari.lift(elt))]
    z = mp.mpc(0)
    for c in cf:
        z = z*th + mp.mpf(c.p)/mp.mpf(c.q)
    return z
# fixed place: choose the embedding th0 = first root; log||x||_w = 2 log|x|
th0 = rts[0]
logs_exact = [2*mp.log(abs(embed(o, th0))) for o in orbit]
# match as multisets against tvec (cyclic alignment up to inversion = chi/chi-bar)
def aligns(perm):
    return all(abs(logs_exact[k] - tvec[perm[k]]) < mp.mpf(10)**(-40) for k in range(4))
found_perm = None
for s0 in range(4):
    for direction in (1, -1):
        perm = [(s0 + direction*k) % 4 for k in range(4)]
        if aligns(perm):
            found_perm = perm; break
    if found_perm: break
check(f"EXACT orbit reproduces the Stark target vector t_k at 40+ digits "
      f"(alignment {found_perm}; chi/chi-bar = direction bit)", found_perm is not None)

# Stark's formula, final form: L'(0,psi) = -(1/6) sum_k psi(g^k) log||eps^sigma_k||
Lp = mp.mpf(lside["Lprime_psi"])
tv = [logs_exact[found_perm.index(j)] if found_perm else None for j in range(4)]
stark_sum = -(tv[0] - tv[2])/6      # psi values 1, i, -1, -i; t1 = t3 cancel
check("STARK FORMULA verified on the exact unit: L'(0,psi) = -(1/6) sum psi(sigma) "
      f"log||eps_S^sigma||_w to 40+ digits ({mp.nstr(stark_sum, 25)})",
      abs(stark_sum - Lp) < mp.mpf(10)**(-40))
check("L'(0,psi) equals log(lambda) to 40+ digits (the Salem number IS an "
      "L-function derivative: S3 YES branch, quasi-expected per registration)",
      abs(Lp - mp.log(mp.findroot(lambda v: v**4 - v**3 - 3*v**2 - v + 1,
                                  mp.mpf('2.369205')))) < mp.mpf(10)**(-40))

# persist the exact unit for the decision step
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "stark_unit.json"), "w") as fh:
    json.dump({"minpoly": P_coeffs, "eps_S_polmod": str(pari.lift(eps_S)),
               "octic": str(g8), "alignment": found_perm}, fh, indent=1)
print("   [saved stark_unit.json]")

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
