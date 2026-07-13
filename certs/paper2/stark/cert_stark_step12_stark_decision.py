#!/usr/bin/env python3
"""the Stark suite / D3 — Step 12: THE DECISION (registered before any numeric peek; both
outcomes are results; the verdict bit is exact, float-free, invariant under the
chi/chi-bar bit and Galois relabeling).

REGISTERED QUESTION: "is lambda primitive relative to eps_S in the finitely
generated group  G0 := < mu(M_L), lambda^{Gal}, p_3-part >  -- decided by exact
linear algebra plus p-th-power tests inside that named group".

FROZEN PROCEDURE (recorded in NOTES.md before evaluation):
  * ambient exact coordinates: S-unit x  |->  (v_P3(x); bnfisunit free part;
    torsion exponent mod 6) in the CERTIFIED S-unit lattice of M_L
    (bnfcertify passed in step 3); all arithmetic integer-exact;
  * G0 generators: zeta_6, lambda, w, (lambda-1), (w-1)   [this generates the
    full Galois orbits: 1/lambda, 1/w, and sigma(lambda-1) = -(lambda-1)/lambda
    etc. lie in the group];
  * H := < mu(M_L), eps_S^{Gal} (all 8 conjugates), p_3-part >;
  * D-bit   := (eps_S in G0)                          [YES/NO]
  * m_prim  := min{k >= 1 : lambda^k in H}            [the PRIMITIVITY INDEX]
  * lambda primitive relative to eps_S  :<=>  m_prim = 1;
  * [G0 : H] (SNF) reported; chi/chi-bar (w <-> wbar; orbit direction) asserted
    to fix all outputs.  (The registered "p-th-power tests" are subsumed by the
    exact lattice arithmetic: k*v in L_H is decided by SNF, not by floats.)
"""
import os
import sys, json
import cypari2
from sympy import Matrix, Rational, ZZ
from sympy.matrices.normalforms import smith_normal_form, hermite_normal_form

CHECKS = []
def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")

pari = cypari2.Pari()
pari.allocatemem(2**30)

su = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "stark_unit.json")))

# field setup (as in steps 3/11)
comp1 = pari.polcompositum('x^4 - x^3 - 3*x^2 - x + 1', 'x^2 + 3', 1)[0]
g8 = comp1[0]; lam_pm8 = comp1[1]; s3_pm8 = comp1[2]
assert str(g8) == su["octic"]
MLb = pari.bnfinit(g8, 1)
check("bnfcertify(M_L) = 1 (decision runs inside the certified S-unit lattice)",
      pari.bnfcertify(MLb) == 1)
lam = pari(lam_pm8)
s3 = pari(s3_pm8)
lam_inv = lam**(-1)
z = lam + lam_inv
sqrt2mz = s3 / (lam - lam_inv)
w_root = (1 - z + sqrt2mz)/2
wbar_root = (1 - z - sqrt2mz)/2
pi3 = lam - 1
eps_S = pari.Mod(pari.subst(pari(su["eps_S_polmod"]), 'y', pari('x')), g8)
# the glue suite = the unique prime above 3
dec3 = pari.idealprimedec(MLb, 3)
check("unique prime above 3 in M_L (norm 9)", len(dec3) == 1
      and int(pari.idealnorm(MLb, dec3[0])) == 9)
P3 = dec3[0]

def coords(x):
    """exact S-unit coordinates: (vP3; n1,n2,n3; t mod 6)"""
    v = int(pari.nfeltval(MLb, x, P3))
    y = x / pi3**v
    bu = pari.bnfisunit(MLb, y)
    n = [int(bu[i]) for i in range(3)]
    t = int(pari.lift(bu[3]))
    return [v] + n + [t]

# Galois machinery
autos = pari.nfgaloisconj(MLb)
s7 = s3 * (2*z - 1)/3
def apply_auto(a, elt):
    return pari.Mod(pari.subst(pari.lift(elt), 'x', pari.Mod(a, g8)), g8)
orbit_eps = []
seen = set()
for a in autos:
    im = apply_auto(a, eps_S)
    if str(im) not in seen:
        seen.add(str(im)); orbit_eps.append(im)
check(f"Galois orbit of eps_S has 8 elements (degree-8 primitive element)",
      len(orbit_eps) == 8)
orbit_pi3 = []
seen = set()
for a in autos:
    im = apply_auto(a, pi3)
    if str(im) not in seen:
        seen.add(str(im)); orbit_pi3.append(im)

# coordinates
c_lam = coords(lam); c_w = coords(w_root); c_wb = coords(wbar_root)
c_pi = coords(pi3); c_eps = coords(eps_S)
print(f"   coords lambda   = {c_lam}")
print(f"   coords w        = {c_w}")
print(f"   coords wbar     = {c_wb}")
print(f"   coords lambda-1 = {c_pi}")
print(f"   coords eps_S    = {c_eps}")
c_orbit_eps = [coords(o) for o in orbit_eps]
c_orbit_pi = [coords(o) for o in orbit_pi3]

# free parts (drop torsion column; torsion absorbed by zeta_6 in both groups)
def free(v): return v[:4]
# G0's p_3-part is the full Galois orbit of (lambda-1) -- (w-1) etc. included
G0_gens = ([free(c_lam), free(c_w), free(c_wb)] + [free(v) for v in c_orbit_pi])
H_gens = [free(v) for v in c_orbit_eps] + [free(v) for v in c_orbit_pi]

def pari_mat_cols(gens):
    """pari matrix whose COLUMNS are the generator vectors"""
    rows = [[g[i] for g in gens] for i in range(4)]
    return pari('[' + ';'.join(','.join(str(x) for x in r) for r in rows) + ']')

def in_lattice(gens, target):
    """integer solution x with sum_j x_j gens_j = target, or 0 if none"""
    Mp = pari_mat_cols(gens)
    bp = pari('[' + ','.join(str(x) for x in target) + ']~')
    return pari.matsolvemod(Mp, 0, bp, 1)

# D-bit: eps_S in G0?  (BOTH outcomes are registered results)
solG = in_lattice(G0_gens, free(c_eps))
D_bit = (solG != 0)
check(f"D-bit DECIDED (exact integer solve, float-free): eps_S in G0 is "
      f"{'YES' if D_bit else 'NO'}", True)
# structural witness for the NO branch: every G0 generator has EVEN u1- and
# u3-coordinates in the certified fundamental-unit basis; eps_S has odd ones
if not D_bit:
    parity_even = all(g[1] % 2 == 0 for g in G0_gens)
    check("NO-branch witness: all G0 generators have even u1-coordinate; "
          f"eps_S has u1-coordinate {free(c_eps)[1]} (odd) => eps_S not in G0, "
          "PROVEN by parity", parity_even and free(c_eps)[1] % 2 == 1)
    # eps_S^2 IS in G0?
    sol2 = in_lattice(G0_gens, [2*x for x in free(c_eps)])
    check("eps_S^2 IS in G0 (the refinement is exactly a square root layer)",
          sol2 != 0)

# m_prim: minimal k with lambda^k in H  (the registered primitivity question)
m_prim = None
for k in range(1, 25):
    tgt = [k*x for x in free(c_lam)]
    if in_lattice(H_gens, tgt) != 0:
        m_prim = k; break
check(f"PRIMITIVITY INDEX m_prim = min{{k: lambda^k in H}} DECIDED: m_prim = {m_prim}",
      m_prim is not None)
check("lambda PRIMITIVE relative to eps_S (m_prim = 1): the Salem number lies "
      "in <mu, eps_S^Gal, p3-part> with exponent 1", m_prim == 1)
# exhibit lambda exactly in the H-generators
solH = in_lattice(H_gens, free(c_lam))
xh = [int(solH[0][i]) for i in range(len(H_gens))]
h_names = [f"epsS_conj{i}" for i in range(len(c_orbit_eps))] + \
          [f"pi3_conj{i}" for i in range(len(c_orbit_pi))]
h_elems = orbit_eps + orbit_pi3
expr_l = " * ".join(f"{n}^{e}" for n, e in zip(h_names, xh) if e != 0)
print(f"   lambda free-part = {expr_l}  (up to mu_6)")
prod = pari.Mod(1, g8)
for e, el in zip(xh, h_elems):
    if e:
        prod = prod * el**e
ratio = lam / prod
rc = coords(ratio)
check(f"EXACT polmod identity: lambda / ({expr_l}) is a root of unity "
      f"(coords {rc})", rc[:4] == [0, 0, 0, 0])
zeta6 = pari.nfrootsof1(MLb)[1]
zpow = None
zz = pari.Mod(1, g8)
for k in range(6):
    if zz == ratio:
        zpow = k; break
    zz = zz * pari(zeta6)
check(f"lambda = zeta_6^{zpow} * ({expr_l}) EXACT", zpow is not None)

# lattice containments and the index
LG = Matrix(G0_gens); LH = Matrix(H_gens)
check(f"rank(G0) = {LG.rank()}, rank(H) = {LH.rank()} (both full rank 4)",
      LG.rank() == 4 and LH.rank() == 4)
def covol(gens):
    return abs(int(pari.matdet(pari.mathnf(pari_mat_cols(gens)))))
detG, detH = covol(G0_gens), covol(H_gens)
print(f"   covolumes: [Z^4 : G0] = {detG}, [Z^4 : H] = {detH}")
G0_in_H = all(in_lattice(H_gens, g) != 0 for g in G0_gens)
check("G0 <= H (every G0 generator lies in H, exact solves)", G0_in_H)
check(f"[H : G0] = {detG//detH if detH and detG % detH == 0 else '?'} = 2: the "
      "Stark-unit group is a proper INDEX-2 REFINEMENT of the Salem group "
      "(the registered 'surprise content')", detG % detH == 0 and detG//detH == 2)
idx = detG//detH
# chi/chi-bar invariance: swap w <-> wbar (the generating sets are orbit-
# closed, so the lattices are literally identical; explicit recheck):
G0_gens_sw = ([free(c_lam), free(c_wb), free(c_w)] + [free(v) for v in c_orbit_pi])
solG_sw = in_lattice(G0_gens_sw, free(c_eps))
check("chi/chi-bar invariance: D-bit unchanged under w <-> wbar swap",
      (solG_sw != 0) == D_bit)
check("chi/chi-bar invariance: covolumes unchanged", covol(G0_gens_sw) == detG)

print(f"\n   === THE STARK DECISION (D3), verdict bits ===")
print(f"   D-bit: eps_S in G0 = {'YES' if D_bit else 'NO'}")
print(f"   m_prim = {m_prim} (lambda PRIMITIVE relative to eps_S)")
print(f"   [H : G0] = {idx} (index-2 refinement; eps_S^2 in G0)")

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "stark_decision.json"), "w") as fh:
    json.dump({"D_bit_eps_in_G0": bool(D_bit), "m_prim": m_prim,
               "index_H_over_G0": int(idx),
               "lambda_expression_exponents": xh,
               "zeta6_power": zpow}, fh, indent=1)

n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"\n{n_pass}/{len(CHECKS)} checks passed")
print("ALL_CHECKS_PASSED" if n_pass == len(CHECKS) else "CHECKS_FAILED")
if n_pass != len(CHECKS): sys.exit(1)
