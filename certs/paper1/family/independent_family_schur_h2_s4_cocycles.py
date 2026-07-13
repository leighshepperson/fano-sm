#!/usr/bin/env python
"""
the Schur unit twin (blind) — Claim 2: H^2(S4; F_2) has dimension 2; the pair
(f(t,t), f(u,u)) (t a transposition, u a double transposition) is a
well-defined cohomological invariant that distinguishes all four classes;
the factor set of the SL(2,7)-preimage extension realises the class with
BOTH lift-order obstructions nontrivial (the 'minus' cover 2.S4^-), while
GL(2,3) (the 'plus' cover) realises (0,1).

Method (fresh): normalised inhomogeneous (bar) cochains over F_2 with GF(2)
bitmask Gaussian elimination:  C^k = maps (S4\\{e})^k -> F_2,
dim H^2 = (dim C^2 - rank d2) - rank d1.

For an involution g and a normalised 2-cocycle f, a section s of the
extension E_f satisfies s(g)^2 = f(g,g) in A = F_2 (since s(g)s(g) =
f(g,g) s(g^2) = f(g,g) s(e) = f(g,g)); coboundaries shift f(g,g) by
(dc)(g,g) = c(g)+c(g)+c(g^2) = c(e) = 0, so f(g,g) is class-invariant, and
conjugation-invariant because conjugate lifts have equal central squares.
Both facts are ALSO verified computationally below.
"""
import sys, random
from itertools import permutations, product

random.seed(20260711)
checks = []
def check(name, ok, extra=""):
    checks.append(ok)
    print(("[PASS] " if ok else "[FAIL] ") + name + (("  " + extra) if extra else ""))

# ---------------- S4 as permutations ----------------------------------------
def pmul(s, t): return tuple(s[t[i]] for i in range(4))
S4 = sorted(permutations(range(4)))
e = (0, 1, 2, 3)
idx = {g: i for i, g in enumerate(S4)}
NT = [g for g in S4 if g != e]                 # 23 nontrivial elements
nt_idx = {g: i for i, g in enumerate(NT)}

def porder(g):
    n, x = 1, g
    while x != e:
        x = pmul(x, g); n += 1
    return n

def sign(g):
    s = 0
    for i in range(4):
        for j in range(i+1, 4):
            if g[i] > g[j]: s += 1
    return s % 2

transpositions = [g for g in S4 if porder(g) == 2 and sign(g) == 1]
dbltrans      = [g for g in S4 if porder(g) == 2 and sign(g) == 0]
assert len(transpositions) == 6 and len(dbltrans) == 3

# ---------------- GF(2) linear algebra with bitmasks -------------------------
def gf2_rank_and_basis(rows, ncols):
    """rows: list of ints (bitmasks). Returns (rank, pivot_dict row-echelon)."""
    pivots = {}   # pivot column -> reduced row
    for r in rows:
        x = r
        while x:
            hb = x.bit_length() - 1
            if hb in pivots:
                x ^= pivots[hb]
            else:
                pivots[hb] = x
                break
    return len(pivots), pivots

def gf2_reduce(x, pivots):
    while x:
        hb = x.bit_length() - 1
        if hb not in pivots: return x
        x ^= pivots[hb]
    return 0

# ---------------- d1 and d2 --------------------------------------------------
NC2 = 23 * 23
def pairbit(g, h): return nt_idx[g] * 23 + nt_idx[h]

# d1: for c = delta_g (g in NT): (dc)(x,y) = c(x)+c(y)+c(xy)
d1_rows = []
for g in NT:
    v = 0
    for x in NT:
        for y in NT:
            bit = 0
            if x == g: bit ^= 1
            if y == g: bit ^= 1
            if pmul(x, y) == g: bit ^= 1
            if bit: v |= 1 << pairbit(x, y)
    d1_rows.append(v)
rank_d1, cob_piv = gf2_rank_and_basis(d1_rows, NC2)

# d2 rows: for each (g,h,k) in NT^3:
#   (df)(g,h,k) = f(h,k) + f(gh,k) + f(g,hk) + f(g,h)   (normalised: f(e,-)=f(-,e)=0)
d2_rows = []
for g in NT:
    for h in NT:
        gh = pmul(g, h)
        for k in NT:
            v = 0
            v ^= 1 << pairbit(h, k)
            v ^= 1 << pairbit(g, h)
            if gh != e: v ^= 1 << pairbit(gh, k)
            hk = pmul(h, k)
            if hk != e: v ^= 1 << pairbit(g, hk)
            if v: d2_rows.append(v)
rank_d2, _ = gf2_rank_and_basis(d2_rows, NC2)

dim_Z2 = NC2 - rank_d2
dim_H2 = dim_Z2 - rank_d1
check("C2.1 dim H^2(S4;F_2) == 2 (normalised bar cochains, GF(2) elimination)",
      dim_H2 == 2, f"dim C^2=529 rank d2={rank_d2} dim Z^2={dim_Z2} rank d1={rank_d1}")
check("C2.2 rank d1 == 22 (i.e. dim Z^1 = Hom(S4,F_2) = 1, the sign map)",
      rank_d1 == 22, f"got {rank_d1}")

# ---------------- helpers: cocycle test, pair invariant ----------------------
def is_cocycle(f):
    """f: dict (g,h)->0/1 on NTxNT, normalised."""
    def F(x, y):
        if x == e or y == e: return 0
        return f[(x, y)]
    for g in NT:
        for h in NT:
            for k in NT:
                if (F(h, k) ^ F(pmul(g, h), k) ^ F(g, pmul(h, k)) ^ F(g, h)) != 0:
                    return False
    return True

def as_vec(f):
    v = 0
    for (g, h), val in f.items():
        if val: v |= 1 << pairbit(g, h)
    return v

def pair_invariant(f):
    tvals = {f[(t, t)] for t in transpositions}
    uvals = {f[(u, u)] for u in dbltrans}
    assert len(tvals) == 1 and len(uvals) == 1, "pair not constant on classes!"
    return (tvals.pop(), uvals.pop())

def in_coboundaries(v):
    return gf2_reduce(v, cob_piv) == 0

# ---------------- factor set of the SL(2,7)-preimage extension ---------------
def mmulp(p):
    def f(A, B):
        a, b, c, d = A; g2, h2, i2, j2 = B
        return ((a*g2 + b*i2) % p, (a*h2 + b*j2) % p,
                (c*g2 + d*i2) % p, (c*h2 + d*j2) % p)
    return f
mul7 = mmulp(7); mul3 = mmulp(3)
I2 = (1, 0, 0, 1)
def mneg(M, p): return tuple((-x) % p for x in M)

SL27 = [M for M in product(range(7), repeat=4) if (M[0]*M[3] - M[1]*M[2]) % 7 == 1]
def rep7(M): return min(M, mneg(M, 7))
def p7mul(A, B): return rep7(mul7(A, B))
e7 = rep7(I2)
PSL = sorted({rep7(M) for M in SL27})

def p7inv(g):
    a, b, c, d = g
    return rep7((d % 7, (-b) % 7, (-c) % 7, a % 7))

# find one S4 subgroup as normaliser of a V4 (fresh, as in c1)
pinvol = [g for g in PSL if g != e7 and p7mul(g, g) == e7]
V4 = None
for i, x in enumerate(pinvol):
    for y in pinvol[i+1:]:
        if p7mul(x, y) == p7mul(y, x):
            V4 = frozenset([e7, x, y, p7mul(x, y)]); break
    if V4: break
H = [g for g in PSL if all(p7mul(p7mul(g, s), p7inv(g)) in V4 for s in V4)]
assert len(H) == 24

# explicit isomorphism S4perm -> H by generator search (fresh mini iso-finder)
def closure2(gens, mul, ee):
    S = {ee}; fr = [ee]
    while fr:
        new = []
        for g in fr:
            for h in gens:
                z = mul(g, h)
                if z not in S: S.add(z); new.append(z)
        fr = new
    return S

def find_iso(Gl, mulG, eG, Hl, mulH, eH):
    def orderf(x, mul, ee):
        n, y = 1, x
        while y != ee: y = mul(y, x); n += 1
        return n
    a, b = None, None
    for x in Gl:
        for y in Gl:
            if len(closure2([x, y], mulG, eG)) == len(Gl): a, b = x, y; break
        if a: break
    oa, ob = orderf(a, mulG, eG), orderf(b, mulG, eG)
    for x in Hl:
        if orderf(x, mulH, eH) != oa: continue
        for y in Hl:
            if orderf(y, mulH, eH) != ob: continue
            phi = {eG: eH}; queue = [eG]; done = {eG}
            while queue:
                g = queue.pop(0)
                for s, t in ((a, x), (b, y)):
                    z = mulG(g, s)
                    if z not in done:
                        phi[z] = mulH(phi[g], t); done.add(z); queue.append(z)
            if len(phi) == len(Gl) and len(set(phi.values())) == len(Hl):
                if all(phi[mulG(g1, g2)] == mulH(phi[g1], phi[g2])
                       for g1 in Gl for g2 in Gl):
                    return phi
    return None

phi7 = find_iso(S4, pmul, e, H, p7mul, e7)
check("C2.3 explicit isomorphism S4 -> S4-subgroup of PSL(2,7) found", phi7 is not None)

def factor_set_from_lifts(phi, lift_choice, mulE, negE, eE):
    """phi: S4->quotient; lift_choice: quotient elt -> matrix lift (identity->I).
    Returns normalised factor set f(g,h) in {0,1} with s(g)s(h) = (+-) s(gh)."""
    s = {g: lift_choice(phi[g]) for g in S4}
    s[e] = eE
    f = {}
    for g in S4:
        for h in S4:
            if g == e or h == e: continue
            prodm = mulE(s[g], s[h])
            tgt = s[pmul(g, h)]
            if prodm == tgt: f[(g, h)] = 0
            elif prodm == negE(tgt): f[(g, h)] = 1
            else: raise RuntimeError("section lift mismatch")
    return f

def liftSL27(q):  # canonical lift: the min representative
    return q
fSL = factor_set_from_lifts(phi7, liftSL27, mul7, lambda M: mneg(M, 7), I2)
check("C2.4 SL(2,7)-preimage factor set is a normalised 2-cocycle", is_cocycle(fSL))
pSL = pair_invariant(fSL)
check("C2.5 SL(2,7)-preimage class has (f(t,t), f(u,u)) == (1,1) "
      "— BOTH lift-order obstructions nontrivial (minus cover)", pSL == (1, 1),
      f"got {pSL}")

# ---------------- factor set of GL(2,3) --------------------------------------
GL23 = [M for M in product(range(3), repeat=4) if (M[0]*M[3] - M[1]*M[2]) % 3 != 0]
def rep3(M): return min(M, mneg(M, 3))
def q3mul(A, B): return rep3(mul3(A, B))
e3 = rep3(I2)
Q3 = sorted({rep3(M) for M in GL23})
phi3 = find_iso(S4, pmul, e, Q3, q3mul, e3)
check("C2.6 explicit isomorphism S4 -> GL(2,3)/{+-I} found", phi3 is not None)
fGL = factor_set_from_lifts(phi3, lambda q: q, mul3, lambda M: mneg(M, 3), I2)
check("C2.7 GL(2,3) factor set is a normalised 2-cocycle", is_cocycle(fGL))
pGL = pair_invariant(fGL)
check("C2.8 GL(2,3) class has (f(t,t), f(u,u)) == (0,1) "
      "— transpositions lift to order 2, double transpositions to order 4 (plus cover)",
      pGL == (0, 1), f"got {pGL}")

# ---------------- the pair distinguishes all four classes --------------------
vSL, vGL = as_vec(fSL), as_vec(fGL)
indep = (not in_coboundaries(vSL)) and (not in_coboundaries(vGL)) \
        and (not in_coboundaries(vSL ^ vGL))
check("C2.9 [fSL], [fGL] are nonzero and distinct in H^2 "
      "(and their sum is nonzero): they form a basis of the 2-dim H^2", indep)

# pair is linear in f; classes: 0, [fGL], [fSL], [fSL+fGL]
pairs = {(0, 0): "split S4 x 2",
         pGL: "2.S4^+ (GL(2,3))",
         pSL: "2.S4^- (binary octahedral, SL(2,7)-preimage)",
         (pSL[0] ^ pGL[0], pSL[1] ^ pGL[1]): "fourth class 2.S4~"}
check("C2.10 the four classes carry four DISTINCT pairs "
      "{(0,0),(0,1),(1,1),(1,0)}", len(pairs) == 4,
      f"pairs: {sorted(pairs)}")

# ---------------- convention robustness --------------------------------------
# (a) pair invariant under coboundaries (random resections of the lifts)
ok = True
for trial in range(20):
    signs = {g: random.randint(0, 1) for g in S4}; signs[e] = 0
    def lift7(q, s=signs):
        # find which S4 element maps to q to apply its sign
        return q  # placeholder; handled below
    # resection: s'(g) = (-1)^{c(g)} s(g) changes f by dc; recompute directly
    fS2 = {}
    for (g, h), val in fSL.items():
        fS2[(g, h)] = val ^ signs[g] ^ signs[h] ^ signs[pmul(g, h)]
    if not is_cocycle(fS2): ok = False
    if pair_invariant(fS2) != pSL: ok = False
    if in_coboundaries(as_vec(fS2) ^ vSL) is False: ok = False
check("C2.11 pair invariant under 20 random resections (coboundary shifts), "
      "and shifted cocycles remain cohomologous", ok)

# (b) opposite-convention factor set f~(g,h) := f(h,g) gives the same pair
fSLop = {(g, h): fSL[(h, g)] for (g, h) in fSL}
fGLop = {(g, h): fGL[(h, g)] for (g, h) in fGL}
check("C2.12 opposite multiplication convention f(h,g): same pairs "
      "(diagonal values are symmetric)",
      pair_invariant(fSLop) == pSL and pair_invariant(fGLop) == pGL)

print()
if all(checks):
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED:", checks.count(False))
    sys.exit(1)
