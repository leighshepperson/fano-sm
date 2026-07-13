#!/usr/bin/env python
"""
the Schur unit twin (blind) — Claim 3, part (c): an EXPLICIT isomorphism A8 ~ GL(4,2)
(Klein correspondence, fresh construction), so that the affine group
AGL(4,2) = 2^4:GL(4,2) is literally 2^4:A8, with GL(4,2) the "A8-Levi".

Construction:
  * M6 = even subsets of {0..7} modulo {empty, full}: a 6-dim F_2 space with
    A8-invariant quadratic form q(S) = (|S|/2) mod 2 and polarisation
    b(S,T) = |S cap T| mod 2.  phi: A8 -> O(M6, q).
  * L6 = Lambda^2(F_2^4) with quadratic form q'(sum a_ij e_ij) =
    a12 a34 + a13 a24 + a14 a23; Lambda^2: GL(4,2) -> O(L6, q') is INJECTIVE
    (verified: no collisions over all 20160 matrices) and q'-preserving
    (verified for ALL matrices and all 64 vectors).
  * Both forms are plus-type: explicit hyperbolic bases found; isometry
    T: M6 -> L6.  For each A8 generator sigma, the conjugated map
    T phi(sigma) T^{-1} is looked up in the (injective) table of Lambda^2
    images; psi(sigma) := the unique preimage in GL(4,2).
  * psi extends to a homomorphism A8 -> GL(4,2) (forced: Lambda^2 injective,
    phi a pointwise-defined homomorphism), and <psi(gens)> = GL(4,2) with
    |A8| = |GL(4,2)| = 20160, so psi is an isomorphism.
Formal consequences for 2^4:A8 are proved in NOTES.md (inflation along the
retraction r: 2^4:A8 -> A8 of the Levi inclusion).
"""
import sys
from itertools import combinations

checks = []
def check(name, ok, extra=""):
    checks.append(ok)
    print(("[PASS] " if ok else "[FAIL] ") + name + (("  " + extra) if extra else ""))

# ---------------- A8 --------------------------------------------------------
N = 8
def perm_mul(s, t): return tuple(s[t[i]] for i in range(N))
ident = tuple(range(N))
def cycle(*pts):
    p = list(range(N))
    for i, a in enumerate(pts):
        p[a] = pts[(i + 1) % len(pts)]
    return tuple(p)
sigma1 = cycle(0, 1, 2)
sigma2 = cycle(1, 2, 3, 4, 5, 6, 7)

A8 = {ident}; frontier = [ident]
while frontier:
    new = []
    for g in frontier:
        for h in (sigma1, sigma2):
            z = perm_mul(g, h)
            if z not in A8: A8.add(z); new.append(z)
    frontier = new
check("C3c.1 |A8| = |<gens>| == 20160", len(A8) == 20160, f"got {len(A8)}")

# ---------------- M6: even subsets mod complement ---------------------------
FULL = 0xFF
def cls(mask): return min(mask, mask ^ FULL)

# basis classes {0,i} for i = 1..6; {0,7} = sum of all six
basis_sets = [cls((1 << 0) | (1 << i)) for i in range(1, 7)]

def coords(mask):
    """coordinates of even-set class in the basis {0,i}, i=1..6."""
    m = mask
    if m & 1: m ^= FULL          # ensure 0 not in the set
    v = 0
    for a in range(1, 8):
        if (m >> a) & 1:
            if a <= 6:
                v ^= 1 << (a - 1)
            else:                # {0,7} = sum_{i=1..6} {0,i}
                v ^= 0b111111
    return v

def set_of_coords(v):
    m = 0
    for i in range(6):
        if (v >> i) & 1:
            m ^= (1 << 0) | (1 << (i + 1))
    return cls(m)

ok = all(coords(set_of_coords(v)) == v for v in range(64))
check("C3c.2 coordinates <-> even-set classes are mutually inverse (64 checks)", ok)

def qM(v):
    m = set_of_coords(v)
    k = bin(m).count("1")
    assert k % 2 == 0
    return (k // 2) % 2

def bM(v, w):
    mv, mw = set_of_coords(v), set_of_coords(w)
    return bin(mv & mw).count("1") % 2

ok = all(qM(v ^ w) == (qM(v) ^ qM(w) ^ bM(v, w)) for v in range(64) for w in range(64))
check("C3c.3 b is the exact polarisation of q on M6 (4096 checks)", ok)
# nondegeneracy
gram_rows = [sum(bM(1 << i, 1 << j) << j for j in range(6)) for i in range(6)]
piv = {}
rk = 0
for r in gram_rows:
    x = r
    while x:
        hb = x.bit_length() - 1
        if hb in piv: x ^= piv[hb]
        else: piv[hb] = x; rk += 1; break
check("C3c.4 b nondegenerate on M6 (Gram rank 6)", rk == 6, f"rank {rk}")

def phi(sigma):
    """matrix (list of 6 column images as 6-bit ints) of sigma on M6."""
    cols = []
    for i in range(6):
        m = set_of_coords(1 << i)
        if m & 1: m ^= FULL
        img = 0
        for a in range(8):
            if (m >> a) & 1: img |= 1 << sigma[a]
        cols.append(coords(cls(img)))
    return tuple(cols)

def apply_lin(M, v):
    r = 0
    for i in range(6):
        if (v >> i) & 1: r ^= M[i]
    return r

ph1, ph2 = phi(sigma1), phi(sigma2)
ok = all(qM(apply_lin(M, v)) == qM(v) for M in (ph1, ph2) for v in range(64))
# also verify phi is a homomorphism on a sample and pointwise-defined (it is, by construction)
import random
random.seed(1)
A8l = sorted(A8)
for _ in range(20):
    a, b = random.choice(A8l), random.choice(A8l)
    Mab = phi(perm_mul(a, b))
    Ma, Mb = phi(a), phi(b)
    comp = tuple(apply_lin(Ma, Mb[i]) for i in range(6))
    if comp != Mab: ok = False
check("C3c.5 phi: A8 -> O(M6,q): generators preserve q (all 64 vectors); "
      "homomorphism (20 random exact checks)", ok)

# ---------------- L6 = Lambda^2 F_2^4 ---------------------------------------
PAIRS = list(combinations(range(4), 2))   # e_ij basis, 6 of them
PIDX = {p: i for i, p in enumerate(PAIRS)}

def wedge(a, b):
    """wedge of two 4-bit vectors -> 6-bit Lambda^2 coordinates."""
    v = 0
    for (i, j) in PAIRS:
        ai, aj = (a >> i) & 1, (a >> j) & 1
        bi, bj = (b >> i) & 1, (b >> j) & 1
        if (ai & bj) ^ (aj & bi):
            v |= 1 << PIDX[(i, j)]
    return v

def qL(v):
    a = [(v >> i) & 1 for i in range(6)]
    # pairs order: (0,1),(0,2),(0,3),(1,2),(1,3),(2,3)
    a12, a13, a14, a23, a24, a34 = a
    return (a12 & a34) ^ (a13 & a24) ^ (a14 & a23)

def bL(v, w): return qL(v ^ w) ^ qL(v) ^ qL(w)

# GL(4,2): enumerate all invertible 4x4 (columns as 4-bit ints)
def rank4(cols):
    piv = {}
    for c in cols:
        x = c
        while x:
            hb = x.bit_length() - 1
            if hb in piv: x ^= piv[hb]
            else: piv[hb] = x; break
    return len(piv)

GL42 = []
for c0 in range(1, 16):
    for c1 in range(1, 16):
        for c2 in range(1, 16):
            for c3 in range(1, 16):
                cols = (c0, c1, c2, c3)
                if rank4(cols) == 4:
                    GL42.append(cols)
check("C3c.6 |GL(4,2)| == 20160 (exhaustive enumeration)",
      len(GL42) == 20160, f"got {len(GL42)}")

def lam2(M):
    return tuple(wedge(M[i], M[j]) for (i, j) in PAIRS)

lam_table = {}
collision = False
qpres = True
for M in GL42:
    LM = lam2(M)
    if LM in lam_table: collision = True
    lam_table[LM] = M
check("C3c.7 Lambda^2 is INJECTIVE on GL(4,2) (no collisions among 20160)",
      not collision)
for M in GL42[:0]:
    pass
# q'-invariance for ALL matrices, all 64 vectors
for M in GL42:
    LM = lam2(M)
    for v in range(64):
        if qL(apply_lin(LM, v)) != qL(v):
            qpres = False; break
    if not qpres: break
check("C3c.8 Lambda^2(GL(4,2)) preserves q' (all 20160 x 64 exact checks)", qpres)

# ---------------- hyperbolic bases and the isometry T ------------------------
def span(vs):
    S = {0}
    for v in vs:
        S |= {x ^ v for x in S}
    return sorted(S)

def hyperbolic_basis(qf, bf):
    """find x1,y1,x2,y2,x3,y3 with q=0, b(xi,yi)=1, other pairs 0."""
    space = list(range(64))
    basis = []
    cur = [1 << i for i in range(6)]
    for step in range(3):
        vecs = [v for v in span(cur) if v != 0]
        x = next(v for v in vecs if qf(v) == 0)
        y = next(w for w in vecs if bf(x, w) == 1)
        if qf(y) == 1: y ^= x
        assert qf(x) == 0 and qf(y) == 0 and bf(x, y) == 1
        basis += [x, y]
        cur = [v for v in vecs if bf(x, v) == 0 and bf(y, v) == 0]
        # spanning set of the perp:
        red = []
        piv = {}
        for v in cur:
            xx = v
            while xx:
                hb = xx.bit_length() - 1
                if hb in piv: xx ^= piv[hb]
                else: piv[hb] = xx; red.append(v); break
        cur = red
    return basis

hbM = hyperbolic_basis(qM, bM)
hbL = hyperbolic_basis(qL, bL)
check("C3c.9 both forms are plus-type: hyperbolic bases found for (M6,q) and (L6,q')",
      len(hbM) == 6 and len(hbL) == 6, f"hbM={hbM} hbL={hbL}")

def mat_from_cols(cols):  # linear map sending 1<<i -> cols[i]
    return tuple(cols)

def invert6(M):
    # gaussian inversion of 6x6 over F2, M given as column images
    aug = [(M[i], 1 << i) for i in range(6)]
    # forward
    piv = []
    used = [False] * 6
    res = [None] * 6
    A = list(aug)
    # solve for each target basis vector: represent as combination
    # build row-reduced form of the column space with tracking
    basis = []
    for (v, t) in A:
        x, tx = v, t
        for (bv, bt) in basis:
            hb = bv.bit_length() - 1
            if (x >> hb) & 1: x ^= bv; tx ^= bt
        if x: basis.append((x, tx))
    basis.sort(key=lambda p: -p[0])
    def solve(target):
        x, tx = target, 0
        for (bv, bt) in basis:
            hb = bv.bit_length() - 1
            if (x >> hb) & 1: x ^= bv; tx ^= bt
        assert x == 0
        return tx
    return tuple(solve(1 << i) for i in range(6))

# T sends hbM[i] -> hbL[i]; as matrix: T = B_L * B_M^{-1}
BM = mat_from_cols(hbM); BL = mat_from_cols(hbL)
BMinv = invert6(BM)
def compose(M2, M1):  # (M2 o M1)
    return tuple(apply_lin(M2, M1[i]) for i in range(6))
T = compose(BL, BMinv)
Tinv = invert6(T)
ok = all(qL(apply_lin(T, v)) == qM(v) for v in range(64))
check("C3c.10 T: (M6,q) -> (L6,q') is an exact isometry (64 checks)", ok)

# ---------------- psi on generators ------------------------------------------
def conj(Mmat):
    return compose(T, compose(Mmat, Tinv))

found = {}
targets = {"sigma1": conj(ph1), "sigma2": conj(ph2)}
missing = [k for k, t in targets.items() if t not in lam_table]
if missing:
    # try the other O(q')-coset: swap first hyperbolic pair of hbL
    hbL2 = [hbL[1], hbL[0]] + hbL[2:]
    BL2 = mat_from_cols(hbL2)
    T = compose(BL2, BMinv); Tinv = invert6(T)
    targets = {"sigma1": conj(ph1), "sigma2": conj(ph2)}
    missing = [k for k, t in targets.items() if t not in lam_table]
check("C3c.11 both conjugated generator images lie in Lambda^2(GL(4,2)) "
      "(after choosing the right O(q')-coset for T)", not missing,
      f"missing: {missing}")

psi1 = lam_table[targets["sigma1"]]
psi2 = lam_table[targets["sigma2"]]
print(f"       psi(sigma1) columns = {psi1}")
print(f"       psi(sigma2) columns = {psi2}")

# <psi(gens)> = GL(4,2)
def apply4(M, v):
    r = 0
    for i in range(4):
        if (v >> i) & 1: r ^= M[i]
    return r
def compose4(M2, M1):
    return tuple(apply4(M2, M1[i]) for i in range(4))
G = {tuple(1 << i for i in range(4))}
frontier = [tuple(1 << i for i in range(4))]
while frontier:
    new = []
    for g in frontier:
        for h in (psi1, psi2):
            z = compose4(g, h)
            if z not in G: G.add(z); new.append(z)
    frontier = new
check("C3c.12 <psi(sigma1), psi(sigma2)> = GL(4,2) (closure order 20160)",
      len(G) == 20160, f"got {len(G)}")

# spot-verify the induced iso: psi(w) := lam_table[conj(phi(w))] is a hom
ok = True
for _ in range(20):
    a, b = random.choice(A8l), random.choice(A8l)
    pa = lam_table.get(conj(phi(a))); pb = lam_table.get(conj(phi(b)))
    pab = lam_table.get(conj(phi(perm_mul(a, b))))
    if pa is None or pb is None or pab is None or compose4(pa, pb) != pab:
        ok = False
check("C3c.13 psi is a homomorphism A8 -> GL(4,2) "
      "(20 random exact checks; forced in general by injectivity of Lambda^2)", ok)
check("C3c.14 |A8| == |GL(4,2)| == 20160, psi surjective (C3c.12) => ISOMORPHISM",
      len(A8) == len(GL42) == 20160)

print()
print("Conclusion: GL(4,2) ~ A8 explicitly; AGL(4,2) = 2^4:GL(4,2) IS 2^4:A8,")
print("with the Levi GL(4,2) identified with A8 via psi.  Combined with")
print("[2.A8] != 0 (c3b) and inflation along the retraction r: 2^4:A8 -> A8")
print("(proof in NOTES.md), 2^4:A8 admits a nonsplit central extension by Z/2")
print("whose restriction to the A8-Levi is the nonsplit 2.A8 — nontrivial.")

print()
if all(checks):
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED:", checks.count(False))
    sys.exit(1)
