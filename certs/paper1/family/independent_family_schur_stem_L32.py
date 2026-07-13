#!/usr/bin/env python
"""
the Schur unit twin (blind) — Claim 3, part (a): M(L3(2)) = Z/2, LOWER BOUND by explicit
stem extension.

Verified fresh here:
  (i)   SL(2,7) is PERFECT (commutator closure = whole group, order 336);
  (ii)  Z(SL(2,7)) = {+-I}, cyclic of order 2; the extension
        1 -> Z/2 -> SL(2,7) -> PSL(2,7) -> 1 is central and STEM
        (Z <= [E,E] = E since E is perfect);
  (iii) PSL(2,7) ~ L3(2): the coset action of PSL(2,7) on the 7 cosets of an
        S4 subgroup is faithful, its orbit of size 7 on 3-subsets is a
        2-(7,3,1) design (a Fano plane), the full automorphism group of that
        design (brute force over S7) has order 168 and hence equals the image;
        the design is isomorphic to the standard PG(2,2) built from F_2^3,
        whose automorphism group is exactly the permutation image of GL(3,2)
        (order 168, faithful).  Chain of explicit isomorphisms:
        PSL(2,7) ~ image_7 = Aut(design) ~ Aut(PG(2,2)) = GL(3,2) = L3(2).

Consequence (standard lemma, proof in NOTES.md): a perfect central extension
E of G with kernel Z embeds Z into the Schur multiplier M(G); here Z = Z/2,
so Z/2 <= M(L3(2)).  UPPER BOUND |M(L3(2))| <= 2 is by citation
(Schur 1907; Karpilovsky, "The Schur Multiplier", Table: M(PSL(2,p)) = Z/2
for p >= 5; ATLAS of Finite Groups, L2(7) page: Mult = 2).
"""
import sys
from itertools import product, permutations, combinations

checks = []
def check(name, ok, extra=""):
    checks.append(ok)
    print(("[PASS] " if ok else "[FAIL] ") + name + (("  " + extra) if extra else ""))

def mul7(A, B):
    a, b, c, d = A; e, f, g, h = B
    return ((a*e + b*g) % 7, (a*f + b*h) % 7, (c*e + d*g) % 7, (c*f + d*h) % 7)
I2 = (1, 0, 0, 1)
negI = (6, 0, 0, 6)
def inv7(M):
    a, b, c, d = M
    return (d % 7, (-b) % 7, (-c) % 7, a % 7)

SL27 = [M for M in product(range(7), repeat=4) if (M[0]*M[3] - M[1]*M[2]) % 7 == 1]

# (i) perfect
comms = {mul7(mul7(g, h), inv7(mul7(h, g))) for g in SL27 for h in SL27}
S = {I2}; frontier = [I2]
comms = sorted(comms)
while frontier:
    new = []
    for g in frontier:
        for h in comms:
            z = mul7(g, h)
            if z not in S: S.add(z); new.append(z)
    frontier = new
check("C3a.1 SL(2,7) is perfect: commutator closure has order 336",
      len(S) == 336, f"got {len(S)}")

# (ii) centre
centre = [M for M in SL27 if all(mul7(M, X) == mul7(X, M) for X in SL27)]
check("C3a.2 Z(SL(2,7)) = {+-I}, order 2", sorted(centre) == sorted([I2, negI]))
check("C3a.3 stem: Z <= [E,E] (E perfect, so [E,E] = E contains Z)", len(S) == 336)

# (iii) PSL(2,7) ~ L3(2)
def mneg7(M): return tuple((-x) % 7 for x in M)
def rep(M): return min(M, mneg7(M))
PSL = sorted({rep(M) for M in SL27})
def pmul(A, B): return rep(mul7(A, B))
def pinv(g): return rep(inv7(g))
eP = rep(I2)

# one S4 subgroup (normaliser of a V4) — fresh
pinvol = [g for g in PSL if g != eP and pmul(g, g) == eP]
V4 = None
for i, x in enumerate(pinvol):
    for y in pinvol[i+1:]:
        if pmul(x, y) == pmul(y, x):
            V4 = frozenset([eP, x, y, pmul(x, y)]); break
    if V4: break
H = frozenset(g for g in PSL
              if all(pmul(pmul(g, s), pinv(g)) in V4 for s in V4))
check("C3a.4 S4 subgroup of index 7 found (order 24)", len(H) == 24)

# coset action on the 7 left cosets gH
cosets = sorted({frozenset(pmul(g, h) for h in H) for g in PSL}, key=sorted)
check("C3a.5 exactly 7 cosets", len(cosets) == 7)
cidx = {c: i for i, c in enumerate(cosets)}
def act(g):
    return tuple(cidx[frozenset(pmul(g, x) for x in c)] for c in cosets)

perm_of = {g: act(g) for g in PSL}
image = set(perm_of.values())
check("C3a.6 coset action is faithful with image of order 168",
      len(image) == 168, f"got {len(image)}")

# orbits of the image on 3-subsets of {0..6}
def apply3(p, T): return frozenset(p[t] for t in T)
triples = [frozenset(T) for T in combinations(range(7), 3)]
unseen = set(triples); orbit_sizes = []; design = None
while unseen:
    T0 = next(iter(unseen))
    orb = {apply3(p, T0) for p in image}
    orbit_sizes.append(len(orb))
    if len(orb) == 7: design = sorted(orb, key=sorted)
    unseen -= orb
check("C3a.7 3-subset orbits have sizes {7, 28}", sorted(orbit_sizes) == [7, 28],
      f"got {sorted(orbit_sizes)}")

# the 7-orbit is a 2-(7,3,1) design: every pair of points on exactly one line
ok = all(sum(1 for L in design if a in L and b in L) == 1
         for a, b in combinations(range(7), 2))
check("C3a.8 the invariant 7-orbit is a Fano plane (2-(7,3,1) design)", ok)

# brute-force Aut of the design over all of S7
Dset = set(design)
aut = [p for p in permutations(range(7)) if {apply3(p, L) for L in design} == Dset]
check("C3a.9 |Aut(design)| == 168, hence Aut(design) == image "
      "(image <= Aut, equal orders)", len(aut) == 168 and image <= set(aut))

# standard PG(2,2) from F_2^3: points = 1..7 (bitmask vectors), lines = triples
std_lines = sorted(frozenset({u, v, u ^ v}) for u, v in combinations(range(1, 8), 2)
                   if u ^ v != 0)
std_lines = sorted(set(std_lines), key=sorted)
check("C3a.10 standard PG(2,2) has 7 lines", len(std_lines) == 7)

# explicit isomorphism of designs (points of design are 0..6; std points 1..7)
iso = None
for p in permutations(range(1, 8)):
    if {frozenset(p[t] for t in L) for L in design} == set(std_lines):
        iso = p; break
check("C3a.11 explicit design isomorphism (our Fano ~ standard PG(2,2))",
      iso is not None, f"point map 0..6 -> {iso}")

# GL(3,2): all invertible 3x3 over F_2, acting on nonzero vectors 1..7
def mat_apply(M, v):  # M: tuple of 3 column bitmasks? use rows: v bits select columns
    r = 0
    for i in range(3):
        if (v >> i) & 1: r ^= M[i]
    return r
GL32 = []
for cols in product(range(1, 8), repeat=3):
    # invertible iff columns linearly independent
    c1, c2, c3 = cols
    span = {0, c1, c2, c3, c1 ^ c2, c1 ^ c3, c2 ^ c3, c1 ^ c2 ^ c3}
    if len(span) == 8: GL32.append(cols)
check("C3a.12 |GL(3,2)| == 168", len(GL32) == 168, f"got {len(GL32)}")

gl_perms = {tuple(mat_apply(M, v) for v in range(1, 8)) for M in GL32}
check("C3a.13 GL(3,2) acts faithfully on the 7 points (168 distinct perms) "
      "and preserves the standard lines",
      len(gl_perms) == 168 and
      all({frozenset(q[t - 1] for t in L) for L in std_lines} == set(std_lines)
          for q in gl_perms))

# Aut(standard PG(2,2)) brute force == GL(3,2) permutation image
aut_std = [p for p in permutations(range(1, 8))
           if {frozenset(p[t - 1] for t in L) for L in std_lines} == set(std_lines)]
check("C3a.14 |Aut(PG(2,2))| == 168 == |GL(3,2)|: Aut(PG(2,2)) = L3(2) exactly",
      len(aut_std) == 168 and {tuple(q) for q in aut_std} == gl_perms)

print()
print("Chain: PSL(2,7) ~(faithful, C3a.6)~ image = Aut(design) "
      "~(C3a.11)~ Aut(PG(2,2)) = GL(3,2) = L3(2).")
print("Lower bound: SL(2,7) is a perfect stem extension of L3(2) by Z/2 "
      "=> Z/2 <= M(L3(2)).")
print("[CITE] Upper bound |M(L3(2))| <= 2: Schur (1907), J. reine angew. Math. 132;")
print("       Karpilovsky, The Schur Multiplier (1987), M(PSL(2,p)) = Z/2, p >= 5;")
print("       ATLAS of Finite Groups, page for L2(7) ~ L3(2): Mult = 2.")

print()
if all(checks):
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED:", checks.count(False))
    sys.exit(1)
