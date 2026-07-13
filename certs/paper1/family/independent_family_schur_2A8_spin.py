#!/usr/bin/env python
"""
the Schur unit twin (blind) — Claim 3, part (b), input fact: 2.A8 exists as a NONSPLIT
central extension of A8 by Z/2, i.e. [2.A8] != 0 in H^2(A8; Z/2).

Fresh construction inside the Clifford algebra Cl(8) over Q (exact rational
arithmetic, Fraction; e_i^2 = +1, e_i e_j = -e_j e_i):

  * A8 <= SO(8) via permutation matrices on basis e_0..e_7.
  * A transposition (i j) acts as the reflection in v = e_i - e_j; an even
    permutation sigma = t_1...t_{2m} lifts to
        g = v_1 v_2 ... v_{2m} / 2^m   (rational coefficients),
    and conjugation x -> g x g^{-1} realises sigma on the e_k.
  * Reversal anti-automorphism ^ : e_S -> (+-)e_S gives the spinor norm
    N(g) = g*rev(g); N is multiplicative on elements with scalar norm, and
    all our lifts have N = 1 exactly.
  * KERNEL FACT (verified): the only basis elements e_S commuting with all
    e_k are the scalars (S = empty); hence any element with pi(w) = 1 is a
    scalar, and a scalar with N = 1 is +-1.  So
        Gamma := <g1, g2>  with  pi(Gamma) = A8
    is a central extension 1 -> {+-1} -> Gamma -> A8 -> 1.
  * NONSPLIT: the lift q = (e_0-e_1)(e_2-e_3)/2 of u = (01)(23) satisfies
    q^2 = -1 exactly; any element of Gamma over u is +-q (kernel fact + norm),
    and both square to -1.  A splitting s: A8 -> Gamma would give an order-2
    element over u — contradiction.  Hence [2.A8] != 0 in H^2(A8; Z/2).

Also verified: <(0 1 2), (1 2 3 4 5 6 7)> = A8 (closure = 20160 = 8!/2, all even).
"""
import sys
from fractions import Fraction
from itertools import permutations

checks = []
def check(name, ok, extra=""):
    checks.append(ok)
    print(("[PASS] " if ok else "[FAIL] ") + name + (("  " + extra) if extra else ""))

N = 8

# ---------------- Clifford algebra Cl(8) over Q, basis = bitmasks -----------
def basis_sign(S, T):
    """sign for e_S * e_T with e_i^2=+1: count transpositions to merge."""
    cnt = 0
    for t in range(N):
        if (T >> t) & 1:
            # elements of S strictly greater than t must jump over e_t
            cnt += bin(S >> (t + 1)).count("1")
    return -1 if cnt & 1 else 1

def cmul(A, B):
    """A,B: dict mask -> Fraction."""
    out = {}
    for S, a in A.items():
        for T, b in B.items():
            s = basis_sign(S, T)
            m = S ^ T
            out[m] = out.get(m, Fraction(0)) + a * b * s
    return {k: v for k, v in out.items() if v != 0}

def cadd(A, B):
    out = dict(A)
    for k, v in B.items():
        out[k] = out.get(k, Fraction(0)) + v
        if out[k] == 0: del out[k]
    return out

def cscale(A, c):
    return {k: v * c for k, v in A.items()} if c != 0 else {}

def creverse(A):
    out = {}
    for S, a in A.items():
        k = bin(S).count("1")
        sgn = -1 if (k * (k - 1) // 2) & 1 else 1
        out[S] = a * sgn
    return out

ONE = {0: Fraction(1)}
MINUS_ONE = {0: Fraction(-1)}
def e(i): return {1 << i: Fraction(1)}
def vec(i, j): return cadd(e(i), cscale(e(j), Fraction(-1)))  # e_i - e_j

# sanity of the multiplication table
ok = (cmul(e(1), e(1)) == ONE and
      cmul(e(1), e(2)) == cscale(cmul(e(2), e(1)), Fraction(-1)) and
      cmul(vec(0, 1), vec(0, 1)) == {0: Fraction(2)})
# associativity spot checks
import random
random.seed(7)
for _ in range(50):
    A = {random.randrange(256): Fraction(random.randrange(-3, 4)) for _ in range(3)}
    B = {random.randrange(256): Fraction(random.randrange(-3, 4)) for _ in range(3)}
    C = {random.randrange(256): Fraction(random.randrange(-3, 4)) for _ in range(3)}
    A = {k: v for k, v in A.items() if v != 0}
    B = {k: v for k, v in B.items() if v != 0}
    C = {k: v for k, v in C.items() if v != 0}
    if cmul(cmul(A, B), C) != cmul(A, cmul(B, C)): ok = False
check("C3b.1 Clifford multiplication: e_i^2=1, anticommutation, "
      "(e_0-e_1)^2 = 2, associativity (50 random spot checks)", ok)

# kernel fact: every nonempty e_S anticommutes with some e_k
ok = True
for S in range(1, 256):
    if not any(cmul(e(k), cmul({S: Fraction(1)}, e(k))) ==
               cscale({S: Fraction(1)}, Fraction(-1)) for k in range(N)):
        ok = False
check("C3b.2 kernel fact: every nonempty basis e_S anticommutes with some e_k "
      "(so the centraliser of all e_k is the scalars)", ok)

# ---------------- permutations and lifts ------------------------------------
def perm_mul(s, t): return tuple(s[t[i]] for i in range(N))
ident = tuple(range(N))

def cycle(*pts):
    p = list(range(N))
    for a, b in zip(pts, pts[1:]):
        p[a] = ...
    # build cycle properly: pts[0]->pts[1]->...->pts[-1]->pts[0]
    p = list(range(N))
    for i, a in enumerate(pts):
        p[a] = pts[(i + 1) % len(pts)]
    return tuple(p)

sigma1 = cycle(0, 1, 2)
sigma2 = cycle(1, 2, 3, 4, 5, 6, 7)

def transpositions_of(perm):
    """decompose perm into transpositions (as list of (i,j)), applied right-to-left
    as functions; we only need SOME decomposition whose product is perm."""
    p = list(perm); trans = []
    for i in range(N):
        if p[i] != i:
            j = p.index(i)
            # swap positions i, j:  new perm = (i j) o p
            p[i], p[j] = p[j], p[i]
            trans.append((i, j))
    # now p = identity, and (t_k ... t_1) o perm = id  => perm = t_1 ... t_k (inverses are themselves)
    return trans[::-1]

def lift(perm):
    """spin lift: product of (e_i - e_j) over a transposition decomposition, / 2^m."""
    trans = transpositions_of(perm)
    assert len(trans) % 2 == 0, "odd permutation cannot be lifted in Spin"
    g = ONE
    for (i, j) in trans:
        g = cmul(g, vec(i, j))
    return cscale(g, Fraction(1, 2 ** (len(trans) // 2)))

def pi(g):
    """the vector representation: e_k -> g e_k g^{-1}; g^{-1} = rev(g) when N(g)=1."""
    gi = creverse(g)
    assert cmul(g, gi) == ONE, "norm != 1"
    img = []
    for k in range(N):
        w = cmul(cmul(g, e(k)), gi)
        # must be +- a single e_m
        assert len(w) == 1
        (m, c), = w.items()
        assert c in (1, -1) and bin(m).count("1") == 1
        img.append((m.bit_length() - 1, int(c)))
    return img

def perm_of_lift(g):
    img = pi(g)
    assert all(c == 1 for _, c in img), f"signs present: {img}"
    return tuple(m for m, _ in img)

g1 = lift(sigma1)
g2 = lift(sigma2)
check("C3b.3 lift of (0 1 2): pi(g1) = sigma1 with all signs +1, N(g1) = 1 exactly",
      perm_of_lift(g1) == sigma1 and cmul(g1, creverse(g1)) == ONE)
check("C3b.4 lift of (1 2 3 4 5 6 7): pi(g2) = sigma2, N(g2) = 1 exactly",
      perm_of_lift(g2) == sigma2 and cmul(g2, creverse(g2)) == ONE)
check("C3b.5 norm multiplicativity spot check: N(g1 g2) = 1, N(g2 g1 g2) = 1",
      cmul(cmul(g1, g2), creverse(cmul(g1, g2))) == ONE and
      cmul(cmul(cmul(g2, g1), g2), creverse(cmul(cmul(g2, g1), g2))) == ONE)

# ---------------- <sigma1, sigma2> = A8 --------------------------------------
S = {ident}; frontier = [ident]
gens = [sigma1, sigma2]
while frontier:
    new = []
    for g in frontier:
        for h in gens:
            z = perm_mul(g, h)
            if z not in S: S.add(z); new.append(z)
    frontier = new
def sgn(p):
    s = 0
    for i in range(N):
        for j in range(i + 1, N):
            if p[i] > p[j]: s += 1
    return s % 2
check("C3b.6 <(0 1 2),(1..7)> has order 20160 = 8!/2, all elements even: it IS A8",
      len(S) == 20160 and all(sgn(p) == 0 for p in S), f"got {len(S)}")
u = cycle(0, 1)
u = perm_mul(cycle(0, 1), cycle(2, 3))
check("C3b.7 u = (0 1)(2 3) lies in A8 = <sigma1, sigma2>", u in S)

# ---------------- the obstruction --------------------------------------------
q = cscale(cmul(vec(0, 1), vec(2, 3)), Fraction(1, 2))
check("C3b.8 q = (e0-e1)(e2-e3)/2 lifts u: pi(q) = (0 1)(2 3), N(q) = 1",
      perm_of_lift(q) == u and cmul(q, creverse(q)) == ONE)
check("C3b.9 q^2 = -1 EXACTLY (so both lifts +-q of u have order 4)",
      cmul(q, q) == MINUS_ONE and
      cmul(cscale(q, Fraction(-1)), cscale(q, Fraction(-1))) == MINUS_ONE)

# consistency: -1 is in Gamma (as q^2 where +-q is the Gamma-element over u),
# and the homomorphism property of the lift on a sample of relations:
ok = True
for _ in range(30):
    a = random.choice(sorted(S)); b = random.choice(sorted(S))
    ga, gb, gab = lift(a), lift(b), lift(perm_mul(a, b))
    prod = cmul(ga, gb)
    if prod != gab and prod != cscale(gab, Fraction(-1)):
        ok = False
check("C3b.10 projective homomorphism: lift(a)lift(b) = +-lift(ab) "
      "(30 random exact checks)", ok)

print()
print("Conclusion: Gamma = <g1, g2> satisfies pi(Gamma) = A8;")
print("ker(pi|Gamma) = Gamma cap Q* = {+-1} (kernel fact C3b.2 + norm 1);")
print("-1 = q^2 in Gamma, so 1 -> {+-1} -> Gamma -> A8 -> 1 is central of order 40320.")
print("Any splitting s: A8 -> Gamma would give s(u)^2 = 1 with s(u) in {+-q},")
print("but (+-q)^2 = -1 (C3b.9).  NONSPLIT: [2.A8] != 0 in H^2(A8; Z/2).")

print()
if all(checks):
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED:", checks.count(False))
    sys.exit(1)
