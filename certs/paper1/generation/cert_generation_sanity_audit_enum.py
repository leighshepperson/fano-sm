#!/usr/bin/env python3
"""Hostile-auditor fresh-code sanity enumeration for the generation suite registration.
Exact integer arithmetic only. Independent of any designer code."""
from math import comb
from itertools import combinations_with_replacement
from collections import Counter

MAXDIM = 15

# --- SU(3) irreps with dim <= 15 ---
irreps = []
for p in range(0, 12):
    for q in range(0, 12):
        d = (p + 1) * (q + 1) * (p + q + 2) // 2
        if d <= MAXDIM:
            irreps.append((p, q, d))

def A_dict(p, q, d3):        # the dictionary unit dictionary route
    return (comb(d3, 3) * (p - q)) % 3

def A_closed(p, q):          # closed product formula route
    num = (p - q) * (p + 2*q + 3) * (2*p + q + 3) * (p + 1) * (q + 1) * (p + q + 2)
    assert num % 120 == 0
    return (num // 120) % 3

# three-route agreement on the window (incl. whole-multiplet binomial route)
for (p, q, d3) in irreps:
    assert A_dict(p, q, d3) == A_closed(p, q), (p, q)
    for d2 in range(1, MAXDIM // d3 + 1):
        assert (comb(d3 * d2, 3) * (p - q)) % 3 == (d2 * A_dict(p, q, d3)) % 3, (p, q, d2)
print("T2 three-route A agreement: OK on all window shapes")

# --- shapes ---
shapes = []
for (p, q, d3) in irreps:
    for d2 in range(1, MAXDIM + 1):
        if d3 * d2 <= MAXDIM:
            shapes.append((p, q, d2, d3))
print("shape count (dim<=15):", len(shapes))
assert len(shapes) == 36

SH = sorted(shapes)
dim = {s[:3]: s[0+3] * s[2] for s in [(p,q,d2,d3) for (p,q,d2,d3) in shapes]}
d3of = {(p, q): d3 for (p, q, d3) in irreps}
Aof = {(p, q): A_dict(p, q, d3) for (p, q, d3) in irreps}

def ybar(p, q, d2):
    return (2 * (p - q) - 3 * (d2 - 1)) % 6

def conj(s):
    p, q, d2 = s
    return (q, p, d2)

# --- enumerate all nonempty multisets with total dim <= 15 ---
keys = sorted({(p, q, d2) for (p, q, d2, d3) in shapes})
multisets = []
def rec(i, budget, cur):
    if cur:
        multisets.append(Counter(cur))
    if i == len(keys):
        return
    for j in range(i, len(keys)):
        s = keys[j]
        d = d3of[s[:2]] * s[2]
        if d <= budget:
            cur.append(s)
            rec(j, budget - d, cur)
            cur.pop()
rec(0, MAXDIM, [])
# dedupe (recursion as written may duplicate) -> use canonical generation instead
uniq = {}
for m in multisets:
    uniq[tuple(sorted(m.items()))] = m
multisets = list(uniq.values())
print("nonempty multisets (dim<=15):", len(multisets))

def totdim(m):
    return sum(d3of[s[:2]] * s[2] * n for s, n in m.items())

def C2(m):
    return sum(s[2] * Aof[s[:2]] * n for s, n in m.items()) % 3 == 0

def C3b(m):
    has_t = any((s[0] - s[1]) % 3 != 0 for s in m)
    has_even = any(s[2] % 2 == 0 for s in m)
    return has_t and has_even

def C4(m):
    return sum(d3of[s[:2]] * n for s, n in m.items() if s[2] % 4 == 2) % 2 == 0

def C6(m):
    return any(s[0] != s[1] and m[s] != m.get(conj(s), 0) for s in m)

def orbit_rep(m):
    mc = Counter({conj(s): n for s, n in m.items()})
    a, b = tuple(sorted(m.items())), tuple(sorted(mc.items()))
    return min(a, b)

def fmt(m):
    def nm(s):
        p, q, d2 = s
        base = f"({d3of[(p,q)]}{'bar' if p < q else ''},{d2})[{ybar(p,q,d2)}]"
        return base
    return " + ".join(f"{n}x{nm(s)}" for s, n in sorted(m.items()))

ladders = {
    "L0": [C2],
    "L1": [C2, C3b],
    "L2": [C2, C3b, C4],
    "L3": [C2, C3b, C4, C6],
}
for name, conds in ladders.items():
    ok = [m for m in multisets if all(c(m) for c in conds)]
    mind = min(totdim(m) for m in ok)
    mins = [m for m in ok if totdim(m) == mind]
    orbits = {}
    for m in mins:
        orbits.setdefault(orbit_rep(m), []).append(m)
    print(f"{name}: min dim = {mind}; minimizers = {len(mins)}; orbits = {len(orbits)}")
    for o in orbits.values():
        print("   ", fmt(o[0]))

# --- witness G at 15 ---
G = Counter({(0, 1, 2): 1, (1, 0, 1): 2, (0, 0, 2): 1, (0, 0, 1): 1})
print("G: dim", totdim(G), "C2", C2(G), "C3b", C3b(G), "C4", C4(G), "C6", C6(G))

# --- ordering-dependence probe: minimal CONSTITUENT COUNT at L3 ---
ok3 = [m for m in multisets if all(c(m) for c in ladders["L3"])]
minc = min(sum(m.values()) for m in ok3)
cmins = [m for m in ok3 if sum(m.values()) == minc]
orbs = {orbit_rep(m) for m in cmins}
print(f"count-order L3: min #constituents = {minc}; achieving multisets (dim<=15) = {len(cmins)}; orbits = {len(orbs)}")
dims_at_minc = sorted({totdim(m) for m in cmins})
print("   total dims of count-minimizers:", dims_at_minc)

# --- omitted mod-6 hypercharge shadows on winner and G ---
def twoT3(p, q):   # 2*Dynkin index of SU(3) irrep = dim*C2/4, C2=(p^2+q^2+pq+3p+3q)/3
    d = d3of[(p, q)]
    num = d * (p*p + q*q + p*q + 3*p + 3*q)
    assert num % 12 == 0
    return num // 12 * 1  # dim*C2/4 with C2 = num2/3 -> d*num2/(3*4)

def twoT2(d2):     # 2*T for spin j=(d2-1)/2 : 2*j(j+1)(2j+1)/3 -> = d2(d2^2-1)/6*... use exact
    j2 = d2 - 1    # 2j
    num = j2 * (j2 + 2) * d2   # 4j(j+1)*(2j+1)... careful: j(j+1)(2j+1)/3*2 = j2(j2+2)d2/6
    assert num % 6 == 0
    return num // 6

def shadows(m):
    grav = sum(d3of[s[:2]] * s[2] * ybar(*s) * n for s, n in m.items()) % 6
    s3 = sum(twoT3(s[0], s[1]) * s[2] * ybar(*s) * n for s, n in m.items()) % 6
    s2 = sum(d3of[s[:2]] * twoT2(s[2]) * ybar(*s) * n for s, n in m.items()) % 6
    return grav, s3, s2

W = Counter({(1, 0, 2): 1, (1, 0, 1): 1, (0, 0, 2): 1})
print("winner shadows (grav, su3^2-u1, su2^2-u1) mod 6:", shadows(W))
print("G shadows:", shadows(G))

# integer [SU(3)]^3 with the exhibited lifts (cubic-index route: fund=+1 per copy)
def a3(p, q):
    num = (p - q) * (p + 2*q + 3) * (2*p + q + 3) * (p + 1) * (q + 1) * (p + q + 2)
    return num // 120
print("winner integer [SU(3)]^3:", sum(a3(s[0], s[1]) * s[2] * n for s, n in W.items()))
print("G integer [SU(3)]^3:", sum(a3(s[0], s[1]) * s[2] * n for s, n in G.items()))
