"""the generation suite planner feasibility check (design-time; MUST be disclosed in the
registration's design-knowledge clause). Exact integer arithmetic only.
Reproduces: shape count, multiset count, rung minima/minimizers, timing,
and worst-case dim<=30 extension timing."""
import time
from math import comb
from itertools import count

def su3_irreps(maxdim):
    out = []
    for p in range(0, 40):
        for q in range(0, 40):
            d = (p + 1) * (q + 1) * (p + q + 2) // 2
            if d <= maxdim:
                out.append((p, q, d))
    return out

def shapes(maxtot):
    """(p,q,d2,dim3) with dim3*d2 <= maxtot"""
    S = []
    for (p, q, d3) in su3_irreps(maxtot):
        d2 = 1
        while d3 * d2 <= maxtot:
            S.append((p, q, d2, d3))
            d2 += 1
    return S

def A(p, q, d3):
    return (comb(d3, 3) * (p - q)) % 3

def A_closed(p, q):
    num = (p - q) * (p + 2 * q + 3) * (2 * p + q + 3) * (p + 1) * (q + 1) * (p + q + 2)
    assert num % 120 == 0
    return (num // 120) % 3

def ybar(p, q, d2):
    t = (p - q) % 3
    pt = (d2 - 1) % 2
    return (2 * t - 3 * pt) % 6

def conds(mult):
    """mult: dict shape->multiplicity. Returns (C2, C3b, C4, C6)."""
    c2 = sum(m * s[2] * A(s[0], s[1], s[3]) for s, m in mult.items()) % 3 == 0
    c3b = any((s[0] - s[1]) % 3 != 0 for s in mult) and any(s[2] % 2 == 0 for s in mult)
    c4 = sum(m * s[3] for s, m in mult.items() if s[2] % 4 == 2) % 2 == 0
    c6 = any(s[0] != s[1] and mult.get(s, 0) != mult.get((s[1], s[0], s[2], s[3]), 0)
             for s in mult)
    return (c2, c3b, c4, c6)

def enum_multisets(S, maxtot):
    """All nonempty multisets of shapes with total dim3*d2 <= maxtot."""
    S = sorted(S, key=lambda s: (s[2] * s[3], s))
    results = []
    n = len(S)
    def rec(i, rem, cur):
        if cur:
            results.append(dict(cur))
        for j in range(i, n):
            sz = S[j][2] * S[j][3]
            if sz > rem:
                continue
            cur[S[j]] = cur.get(S[j], 0) + 1
            rec(j, rem - sz, cur)
            cur[S[j]] -= 1
            if cur[S[j]] == 0:
                del cur[S[j]]
    rec(0, maxtot, {})
    return results

def totdim(mult):
    return sum(m * s[2] * s[3] for s, m in mult.items())

def conj(mult):
    return {(s[1], s[0], s[2], s[3]): m for s, m in mult.items()}

def canon(mult):
    a = tuple(sorted(mult.items()))
    b = tuple(sorted(conj(mult).items()))
    return min(a, b)

def fmt(mult):
    parts = []
    for s, m in sorted(mult.items()):
        p, q, d2, d3 = s
        name = f"({d3}{'bar' if q > p else ''},{d2})[y={ybar(p,q,d2)}]"
        parts.append(name + (f"x{m}" if m > 1 else ""))
    return "{" + ", ".join(parts) + "}"

t0 = time.time()
S15 = shapes(15)
print(f"shapes dim<=15: {len(S15)} (claimed 36)")
# three-way A agreement on window
for (p, q, d2, d3) in S15:
    assert A(p, q, d3) == A_closed(p, q), (p, q)
    assert (comb(d3 * d2, 3) * (p - q)) % 3 == (d2 * A(p, q, d3)) % 3, (p, q, d2)
print("three-route A agreement on window: OK")

M15 = enum_multisets(S15, 15)
print(f"nonempty multisets totdim<=15: {len(M15)} (claimed 2778)")

rungs = {"L0": (0,), "L1": (0, 1), "L2": (0, 1, 2), "L3": (0, 1, 2, 3)}
for name, idx in rungs.items():
    best, mins = None, []
    for mult in M15:
        c = conds(mult)
        if all(c[i] for i in idx):
            d = totdim(mult)
            if best is None or d < best:
                best, mins = d, [mult]
            elif d == best:
                mins.append(mult)
    orbits = {}
    for m in mins:
        orbits.setdefault(canon(m), []).append(m)
    print(f"{name}: min={best}, minimizers={len(mins)}, orbits={len(orbits)}")
    for o in orbits.values():
        print("   ", fmt(o[0]))
t1 = time.time()
print(f"window sweep time: {t1-t0:.2f}s")

# worst-case boundary extension timing: dim <= 30
t2 = time.time()
S30 = shapes(30)
cnt = 0
found = {k: None for k in rungs}
S30s = sorted(S30, key=lambda s: (s[2] * s[3], s))
M30 = enum_multisets(S30, 30)
t3 = time.time()
print(f"extension: shapes dim<=30: {len(S30)}, multisets totdim<=30: {len(M30)}, "
      f"enum time {t3-t2:.1f}s")
# just evaluate L3 over all of them for timing
n_l3 = sum(1 for m in M30 if all(conds(m)))
t4 = time.time()
print(f"L3-satisfying multisets <=30: {n_l3}, eval time {t4-t3:.1f}s")
