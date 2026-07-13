"""the generation suite design-round sanity computation (designer C; design-time, disclosed).
Exact integer arithmetic only.

Shape resolution: s = (a,b,d): SU(3) Dynkin (a,b), SU(2) dim d.
ybar = 2(a-b) - 3(d-1) mod 6 (paper convention, Lem 5.3) -- determined, not data.
Invariants:
  A(s)  = d * A3(a,b) mod 3, A3 = C(dim3,3)*(a-b) mod 3    [the dictionary unit PROVEN]
  w(s)  = dim3 * [d == 2 mod 4] mod 2                      [Witten, imported]
  conj(s) = (b,a,d)
Ladder:
  C2: sum A = 0 mod 3
  C3b: exists (a-b)!=0 mod 3 AND exists d even  (realizes mu3 x mu2)
  C4: sum w = 0 mod 2
  C6: exists s, a!=b, mult(s) != mult(conj(s))  (free K_- class != 0)
Rungs L0={C2}, L1={C2,C3b}, L2={C2,C3b,C4}, L3={C2,C3b,C4,C6}.
Enumerate all shape multisets with total dim <= 15 (witness: SM generation
is an L3 solution at dim 15). Report minima + all minimizers, orbit-reduced.
"""
from math import comb
from collections import Counter

def dim3(a, b):
    return (a + 1) * (b + 1) * (a + b + 2) // 2

def A3_int(a, b):
    num = (a - b) * (a + 2*b + 3) * (2*a + b + 3) * (a + 1) * (b + 1) * (a + b + 2)
    assert num % 120 == 0
    return num // 120

MAXDIM = 15
shapes = []
for a in range(0, 8):
    for b in range(0, 8):
        d3 = dim3(a, b)
        if d3 > MAXDIM: continue
        for d in range(1, MAXDIM // d3 + 1):
            shapes.append((a, b, d))
shapes.sort(key=lambda s: (dim3(s[0], s[1]) * s[2], s))

def sdim(s): return dim3(s[0], s[1]) * s[2]

def Amod3(s):
    a, b, d = s
    v1 = d * (comb(dim3(a, b), 3) * (a - b)) % 3
    v2 = d * A3_int(a, b) % 3
    assert v1 == v2, (s, v1, v2)                      # two-route check
    v3 = (comb(dim3(a, b) * d, 3) * (a - b)) % 3      # constant-charge union route
    assert v1 == v3, (s, v1, v3)
    return v1

def wit(s):
    a, b, d = s
    return (dim3(a, b) * (1 if d % 4 == 2 else 0)) % 2

def ybar(s):
    a, b, d = s
    return (2 * (a - b) - 3 * (d - 1)) % 6

def conj(s): return (s[1], s[0], s[2])

for s in shapes:
    assert ybar(conj(s)) == (-ybar(s)) % 6
    assert Amod3(conj(s)) == (-Amod3(s)) % 3          # duality-odd
    assert wit(conj(s)) == wit(s)                     # Witten duality-even

print(f"{len(shapes)} shapes with dim <= {MAXDIM}")
print("A: 3=%d 3b=%d 6=%d 8=%d 10=%d 15'=%d" % (
    Amod3((1,0,1)), Amod3((0,1,1)), Amod3((2,0,1)),
    Amod3((1,1,1)), Amod3((3,0,1)), Amod3((2,1,1))))
print("ybar: (3,2)=%d (3,1)=%d (1,2)=%d (3b,2)=%d (3b,1)=%d (1,1)=%d" % (
    ybar((1,0,2)), ybar((1,0,1)), ybar((0,0,2)),
    ybar((0,1,2)), ybar((0,1,1)), ybar((0,0,1))))

results = []
def rec(start, budget, cur):
    if cur: results.append(tuple(cur))
    for i in range(start, len(shapes)):
        c = sdim(shapes[i])
        if c > budget: continue
        cur.append(i)
        rec(i, budget - c, cur)
        cur.pop()
rec(0, MAXDIM, [])
print(f"{len(results)} nonempty multisets with dim <= {MAXDIM}")

def conds(ms):
    S = [shapes[i] for i in ms]
    c2 = sum(Amod3(s) for s in S) % 3 == 0
    c3b = any((s[0]-s[1]) % 3 != 0 for s in S) and any(s[2] % 2 == 0 for s in S)
    c4 = sum(wit(s) for s in S) % 2 == 0
    cnt = Counter(S)
    c6 = any(s[0] != s[1] and cnt[s] != cnt[conj(s)] for s in S)
    return c2, c3b, c4, c6

def orbit_key(ms):
    S = tuple(sorted(shapes[i] for i in ms))
    Sc = tuple(sorted(conj(shapes[i]) for i in ms))
    return min(S, Sc)

rungs = {"L0": [], "L1": [], "L2": [], "L3": []}
for ms in results:
    c2, c3b, c4, c6 = conds(ms)
    if c2:
        rungs["L0"].append(ms)
        if c3b:
            rungs["L1"].append(ms)
            if c4:
                rungs["L2"].append(ms)
                if c6:
                    rungs["L3"].append(ms)

def pretty(k):
    out = []
    for (a, b, d) in k:
        name = f"{dim3(a,b)}{'bar' if b > a else ''}"
        out.append(f"({name},{d})[{ybar((a,b,d))}]")
    return out

for name in ("L0", "L1", "L2", "L3"):
    sols = rungs[name]
    if not sols:
        print(f"{name}: EMPTY"); continue
    mind = min(sum(sdim(shapes[i]) for i in ms) for ms in sols)
    mins = [ms for ms in sols if sum(sdim(shapes[i]) for i in ms) == mind]
    orbits = {}
    for ms in mins: orbits.setdefault(orbit_key(ms), []).append(ms)
    print(f"{name}: min dim = {mind}, minimizers = {len(mins)}, orbits = {len(orbits)}")
    for k in orbits: print("   orbit:", pretty(k))

gen = [(0,1,2), (1,0,1), (1,0,1), (0,0,2), (0,0,1)]
gidx = tuple(sorted(shapes.index(s) for s in gen))
print("generation witness dim=%d conds=%s" % (sum(sdim(s) for s in gen), conds(gidx)))

winner = [(1,0,2), (1,0,1), (0,0,2)]
print("winner integer SU(3)^3 =", sum(s[2]*A3_int(s[0], s[1]) for s in winner),
      " generation integer SU(3)^3 =", sum(s[2]*A3_int(s[0], s[1]) for s in gen))
