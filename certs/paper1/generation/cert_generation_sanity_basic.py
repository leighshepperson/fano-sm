"""the generation suite design sanity check (DESIGN-SIDE ONLY, not the registered computation).

Universe window (superset of the canonical U_5 = constituents of (W+Wbar)^{<=5}):
items (p,q,n,y): SU(3) irrep (p,q) with p+q<=5, SU(2) dim n<=7, hypercharge y
with descent y = 2t - 3ptilde mod 6 (paper convention), |y| <= 15.
Multisets with total dim <= 15 (16 to catch ties just above).

Conditions:
 K1 descent (menu), K2 mod-3 colour anomaly (the dictionary unit dictionary shadow),
 K3 Witten mod 2, K4 det-triviality sum(d*y)=0,
 K5 ch3 = 0 (integer [SU(3)]^3, [SU(3)]^2 Y, [SU(2)]^2 Y, Y^3),
 K6 duality-reduced (S cap sigma(S) empty, sigma=(q,p,n,-y)),
 K7 faithful as rep of S(U(3)xU(2)) (kernel exactly mu_6).

Tiers reported: A = {K1,K2,K3,K4,K6,K7}; AB = A + K5.
Also two-object branch control (no y): conditions {mod-3, Witten, chiral, faithful}.
Exact integer arithmetic throughout.
"""
from math import gcd
from functools import lru_cache
import sys, itertools, time

def dim3(p, q): return (p+1)*(q+1)*(p+q+2)//2
def A3(p, q):   # integer cubic anomaly coefficient, A3(1,0)=1, A3(2,0)=7
    num = (p+1)*(q+1)*(p+q+2)*(p-q)*(p+2*q+3)*(q+2*p+3)
    assert num % 120 == 0
    return num // 120
def twoT3(p, q):  # 2*T(R3), integer (Dynkin index normalised T(3)=1/2)
    # T = dim * C2 / 8, C2 = (p^2+q^2+pq+3p+3q)/3
    num = dim3(p,q)*(p*p+q*q+p*q+3*p+3*q)
    assert (2*num) % 24 == 0
    return (2*num)//24
def twoT2(n):  # 2*T(su(2) dim n) = n(n^2-1)/6, integer
    assert (n*(n*n-1)) % 6 == 0
    return n*(n*n-1)//6

YMAX = 15
DMAX = 16   # enumerate up to 16 to see ties just above 15

items = []
for p in range(6):
    for q in range(6-p):
        d3 = dim3(p,q)
        for n in range(1, 8):
            d = d3*n
            if d > DMAX: continue
            t = (p - q) % 3
            pt = (n - 1) % 2
            cls = (2*t - 3*pt) % 6
            for y in range(-YMAX, YMAX+1):
                if y % 6 != cls: continue
                if (p,q,n,y) == (0,0,1,0): continue      # trivial rep
                if (q,p,n,-y) == (p,q,n,y): continue      # self-conjugate: K6-dead
                items.append(dict(p=p,q=q,n=n,y=y,d=d,
                                  a3=A3(p,q)*n,
                                  m1=twoT3(p,q)*n*y,
                                  m2=twoT2(n)*d3*y,
                                  lin=d*y, cub=d*y**3,
                                  wit=(d3*(twoT2(n)%2))%2))
# sort: big dims first (prunes fast)
items.sort(key=lambda it: (-it['d'], it['p'], it['q'], it['n'], it['y']))
NI = len(items)
print("menu size:", NI)

def faithful(S):
    """kernel of S as rep of SU(3)xSU(2)xU(1) equals exactly the descended mu_6?"""
    if all(it['p']==0 and it['q']==0 for it in S): return False
    if all(it['n']==1 for it in S): return False
    ys = [it['y'] for it in S]
    if all(y==0 for y in ys): return False
    Lbase = 6
    for y in ys:
        if y: Lbase = Lbase*abs(y)//gcd(Lbase, abs(y))
    L = Lbase
    total = 0
    for a in range(3):        # alpha = zeta_3^a
        for b in range(2):    # s = (-1)^b
            # constraints: t_i*a*(L//3) + (n_i-1)*b*(L//2) + y_i*m = 0 mod L
            r, M = 0, 1       # solution set m = r mod M (within Z/L), M | L
            ok = True
            for it in S:
                t = (it['p']-it['q']) % 3
                c = (-(t*a*(L//3) + (it['n']-1)*b*(L//2))) % L
                yy = it['y'] % L
                # solve yy*(r + M*k) = c mod L  ->  (yy*M) k = c - yy*r mod L
                A_, B_ = (yy*M) % L, (c - yy*r) % L
                g = gcd(A_, L)
                if B_ % g != 0:
                    ok = False; break
                if A_ == 0:
                    continue   # any k works (constraint already satisfied)
                Lg = L//g
                k0 = (B_//g) * pow(A_//g, -1, Lg) % Lg
                r = (r + M*k0) % (M*Lg)
                M = M*Lg
            if not ok: continue
            total += L//M if M<=L else 0
            if total > 6: return False
    return total == 6

def check(S, tier):
    if sum(it['a3'] for it in S) % 3 != 0: return False            # K2
    if sum(it['wit'] for it in S) % 2 != 0: return False           # K3
    if sum(it['lin'] for it in S) != 0: return False               # K4
    if tier == 'AB':
        if sum(it['a3'] for it in S) != 0: return False            # K5 [SU(3)]^3
        if sum(it['m1'] for it in S) != 0: return False            # K5 [SU(3)]^2 Y
        if sum(it['m2'] for it in S) != 0: return False            # K5 [SU(2)]^2 Y
        if sum(it['cub'] for it in S) != 0: return False           # K5 Y^3
    # K6 duality-reduced
    keyset = {}
    for it in S: keyset[(it['p'],it['q'],it['n'],it['y'])] = keyset.get((it['p'],it['q'],it['n'],it['y']),0)+1
    for (p,q,n,y) in keyset:
        if (q,p,n,-y) in keyset: return False
    if not faithful(S): return False                               # K7
    return True

solsA, solsAB = [], []
cnt = [0]
def dfs(i, rem, S):
    cnt[0]+=1
    if S:
        dS = sum(it['d'] for it in S)
        if check(S,'A'):  solsA.append(list(S))
        if check(S,'AB'): solsAB.append(list(S))
    if i>=NI or rem<=0: return
    for j in range(i, NI):
        if items[j]['d'] <= rem:
            S.append(items[j]); dfs(j, rem-items[j]['d'], S); S.pop()

t0=time.time()
sys.setrecursionlimit(10000)
dfs(0, DMAX, [])
print("nodes:", cnt[0], "time", round(time.time()-t0,1), "s")

def show(sols, name):
    print("="*70); print(name, "solutions:", len(sols))
    if not sols: return
    def key(S): return (sum(it['d'] for it in S), max(abs(it['y']) for it in S))
    sols = sorted(sols, key=key)
    best = key(sols[0])
    print("minimum (dim, height):", best)
    for S in sols:
        k = key(S)
        if k[0] <= best[0]+1:
            print("  (d=%d,h=%d): "%k, sorted(((it['p'],it['q']),it['n'],it['y']) for it in S))
show(solsA,  "Tier A (mod-3 world: K1-K4,K6,K7)")
show(solsAB, "Tier A+B (full canonical: +K5 ch3=0)")
