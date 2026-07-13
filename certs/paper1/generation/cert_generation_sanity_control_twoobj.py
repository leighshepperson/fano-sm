"""the generation suite design sanity: two-object branch control (gauge SU(3)xSU(2), no hypercharge).
Items (p,q,n), p+q<=5, n<=7, dim<=16. Conditions: mod-3 dictionary, Witten,
duality-reduced (sigma=(q,p,n); self-conj items excluded), faithful (kernel
trivial in SU(3)xSU(2); central check + factor-triviality check).
Tier AB adds integer [SU(3)]^3 = 0. Exact arithmetic."""
from math import gcd
def dim3(p,q): return (p+1)*(q+1)*(p+q+2)//2
def A3(p,q):
    num=(p+1)*(q+1)*(p+q+2)*(p-q)*(p+2*q+3)*(q+2*p+3); assert num%120==0; return num//120
def twoT2(n): assert (n*(n*n-1))%6==0; return n*(n*n-1)//6

DMAX=16
items=[]
for p in range(6):
    for q in range(6-p):
        for n in range(1,8):
            d=dim3(p,q)*n
            if d>DMAX: continue
            if (p,q,n)==(0,0,1): continue
            if (q,p,n)==(p,q,n): continue  # self-conjugate (p==q): K6-dead
            items.append(dict(p=p,q=q,n=n,d=d,a3=A3(p,q)*n,
                              wit=(dim3(p,q)*(twoT2(n)%2))%2))
items.sort(key=lambda it:(-it['d'],it['p'],it['q'],it['n']))
NI=len(items); print("menu:",NI)

def faithful(S):
    if all(it['p']==0 and it['q']==0 for it in S): return False
    if all(it['n']==1 for it in S): return False
    # central kernel in mu_3 x mu_2 must be trivial
    cnt=0
    for a in range(3):
        for b in range(2):
            if all(((it['p']-it['q'])*a)%3==0 and ((it['n']-1)*b)%2==0 for it in S): cnt+=1
    return cnt==1

def check(S,tier):
    if sum(it['a3'] for it in S)%3: return False
    if sum(it['wit'] for it in S)%2: return False
    if tier=='AB' and sum(it['a3'] for it in S)!=0: return False
    ks={(it['p'],it['q'],it['n']) for it in S}
    for (p,q,n) in ks:
        if (q,p,n) in ks: return False
    return faithful(S)

solsA,solsAB=[],[]
def dfs(i,rem,S):
    if S:
        if check(S,'A'): solsA.append(list(S))
        if check(S,'AB'): solsAB.append(list(S))
    for j in range(i,NI):
        if items[j]['d']<=rem:
            S.append(items[j]); dfs(j,rem-items[j]['d'],S); S.pop()
dfs(0,DMAX,[])
for name,sols in [("two-object Tier A",solsA),("two-object Tier A+B(int SU3^3)",solsAB)]:
    print("="*60); print(name,"count:",len(sols))
    if sols:
        sols=sorted(sols,key=lambda S: sum(it['d'] for it in S))
        m=sum(it['d'] for it in sols[0]); print("min dim:",m)
        for S in sols:
            if sum(it['d'] for it in S)<=m+1:
                print("  ",sorted(((it['p'],it['q']),it['n']) for it in S))
