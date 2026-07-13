from math import comb
from fractions import Fraction

def d3(p,q): return (p+1)*(q+1)*(p+q+2)//2
def A3(p,q): return Fraction((p+1)*(q+1)*(p+q+2)*(p-q)*(p+2*q+3)*(q+2*p+3),120)
def T3x2(p,q): return Fraction(d3(p,q)*(p*p+q*q+p*q+3*p+3*q),12)
def T2x2(n): return Fraction(n*(n*n-1),6)
def descent_ok(p,q,n,y):
    t=(p-q)%3; pt=(n-1)%2
    return (y-(2*t-3*pt))%6==0

# candidate g and sigma-g
g=[(1,0,1,2),(0,0,2,-3),(0,1,2,1),(1,0,1,-4),(0,0,1,6)]
sg=[(0,1,1,-2),(0,0,2,3),(1,0,2,-1),(0,1,1,4),(0,0,1,-6)]

# Lambda^odd W minus det W, W=U(+2) + H(-3): exterior decomposition
# L1 = (3,1)_2 + (1,2)_-3 ; L3 = L3U=(1,1)_6, L2U*H=(3bar,2)_1, U*L2H=(3,1)_-4 ; L5=(1,1)_0
lam_odd_minus_det=[(1,0,1,2),(0,0,2,-3),(0,0,1,6),(0,1,2,1),(1,0,1,-4)]
print("g == Lambda^odd W - det W :", sorted(g)==sorted(lam_odd_minus_det))
print("dim g =", sum(d3(p,q)*n for p,q,n,y in g), " height =", max(abs(y) for *_,y in g))
print("descent all:", all(descent_ok(*it) for it in g+sg))

def sums(S):
    su3cube=sum(n*A3(p,q) for p,q,n,y in S)
    su3sqY=sum(T3x2(p,q)*n*y for p,q,n,y in S)
    su2sqY=sum(T2x2(n)*d3(p,q)*y for p,q,n,y in S)
    gravY=sum(d3(p,q)*n*y for p,q,n,y in S)
    Y3=sum(d3(p,q)*n*y**3 for p,q,n,y in S)
    witten=sum(d3(p,q)*(int(T2x2(n))%2) for p,q,n,y in S)%2
    return su3cube,su3sqY,su2sqY,gravY,Y3,witten
print("g sums  [3^3, 3^2Y, 2^2Y, dY, Y^3, witten]:", sums(g))
print("sg sums:", sums(sg))
# K6 on g: no conjugate pairs / sigma-fixed
sig=lambda it:(it[1],it[0],it[2],-it[3])
print("g sigma-reduced:", all(sig(it) not in g for it in g))

# the dictionary unit shadow identity A3 == C(d3,3)(p-q) mod 3 on a sweep
ok=True
for p in range(6):
    for q in range(6):
        if (p,q)==(0,0): continue
        a=A3(p,q)
        if a.denominator!=1: ok=False; print("non-integer A3 at",p,q)
        if (int(a)-comb(d3(p,q),3)*(p-q))%3!=0: ok=False; print("B2 shadow FAIL",p,q)
print("A3 integer + B2 mod-3 shadow identity (p+q<=10 sweep):", ok)
print("A3(fund)=",A3(1,0), " 2T3(fund)=",T3x2(1,0), " 2T3(adj)=",T3x2(1,1))

# MOD3 witness: passes K2/K3/K4/K6-ish, fails K5
w=[(0,0,4,-9),(0,1,1,4),(1,0,1,8)]
print("witness dim/height:", sum(d3(p,q)*n for p,q,n,y in w), max(abs(y) for *_,y in w))
print("witness descent:", all(descent_ok(*it) for it in w))
print("witness sums:", sums(w))  # expect su3cube==0 mod3(int 0 here), gravY=0, Y3 != 0
# Witten parity of n=4: 2T2=10 even -> safe; n=6: 35 odd -> anomalous (sanity of the formula)
print("2T2 n=2..6:", [T2x2(n) for n in range(2,7)])
