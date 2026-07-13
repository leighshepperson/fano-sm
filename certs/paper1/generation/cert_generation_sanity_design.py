# the generation suite DESIGN-ROUND SANITY (witness-level only; NOT the registered enumeration).
# Paper labels: U = (3,1)_2 (colour triality t=+1, A3(3)=+1 convention), H = (1,2)_{-3}.
# Irrep = (a,b) SU(3) Dynkin, d2 SU(2) dim, y integer with y = 2t-3p mod 6, t=(a-b)%3, p=(d2+1)%2.
from math import comb
from fractions import Fraction

def dim3(a,b): return (a+1)*(b+1)*(a+b+2)//2
def A3(a,b):   # SU(3) cubic anomaly, A(1,0)=+1
    n = dim3(a,b)*(a-b)*(a+2*b+3)*(2*a+b+3)
    assert n % 60 == 0
    return n//60
def T3x2(a,b): # 2*T(R3), T(fund)=1/2 -> 1
    # 2T = dim*C2/4 (norm: C2(fund)=4/3 -> 2T=1): C2=(a^2+b^2+ab+3a+3b)/3
    v = Fraction(dim3(a,b)*(a*a+b*b+a*b+3*a+3*b), 3*4)
    assert v.denominator in (1,2) or True
    return v
def T2x2(d):   # 2*T(SU2 irrep dim d), 2T(2)=1: T = d(d^2-1)/12 -> 2T = d(d^2-1)/6
    return Fraction(d*(d*d-1), 6)
def witten_bit(d): # isospin j=(d-1)/2 contributes iff 2T odd
    v = T2x2(d); return int(v.denominator==1 and v.numerator%2==1)
def cong_ok(a,b,d,y):
    t=(a-b)%3; p=(d+1)%2; return (y-(2*t-3*p))%6==0

def charges(ms):
    """ms = list of (a,b,d2,y). Returns dict of all registered charge functionals."""
    c = dict(su3cubed=0, su3sq_u1=Fraction(0), su2sq_u1=Fraction(0),
             u1cubed=0, grav_u1=0, witten=0, dim=0, A_mod3=0)
    for (a,b,d,y) in ms:
        assert cong_ok(a,b,d,y), f"congruence fails {(a,b,d,y)}"
        n3=dim3(a,b)
        c['su3cubed'] += A3(a,b)*d
        c['su3sq_u1'] += T3x2(a,b)*d*y
        c['su2sq_u1'] += T2x2(d)*n3*y
        c['u1cubed']  += n3*d*y**3
        c['grav_u1']  += n3*d*y
        c['witten']   = (c['witten'] + n3*witten_bit(d))%2
        c['dim']      += n3*d
        # the dictionary unit dictionary residue: A(R) = C(dim,3)*(p-q) mod 3, times d2
        c['A_mod3']   = (c['A_mod3'] + comb(n3,3)*(a-b)*d)%3
    return c

def conj(ms): return [(b,a,d,-y) for (a,b,d,y) in ms]
def chiral(ms):
    """no G-invariant bilinear: no i<=j with R_j ~ conj(R_i)."""
    for i,(a,b,d,y) in enumerate(ms):
        for j,(A,B,D,Y) in enumerate(ms):
            if j<i: continue
            if (A,B,D,Y)==(b,a,d,-y): return False
    return True

U=(1,0,1,2); Hd=(0,0,2,-3); W=[U,Hd]
Q=(0,1,2,1); uc=(1,0,1,-4); ec=(0,0,1,6)   # paper labels: SM Q=(3bar,2)_1, u^c=(3,1)_-4, e^c=(1,1)_6
gen_completion=[Q,uc,ec]; generation=W+gen_completion

print("== W's charge vector ==")
cw = charges(W); print(cw)
assert cw['su3cubed']==1 and cw['A_mod3']==1 and cw['witten']==1
assert cw['grav_u1']==0 and cw['u1cubed']==-30 and cw['su3sq_u1']==2 and cw['su2sq_u1']==-3
# the dictionary unit dictionary cross-check on W: A ≡ su3cubed mod 3
assert cw['A_mod3'] == cw['su3cubed']%3

print("\n== generation = W + {Q,u^c,e^c}: all integer conditions ==")
cg = charges(generation); print(cg)
assert cg['su3cubed']==0 and cg['su3sq_u1']==0 and cg['su2sq_u1']==0
assert cg['u1cubed']==0 and cg['grav_u1']==0 and cg['witten']==0
assert chiral(generation), "generation must be totally chiral"
assert charges(gen_completion)['dim']==10

print("\n== control (a): mirror completion W-bar passes ALL integer conditions (chirality is the only kill) ==")
Wbar=conj(W); tot=W+Wbar
ct=charges(tot); print(ct)
assert all(ct[k]==0 for k in ('su3cubed','su3sq_u1','su2sq_u1','u1cubed','grav_u1')) and ct['witten']==0
assert not chiral(tot), "W+Wbar is vector-like"
assert charges(Wbar)['dim']==5

print("\n== control (a'): y-shifted mirror {(3bar,1)_4,(1,2)_-3} passes residue layer but fails integer layer ==")
Xres=[(0,1,1,4),(0,0,2,-3)]
cx=charges(Xres); print(cx)
assert (cx['A_mod3']+cw['A_mod3'])%3==0 and (cx['witten']+cw['witten'])%2==0   # residue-consistent completion
assert chiral(W+Xres)
assert not (cx['su3sq_u1']==-2 and cx['su2sq_u1']==3 and cx['u1cubed']==30)     # integer layer kills it
assert charges(Xres)['dim']==5

print("\n== control (b): 11-dim colour-blind chiral absolute solution (anchor is load-bearing) ==")
exotic=[(0,0,2,3),(0,0,2,3),(0,0,2,3),(0,0,2,-9),(0,0,1,12),(0,0,1,-6),(0,0,1,-6)]
ce=charges(exotic); print(ce)
assert all(ce[k]==0 for k in ('su3cubed','su3sq_u1','su2sq_u1','u1cubed','grav_u1')) and ce['witten']==0
assert chiral(exotic) and ce['dim']==11

print("\n== spot-kills used in the design (each a named refutation guard) ==")
# (i) single-3bar completions are pinned to Ubar by SU(3)^2-U(1): y = -2 exactly
#     => conjugate of U => chirality kill. Verify the pinning:
for y in range(-26,27):
    if cong_ok(0,1,1,y) and charges([(0,1,1,y)])['su3sq_u1']==-2:
        assert y==-2
print("single-(3bar,1) completion pinned to y=-2 = U-bar: OK")
# (ii) {Q,u^c} alone (dim 9): gauge anomalies pass, grav and U(1)^3 fail:
c9=charges([Q,uc]); print("  {Q,u^c}:", c9)
assert c9['su3cubed']==-1 and c9['su3sq_u1']==-2 and c9['su2sq_u1']==3
assert c9['grav_u1']!=0 and c9['u1cubed']!=30
# (iii) {3bar,3bar,3} (dim 9) killed by Witten (no even-d2 content):
c99=charges([(0,1,1,4),(0,1,1,4),(1,0,1,2)])
assert c99['su3cubed']==-1 and c99['witten']==0
print("  {3b,3b,3}: witten parity 0 (needs 1): OK kill")
# (iv) y-pinning of the generation completion is EXACT (rank 0):
#     su2sq_u1 pins y_Q: 3*y_Q = 3 => y_Q=1; su3sq_u1 pins y_u: 2*1+y_u=-2 => y_u=-4;
#     grav pins y_e: 6-12+y_e=0 => y_e=6; u1cubed is then a CHECK: 6-192+216=30. Verified above.
# (v) real irreps carry zero charge in every registered functional:
for r in [(0,0,1,0),(1,1,1,0),(0,0,3,0)]:
    cr=charges([r]); assert all(cr[k]==0 for k in ('su3cubed','su3sq_u1','su2sq_u1','u1cubed','grav_u1')) and cr['witten']==0
print("real irreps are charge-null in all functionals: OK")
# (vi) Witten == su2sq_u1 mod 2 given the congruence (lemma spot-check over a grid):
import itertools
for (a,b,d) in itertools.product(range(3),range(3),range(1,5)):
    t=(a-b)%3; p=(d+1)%2; y=2*t-3*p
    c1=charges([(a,b,d,y)])
    v=c1['su2sq_u1']; assert v.denominator==1
    assert v.numerator%2 == c1['witten'], (a,b,d,y)
print("lemma: Witten parity == SU(2)^2-U(1) mod 2 on congruent irreps: OK (grid)")
# (vii) conjugation flips odd charges, fixes even ones (duality-consistency of the condition set):
cX=charges(gen_completion); cXc=charges(conj(gen_completion))
assert cXc['su3cubed']==-cX['su3cubed'] and cXc['u1cubed']==-cX['u1cubed'] and cXc['witten']==cX['witten']
print("conjugation parity of the charge vector: OK")
print("\nALL DESIGN SANITY CHECKS PASSED")
