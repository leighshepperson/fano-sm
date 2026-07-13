#!/usr/bin/env python
"""
the Schur unit twin (blind) — Claim 1: Schur-multiplier rigidity, group-theoretic layer.

Fresh code. Exact arithmetic (integers mod p only).

(1a) SL(2,7) (explicit matrices over F_7) has a UNIQUE involution, namely -I.
(1b) PSL(2,7) = SL(2,7)/{+-I} has exactly 14 subgroups isomorphic to S4
     (found exhaustively as normalisers of the 14 Klein four-subgroups;
     every S4 contains a normal V4 whose normaliser has order 24, so this
     enumeration is complete), in 2 conjugacy classes of 7.
(1c) For EVERY one of the 14 S4s, the preimage P in SL(2,7) has order 48 with
     unique involution -I; transposition-lifts have order 4;
     double-transposition-lifts have order 4; 4-cycle-lifts have order 8;
     and the even-part preimage (preimage of A4) is isomorphic to SL(2,3)
     (explicit isomorphism), with normal Q8 Sylow-2 and centre of order 2.
(1d) Control: GL(2,3) (the other double cover 2.S4^+) has 13 involutions
     (multiple), and every transposition of its S4-quotient has BOTH lifts
     of order 2.  In particular P is NOT isomorphic to GL(2,3).
"""
import sys
from itertools import product

checks = []
def check(name, ok, extra=""):
    checks.append(ok)
    print(("[PASS] " if ok else "[FAIL] ") + name + (("  " + extra) if extra else ""))

# ---------------- matrix helpers over F_p (2x2 as 4-tuples) ----------------
def mmul(p):
    def f(A, B):
        a, b, c, d = A; e, g, h, i = B
        return ((a*e + b*h) % p, (a*g + b*i) % p, (c*e + d*h) % p, (c*g + d*i) % p)
    return f

def mneg(A, p): return tuple((-x) % p for x in A)

def order_of(x, mul, e):
    n, y = 1, x
    while y != e:
        y = mul(y, x); n += 1
        assert n < 1000
    return n

def closure(gens, mul, e):
    S = {e}; frontier = [e]
    while frontier:
        new = []
        for g in frontier:
            for h in gens:
                for z in (mul(g, h), mul(h, g)):
                    if z not in S:
                        S.add(z); new.append(z)
        frontier = new
    return S

# generic isomorphism finder between two small groups -----------------------
def elem_orders(G, mul, e):
    return {g: order_of(g, mul, e) for g in G}

def gen_pair(G, mul, e):
    Gl = sorted(G)
    for a in Gl:
        for b in Gl:
            if len(closure([a, b], mul, e)) == len(G):
                return a, b
    return None

def find_iso(G, mulG, eG, H, mulH, eH):
    """Return dict phi: G -> H that is a group isomorphism, or None."""
    if len(G) != len(H): return None
    ordG = elem_orders(G, mulG, eG); ordH = elem_orders(H, mulH, eH)
    pr = gen_pair(G, mulG, eG)
    if pr is None: return None
    a, b = pr
    # express every g in G as word in a,b via BFS
    expr = {eG: None}
    frontier = [eG]
    while frontier:
        new = []
        for g in frontier:
            for idx, s in enumerate((a, b)):
                z = mulG(g, s)
                if z not in expr:
                    expr[z] = (g, idx); new.append(z)
        frontier = new
    Gl = sorted(G)
    Hl = sorted(H)
    for x in Hl:
        if ordH[x] != ordG[a]: continue
        for y in Hl:
            if ordH[y] != ordG[b]: continue
            phi = {eG: eH}
            ok = True
            # build phi following BFS words
            order_bfs = sorted(expr, key=lambda g: 0 if expr[g] is None else 1)
            # need topological (BFS) order; rebuild properly:
            done = {eG}
            queue = [eG]
            while queue:
                g = queue.pop(0)
                for idx, (s, t) in enumerate(((a, x), (b, y))):
                    z = mulG(g, s)
                    if z not in done:
                        phi[z] = mulH(phi[g], t)
                        done.add(z); queue.append(z)
            if len(phi) != len(G): ok = False
            if ok and len(set(phi.values())) != len(H): ok = False
            if ok:
                for g1 in Gl:
                    for g2 in Gl:
                        if phi[mulG(g1, g2)] != mulH(phi[g1], phi[g2]):
                            ok = False; break
                    if not ok: break
            if ok:
                return phi
    return None

# ---------------- build SL(2,7) --------------------------------------------
p = 7
mul7 = mmul(7)
I2 = (1, 0, 0, 1)
negI = mneg(I2, 7)
SL27 = [M for M in product(range(7), repeat=4) if (M[0]*M[3] - M[1]*M[2]) % 7 == 1]
check("C1.1 |SL(2,7)| == 336", len(SL27) == 336, f"got {len(SL27)}")

invs = [M for M in SL27 if M != I2 and mul7(M, M) == I2]
check("C1.2 SL(2,7) has a UNIQUE involution, equal to -I",
      invs == [negI] or (len(invs) == 1 and invs[0] == negI), f"involutions: {invs}")

# ---------------- PSL(2,7) as +-classes -------------------------------------
def rep(M): return min(M, mneg(M, 7))
PSL = sorted({rep(M) for M in SL27})
def pmul(A, B): return rep(mul7(A, B))
eP = rep(I2)
check("C1.3 |PSL(2,7)| == 168", len(PSL) == 168, f"got {len(PSL)}")

pinv = [g for g in PSL if g != eP and pmul(g, g) == eP]
check("C1.4 PSL(2,7) has 21 involutions", len(pinv) == 21, f"got {len(pinv)}")

# all Klein four subgroups (exhaustive from commuting involution pairs)
V4s = set()
for i, x in enumerate(pinv):
    for y in pinv[i+1:]:
        if pmul(x, y) == pmul(y, x):
            V4s.add(frozenset([eP, x, y, pmul(x, y)]))
V4s = sorted(V4s, key=sorted)
check("C1.5 PSL(2,7) has exactly 14 Klein four-subgroups", len(V4s) == 14,
      f"got {len(V4s)}")

def normaliser(Sset):
    return [g for g in PSL
            if all(pmul(pmul(g, s), pinvert(g)) in Sset for s in Sset)]

def pinvert(g):
    # inverse of 2x2 with det 1 (mod sign): (a b;c d)^-1 = (d -b; -c a)
    a, b, c, d = g
    return rep((d % 7, (-b) % 7, (-c) % 7, a % 7))

# concrete S4 as permutations of 0..3
def permmul(s, t):  # (s*t)(x) = s(t(x))
    return tuple(s[t[i]] for i in range(len(t)))
S4perm = sorted(set(product(*[range(4)]*4)) & set(__import__('itertools').permutations(range(4))))
S4perm = sorted(set(__import__('itertools').permutations(range(4))))
eS4 = (0, 1, 2, 3)

S4subs = set()
allS4iso = True
for V in V4s:
    N = normaliser(V)
    if len(N) != 24:
        allS4iso = False
        print(f"  normaliser of {sorted(V)} has order {len(N)}")
        continue
    Nset = frozenset(N)
    phi = find_iso(Nset, pmul, eP, frozenset(S4perm), permmul, eS4)
    if phi is None:
        allS4iso = False
    S4subs.add(Nset)
S4subs = sorted(S4subs, key=sorted)
check("C1.6 all 14 V4-normalisers have order 24 and are isomorphic to S4 "
      "(explicit isomorphisms found)", allS4iso and len(S4subs) == 14,
      f"distinct S4 subgroups: {len(S4subs)}")
print("       completeness: every S4 <= PSL(2,7) contains its normal V4, and its")
print("       normaliser has order 24, so S4 = N(V4); the V4 list is exhaustive.")

# conjugacy classes of the 14 S4s
unseen = set(S4subs); orbits = []
while unseen:
    H = next(iter(unseen)); orb = set()
    for g in PSL:
        gH = frozenset(pmul(pmul(g, h), pinvert(g)) for h in H)
        orb.add(gH)
    orbits.append(orb); unseen -= orb
sizes = sorted(len(o) for o in orbits)
check("C1.7 the 14 S4s fall into 2 PSL(2,7)-conjugacy classes of size 7",
      sizes == [7, 7], f"orbit sizes {sizes}")

# ---------------- preimages in SL(2,7) --------------------------------------
def derived(G, mul, invf, e):
    comms = {mul(mul(g, h), invf(mul(h, g))) for g in G for h in G}
    return closure(sorted(comms), mul, e)

def sl_order(M):
    return order_of(M, mul7, I2)

# explicit SL(2,3) and its Q8 for isomorphism targets
mul3 = mmul(3)
I23 = (1, 0, 0, 1)
GL23 = [M for M in product(range(3), repeat=4) if (M[0]*M[3] - M[1]*M[2]) % 3 != 0]
SL23 = [M for M in GL23 if (M[0]*M[3] - M[1]*M[2]) % 3 == 1]
Q8model = [M for M in SL23 if order_of(M, mul3, I23) in (1, 2, 4)]

ok_pre = ok_lift = ok_even = ok_notgl = True
lift_orders_seen = {"t": set(), "u": set(), "c4": set(), "c3": set()}
for H in S4subs:
    P = [M for M in SL27 if rep(M) in H]
    if len(P) != 48: ok_pre = False
    pinvols = [M for M in P if M != I2 and mul7(M, M) == I2]
    if pinvols != [negI] and not (len(pinvols) == 1 and pinvols[0] == negI):
        ok_pre = False
    # classify elements of H (as abstract S4): derived subgroup = A4
    Hs = frozenset(H)
    def hinv(g): return pinvert(g)
    A4 = derived(Hs, pmul, hinv, eP)
    if len(A4) != 12: ok_pre = False
    for g in H:
        og = order_of(g, pmul, eP)
        lifts = [M for M in P if rep(M) == g]
        lords = sorted(sl_order(M) for M in lifts)
        if og == 2 and g not in A4:      # transposition
            lift_orders_seen["t"].update(lords)
            if lords != [4, 4]: ok_lift = False
        elif og == 2:                    # double transposition
            lift_orders_seen["u"].update(lords)
            if lords != [4, 4]: ok_lift = False
        elif og == 4:                    # 4-cycle
            lift_orders_seen["c4"].update(lords)
            if lords != [8, 8]: ok_lift = False
        elif og == 3:
            lift_orders_seen["c3"].update(lords)
    # even part: preimage of A4
    E = [M for M in P if rep(M) in A4]
    if len(E) != 24: ok_even = False
    einv = [M for M in E if M != I2 and mul7(M, M) == I2]
    if len(einv) != 1 or einv[0] != negI: ok_even = False
    centre = [M for M in E if all(mul7(M, X) == mul7(X, M) for X in E)]
    if sorted(centre) != sorted([I2, negI]): ok_even = False
    syl2 = [M for M in E if sl_order(M) in (1, 2, 4)]
    if len(syl2) != 8: ok_even = False
    Sy = set(syl2)
    if any(mul7(a, b) not in Sy for a in syl2 for b in syl2): ok_even = False
    def minv7(M):
        a, b, c, d = M
        return (d % 7, (-b) % 7, (-c) % 7, a % 7)
    if any(mul7(mul7(g, s), minv7(g)) not in Sy for g in E for s in syl2):
        ok_even = False  # normality
    phiQ = find_iso(frozenset(syl2), mul7, I2, frozenset(Q8model), mul3, I23)
    if phiQ is None: ok_even = False
    phiE = find_iso(frozenset(E), mul7, I2, frozenset(SL23), mul3, I23)
    if phiE is None: ok_even = False
    # NOT GL(2,3): involution count 1 vs 13
    if len(pinvols) != 1: ok_notgl = False

check("C1.8 all 14 preimages have order 48 with unique involution -I and "
      "derived-image A4 of order 12", ok_pre)
check("C1.9 lift orders: transpositions -> [4,4]; double transpositions -> "
      "[4,4]; 4-cycles -> [8,8]", ok_lift,
      f"(3-cycle lift orders seen: {sorted(lift_orders_seen['c3'])})")
check("C1.10 even-part preimage ~ SL(2,3): order 24, unique involution, "
      "centre {+-I} of order 2, normal Q8 Sylow-2, explicit isomorphism",
      ok_even)

# ---------------- control: GL(2,3) ------------------------------------------
check("C1.11 |GL(2,3)| == 48", len(GL23) == 48, f"got {len(GL23)}")
negI3 = (2, 0, 0, 2)
gl_inv = [M for M in GL23 if M != I23 and mul3(M, M) == I23]
check("C1.12 GL(2,3) has MULTIPLE involutions (13, including -I)",
      len(gl_inv) == 13 and negI3 in gl_inv, f"got {len(gl_inv)}")

def rep3(M): return min(M, mneg(M, 3))
Q = sorted({rep3(M) for M in GL23})
def qmul(A, B): return rep3(mul3(A, B))
eQ = rep3(I23)
phiS4 = find_iso(frozenset(Q), qmul, eQ, frozenset(S4perm), permmul, eS4)
check("C1.13 GL(2,3)/{+-I} isomorphic to S4 (explicit isomorphism)", phiS4 is not None)

def qinv(g):
    a, b, c, d = g
    det = (a*d - b*c) % 3
    di = pow(det, -1, 3)
    return rep3(((d*di) % 3, (-b*di) % 3, (-c*di) % 3, (a*di) % 3))
QA4 = derived(frozenset(Q), qmul, qinv, eQ)
ok_ctrl = len(QA4) == 12
for g in Q:
    og = order_of(g, qmul, eQ)
    if og == 2 and g not in QA4:  # transposition of the S4 quotient
        lifts = [M for M in GL23 if rep3(M) == g]
        if sorted(order_of(M, mul3, I23) for M in lifts) != [2, 2]:
            ok_ctrl = False
    if og == 2 and g in QA4:      # double transposition: control for contrast
        lifts = [M for M in GL23 if rep3(M) == g]
        if sorted(order_of(M, mul3, I23) for M in lifts) != [4, 4]:
            ok_ctrl = False
check("C1.14 GL(2,3): every transposition has BOTH lifts of order 2 "
      "(and double transpositions lift to order 4)", ok_ctrl)
check("C1.15 SL(2,7)-preimage is NOT isomorphic to GL(2,3) "
      "(1 involution vs 13)", ok_notgl and len(gl_inv) == 13)

print()
if all(checks):
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED:", checks.count(False))
    sys.exit(1)
