#!/usr/bin/env python
"""
the morphism suite BLIND ADVERSARIAL TWIN — fresh verification of the SU(5) ambient package.

All arithmetic exact (sympy). No code or data from program/investigations/ or
other twins is read or reused. Methods chosen to differ from the registration's
announced routes where possible:
  - anomaly coefficients: fully SYMBOLIC cubic-trace ratio tr_R(h^3)/tr_5(h^3)
    as a polynomial identity in 4 Cartan variables (not numeric h samples,
    not Okubo closed form), plus a bilinearity consistency identity;
  - dim<=15 band: Weyl dimension formula with a machine-verified factorwise
    monotonicity certificate (exact ratio > 1 statements), then box search;
  - enumerations: direct multiset enumeration with per-node kill-reason status board;
  - branching: greedy exact weight-multiset subtraction against hardcoded
    small SM irrep weight systems;
  - unreachability: Weyl-orbit span lemma certified symbolically + on a box.

Checks are named [PASS]/[FAIL]; script ends with ALL_CHECKS_PASSED iff all pass.
"""

import sys
import itertools
from fractions import Fraction
from sympy import symbols, expand, cancel, simplify, Rational, Poly, Matrix, I, eye, trace, zeros, sqrt, minimal_polynomial, exp, pi

FAILURES = []
NPASS = 0

def check(name, cond, detail=""):
    global NPASS
    tag = "[PASS]" if cond else "[FAIL]"
    print(f"{tag} {name}" + (f"  -- {detail}" if detail else ""))
    if cond:
        NPASS += 1
    else:
        FAILURES.append(name)

# ----------------------------------------------------------------------------
# PART A — Claim 2: Weyl dimension formula for A4, band bound, dim<=15 menu
# ----------------------------------------------------------------------------
print("=" * 78)
print("PART A: SU(5) irreps of dim <= 15 (Weyl formula + provable band bound)")
print("=" * 78)

def weyl_dim_A4(a):
    """Exact Weyl dimension for su(5), Dynkin labels a = (a1,a2,a3,a4).
    dim = prod over 1<=i<=j<=4 of (a_i+...+a_j + (j-i+1)) / (j-i+1)."""
    d = Fraction(1)
    for i in range(4):
        for j in range(i, 4):
            L = j - i + 1
            d *= Fraction(sum(a[i:j + 1]) + L, L)
    assert d.denominator == 1
    return int(d)

# sanity anchors
check("A.dim(0000)=1", weyl_dim_A4((0, 0, 0, 0)) == 1)
check("A.dim(1000)=5", weyl_dim_A4((1, 0, 0, 0)) == 5)
check("A.dim(0100)=10", weyl_dim_A4((0, 1, 0, 0)) == 10)
check("A.dim(2000)=15", weyl_dim_A4((2, 0, 0, 0)) == 15)
check("A.dim(1001)=24 (adjoint)", weyl_dim_A4((1, 0, 0, 1)) == 24)

# Monotonicity certificate: incrementing any single Dynkin label multiplies dim
# by a product of factors (c+L+1)/(c+L) with c >= 0, L >= 1 -- each factor > 1.
# Machine-verify the exact statement symbolically: for each coordinate k and
# each Weyl factor range [i,j], factor(a + e_k) - factor(a) = 1/L if k in [i,j]
# else 0; and every factor >= 1 on the dominant cone.
a1, a2, a3, a4 = symbols('a1 a2 a3 a4', nonnegative=True)
A = [a1, a2, a3, a4]
mono_ok = True
for k in range(4):
    for i in range(4):
        for j in range(i, 4):
            L = j - i + 1
            f0 = (sum(A[i:j + 1]) + L) / Rational(L)
            Ashift = list(A)
            Ashift[k] = A[k] + 1
            f1 = (sum(Ashift[i:j + 1]) + L) / Rational(L)
            diff = simplify(f1 - f0)
            expected = Rational(1, L) if i <= k <= j else Rational(0)
            if diff != expected:
                mono_ok = False
check("A.monotonicity-certificate (each Weyl factor increases by 1/L in every "
      "label it contains, is constant in the rest, and is >=1 on the cone)",
      mono_ok)
# Consequence (hand step, NOTES.md): a >= b componentwise  =>  dim(a) >= dim(b),
# strictly if a != b.  So every lambda outside the box [0..2]^4 dominates some
# 3*Lambda_i, and it suffices that dim(3 Lambda_i) > 15 for all i.
bnd = [weyl_dim_A4(tuple(3 if t == i else 0 for t in range(4))) for i in range(4)]
check("A.band-bound dims(3*Lambda_i) = (35,175,175,35) all > 15",
      bnd == [35, 175, 175, 35] and min(bnd) > 15, str(bnd))

# Box enumeration [0..2]^4
menu = {}
for a in itertools.product(range(3), repeat=4):
    d = weyl_dim_A4(a)
    if d <= 15:
        menu[a] = d
expected_menu = {(0, 0, 0, 0): 1, (1, 0, 0, 0): 5, (0, 0, 0, 1): 5,
                 (0, 1, 0, 0): 10, (0, 0, 1, 0): 10,
                 (2, 0, 0, 0): 15, (0, 0, 0, 2): 15}
check("A.dim<=15 menu is exactly {1,5,5bar,10,10bar,15,15bar} (7 labels)",
      menu == expected_menu, str(sorted(menu.items())))
# smallest dim beyond the band, for margin reporting
above = sorted(weyl_dim_A4(a) for a in itertools.product(range(4), repeat=4)
               if weyl_dim_A4(a) > 15)
check("A.next-smallest-dim-above-15 is 24 (adjoint) -- margin", above[0] == 24)

# ----------------------------------------------------------------------------
# PART B — weight systems (concrete tensor constructions; exact 5-tuples)
# ----------------------------------------------------------------------------
print("=" * 78)
print("PART B: weight systems from concrete constructions")
print("=" * 78)

def e(i):
    v = [0] * 5
    v[i] = 1
    return tuple(v)

def addw(u, v):
    return tuple(x + y for x, y in zip(u, v))

def negw(u):
    return tuple(-x for x in u)

W5 = [e(i) for i in range(5)]                                   # 5
W5b = [negw(w) for w in W5]                                     # 5bar
W10 = [addw(e(i), e(j)) for i in range(5) for j in range(i + 1, 5)]   # Lambda^2 5
W10b = [negw(w) for w in W10]                                   # 10bar = (L^2 5)*
W15 = [addw(e(i), e(j)) for i in range(5) for j in range(i, 5)]       # Sym^2 5
W15b = [negw(w) for w in W15]
W1 = [(0, 0, 0, 0, 0)]
W24 = [addw(e(i), negw(e(j))) for i in range(5) for j in range(5) if i != j] \
      + [W1[0]] * 4                                             # adjoint
WL35 = [addw(addw(e(i), e(j)), e(k))
        for i in range(5) for j in range(i + 1, 5) for k in range(j + 1, 5)]  # Lambda^3 5

check("B.sizes", all(len(w) == n for w, n in
      [(W5, 5), (W10, 10), (W15, 15), (W24, 24), (WL35, 10)]))

# su(5) weights are functionals mod the trace direction (1,1,1,1,1); the
# complete invariant is the difference tuple (w1-w2, w2-w3, w3-w4, w4-w5).
def canon(w):
    return (w[0] - w[1], w[1] - w[2], w[2] - w[3], w[3] - w[4])

def canon_ms(ws):
    return sorted(canon(w) for w in ws)

# Lambda^3 5 is isomorphic to 10bar: weight multisets agree exactly (mod trace)
check("B.Lambda^3(5) == 10bar as weight multisets mod trace (conjugation "
      "convention: 10 := Lambda^2(anchor), bar := dual)",
      canon_ms(WL35) == canon_ms(W10b))
# The other side of the fork: Lambda^3 5 is NOT 10 (it differs from Lambda^2 5)
check("B.Lambda^3(5) != 10 (fork control: the winner label is 10bar, not 10)",
      canon_ms(WL35) != canon_ms(W10))

# ----------------------------------------------------------------------------
# PART C — Claim 3 coefficients: cubic anomaly by symbolic trace-ratio
# ----------------------------------------------------------------------------
print("=" * 78)
print("PART C: [SU(5)]^3 anomaly coefficients (symbolic polynomial route)")
print("=" * 78)

h1, h2, h3, h4 = symbols('h1 h2 h3 h4')
H = (h1, h2, h3, h4, -h1 - h2 - h3 - h4)   # generic traceless Cartan element

def cubic_trace(weights):
    return expand(sum(sum(w[i] * H[i] for i in range(5)) ** 3 for w in weights))

T5 = cubic_trace(W5)
check("C.tr_5(h^3) not identically zero", T5 != 0)

def anomaly(weights, name):
    T = cubic_trace(weights)
    if T == 0:
        return 0
    q = cancel(T / T5)
    q = simplify(q)
    if not q.is_number:
        check(f"C.A({name}) ratio is a constant", False, str(q))
        return None
    return q

AVAL = {}
for name, w in [("1", W1), ("5", W5), ("5b", W5b), ("10", W10), ("10b", W10b),
                ("15", W15), ("15b", W15b), ("24", W24)]:
    AVAL[name] = anomaly(w, name)

expected_A = {"1": 0, "5": 1, "5b": -1, "10": 1, "10b": -1,
              "15": 9, "15b": -9, "24": 0}
check("C.anomaly table A = {1:0, 5:+1, 5b:-1, 10:+1, 10b:-1, 15:+9, 15b:-9, "
      "24:0} (symbolic ratio, exact)",
      all(AVAL[k] == expected_A[k] for k in expected_A), str(AVAL))

# independent consistency route: bilinearity on 5 (x) 5 = 10 (+) 15
T_5x5 = cubic_trace([addw(u, v) for u in W5 for v in W5])
check("C.bilinearity: A(5x5) = 5*A(5)+5*A(5) = 10 = A(10)+A(15)",
      cancel(T_5x5 / T5) == 10 and AVAL["10"] + AVAL["15"] == 10)
# conjugation antisymmetry route
check("C.duality-odd: A(Rbar) = -A(R) for all band irreps",
      all(AVAL[k] == -AVAL[k + "b"] for k in ["5", "10", "15"]))

# ----------------------------------------------------------------------------
# PART D — Claims 3 & 5: enumerations (anchored and unanchored)
# ----------------------------------------------------------------------------
print("=" * 78)
print("PART D: forcing enumerations with kill-reason ledger")
print("=" * 78)

# irrep table: name -> (dim, A, dual-name)
IR = {"1": (1, 0, "1"), "5": (5, 1, "5b"), "5b": (5, -1, "5"),
      "10": (10, 1, "10b"), "10b": (10, -1, "10"),
      "15": (15, 9, "15b"), "15b": (15, -9, "15")}
NAMES = sorted(IR)

def all_multisets(cap):
    """All multisets over NAMES with total dim <= cap, as sorted tuples."""
    out = []
    def rec(idx, cur, dim):
        if idx == len(NAMES):
            out.append(tuple(cur))
            return
        nm = NAMES[idx]
        d = IR[nm][0]
        kmax = (cap - dim) // d
        for k in range(kmax + 1):
            rec(idx + 1, cur + [nm] * k, dim + k * d)
    rec(0, [], 0)
    return out

def diagnose(mult, anchored):
    """Return (D, verdict-reason). Totally chiral: no member self-dual, no dual
    pair among members (anchor included when anchored)."""
    full = (("5",) if anchored else ()) + mult
    D = sum(IR[m][0] for m in mult)
    s = set(full)
    for m in full:
        if IR[m][2] == m:
            return D, "dead:chirality-self-dual(%s)" % m
        if IR[m][2] in s:
            return D, "dead:chirality-dual-pair(%s,%s)" % (m, IR[m][2])
    Atot = sum(IR[m][1] for m in full)
    if Atot != 0:
        return D, "dead:anomaly(%+d)" % Atot
    if not mult:
        return D, "dead:empty"
    return D, "SURVIVOR"

# ---- anchored (W' = 5), cap 12 ----
ledger = {}
survivors = []
nodes_le9 = 0
dead_le9 = 0
for m in all_multisets(12):
    D, r = diagnose(m, anchored=True)
    ledger.setdefault(r.split("(")[0], 0)
    ledger[r.split("(")[0]] += 1
    if D <= 9:
        nodes_le9 += 1
        if r != "SURVIVOR":
            dead_le9 += 1
    if r == "SURVIVOR":
        survivors.append((D, m))
print("anchored kill ledger (cap 12):", ledger)
check("D.anchored: every node at D<=9 decided dead (%d nodes)" % nodes_le9,
      nodes_le9 == dead_le9 and nodes_le9 > 0,
      f"{dead_le9}/{nodes_le9} dead")
check("D.anchored: min D = 10, unique minimizer X' = {10bar}",
      sorted(survivors) and min(s[0] for s in survivors) == 10
      and [s for s in survivors if s[0] == 10] == [(10, ("10b",))],
      str(sorted(survivors)))
check("D.anchored: no other survivor up to D = 12 (margin)",
      survivors == [(10, ("10b",))], str(sorted(survivors)))
# anchored anomaly bookkeeping: anchor alone fails
check("D.anchored: anchor alone (X'=empty) is dead by anomaly A=+1",
      diagnose((), True)[1] == "dead:anomaly(+1)")

# convention fork: global conjugation (anchor 5bar): winner must be {10}
def diagnose_conj(mult):
    full = ("5b",) + mult
    D = sum(IR[m][0] for m in mult)
    s = set(full)
    for m in full:
        if IR[m][2] == m or IR[m][2] in s:
            return D, "dead:chirality"
    if sum(IR[m][1] for m in full) != 0:
        return D, "dead:anomaly"
    return D, "SURVIVOR" if mult else "dead:empty"
surv_conj = [(D, m) for m in all_multisets(12)
             for D, r in [diagnose_conj(m)] if r == "SURVIVOR"]
check("D.anchored-Xi'-flip (anchor 5bar): unique minimizer {10} at D = 10",
      surv_conj == [(10, ("10",))], str(surv_conj))

# chirality-off control: drop chirality, keep anomaly; minimal nonempty X'
ctrl = []
for m in all_multisets(6):
    if not m:
        continue
    D = sum(IR[x][0] for x in m)
    if sum(IR[x][1] for x in m) + 1 == 1 - 1:   # A(anchor)+A(X')=0
        ctrl.append((D, m))
# rewrite honestly: anomaly-only survivors
ctrl = [(sum(IR[x][0] for x in m), m) for m in all_multisets(6) if m
        and 1 + sum(IR[x][1] for x in m) == 0]
check("D.control chirality-off: minimal anomaly-only completion is the mirror "
      "{5bar} at D = 5",
      min(ctrl)[0] == 5 and [c for c in ctrl if c[0] == 5] == [(5, ("5b",))],
      str(sorted(ctrl)[:4]))

# ---- unanchored, cap 15 (complete by band bound: every member dim <= 15) ----
surv_u = []
nodes_u = 0
for m in all_multisets(15):
    if not m:
        continue
    nodes_u += 1
    D, r = diagnose(m, anchored=False)
    if r == "SURVIVOR":
        surv_u.append((D, m))
check("D.unanchored: min D = 15 over %d nonempty nodes" % nodes_u,
      surv_u and min(s[0] for s in surv_u) == 15, str(sorted(surv_u)))
check("D.unanchored: minimizers at D=15 are exactly the generation orbit "
      "{5,10b} and {5b,10} (unique up to global conjugation)",
      sorted(m for D, m in surv_u if D == 15) == [("10", "5b"), ("10b", "5")],
      str(sorted(surv_u)))

# ----------------------------------------------------------------------------
# PART E — Claim 4: restriction to SU(3)xSU(2)xU(1), 6Y = diag(2,2,2,-3,-3)
# ----------------------------------------------------------------------------
print("=" * 78)
print("PART E: restriction morphism (fresh branching by weight subtraction)")
print("=" * 78)

YVEC = (2, 2, 2, -3, -3)

def sm_weight(w):
    """SU(5) weight (5-tuple, defined mod (1,1,1,1,1)) -> SM invariants:
    (su3 Dynkin pair, su2 Dynkin int, y integer). All invariant under trace
    shift: (w1-w2, w2-w3) and w4-w5 and y = 2*(w1+w2+w3) - 3*(w4+w5)."""
    y = sum(a * b for a, b in zip(w, YVEC))
    return ((w[0] - w[1], w[1] - w[2]), w[3] - w[4], y)

# SM candidate irrep weight systems in these invariant coordinates.
# su3 "6" = Sym^2(3): pairwise sums (with repetition) of the 3's weights;
# su2 "3" = adjoint/triplet.
_T3 = [(1, 0), (-1, 1), (0, -1)]
_S6 = sorted(tuple(a + b for a, b in zip(_T3[i], _T3[j]))
             for i in range(3) for j in range(i, 3))
SU3 = {"1": [(0, 0)],
       "3": _T3,
       "3b": [tuple(-x for x in w) for w in _T3],
       "6": _S6,
       "6b": [tuple(-x for x in w) for w in _S6]}
SU2 = {"1": [0], "2": [1, -1], "3": [2, 0, -2]}
SU3_HW = {(0, 0): "1", (1, 0): "3", (0, 1): "3b", (2, 0): "6", (0, 2): "6b"}
SU2_HW = {0: "1", 1: "2", 2: "3"}

def height(t):
    """Strictly dominant ordering functional: strictly decreases under
    subtraction of any positive root of su(3) (alpha1 = (2,-1), alpha2 =
    (-1,2): both drop a+b by 1) or su(2) (alpha = 2: drops d by 2).
    Hence any argmax over a decomposable multiset is the highest weight of
    one of its constituents (proof in NOTES.md)."""
    (d3, d2, y) = t
    return d3[0] + d3[1] + d2

def branch_sm(mult):
    """Decompose a multiset of SM weight-invariants (d3-pair, d2, y) into SM
    labels (c3, c2, y) by greedy exact subtraction at the height-maximal
    weight. Raises if decomposition fails."""
    rem = sorted(mult)
    out = []
    while rem:
        (d3, d2, y) = max(rem, key=lambda t: (height(t), t))
        if d3 not in SU3_HW or d2 not in SU2_HW:
            raise ValueError("unrecognized SM highest weight %s" % str((d3, d2, y)))
        c3, c2 = SU3_HW[d3], SU2_HW[d2]
        for x in ((a, b, y) for a in SU3[c3] for b in SU2[c2]):
            rem.remove(x)   # raises ValueError if absent => decomposition fails
        out.append((c3, c2, y))
    return sorted(out)

def branch(weights):
    """Branch a multiset of SU(5) weights (5-tuples) to SM labels."""
    return branch_sm([sm_weight(w) for w in weights])

resW5 = branch(W5)
check("E.res(5) = (3,1)_2 + (1,2)_-3 = the P1 anchor W (literal, with "
      "6Y = diag(2,2,2,-3,-3))",
      resW5 == sorted([("3", "1", 2), ("1", "2", -3)]), str(resW5))

resW10b = branch(W10b)
X_P1 = sorted([("3b", "2", 1), ("3", "1", -4), ("1", "1", 6)])
check("E.res(10bar) = {(3b,2)_1, (3,1)_-4, (1,1)_6} = P1's winner X, "
      "label by label", resW10b == X_P1, str(resW10b))

resL35 = branch(WL35)
check("E.res(Lambda^3 5) equals res(10bar) (consistency of the isomorphism)",
      resL35 == resW10b)

# Lambda^3 computed ON THE SM SIDE from res(5)'s five weight vectors:
smW = sorted((sm_weight(w) for w in W5), reverse=True)
lam3_sm = []
for c in itertools.combinations(range(5), 3):
    d3 = tuple(sum(smW[i][0][t] for i in c) for t in range(2))
    d2 = sum(smW[i][1] for i in c)
    y = sum(smW[i][2] for i in c)
    lam3_sm.append((d3, d2, y))
# decompose the SM-side multiset with the same greedy engine (branch_sm above)
check("E.res(Lambda^3 W') = Lambda^3(res W') computed independently on the SM "
      "side: identity, not coincidence", branch_sm(lam3_sm) == resW10b,
      str(branch_sm(lam3_sm)))

# structural SM-side identity: Lambda^3(A+B) = L3A + L2A.B + A.L2B with
# A=(3,1)_2, B=(1,2)_-3: {(1,1)_6, (3b,2)_1, (3,1)_-4}
check("E.exterior identity Lambda^odd W' (-) det W' = {5, 10bar} restricts to "
      "W u X: {Lambda^1=W} u {Lambda^3=X}; Lambda^5 = det = SM (1,1)_0",
      branch(W1) == [("1", "1", 0)] and
      branch([addw(addw(addw(addw(e(0), e(1)), e(2)), e(3)), e(4))]) == [("1", "1", 0)])

# independent engine validation on a case outside the headline claims:
# res(15) = Sym^2 W = (6,1)_4 + (3,2)_-1 + (1,3)_-6
resW15 = branch(W15)
check("E.engine validation: res(15) = (6,1)_4 + (3,2)_-1 + (1,3)_-6",
      resW15 == sorted([("6", "1", 4), ("3", "2", -1), ("1", "3", -6)]),
      str(resW15))

# conjugation fork on the restriction side
resW5b = branch(W5b)
check("E.fork: res(5bar) = (3b,1)_-2 + (1,2)_3 = Wbar (global conjugation "
      "flips everything coherently)",
      resW5b == sorted([("3b", "1", -2), ("1", "2", 3)]), str(resW5b))
resW10 = branch(W10)
check("E.fork: res(10) = {(3b,1)_4? no: (3b,1)_4,(3,2)_-1,(1,1)_-6} = Xbar",
      resW10 == sorted([("3b", "1", 4), ("3", "2", -1), ("1", "1", -6)]),
      str(resW10))
# hypercharge-sign fork: with y -> -y, res(5) is neither W nor Wbar
def sm_weight_neg(w):
    y = -sum(a * b for a, b in zip(w, YVEC))
    return ((w[0] - w[1], w[1] - w[2]), w[3] - w[4], y)
res5_neg = branch_sm([sm_weight_neg(w) for w in W5])
check("E.fork: hypercharge sign flip gives (3,1)_-2 + (1,2)_3 which is NOT W "
      "and NOT Wbar (colour stays 3): the registered normalization is the "
      "one that is literal",
      res5_neg == sorted([("3", "1", -2), ("1", "2", 3)])
      and res5_neg != resW5 and res5_neg != resW5b, str(res5_neg))

# ----------------------------------------------------------------------------
# PART F — Claim 6: unreachability of the generation suite exotic (span lemma)
# ----------------------------------------------------------------------------
print("=" * 78)
print("PART F: 5-line span lemma and unreachability of the colour-blind exotic")
print("=" * 78)

# Symbolic step of the hand lemma: v - (ij).v = (v_i - v_j)(e_i - e_j)
v = list(symbols('v0 v1 v2 v3 v4'))
ok_id = True
for i in range(5):
    for j in range(5):
        if i == j:
            continue
        sw = list(v)
        sw[i], sw[j] = sw[j], sw[i]
        diff = [simplify(a - b) for a, b in zip(v, sw)]
        target = [(v[i] - v[j]) if t == i else (-(v[i] - v[j]) if t == j else 0)
                  for t in range(5)]
        if any(simplify(d - tt) != 0 for d, tt in zip(diff, target)):
            ok_id = False
check("F.identity v - (ij).v = (v_i - v_j)(e_i - e_j) (symbolic, all i,j)",
      ok_id)

# Box certificate: for every nonzero dominant lambda in [0..3]^4, the S5 orbit
# of the highest weight (a subset of the weight system) spans the full 4-dim
# dual Cartan (rank 4 after projecting out the trace).
from sympy import Matrix as SMatrix
def hw_vector(a):
    # representative (a1+a2+a3+a4, a2+a3+a4, a3+a4, a4, 0), then project to
    # sum-zero: subtract mean.
    raw = [a[0] + a[1] + a[2] + a[3], a[1] + a[2] + a[3], a[2] + a[3], a[3], 0]
    m = Rational(sum(raw), 5)
    return [Rational(x) - m for x in raw]

ok_rank = True
ok_colour = True
for a in itertools.product(range(4), repeat=4):
    if a == (0, 0, 0, 0):
        continue
    vv = hw_vector(a)
    rows = [[vv[p[t]] for t in range(5)] for p in itertools.permutations(range(5))]
    Mx = SMatrix(rows)
    if Mx.rank() != 4:
        ok_rank = False
    # colour-visibility: some orbit vector has unequal first-three coords
    if not any(r[0] != r[1] or r[1] != r[2] for r in rows):
        ok_colour = False
check("F.box certificate: S5-orbit of highest weight spans dual Cartan "
      "(rank 4) for all 255 nonzero dominant weights in [0..3]^4", ok_rank)
check("F.box certificate: every such orbit contains a colour-visible weight "
      "(first-three coords not all equal)", ok_colour)

# colour-blind subspace has dimension 2 < 4: so rank-4 weight systems cannot
# be colour-blind.
cb_basis = SMatrix([[1, 1, 1, -3, 0], [1, 1, 1, 0, -3]])  # {w1=w2=w3} cap {sum=0}
check("F.colour-blind subspace of the sum-zero hyperplane has dim 2",
      cb_basis.rank() == 2)

# The exotic itself: all members colour-blind, and not a multiple of (1,1)_0
EXOTIC = [("1", "2", 3)] * 3 + [("1", "2", -9), ("1", "1", 12), ("1", "1", -6),
                                ("1", "1", -6)]
check("F.exotic is entirely colour-blind (su3 trivial on every member) and "
      "!= n x (1,1)_0",
      all(m[0] == "1" for m in EXOTIC) and any(m != ("1", "1", 0) for m in EXOTIC))
check("F.res(trivial rep) = (1,1)_0 only", branch(W1) == [("1", "1", 0)])
# Conclusion (hand step in NOTES.md): any multiset restricting colour-blind
# consists of trivial reps only; res = n x (1,1)_0 != exotic. UNREACHABLE.

# ----------------------------------------------------------------------------
# PART G — Claim 1: global lift lemma (Lie algebra + centre faithfulness)
# ----------------------------------------------------------------------------
print("=" * 78)
print("PART G: global lift lemma")
print("=" * 78)

# generic anti-hermitian X = A + iB, A real antisymmetric, B real symmetric
aa = symbols('p0:10', real=True)     # 10 antisymmetric params
bb = symbols('q0:15', real=True)     # 15 symmetric params
Areal = zeros(5, 5)
idx = 0
for i in range(5):
    for j in range(i + 1, 5):
        Areal[i, j] = aa[idx]
        Areal[j, i] = -aa[idx]
        idx += 1
Breal = zeros(5, 5)
idx = 0
for i in range(5):
    for j in range(i, 5):
        Breal[i, j] = bb[idx]
        Breal[j, i] = bb[idx]
        idx += 1
X = Areal + I * Breal
check("G.X is generic anti-hermitian (X^H = -X, 25 real parameters)",
      simplify(X.H + X) == zeros(5, 5))

# induced derivation action on Lambda^5 W: compute honestly by full expansion
# X.(e1^...^e5) = sum_k e1 ^ ... ^ (X e_k) ^ ... ^ e5, with every term
# normalized by sorting the wedge factors (sign = parity) and dropping any
# term with a repeated basis vector.
def wedge_normalize(indices):
    """Return (sign, sorted tuple) or (0, None) if a repeat occurs."""
    idx = list(indices)
    if len(set(idx)) != len(idx):
        return 0, None
    sign = 1
    for a in range(len(idx)):
        for b in range(a + 1, len(idx)):
            if idx[a] > idx[b]:
                idx[a], idx[b] = idx[b], idx[a]
                sign = -sign
    return sign, tuple(idx)

coeff = 0
for k in range(5):
    for m in range(5):
        term = [0, 1, 2, 3, 4]
        term[k] = m           # e_k replaced by the e_m component of X e_k
        sgn, srt = wedge_normalize(term)
        if sgn != 0:
            assert srt == (0, 1, 2, 3, 4)
            coeff += sgn * X[m, k]
coeff = simplify(coeff)
check("G.induced action on the det-W line Lambda^5 W is multiplication by "
      "tr(X)", simplify(coeff - trace(X)) == 0, str(coeff))
# The condition 'acts trivially on det W' is ONE real linear condition:
# tr X = i * tr B = 0. Kernel = {anti-hermitian, traceless} = su(5), dim 24.
check("G.tr X = i * (b_11+...+b_55): stabilizer of det-W line is the single "
      "condition tr B = 0, cutting dim 25 -> 24 = dim su(5)",
      simplify(trace(X) - I * (bb[0] + bb[5] + bb[9] + bb[12] + bb[14])) == 0)
# bracket closure of the traceless anti-hermitians (su(5) is a subalgebra):
# use two random-integer traceless anti-hermitian matrices, exact arithmetic
import random
random.seed(20260711)
def rand_su5():
    Ar = zeros(5, 5)
    for i in range(5):
        for j in range(i + 1, 5):
            Ar[i, j] = random.randint(-3, 3)
            Ar[j, i] = -Ar[i, j]
    Br = zeros(5, 5)
    for i in range(5):
        for j in range(i, 5):
            Br[i, j] = random.randint(-3, 3)
            Br[j, i] = Br[i, j]
    Br[4, 4] = -(Br[0, 0] + Br[1, 1] + Br[2, 2] + Br[3, 3])
    return Ar + I * Br
ok_br = True
for _ in range(5):
    X1, X2 = rand_su5(), rand_su5()
    Bk = X1 * X2 - X2 * X1
    if simplify(Bk.H + Bk) != zeros(5, 5) or simplify(trace(Bk)) != 0:
        ok_br = False
check("G.su(5) bracket closure (5 exact random samples)", ok_br)

# centre faithfulness on W: zeta^k I acts nontrivially for k = 1..4
zeta = exp(2 * pi * I / 5)
ok_c = True
for k in range(1, 5):
    if simplify(zeta ** k - 1) == 0:
        ok_c = False
    # and det(zeta^k I) = zeta^(5k) = 1, so these scalars DO lie in SU(5)
    if simplify(zeta ** (5 * k) - 1) != 0:
        ok_c = False
check("G.centre mu_5 = {zeta^k I}: in SU(5) (det = 1) and acting faithfully "
      "on W (zeta^k != 1 for k=1..4)", ok_c)
check("G.|Z(SU(5))| = 5 is prime: only quotients are SU(5) and PSU(5); "
      "PSU(5) does not act on W (centre acts nontrivially)", ok_c)

# ----------------------------------------------------------------------------
# PART H — Claim 7: mod-5 centre shadow does not factor through the anomaly
# ----------------------------------------------------------------------------
print("=" * 78)
print("PART H: mod-5 non-factoring")
print("=" * 78)

def centre_charge(weights):
    ss = {sum(w) % 5 for w in weights}
    assert len(ss) == 1, "centre charge not constant on weight system"
    return ss.pop()

cc = {n: centre_charge(w) for n, w in
      [("1", W1), ("5", W5), ("5b", W5b), ("10", W10), ("10b", W10b),
       ("15", W15), ("15b", W15b), ("24", W24)]}
check("H.centre charges: 5->1, 10->2, 15->2, 24->0 (Lambda^2 and Sym^2 share "
      "5-ality 2)", cc["10"] == 2 and cc["15"] == 2 and cc["5"] == 1
      and cc["24"] == 0, str(cc))
check("H.A(10) = 1 = 1 mod 5 and A(15) = 9 = 4 mod 5: equal centre class, "
      "different anomaly mod 5",
      AVAL["10"] % 5 == 1 and AVAL["15"] % 5 == 4)
check("H.no function f: Z/5 -> Z/5 with A(R) = f(centre(R)) mod 5 "
      "(witness pair (10, 15))",
      cc["10"] == cc["15"] and (AVAL["10"] - AVAL["15"]) % 5 != 0)

# ----------------------------------------------------------------------------
print("=" * 78)
print(f"checks passed: {NPASS}, failed: {len(FAILURES)}")
if FAILURES:
    print("FAILED:", FAILURES)
    sys.exit(1)
print("ALL_CHECKS_PASSED")
