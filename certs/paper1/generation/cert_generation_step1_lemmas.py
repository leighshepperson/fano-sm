"""the generation suite Step 1 — registered lemmas (hand + cert), per registered_targets_1.md.

(i)   Peter-Weyl generation: W faithful on G (kernel of the covering action
      = mu6 exactly, exact root-of-unity arithmetic) + constructive band
      corroboration: every Irr(G) label with dim <= 12, |y| <= 24 appears in
      the tensor closure of {U, H, Ubar, Hbar} (Klimyk/GT, exact).
(ii)  [G,G] = SU(3)xSU(2) and mu6 n (SU(3)xSU(2)) = 1 (exact).
(iii) The five integer anomaly functionals factor through the chiral class
      group K = Z[Irr(G)]/(R + Rbar), while the Witten functional factors
      through K tensor F_2: the former are odd, the latter is even modulo 2,
      and real irreps are charge-null (symbolic + band).
(iv)  Witten = [SU(2)]^2 U(1) mod 2 on congruent irreps (hand proof recorded
      + exhaustive band check).
(v)   Convention lemma: the Klein group {1, c3, iota, Xi} of naive label
      flips; only 1 and Xi = c3 o iota preserve Irr(G); every documented
      convention bit lands in the Klein group and preserves Irr(G), hence
      acts as 1 or Xi.  Xi-EQUIVARIANCE: Xi intertwines the W- and
      Wbar-anchored problems (equivariance, NOT stability).
(vi)  Normal subgroups of a compact connected group are central or contain a
      full simple factor (one-line citation, underlying (ii)).

Exact arithmetic only (integers; exact cyclotomics via sympy for kernels).
"""
import sys, os, itertools, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_generation import (dim3, A3, twoT3, twoT2, wittenbit, residue, triality,
                    su2parity, anomaly_vector, conj, xi_multiset,
                    totally_chiral, W_ANCHOR, WBAR_ANCHOR, W_VECTOR,
                    completion_targets, colour_irreps, shapes_upto, shape_dim,
                    check, finish, fmt_member)
import sympy as sp

random.seed(20260711)

# =====================================================================
# (i) faithfulness: kernel of Phi(A,B,z) = (z^2 A, z^-3 B) on W is mu6
# =====================================================================
I = sp.I
pi = sp.pi
z6 = sp.exp(I * pi / 3)  # primitive 6th root of unity, z = e^{i pi/3}

# Kernel condition: z^2 A = I3 and z^-3 B = I2 with A in SU(3), B in SU(2)
# force A = z^-2 I3 (det: z^-6 = 1), B = z^3 I2 (det: z^6 = 1) -> z^6 = 1.
detA = sp.simplify((z6 ** -2) ** 3)
detB = sp.simplify((z6 ** 3) ** 2)
check("(i) kernel scalars: det(z^-2 I3) = z^-6 = 1 and det(z^3 I2) = z^6 = 1 "
      "at z = e^{i pi/3}", detA == 1 and detB == 1)

ok = True
for k in range(6):
    zk = z6 ** k
    # element g_k = (z^-2k I3, z^3k I2, z^k): check it acts trivially on W:
    # on U (charge y=2):  (z^k)^2 * z^-2k = 1 ; on H (y=-3): (z^k)^-3 * z^3k = 1
    actU = sp.simplify(zk ** 2 * zk ** -2)
    actH = sp.simplify(zk ** -3 * zk ** 3)
    if not (actU == 1 and actH == 1):
        ok = False
check("(i) all six powers of the kernel generator act trivially on W", ok)

# and NO other (A,B,z) acts trivially: z^2 A = I3 forces A scalar with
# det A = z^-6; A in SU(3) => z^6 = 1 => z is a power of z6.  Verify z^6=1 has
# exactly the six roots z6^k (polynomial factorisation, exact):
t = sp.symbols("t")
roots = sp.roots(t ** 6 - 1, t)
check("(i) z^6 = 1 has exactly the six roots z6^k (so ker Phi = mu6, W "
      "faithful on G = image)", len(roots) == 6 and
      all(any(sp.simplify(sp.expand_complex(r - z6 ** k)) == 0
              for k in range(6)) for r in roots))

# kernel generator acts on label (a,b,d2,y) by z^(-2t+3p+y): trivial iff
# y = 2t - 3p (mod 6): symbolic over the six (t,p) residue combinations
ok = True
for tt in range(3):
    for pp in range(2):
        for y in range(-12, 13):
            phase = sp.simplify(z6 ** ((-2 * tt + 3 * pp + y) % 6))
            triv = (phase == 1)
            cong = ((y - (2 * tt - 3 * pp)) % 6 == 0)
            if triv != cong:
                ok = False
check("(i) kernel generator phase z^(-2t+3p+y) trivial <=> descent "
      "congruence y = 2t-3p (mod 6) (all t,p residues, |y|<=12)", ok)

# =====================================================================
# SU(3) Klimyk tensor machinery (GT weights), for the Peter-Weyl band check
# =====================================================================
def gt_weights_dynkin(a, b):
    l1, l2, l3 = a + b, b, 0
    wts = []
    for m1 in range(l2, l1 + 1):
        for m2 in range(l3, l2 + 1):
            for k in range(m2, m1 + 1):
                w = (k, m1 + m2 - k, l1 + l2 + l3 - m1 - m2)
                wts.append((w[0] - w[1], w[1] - w[2]))
    return wts

WEYL = None
def weyl_elements():
    """SU(3) Weyl group acting on omega-coordinates, with signs."""
    global WEYL
    if WEYL is not None:
        return WEYL
    def s1(v):
        return (-v[0], v[0] + v[1])
    def s2(v):
        return (v[0] + v[1], -v[1])
    elems = {}
    frontier = [((0,), lambda v: v, 1)]
    # generate group by words in s1, s2 up to length 3
    words = [[], [1], [2], [1, 2], [2, 1], [1, 2, 1]]
    def apply_word(word, v):
        for s in word:
            v = s1(v) if s == 1 else s2(v)
        return v
    WEYL = [(w, (-1) ** len(w)) for w in words]
    return WEYL

def dominant_reflect(x, y):
    """Bring weight+rho (x,y) to the dominant chamber; return (sign, (x,y))
    or (0, None) if on a wall."""
    for (word, sgn) in weyl_elements():
        v = (x, y)
        for s in word:
            v = (-v[0], v[0] + v[1]) if s == 1 else (v[0] + v[1], -v[1])
        if v[0] > 0 and v[1] > 0:
            return sgn, v
    return 0, None

def su3_tensor(ab, cd):
    """Klimyk: decompose (a,b) x (c,d) -> dict {(e,f): mult}."""
    a, b = ab
    out = {}
    for (n1, n2) in gt_weights_dynkin(*cd):
        x, y = a + n1 + 1, b + n2 + 1
        sgn, v = dominant_reflect(x, y)
        if sgn == 0:
            continue
        ef = (v[0] - 1, v[1] - 1)
        out[ef] = out.get(ef, 0) + sgn
    return {k: m for (k, m) in out.items() if m != 0}

# sanity: known decompositions + dimension conservation
dec = su3_tensor((1, 0), (0, 1))
check("(i) Klimyk sanity: 3 x 3bar = 8 + 1",
      dec == {(1, 1): 1, (0, 0): 1})
dec = su3_tensor((1, 0), (1, 0))
check("(i) Klimyk sanity: 3 x 3 = 6 + 3bar",
      dec == {(2, 0): 1, (0, 1): 1})
dec = su3_tensor((1, 1), (1, 1))
check("(i) Klimyk sanity: 8 x 8 = 27+10+10bar+8+8+1",
      dec == {(2, 2): 1, (3, 0): 1, (0, 3): 1, (1, 1): 2, (0, 0): 1})
ok = True
for _ in range(20):
    ab = (random.randint(0, 3), random.randint(0, 3))
    cd = (random.randint(0, 3), random.randint(0, 3))
    dec = su3_tensor(ab, cd)
    if any(m < 0 for m in dec.values()):
        ok = False
    if sum(dim3(*k) * m for (k, m) in dec.items()) != dim3(*ab) * dim3(*cd):
        ok = False
check("(i) Klimyk dimension conservation + positivity on 20 random products",
      ok)

def su2_tensor(d1, d2):
    return list(range(abs(d1 - d2) + 1, d1 + d2, 2))

def g_tensor(lbl1, lbl2):
    a, b, d, y = lbl1
    c, e, dd, yy = lbl2
    out = set()
    for (ef, m) in su3_tensor((a, b), (c, e)).items():
        for d3 in su2_tensor(d, dd):
            out.add((ef[0], ef[1], d3, y + yy))
    return out

# BFS tensor closure from the trivial rep by the four generators
GENS = [(1, 0, 1, 2), (0, 0, 2, -3), (0, 1, 1, -2), (0, 0, 2, 3)]
WINDOW = lambda l: l[0] <= 7 and l[1] <= 7 and l[2] <= 13 and abs(l[3]) <= 39

targets = set()
for s in shapes_upto(12):
    r = residue(*s)
    for y in range(-24, 25):
        if y % 6 == r:
            targets.add((s[0], s[1], s[2], y))

reached = {(0, 0, 1, 0)}
frontier = {(0, 0, 1, 0)}
for _ in range(40):
    new = set()
    for l in frontier:
        for g in GENS:
            for l2 in g_tensor(l, g):
                if WINDOW(l2) and l2 not in reached:
                    new.add(l2)
    if not new:
        break
    reached |= new
    frontier = new

missing = targets - reached
check("(i) Peter-Weyl band corroboration: every Irr(G) label with dim<=12, "
      "|y|<=24 lies in the tensor closure of {U,H,Ubar,Hbar} "
      "(%d targets)" % len(targets), not missing,
      "missing: %s" % (sorted(missing)[:5] if missing else "none"))
check("(i) closure sanity: every reached label satisfies the descent "
      "congruence (Klimyk consistency with L0)",
      all(l[3] % 6 == residue(l[0], l[1], l[2]) for l in reached))

# =====================================================================
# (ii) [G,G] and the mu6 intersection
# =====================================================================
ok = True
for k in range(6):
    zk = sp.simplify(z6 ** k)
    in_der = (zk == 1)  # third coordinate must be 1 to lie in SU(3)xSU(2)x{1}
    if in_der != (k % 6 == 0):
        ok = False
check("(ii) mu6 n (SU(3)xSU(2)) = 1: kernel element has z-coordinate "
      "z6^k = 1 iff k = 0 (mod 6)", ok)
print("   [citation] SU(3), SU(2) are perfect; U(1) abelian; hence the derived "
      "group of (SU(3)xSU(2)xU(1))/mu6 is the image of SU(3)xSU(2), which is "
      "SU(3)xSU(2) itself by the trivial intersection above.  [Thm 5.4 / "
      "classical]")
print("   [INFO] The exact intersection calculation above is combined with the "
      "named perfectness input to identify [G,G]; this route does not prove "
      "the classical perfectness theorem locally.")

# =====================================================================
# (iii) conjugation parities: functionals factor through K = Z[Irr]/(R+Rbar)
# =====================================================================
aa, bb = sp.symbols("aa bb", nonnegative=True)
d3s = (aa + 1) * (bb + 1) * (aa + bb + 2) / 2
A3s = d3s * (aa - bb) * (aa + 2 * bb + 3) * (2 * aa + bb + 3) / 60
T3s = d3s * (aa ** 2 + bb ** 2 + aa * bb + 3 * aa + 3 * bb) / 12
A3c = A3s.subs({aa: bb, bb: aa}, simultaneous=True)
T3c = T3s.subs({aa: bb, bb: aa}, simultaneous=True)
d3c = d3s.subs({aa: bb, bb: aa}, simultaneous=True)
check("(iii) symbolic: A3(b,a) = -A3(a,b)", sp.simplify(A3c + A3s) == 0)
check("(iii) symbolic: twoT3(b,a) = twoT3(a,b)", sp.simplify(T3c - T3s) == 0)
check("(iii) symbolic: dim3(b,a) = dim3(a,b)", sp.simplify(d3c - d3s) == 0)
check("(iii) symbolic: A3(a,a) = 0 (real colour charge-null)",
      sp.simplify(A3s.subs(bb, aa)) == 0)

# per-member parity table under conj(a,b,d,y) = (b,a,d,-y), on the band:
ok = True
for s in shapes_upto(12):
    r = residue(*s)
    for k in (-2, -1, 0, 1, 2):
        y = r + 6 * k
        m = (s[0], s[1], s[2], y)
        v = anomaly_vector([m])
        vc = anomaly_vector([conj(m)])
        odd_ok = all(vc[i] == -v[i] for i in range(5))
        even_ok = (vc[5] == v[5])
        if not (odd_ok and even_ok):
            ok = False
check("(iii) parity table on band (dim<=12, five y's per shape): five "
      "integer functionals odd, Witten even, under conj", ok)
ok = True
for s in shapes_upto(12):
    if s[0] == s[1]:
        m = (s[0], s[1], s[2], 0)
        v = anomaly_vector([m])
        if any(v[i] != 0 for i in range(5)):
            ok = False
check("(iii) real members (a=b, y=0) are charge-null on all five integer "
      "functionals", ok)

# This is the unbounded algebraic statement, not merely the finite-band
# parity table above.  The first five forms are odd under
# (a,b,d,y) -> (b,a,d,-y), so each kills R+Rbar over Z.  The Witten value is
# unchanged, and the pair contributes 2n = 0 in F_2 for arbitrary n in Z.
dd, yy = sp.symbols("dd yy", integer=True)
twoT2s = dd * (dd**2 - 1) / 6
integer_forms = [A3s * dd,
                 T3s * dd * yy,
                 d3s * twoT2s * yy,
                 d3s * dd * yy**3,
                 d3s * dd * yy]
integer_factor_exact = all(
    sp.simplify(form + form.subs({aa: bb, bb: aa, yy: -yy}, simultaneous=True)) == 0
    for form in integer_forms)
n = sp.symbols("n", integer=True)
witten_factor_exact = sp.rem(2*n, 2) == 0
check("(iii) five integer anomaly maps factor through K = Z[Irr]/(R+Rbar), "
      "and Witten through K tensor F_2 (symbolic, all labels)",
      integer_factor_exact and witten_factor_exact)

# =====================================================================
# (iv) Witten = [SU(2)]^2 U(1) mod 2 on congruent irreps
# =====================================================================
check("(iv) sub-lemma: twoT2(d) odd <=> d = 2 (mod 4), d <= 200",
      all((twoT2(d) % 2 == 1) == (d % 4 == 2) for d in range(1, 201)))
check("(iv) sub-lemma: congruent y has parity p (y = p mod 2), from "
      "y = 2t-3p mod 6",
      all((residue(a, b, d) - su2parity(d)) % 2 == 0
          for (a, b, d) in shapes_upto(12)))
ok = True
for s in shapes_upto(12):
    r = residue(*s)
    for k in range(-3, 4):
        y = r + 6 * k
        m21 = dim3(s[0], s[1]) * twoT2(s[2]) * y
        wit = dim3(s[0], s[1]) * wittenbit(s[2])
        if (m21 - wit) % 2 != 0:
            ok = False
check("(iv) exhaustive band check: dim3*twoT2(d2)*y = dim3*[d2=2 mod 4] "
      "(mod 2) on every congruent member (dim<=12, seven y's per shape)", ok)
print("   [hand proof recorded] d2 = 2 (mod 4): twoT2 odd and congruence "
      "forces y odd (p=1), so both sides = dim3 (mod 2); otherwise twoT2 "
      "even and Witten bit 0.  With Step 0's three-route B2 agreement this "
      "is the registered lemma: given L0, L-R is exactly the mu3 x mu2 = mu6 "
      "shadow of L-Z.")
# shadow lemma, multiset instance check on random congruent multisets
ok = True
for _ in range(200):
    ms = []
    for _k in range(random.randint(1, 5)):
        s = random.choice(shapes_upto(12))
        y = residue(*s) + 6 * random.randint(-3, 3)
        ms.append((s[0], s[1], s[2], y))
    v = anomaly_vector(ms)
    modA = sum(sp.binomial(dim3(a, b), 3) * (a - b) * d
               for (a, b, d, y) in ms) % 3
    if v[0] % 3 != modA:
        ok = False
    if v[2] % 2 != v[5] % 2:
        ok = False
check("(iv) shadow lemma instances: (su3cube mod 3, su2sqU1 mod 2) == "
      "(B2 dictionary sum mod 3, Witten mod 2) on 200 random congruent "
      "multisets", ok)

# =====================================================================
# (v) convention lemma + Xi-equivariance
# =====================================================================
def c3(l):
    return (l[1], l[0], l[2], l[3])
def iota(l):
    return (l[0], l[1], l[2], -l[3])
def xi(l):
    return conj(l)

def in_irr(l):
    return l[3] % 6 == residue(l[0], l[1], l[2])

band_members = []
for s in shapes_upto(12):
    r = residue(*s)
    for k in (-2, -1, 0, 1, 2):
        band_members.append((s[0], s[1], s[2], r + 6 * k))

check("(v) Xi = c3 o iota preserves Irr(G) on the whole band",
      all(in_irr(xi(l)) for l in band_members))
check("(v) Xi is an involution", all(xi(xi(l)) == l for l in band_members))
uw = (1, 0, 1, 2)
check("(v) c3 alone does NOT preserve Irr(G): witness c3(U) = (0,1;1;y=2) "
      "has residue 4 != 2", not in_irr(c3(uw)))
check("(v) iota alone does NOT preserve Irr(G): witness iota(U) = "
      "(1,0;1;y=-2) has residue 2, -2 = 4 mod 6", not in_irr(iota(uw)))
# general residue argument: c3 preserves iff 4t = 0 mod 6, fails at t=1;
ok = True
for tt in range(3):
    for pp in range(2):
        y = (2 * tt - 3 * pp) % 6
        c3_ok = ((y - (2 * ((-tt) % 3) - 3 * pp)) % 6 == 0)
        if c3_ok != (tt % 3 == 0):
            ok = False
check("(v) residue argument: c3 preserves the congruence class exactly when "
      "t = 0 (mod 3) — not globally; iota likewise; only {1, Xi} of the "
      "Klein group act on all of Irr(G)", ok)

# documented bits (paper spine, pinned commit):
print("   [bit 1: marked point] G transitive on points => stabilisers "
      "conjugate => label action trivial (verified below on GL(3,2)).")
print("   [bit 2: duality side] outer duality contains colour conjugation "
      "(swaps the two degree-3 characters; verified below via 7-classes).")
print("   [bit 3: U vs Ubar] colour conjugation by definition.")
print("   [bit 4: theta6 inversion] y-inversion of the covering presentation "
      "(Lem 5.1 R3-M1 kernel exchange).")
print("   [bit 5: B2 chi/chibar] the dictionary's single duality-odd bit "
      "(colour conjugation side).")
print("   Each bit acts within the Klein group {1, c3, iota, c3 iota}; being "
      "well-defined on Irr(G), each is forced to 1 or Xi by the residue "
      "argument above.  QED (registered convention lemma).")

# GL(3,2) computations for bits 1 and 2 (exact, F2 matrices)
def mats_gl32():
    import itertools as it
    els = []
    for bits in range(512):
        m = [[(bits >> (3 * i + j)) & 1 for j in range(3)] for i in range(3)]
        # det over F2
        det = (m[0][0] * (m[1][1] * m[2][2] + m[1][2] * m[2][1])
               + m[0][1] * (m[1][0] * m[2][2] + m[1][2] * m[2][0])
               + m[0][2] * (m[1][0] * m[2][1] + m[1][1] * m[2][0])) % 2
        if det == 1:
            els.append(tuple(tuple(r) for r in m))
    return els

def mmul(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(3)) % 2
                       for j in range(3)) for i in range(3))

def mvec(A, v):
    return tuple(sum(A[i][k] * v[k] for k in range(3)) % 2 for i in range(3))

G168 = mats_gl32()
check("(v) |GL(3,2)| = 168", len(G168) == 168)
pts = [v for v in itertools.product((0, 1), repeat=3) if v != (0, 0, 0)]
orb = {pts[0]}
frontier = {pts[0]}
while frontier:
    new = set()
    for v in frontier:
        for g in G168:
            w = mvec(g, v)
            if w not in orb:
                new.add(w)
    orb |= new
    frontier = new
check("(v) bit 1: GL(3,2) transitive on the 7 points (marked-point bit acts "
      "trivially on labels)", orb == set(pts))

def order(g):
    e = tuple(tuple(1 if i == j else 0 for j in range(3)) for i in range(3))
    k, h = 1, g
    while h != e:
        h = mmul(h, g)
        k += 1
    return k

g7 = next(g for g in G168 if order(g) == 7)
def minv(g):
    # inverse by power: g^(order-1)
    e = tuple(tuple(1 if i == j else 0 for j in range(3)) for i in range(3))
    h, prev = g, e
    while True:
        nxt = mmul(prev, g)
        if nxt == e:
            return prev
        prev = nxt

g7inv = minv(g7)
conj_class = set()
for h in G168:
    conj_class.add(mmul(mmul(h, g7), minv(h)))
check("(v) bit 2: 7-element NOT conjugate to its inverse in GL(3,2) "
      "(two 7-classes; class size %d)" % len(conj_class),
      g7inv not in conj_class and len(conj_class) == 24)
g7T = tuple(tuple(g7[j][i] for j in range(3)) for i in range(3))
check("(v) bit 2: g^T conjugate to g (so inverse-transpose sends 7A to 7B: "
      "duality swaps the two degree-3 characters, i.e. colour conjugation)",
      g7T in conj_class)

# ---- Xi-equivariance (equivariance, NOT stability)
check("(v) Xi(W) = Wbar (the anchor transforms with the convention)",
      xi_multiset(W_ANCHOR) == WBAR_ANCHOR)
tW = completion_targets(W_ANCHOR)
tWb = completion_targets(WBAR_ANCHOR)
check("(v) the two anchored problems are DIFFERENT (not Xi-stable): "
      "targets W %s vs Wbar %s" % (tW, tWb), tW != tWb)
check("(v) target intertwining: targets(Wbar) = parity-flip of targets(W)",
      tWb == (-tW[0], -tW[1], -tW[2], -tW[3], -tW[4], tW[5] % 2))
ok = True
for _ in range(300):
    ms = []
    for _k in range(random.randint(1, 5)):
        s = random.choice(shapes_upto(12))
        y = residue(*s) + 6 * random.randint(-3, 3)
        ms.append((s[0], s[1], s[2], y))
    v = anomaly_vector(ms)
    vx = anomaly_vector(xi_multiset(ms))
    if vx != (-v[0], -v[1], -v[2], -v[3], -v[4], v[5] % 2):
        ok = False
    # chirality is Xi-invariant
    if totally_chiral(tuple(W_ANCHOR) + tuple(ms)) != \
       totally_chiral(tuple(WBAR_ANCHOR) + tuple(xi_multiset(ms))):
        ok = False
check("(v) Xi-equivariance on 300 random congruent multisets: "
      "vec(Xi X) = parity(vec(X)) and chirality intertwines, so X solves the "
      "W-anchored problem iff Xi X solves the Wbar-anchored problem", ok)

# =====================================================================
# (vi) citation
# =====================================================================
print("   [citation, imported-classical] A closed normal subgroup of a "
      "compact connected Lie group is either central or contains a full "
      "simple factor of the derived group (structure theory of compact "
      "groups; underlies (ii)).")
print("   [INFO] The normal-subgroup dichotomy is a named structural-theory "
      "input, not an executable theorem proved by this finite certificate.")

finish()
