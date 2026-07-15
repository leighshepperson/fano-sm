"""the eta suite shared library — EXACT arithmetic only.  FRESH CODE (lib_anomaly_twist is an
allowed prior artifact for its recorded candidate + instances; the engine
below — lifts, characters, solver, pipeline — is written fresh).

Registration: certs/lib/data/registered_targets_3.md section the eta suite (BINDING).

================================ FROZEN BLOCK ================================
(committed BEFORE any evaluation on D*; any post-evaluation change VOIDS the
run — the weld-quadratic suite chain-freeze precedent.  See NOTES.md "Freeze" for the hand
derivations; this docstring is the machine copy.)

LABELS.  Member of Irr(G) = (a,b,d2,y), G = S(U(3)xU(2));
descent congruence y = 2(a-b) - 3(d2-1) mod 6; q in {1,3} the Z4 label.
conj(a,b,d2,y) = (b,a,d2,-y); Xi = global conjugation ext. by q -> 4-q.
Anchor W = ((1,0,1,2),(0,0,2,-3)), q_W = (1,1)  [the twist suite inheritance, frozen].
eps(q): convention A: eps(1)=+1, eps(3)=-1; convention B = global flip.

STATE EXPONENT LIFTS.  Torus of G: (diag(u1,u2,u3),diag(v1,v2)),
u1u2u3v1v2 = 1.  Each state s of (a,b,d2,y) gets an exponent lift
(f1,f2,f3,g1,g2) in Z^5, well defined mod Z(1,1,1,1,1):
  SU(3) GT triple w with sum = a+2b;  SU(2) pair (d2-1-j, j);
  f = w + delta*(1,1,1), g = (d2-1-j, j),
  delta = (y - 2(a+2b) + 3(d2-1))/6 in Z  (= the descent congruence).
Then 2*sum(f) - 3*sum(g) = y on every state.

COCHARACTERS (5-vectors c with sum(c) = 0; state charge = c . lift):
  t_min = (1,0,0,-1,0)   [the minimal circle, the twist suite convention]
  y_c   = (2,2,2,-3,-3)  [central/covering circle; charge = y]
  l3    = (1,-1,0,0,0),  l8 = (1,1,-2,0,0)  [colour]
  tau   = (0,0,0,1,-1)   [isospin]
c1(U(3)) flux n1(mu) = mu1+mu2+mu3.

ROUTE A-even GENERATORS.  M(mu,mu') = S1_gen x S2_mu x S2_mu' :
S1_gen = the Omega_1^{Spin x_{Z2} Z4} = Z4 generator circle FROZEN as
(R/periodic spin, Z4-twist with combined charge-q fermion boundary phase
nu(q) = q/4); underlying tilde-eta = 1 (matches "extension of a by
tilde-eta").  1d xi-invariant (APS xi = (eta+h)/2 mod 1):
  e(q) = xi(nu(q)) : e(0)=1/2, e(1)=1/4, e(2)=0, e(3)=3/4 == -1/4.
S2_mu = round sphere, G-bundle by clutching along mu; ind(S2, flux n) = n.
w2 = 0 = a^2 (spin product, a from S1).  FACTORIZATION LEMMA (APS III;
hand proof in NOTES): for each state s, the S2xS2 index is mu(s)mu'(s) and
  A_{mu,mu'}(R,q) = e(q) * B_{mu,mu'}(R) mod 1,
  B_{mu,mu'}(R) = sum_s mu(s)mu'(s).
CONDITION (necessary, import-free): for anomaly-free content,
  P_{mu,mu'}(C) = sum_i eps(q_i) B_{mu,mu'}(R_i) = 0 mod 4.
Pre-recorded: phi4(M(mu,mu')) = 2 n1(mu) n1(mu') — products reach ONLY the
even part of the Z4 leg.

ROUTE A-odd GENERATOR (the crux, BL-1).  gam = [(i*I4, u)] in
(Spin(6) x Z4)/Z2  (Spin(6) = SU(4); i*I4 covers -I6 in SO(6); u = Z4
generator).  gam^2 = [(-I4, u^2)] = identity in Spin x_{Z2} Z4, so gam has
order 2 and acts freely on S5 through -I6:
  M* = S5/<gam> = RP5 with Spin x_{Z2} Z4 structure, a = x, w2 = a = x^2
  (w(RP5) = (1+x)^6 => w1 = 0, w2 = x^2): the twisted structure exists and
  is "L5(4)-type": charge-q spinors see the order-4 holonomy i^q x (i*I4).
Flat G-bundles: rho(deck) = g with g^2 = 1 in G: g = g(E), E in {0,2}^5,
sum(E) = 0 mod 4 (equivalently det g = 1), i.e. (n3,n2) #(-1)-eigenvalues
in {(0,0),(1,1),(2,0),(0,2),(2,2),(3,1)}.  c1(U(3))(rho) = torsion class,
nonzero iff detU3(g) = -1 iff n3 odd.  Oddness (hand proof, NOTES): for
n3 odd, c1^2 = tau^2 = generator of H^4(RP5;Z) = Z2, PD = deck circle RP1
whose Omega_1-class is the generator: phi4(M*,g) = eta'(RP1) = odd.
EQUIVARIANT ETA (APS II / Gilkey character sum; hand proof in NOTES):
  A(R,q; g) = (1/2) * tr_{C_q (x) R}(gam,g) * D,
  D = (-1)^3 * prod_{j=1..3} (lam_j^{1/2} - lam_j^{-1/2})^{-1},
  lam_j = -1, lam_j^{1/2} = i (the frozen lift)  =>  D = -i/8,
  =>  A(R,q; g) = (1/16) * eps(q) * chi_R(g)   mod 1   (real; exact).
CONDITION (necessary, import-free): for anomaly-free content,
  K_g(C) = sum_i eps(q_i) chi_{R_i}(g) = 0 mod 16, for each of the six g.
K_{triv} = the pinned Z16 leg  sum eps(q) dim  (consistency gate).

CONVENTION ORBIT (BL-5, certified by the flip suite): global eps flip
(= indicator convention B), q -> 4-q (Xi extension), lift flip
lam^{1/2} = -i and gam -> -gam (negates D), orientation flip.  All flip
VERDICTS (zero vs nonzero), never averaged.

ROUTE B (cross-check ONLY): F_B(R,q) = eps(q) * sum_s w_s^2 mod 4 with
w_s = t_min charge = the published q=1 functional (JW 4.2.4) pulled back
along phi_min.  Identity: F_B = P_{t,t} member-wise (exact).  NULL
CONTROL: pullback along y_c gives 36 = 0 mod 4: ZERO confirmation weight.

H-T4 (NAMED HYPOTHESIS, recorded NOT pinned, lib_anomaly_twist.t4cand_member):
nu4 = eps(q) sum_s w_s^2 mod 4.  COARSE twin: eps(q) dim y^2 mod 4.
Truth values decided by the frozen conditions above; matching = outcome.
==============================================================================
"""
import sys

from fractions import Fraction
from itertools import product as iproduct

# ------------------------------------------------------------------ checks
CHECKS = {"pass": 0, "fail": 0}

def check(name, ok, detail=""):
    tag = "[PASS]" if ok else "[FAIL]"
    CHECKS["pass" if ok else "fail"] += 1
    print("%s %s%s" % (tag, name, (" — " + str(detail)) if detail else ""))
    return ok

def record(name, detail=""):
    print("[RECORD] %s%s" % (name, (" — " + str(detail)) if detail else ""))

def finish():
    print("checks: %d passed, %d failed" % (CHECKS["pass"], CHECKS["fail"]))
    if CHECKS["fail"]:
        print("CHECKS_FAILED")
        raise SystemExit(1)
    print("ALL_CHECKS_PASSED")

# ------------------------------------------------------------- basic irrep
def dim3(a, b):
    n = (a + 1) * (b + 1) * (a + b + 2)
    assert n % 2 == 0
    return n // 2

def member_dim(r):
    a, b, d, y = r
    return dim3(a, b) * d

def conj(r):
    a, b, d, y = r
    return (b, a, d, -y)

def residue(a, b, d):
    return (2 * (a - b) - 3 * (d - 1)) % 6

def eps(q, convention="A"):
    assert q in (1, 3)
    s = 1 if q == 1 else -1
    return s if convention == "A" else -s

# GT triples of SU(3) irrep (a,b): integer triples, sum = a+2b (fresh).
def su3_triples(a, b):
    l1, l2, l3 = a + b, b, 0
    out = []
    for m1 in range(l2, l1 + 1):
        for m2 in range(l3, l2 + 1):
            for k in range(m2, m1 + 1):
                out.append((k, m1 + m2 - k, l1 + l2 + l3 - m1 - m2))
    assert len(out) == dim3(a, b)
    return out

def state_lifts(r):
    """All states of (a,b,d2,y) as exponent 5-vectors (f1,f2,f3,g1,g2)."""
    a, b, d, y = r
    num = y - 2 * (a + 2 * b) + 3 * (d - 1)
    assert num % 6 == 0, ("descent congruence violated", r)
    delta = num // 6
    out = []
    for w in su3_triples(a, b):
        f = (w[0] + delta, w[1] + delta, w[2] + delta)
        for j in range(d):
            g = (d - 1 - j, j)
            out.append(f + g)
    assert len(out) == member_dim(r)
    for s in out:
        assert 2 * sum(s[:3]) - 3 * sum(s[3:]) == y
    return out

# ------------------------------------------------- cocharacters and fluxes
T_MIN = (1, 0, 0, -1, 0)
Y_C = (2, 2, 2, -3, -3)
L3 = (1, -1, 0, 0, 0)
L8 = (1, 1, -2, 0, 0)
TAU = (0, 0, 0, 1, -1)
COCHARS = {"t": T_MIN, "y": Y_C, "l3": L3, "l8": L8, "tau": TAU}

def charge(s, mu):
    return sum(si * mi for si, mi in zip(s, mu))

def n1_flux(mu):
    return mu[0] + mu[1] + mu[2]

def B_pair(r, mu, mup):
    return sum(charge(s, mu) * charge(s, mup) for s in state_lifts(r))

def P_member(r, q, mu, mup, convention="A"):
    """Route A-even condition contribution: eps(q)*B mod 4 (as int)."""
    return eps(q, convention) * B_pair(r, mu, mup)

# c2 cross-pairings on S2_mu x S2_mu' (contamination bookkeeping only)
def c2_cross_u3(mu, mup):
    return sum(mu[i] * mup[j] for i in range(3) for j in range(3) if i != j)

def c2_cross_u2(mu, mup):
    return sum(mu[3 + i] * mup[3 + j] for i in range(2) for j in range(2)
               if i != j)

# ------------------------------------------------- flat order-2 characters
# g(E): element (diag(i^E1,i^E2,i^E3), diag(i^E4,i^E5)), E in {0,2}^5,
# sum(E) = 0 mod 4.  Eigenvalue on state s = i^(E . s); well defined since
# sum(E) = 0 mod 4 kills the lift ambiguity (1,1,1,1,1).
G_ELEMS = {
    "triv": (0, 0, 0, 0, 0),
    "g11": (2, 0, 0, 2, 0),
    "g20": (2, 2, 0, 0, 0),
    "g02": (0, 0, 0, 2, 2),
    "g22": (2, 2, 0, 2, 2),
    "g31": (2, 2, 2, 2, 0),
}

def chi_member(r, E):
    """chi_R(g(E)) — exact integer (i-powers are +-1 here)."""
    assert sum(E) % 4 == 0
    tot = 0
    for s in state_lifts(r):
        e = sum(Ei * si for Ei, si in zip(E, s)) % 4
        assert e % 2 == 0, "order-2 g must give real eigenvalues"
        tot += 1 if e == 0 else -1
    return tot

def K_member(r, q, E, convention="A"):
    """Route A-odd condition contribution: eps(q)*chi_R(g) (mod 16 later)."""
    return eps(q, convention) * chi_member(r, E)

def detU3_is_minus(E):
    return (E[0] + E[1] + E[2]) % 4 == 2

# --------------------------------------------------------- 1d xi invariant
def e1d(q):
    """xi mod 1 of a charge-q 1d fermion on the frozen generator circle."""
    nu = Fraction(q % 4, 4)
    if nu == 0:
        return Fraction(1, 2)          # (eta + h)/2 = (0 + 1)/2
    return (Fraction(1, 1) - 2 * nu) / 2 % 1

# ------------------------------------------------- candidates (hypotheses)
def w_charges(r):
    return [charge(s, T_MIN) for s in state_lifts(r)]

def ht4_member(r, q, convention="A"):
    """H-T4 hypothesis value (minimal-circle candidate), mod 4 as int."""
    return eps(q, convention) * sum(w * w for w in w_charges(r))

def coarse_member(r, q, convention="A"):
    a, b, d, y = r
    return eps(q, convention) * dim3(a, b) * d * y * y

# ------------------------------------------------------- anomaly (integer)
def A3(a, b):
    n = dim3(a, b) * (a - b) * (a + 2 * b + 3) * (2 * a + b + 3)
    assert n % 60 == 0
    return n // 60

def twoT3(a, b):
    n = dim3(a, b) * (a * a + b * b + a * b + 3 * a + 3 * b)
    assert n % 12 == 0
    return n // 12

def twoT2(d):
    n = d * (d * d - 1)
    assert n % 6 == 0
    return n // 6

W_ANCHOR = ((1, 0, 1, 2), (0, 0, 2, -3))
W_ANCHOR_Q = (1, 1)

def anomaly_vector(ms):
    v = [0, 0, 0, 0, 0, 0]
    for (a, b, d, y) in ms:
        D3 = dim3(a, b)
        v[0] += A3(a, b) * d
        v[1] += twoT3(a, b) * d * y
        v[2] += D3 * twoT2(d) * y
        v[3] += D3 * d * y ** 3
        v[4] += D3 * d * y
        v[5] += D3 * twoT2(d)
    v[5] %= 2
    return tuple(v)

# pinned torsion legs (the twist suite transcription, frozen inheritance)
def t1_member(r, q, convention="A"):
    return eps(q, convention) * member_dim(r)

def t2_member(r):
    a, b, d, y = r
    return (twoT3(a, b) * d) % 2

def t3_member(r):
    a, b, d, y = r
    return (dim3(a, b) * twoT2(d)) % 2

def chirality_ok(members, qs):
    n = len(members)
    for i in range(n):
        for j in range(i + 1, n):
            if conj(members[i]) == members[j] and (qs[i] + qs[j]) % 4 == 0:
                return False
    return True

# ------------------------------------------------ frozen condition bundle
PAIR_LIST = [("t", "t"), ("t", "y"), ("t", "l3"), ("t", "l8"), ("t", "tau"),
             ("y", "y"), ("y", "l3"), ("y", "l8"), ("y", "tau"),
             ("l3", "l3"), ("l3", "l8"), ("l3", "tau"),
             ("l8", "l8"), ("l8", "tau"), ("tau", "tau")]
G_LIST = ["g11", "g20", "g02", "g22", "g31"]

def condition_vector(members, qs, convention="A"):
    """All frozen new-layer condition values for decorated content.
    Returns dict: 'P:mu,mup' -> value mod 4; 'K:g' -> value mod 16."""
    out = {}
    for (m1, m2) in PAIR_LIST:
        v = sum(P_member(r, q, COCHARS[m1], COCHARS[m2], convention)
                for r, q in zip(members, qs)) % 4
        out["P:%s,%s" % (m1, m2)] = v
    for gname in G_LIST:
        v = sum(K_member(r, q, G_ELEMS[gname], convention)
                for r, q in zip(members, qs)) % 16
        out["K:%s" % gname] = v
    return out

def passes_new_layer(members, qs, convention="A"):
    return all(v == 0 for v in condition_vector(members, qs, convention).values())

def t1_total(members, qs, convention="A"):
    return sum(t1_member(r, q, convention) for r, q in zip(members, qs)) % 16

def exists_q_full(anchor, anchor_q, X, convention="A", require_new=True):
    """EXISTS-q decision (the twist suite stipulation cell) with the new layer added.
    Returns (passing_pinned, passing_full) lists of q-tuples for X."""
    members = tuple(anchor) + tuple(X)
    pinned, full = [], []
    for qs in iproduct((1, 3), repeat=len(X)):
        fq = tuple(anchor_q) + qs
        if not chirality_ok(members, fq):
            continue
        if t1_total(members, fq, convention) != 0:
            continue
        pinned.append(qs)
        if require_new and passes_new_layer(members, fq, convention):
            full.append(qs)
    return pinned, full

# ------------------------------------------------------- fresh HNF solver
def solve_integer(A, c):
    """All integer solutions of A x = c (fresh row-HNF implementation).
    Returns (x0, basis) or (None, None)."""
    m, n = len(A), len(A[0]) if A else 0
    M = [list(row) + ([0] * m) for row in A]  # work on transpose-augmented
    # Use column ops on A^T trick: operate on rows of [A^T | I_n]
    M = [[A[i][j] for i in range(m)] + [1 if k == j else 0 for k in range(n)]
         for j in range(n)]
    row = 0
    for col in range(m):
        piv = None
        while True:
            nz = [i for i in range(row, n) if M[i][col] != 0]
            if not nz:
                break
            nz.sort(key=lambda i: abs(M[i][col]))
            i0 = nz[0]
            for i in nz[1:]:
                f = M[i][col] // M[i0][col]
                M[i] = [x - f * y for x, y in zip(M[i], M[i0])]
            nz2 = [i for i in range(row, n) if M[i][col] != 0]
            if len(nz2) == 1:
                piv = nz2[0]
                break
        if piv is not None:
            M[row], M[piv] = M[piv], M[row]
            if M[row][col] < 0:
                M[row] = [-x for x in M[row]]
            row += 1
    # back-substitute: rows 0..row-1 of [H | U] with H = U A^T (staircase)
    x = [0] * n
    resid = list(c)
    r_i = 0
    for i in range(row):
        cols = [jj for jj in range(m) if M[i][jj] != 0]
        if not cols:
            continue
        lead = cols[0]
        if resid[lead] % M[i][lead] != 0:
            return None, None
        t = resid[lead] // M[i][lead]
        for jj in range(m):
            resid[jj] -= t * M[i][jj]
        for k in range(n):
            x[k] += t * M[i][m + k]
        r_i += 1
    if any(v != 0 for v in resid):
        return None, None
    basis = [Mi[m:] for Mi in M[row:] if all(v == 0 for v in Mi[:m])]
    for i in range(m):
        assert sum(A[i][k] * x[k] for k in range(n)) == c[i]
        for v in basis:
            assert sum(A[i][k] * v[k] for k in range(n)) == 0
    return x, basis

# ------------------------------------------------------------- enumeration
def colour_irreps(maxdim):
    out = []
    a = 0
    while dim3(a, 0) <= maxdim:
        b = 0
        while dim3(a, b) <= maxdim:
            out.append((a, b))
            b += 1
        a += 1
    return sorted(out, key=lambda ab: (dim3(*ab), ab))

def shapes_upto(maxdim):
    out = []
    for (a, b) in colour_irreps(maxdim):
        for d in range(1, maxdim // dim3(a, b) + 1):
            out.append((a, b, d))
    return sorted(out, key=lambda s: (dim3(s[0], s[1]) * s[2], s))

def shape_dim(s):
    return dim3(s[0], s[1]) * s[2]

def enumerate_nodes(maxdim):
    shp = shapes_upto(maxdim)
    nodes = []

    def rec(j, remaining, acc):
        if j == len(shp):
            if acc:
                nodes.append(tuple(sorted(acc)))
            return
        d = shape_dim(shp[j])
        for mcount in range(remaining // d + 1):
            rec(j + 1, remaining - mcount * d, acc + [shp[j]] * mcount)

    rec(0, maxdim, [])
    return sorted(set(nodes), key=lambda nd: (sum(shape_dim(s) for s in nd), nd))

def fmt(ms):
    return "{" + ",".join("(%d,%d;%d;y=%d)" % r for r in ms) + "}"

# ------------------------------------------------- D* (frozen registration)
# Seven D = 11 pinned survivor nodes (the twist suite, allowed input; label convention:
# (a,b) = (0,1) prints as 3bar, (1,0) as 3; the 16 is
# Q=(0,1,2,1), u^c=(1,0,1,-4), d^c=(1,0,1,2), L=(0,0,2,-3), e^c=(0,0,1,6),
# nu=(0,0,1,0); W = (d^c, L)).
GEN15 = ((0, 1, 2, 1), (1, 0, 1, -4), (1, 0, 1, 2), (0, 0, 2, -3),
         (0, 0, 1, 6))
GEN16 = GEN15 + ((0, 0, 1, 0),)
DSTAR_NODES = [
    ("winner", ((0, 0, 1), (0, 0, 1), (0, 1, 2), (1, 0, 1))),
    ("exact2", ((0, 0, 1), (0, 0, 2), (0, 0, 5), (0, 1, 1))),
    ("fam-mirror", ((0, 0, 1),) * 6 + ((0, 0, 2), (0, 1, 1))),
    ("fam-133", ((0, 0, 1),) * 3 + ((0, 0, 2), (0, 0, 3), (0, 1, 1))),
    ("fam-222", ((0, 0, 1),) * 2 + ((0, 0, 2),) * 3 + ((0, 1, 1),)),
    ("fam-sf1", ((0, 0, 2), (0, 0, 3), (0, 0, 3), (0, 1, 1))),
    ("fam-sf2", ((0, 0, 2), (0, 1, 1), (0, 1, 1), (1, 0, 1))),
]
WINNER_X = ((0, 0, 1, 0), (0, 0, 1, 6), (0, 1, 2, 1), (1, 0, 1, -4))
WINNER_ORBITS = ((1, 1, 1, 1), (3, 3, 3, 1))   # slots in WINNER_X sorted order
EXACT2_X = ((0, 0, 1, 0), (0, 0, 2, 3), (0, 0, 5, 0), (0, 1, 1, -2))
MIRROR_X = ((0, 0, 1, -18), (0, 0, 1, -12), (0, 0, 1, -6), (0, 0, 1, 6),
            (0, 0, 1, 12), (0, 0, 1, 18), (0, 0, 2, 3), (0, 1, 1, -2))
# the twist suite quarantine item 1: the discriminating instance (member of fam-sf2)
CDISC_X = ((0, 0, 2, 3), (0, 1, 1, -2), (0, 1, 1, -2), (1, 0, 1, 2))
