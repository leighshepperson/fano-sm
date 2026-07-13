"""the eta suite Step 2 — COINCIDENCE CALIBRATION (auditable, before derivation
evaluation; after the Step-1 freeze).

Registered constraints on a Z4-valued per-member functional nu(R,q),
extended to contents by linearity: (i) content-linearity; (ii) mass
pairing nu(R,q) + nu(Rbar,4-q) = 0; (iii) Xi covariance; (iv) vanishing
on the 16; (v) descent-congruence well-definedness on Irr(G).

LAYER (a) — the raw constraint space on the band.  The domain Irr(G) x
{1,3} is INFINITE (y unbounded); constraints (ii)+(iii) identify
(R,q) ~ (Rbar,4-q) with a sign and (iv) is ONE linear condition.  The
space is an infinite-rank Z4-module: the registration's 2-element-menu
contingency does NOT fire, and per the registered wording the evidential
weight rests ENTIRELY on the two-route agreement chain.  This layer is
recorded exactly (a finite witness: on the D <= 12 band truncated to
|k| <= 2 y-lifts, the solution module already has hundreds of free Z4
parameters — counted below).

LAYER (b) — the derivation-shaped submenu (declared ansatz: the invariant
is quadratic in c1, so candidate per-irrep reductions are
nu_phi(R,q) = eps(q) * sum_s phi(s)^2 mod 4 with phi a COCHARACTER of G
(integrality on Irr(G) = constraint (v)); nu_phi depends only on
phi mod 4*Lambda).  Enumerate all 256 classes, quotient by the Weyl group
(S3 x S2 block permutations) and phi -> -phi, verify constraints
(ii)-(iv) hold, count DISTINCT functionals on the band, and record their
split on the recorded discriminator instance (anchor-inclusive, all-q-1)
BEFORE any route is evaluated on D*.  H-T4 = nu_t and COARSE = nu_{y_c}
are members; their positions are recorded.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from itertools import product as iproduct, permutations
import lib_anomaly_eta as L

# ------------------------------------------------------------ band domain
band = []
for s in L.shapes_upto(12):
    r0 = L.residue(*s)
    for k in (-2, -1, 0, 1, 2):
        band.append((s[0], s[1], s[2], r0 + 6 * k))
band = sorted(set(band))
L.record("band domain", "%d members x {1,3}" % len(band))

# LAYER (a): count free Z4 parameters after constraints on the truncation.
# Orbits of (R,q) <-> (Rbar,4-q): each orbit contributes one free Z4 value
# (sign-linked), EXCEPT self-paired orbits (R = Rbar, q = 4-q impossible:
# q in {1,3}, 4-q swaps 1<->3, so no fixed points unless R=Rbar AND q=2).
orbits = set()
for r in band:
    for q in (1, 3):
        key = min((r, q), (L.conj(r), 4 - q))
        orbits.add(key)
n_orbits = len(orbits)
# constraint (iv): one Z4-linear condition on the 16's orbit values.
free_params = n_orbits - 1
L.check("layer (a): raw constraint space has >= 100 free Z4 parameters "
        "on the truncated band alone (NOT a 2-element menu)",
        free_params >= 100, "free Z4 params = %d (truncation witness; the "
        "full domain is infinite)" % free_params)
L.record("layer (a) consequence (registered wording)", "evidential weight "
         "rests ENTIRELY on the two-route agreement chain")

# ------------------------------------------------- LAYER (b): the submenu
def canon(c):
    """Canonical form of cochar class mod 4Lambda under Weyl x {+-1}."""
    best = None
    for sg in (1, -1):
        cc = [(sg * x) % 4 for x in c]
        for p3 in permutations(range(3)):
            for p2 in permutations((3, 4)):
                v = (cc[p3[0]], cc[p3[1]], cc[p3[2]], cc[p2[0]], cc[p2[1]])
                if best is None or v < best:
                    best = v
    return best

reps = {}
for c in iproduct(range(4), repeat=5):
    if sum(c) % 4 != 0:
        continue
    reps.setdefault(canon(c), c)
L.check("layer (b): 4^5/4 = 256 classes; Weyl x sign quotient computed",
        sum(1 for c in iproduct(range(4), repeat=5) if sum(c) % 4 == 0)
        == 256, "%d orbit representatives" % len(reps))

def lift(c):
    cl = list(c)
    cl[4] -= sum(cl)
    assert sum(cl) == 0
    return tuple(cl)

def nu_phi_vec(phi):
    """Value vector of nu_phi on the band (q = 1 suffices: q = 3 is the
    negative by mass pairing) and the 16-sum."""
    vals = []
    for r in band:
        vals.append(sum(L.charge(s, phi) ** 2 for s in L.state_lifts(r)) % 4)
    s16 = sum(sum(L.charge(s, phi) ** 2 for s in L.state_lifts(r)) for r in
              L.GEN16) % 4
    return tuple(vals), s16

menu = {}
sixteen_ok = 0
for key, c in sorted(reps.items()):
    phi = lift(c)
    vec, s16 = nu_phi_vec(phi)
    if s16 == 0:
        sixteen_ok += 1
        menu.setdefault(vec, []).append(c)
L.record("layer (b) constraint (iv)", "%d/%d orbit reps vanish on the 16"
         % (sixteen_ok, len(reps)))
L.check("layer (b): menu of DISTINCT band functionals computed",
        len(menu) >= 2, "%d distinct functionals" % len(menu))

# positions of H-T4 (phi = t) and COARSE (phi = y_c):
t_vec, t16 = nu_phi_vec(L.T_MIN)
y_vec, y16 = nu_phi_vec(L.Y_C)
L.check("H-T4 (phi = t) is in the menu (16-vanishing holds)",
        t16 == 0 and t_vec in menu)
L.check("COARSE (phi = y_c) is in the menu (16-vanishing holds)",
        y16 == 0 and y_vec in menu)
L.check("H-T4 and COARSE are DISTINCT band functionals", t_vec != y_vec)

# split on the recorded discriminator (anchor-inclusive, all-q-1):
CD = L.W_ANCHOR + L.CDISC_X
def nu_phi_content(phi, ms):
    return sum(sum(L.charge(s, phi) ** 2 for s in L.state_lifts(r))
               for r in ms) % 4

split = {}
for vec, cs in menu.items():
    phi = lift(cs[0])
    v = nu_phi_content(phi, CD)
    split[v] = split.get(v, 0) + 1
L.record("layer (b) split on the discriminator W u X (all-q-1, "
         "anchor-inclusive)", "value -> #functionals: %s" %
         dict(sorted(split.items())))
vt = nu_phi_content(L.T_MIN, CD)
vy = nu_phi_content(L.Y_C, CD)
L.check("recorded discriminator values reproduced: H-T4 -> 2, COARSE -> 0",
        vt == 2 and vy == 0, "(twin trap pin honoured: inclusive reading)")
n_kill = sum(n for v, n in split.items() if v != 0)
n_tot = sum(split.values())
L.record("BASE RATE (recorded before route evaluation on D*)",
         "menu size %d; %d/%d kill the discriminator instance; "
         "kill-verdict base rate %.2f; the derivation's evidential weight "
         "rests on the two-route agreement chain, not on any single "
         "verdict" % (n_tot, n_kill, n_tot, n_kill / n_tot))
L.finish()
