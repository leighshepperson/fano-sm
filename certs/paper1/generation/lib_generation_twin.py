"""the generation suite adversarial twin library: exact group theory + anomaly layers.

Conventions (as given in spec):
  Irrep label: (p, q, d2, y): SU(3) Dynkin (p,q), SU(2) dim d2>=1, integer y.
  conj(p,q,d2,y) = (q,p,d2,-y).
  mu6 descent congruence: y = 2t - 3*ptilde (mod 6), t=(p-q)%3, ptilde=(d2-1)%2.
  Anchor W = {(1,0,1,2), (0,0,2,-3)}.
"""
from fractions import Fraction
from itertools import product

# ---------- SU(3) invariants: closed forms ----------

def dim3(p, q):
    n = (p + 1) * (q + 1) * (p + q + 2)
    assert n % 2 == 0
    return n // 2

def T3(p, q):
    # Dynkin index, T(fund)=1/2. T = dim * C2 / dim(adj), C2=(p^2+q^2+pq+3p+3q)/3
    return Fraction(dim3(p, q) * (p * p + q * q + p * q + 3 * p + 3 * q), 24)

def A3(p, q):
    # cubic anomaly, A(fund)=1
    num = (p - q) * (p + 2 * q + 3) * (2 * p + q + 3) * dim3(p, q)
    assert num % 60 == 0
    return num // 60

# ---------- SU(3) invariants: independent Gelfand-Tsetlin weight-system route ----------

def gt_weights(p, q):
    """All gl(3) weights (w1,w2,w3) with multiplicity of irrep with partition
    (p+q, q, 0), enumerated via Gelfand-Tsetlin patterns."""
    l1, l2, l3 = p + q, q, 0
    out = []
    for a in range(l2, l1 + 1):
        for b in range(l3, l2 + 1):
            for c in range(b, a + 1):
                w1 = c
                w2 = a + b - c
                w3 = l1 + l2 + l3 - a - b
                out.append((w1, w2, w3))
    return out

def dim3_gt(p, q):
    return len(gt_weights(p, q))

def T3_gt(p, q):
    # T(R) via tr(H^2) with H=diag(1,-1,0)/2... use H=diag(1,-1,0): tr_fund H^2 = 2 = 4*T(fund)
    s = sum((w1 - w2) ** 2 for (w1, w2, w3) in gt_weights(p, q))
    return Fraction(s, 4)

def A3_gt(p, q):
    # A(R) via tr(Y^3), Y=diag(1,1,-2) (traceless): tr_fund Y^3 = -6 = -6*A(fund)
    s = sum((w1 + w2 - 2 * w3) ** 3 for (w1, w2, w3) in gt_weights(p, q))
    assert s % 6 == 0
    return -s // 6

# ---------- SU(2) ----------

def T2(d):
    return Fraction(d * (d * d - 1), 12)

def T2_gt(d):
    # weights of spin j=(d-1)/2 rep of SU(2), H=diag(1,-1): eigenvalues (d-1-2k)
    # tr H^2 = sum (d-1-2k)^2 = 4*T2(d) since fund gives 2 = 4*(1/2)
    return Fraction(sum((d - 1 - 2 * k) ** 2 for k in range(d)), 4)

def witten_charged(d):
    """True iff SU(2) rep of dim d has half-integral index (contributes to the
    Z2 Witten anomaly). Exact form: T2(d) not an integer, i.e. d = 2 mod 4."""
    return T2(d).denominator != 1

# ---------- labels, congruence, conjugation ----------

def mu6_residue(p, q, d2, sign=+1):
    """Required residue of y mod 6. sign=-1 tests the conjugate convention fork."""
    t = (p - q) % 3
    pt = (d2 - 1) % 2
    return (sign * 2 * t - 3 * pt) % 6

def mu6_ok(p, q, d2, y, sign=+1):
    return y % 6 == mu6_residue(p, q, d2, sign)

def conj(mem):
    p, q, d2, y = mem
    return (q, p, d2, -y)

def totally_chiral(members):
    """members: list of (p,q,d2,y) WITH multiplicity. Totally chiral: no member's
    conjugate is a member (incl. itself)."""
    s = set(members)
    for m in s:
        if conj(m) in s:
            return False
    return True

# ---------- anomaly layers (exact) ----------

W_ANCHOR = ((1, 0, 1, 2), (0, 0, 2, -3))

def anomaly_report(members):
    """members: iterable of (p,q,d2,y) with multiplicity expanded.
    Returns dict of exact values of all six layers."""
    su3cube = 0
    su3sq_u1 = Fraction(0)
    su2sq_u1 = Fraction(0)
    u1cube = 0
    grav_u1 = 0
    witten = 0
    for (p, q, d2, y) in members:
        D3 = dim3(p, q)
        su3cube += d2 * A3(p, q)
        su3sq_u1 += d2 * T3(p, q) * y
        su2sq_u1 += D3 * T2(d2) * y
        u1cube += D3 * d2 * y ** 3
        grav_u1 += D3 * d2 * y
        if witten_charged(d2):
            witten += D3
    return {
        "su3^3": su3cube,
        "su3^2-u1": su3sq_u1,
        "su2^2-u1": su2sq_u1,
        "u1^3": u1cube,
        "grav^2-u1": grav_u1,
        "witten_mod2": witten % 2,
    }

def all_anomalies_vanish(members):
    r = anomaly_report(members)
    return (r["su3^3"] == 0 and r["su3^2-u1"] == 0 and r["su2^2-u1"] == 0
            and r["u1^3"] == 0 and r["grav^2-u1"] == 0 and r["witten_mod2"] == 0)

def D_measure(members):
    return sum(dim3(p, q) * d2 for (p, q, d2, y) in members)

# ---------- checks harness ----------

class Checks:
    def __init__(self):
        self.passed = 0
        self.failed = 0
        self.names_failed = []

    def check(self, name, cond, detail=""):
        if cond:
            self.passed += 1
            print(f"[PASS] {name}" + (f" -- {detail}" if detail else ""))
        else:
            self.failed += 1
            self.names_failed.append(name)
            print(f"[FAIL] {name}" + (f" -- {detail}" if detail else ""))

    def finish(self):
        if self.failed == 0:
            print(f"ALL_CHECKS_PASSED ({self.passed} checks)")
        else:
            print(f"CHECKS_FAILED: {self.failed} failed, {self.passed} passed: {self.names_failed}")
        return self.failed == 0
