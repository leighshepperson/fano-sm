"""
the twist suite BLIND ADVERSARIAL TWIN -- shared library (fresh code, no primary imports).

Universe and functionals rebuilt from:
  - registered_targets_2.md the twist suite section (binding text),
  - registered_targets_1.md (universe/functional definitions, anchor),
  - fresh transcription of the twisted-torsion condition list from
    Wan-Wang arXiv:1910.14668 Table 16 (Sec 3.4, the /Z6 global form):
      TP5(Spin x_{Z2} Z4 x SU(3)xSU(2)xU(1)/Z6) = Z^5 x Z2^2 x Z4 x Z16
      generators: five perturbative Z classes;
                  Z2^2: a c2(U(3)), a c2(U(2));
                  Z4:   c1(U(3))^2 eta'   [BLOCKED leg, excluded by registration];
                  Z16:  eta(PD(a)).
    cross-checked against Wang-Wan-You PRD 106 L041701 (arXiv:2112.14765
    eq (6): Z^5 x Z2^2 x Z4 x Z16 for q=2,6; eq (8): Z16 coefficient
    -N_f + n_nuR per family, i.e. +1 per Weyl state of Z4-charge q=1 and
    -1 per state of q=3, mod 16).

Conventions (integer y normalization, y = 6Y):
  member = (a, b, d2, y, q) : SU(3) Dynkin (a,b), SU(2) dim d2, U(1) y, Z4 charge q in {1,3}
  anchor W = U + H = (1,0;1;+2) + (0,0;2;-3), canonical twist q_W = (1,1) (Xi-image (3,3)).
"""

from fractions import Fraction
from itertools import product, combinations_with_replacement

# ---------------------------------------------------------------- SU(3) data
def dim3(a, b):
    n = (a + 1) * (b + 1) * (a + b + 2)
    assert n % 2 == 0
    return n // 2

def A3(a, b):
    """Cubic anomaly, normalized A3(3)=A3(1,0)=+1."""
    n = dim3(a, b) * (a - b) * (a + 2 * b + 3) * (2 * a + b + 3)
    assert n % 60 == 0
    return n // 60

def T3x2(a, b):
    """2*T(R3), normalized T3x2(3)=1 (Dynkin index doubled)."""
    n = dim3(a, b) * (a * a + b * b + a * b + 3 * a + 3 * b)
    assert n % 12 == 0
    return n // 12

def triality(a, b):
    return (a - b) % 3

# ---------------------------------------------------------------- SU(2) data
def T2x2(d):
    """2*T(d2-dim irrep of SU(2)), normalized T2x2(2)=1."""
    n = d * (d * d - 1)
    assert n % 6 == 0
    return n // 6

def parity2(d):
    """SU(2)-parity ptilde: 0 for odd d2, 1 for even d2 (-1 on irrep iff even)."""
    return (d - 1) % 2

# ---------------------------------------------------------------- Irr(G) members
def congr_residue(a, b, d2):
    """L0 descent congruence: y = 2t - 3*ptilde (mod 6)."""
    return (2 * triality(a, b) - 3 * parity2(d2)) % 6

def conj_label(m):
    """Global conjugation on labels (a,b,d2,y) -> (b,a,d2,-y)."""
    a, b, d2, y = m
    return (b, a, d2, -y)

def is_real_label(m):
    a, b, d2, y = m
    return a == b and y == 0

def member_dim(m):
    a, b, d2, y = m
    return dim3(a, b) * d2

# ------------------------------------------------------- per-member functionals
def f_su3cube(m):        # [SU(3)]^3
    a, b, d2, y = m
    return d2 * A3(a, b)

def f_su3su3u1(m):       # [SU(3)]^2 U(1)
    a, b, d2, y = m
    return d2 * T3x2(a, b) * y

def f_su2su2u1(m):       # [SU(2)]^2 U(1)
    a, b, d2, y = m
    return dim3(a, b) * T2x2(d2) * y

def f_u1cube(m):         # U(1)^3
    a, b, d2, y = m
    return dim3(a, b) * d2 * y ** 3

def f_grav(m):           # grav^2 U(1)
    a, b, d2, y = m
    return dim3(a, b) * d2 * y

def f_z2_colour(m):      # a c2(U(3)) leg, mod 2  (fresh transcription, WW Table 16)
    a, b, d2, y = m
    return (d2 * T3x2(a, b)) % 2

def f_z2_weak(m):        # a c2(U(2)) leg, mod 2  (twisted Witten leg)
    a, b, d2, y = m
    return (dim3(a, b) * T2x2(d2)) % 2

def f_witten(m):         # plain Witten bit, the generation suite form: dim3 * [d2 = 2 mod 4]
    a, b, d2, y = m
    return dim3(a, b) * (1 if d2 % 4 == 2 else 0)

def z16_sign(q, convention=+1):
    """eta indicator: +1 per Weyl state with q=1, -1 with q=3 (convention=+1);
    convention=-1 is the global Xi-flip of the indicator."""
    assert q in (1, 3)
    return convention * (1 if q == 1 else -1)

def f_z16(m, q, convention=+1):
    return member_dim(m) * z16_sign(q, convention)

# ---------------------------------------------------------------- the anchor
U_LAB = (1, 0, 1, 2)
H_LAB = (0, 0, 2, -3)
W_LABS = [U_LAB, H_LAB]
UBAR_LAB = conj_label(U_LAB)   # (0,1,1,-2)
HBAR_LAB = conj_label(H_LAB)   # (0,0,2,3)

# the generation suite registered winner completion (integer-pinned)
X_P1 = [(0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 1, 6)]
# the twist suite registered winner: X_P1 + the restored det-W slot
X_W2A = X_P1 + [(0, 0, 1, 0)]

FIVE_LEGS = (f_su3cube, f_su3su3u1, f_su2su2u1, f_u1cube, f_grav)

def leg_vector(labels):
    return tuple(sum(f(m) for m in labels) for f in FIVE_LEGS)

# ---------------------------------------------------------------- shapes
def su3_shapes(maxdim):
    out = []
    for a in range(0, 12):
        for b in range(0, 12):
            if dim3(a, b) <= maxdim:
                out.append((a, b))
    return sorted(out, key=lambda ab: (dim3(*ab), ab))

def shapes_upto(maxdim):
    """All (a,b,d2) shapes with dim3*d2 <= maxdim."""
    out = []
    for (a, b) in su3_shapes(maxdim):
        d3 = dim3(a, b)
        for d2 in range(1, maxdim // d3 + 1):
            out.append((a, b, d2))
    return sorted(out, key=lambda s: (dim3(s[0], s[1]) * s[2], s))

def multisets_upto(items, weight, maxw, allow_empty=False):
    """All multisets over items with total weight <= maxw. items sorted."""
    res = []
    def rec(idx, budget, cur):
        if cur and True:
            res.append(tuple(cur))
        for j in range(idx, len(items)):
            w = weight(items[j])
            if w <= budget:
                cur.append(items[j])
                rec(j, budget - w, cur)
                cur.pop()
    rec(0, maxw, [])
    if allow_empty:
        return [()] + res
    return res

# ---------------------------------------------- exact integer affine lattice solve
def _int_rref_solve(Arows, tvec):
    """Solve A u = t over the integers.  A: list of rows (ints), t: list of ints.
    Returns (feasible, particular u0 (list of Fractions->ints), basis (list of int vectors)).
    Method: Smith-normal-form-free approach via sympy exact matrices.
    """
    from sympy import Matrix
    from sympy.matrices.normalforms import smith_normal_decomp
    A = Matrix(Arows)
    t = Matrix(tvec)
    m, n = A.shape
    # Smith decomposition: S = U A V  (sympy >=1.13: smith_normal_decomp returns (S,U,V))
    S, Uu, Vv = smith_normal_decomp(A)
    c = Uu * t
    r = min(m, n)
    w = [0] * n
    for i in range(m):
        s = S[i, i] if i < r else 0
        if i < n and i < m:
            s = S[i, i]
        else:
            s = 0
        if s != 0:
            if c[i] % s != 0:
                return False, None, None
            w[i] = c[i] // s
        else:
            if i < m and c[i] != 0:
                return False, None, None
    # free coordinates: those j with S[j,j]==0 (j < n)
    free = [j for j in range(n) if (j >= m or S[j, j] == 0)]
    u0 = Vv * Matrix(w)
    basis = [Vv[:, j] for j in free]
    return True, [int(x) for x in u0], [[int(x) for x in bcol] for bcol in basis]

def solve_linear_layer(labels_shape):
    """labels_shape: list of (a,b,d2) shapes for X's members.
    Unknowns y_i = r_i + 6 u_i (L0).  Equations (targets fixed by anchor W):
      sum d2*T3x2*y = -2 ; sum dim3*T2x2*y = +3 ; sum dim3*d2*y = 0.
    Returns (feasible, y0 (ints), basis (int vectors in y-space, i.e. 6*u-basis))."""
    n = len(labels_shape)
    r = [congr_residue(a, b, d2) for (a, b, d2) in labels_shape]
    coef = []
    for (a, b, d2) in labels_shape:
        coef.append((d2 * T3x2(a, b), dim3(a, b) * T2x2(d2), dim3(a, b) * d2))
    targets = (-2, 3, 0)
    Arows, tvec = [], []
    for k in range(3):
        row = [6 * coef[i][k] for i in range(n)]
        rhs = targets[k] - sum(coef[i][k] * r[i] for i in range(n))
        Arows.append(row)
        tvec.append(rhs)
    ok, u0, basis = _int_rref_solve(Arows, tvec)
    if not ok:
        return False, None, None
    y0 = [r[i] + 6 * u0[i] for i in range(n)]
    ybasis = [[6 * bv[i] for i in range(n)] for bv in basis]
    return True, y0, ybasis

# ---------------------------------------------------------------- chirality
def weak_chirality_ok(members_q):
    """members_q: list of ((a,b,d2,y), q) for the FULL content W u X with q's.
    Totally chiral (weak/twisted predicate): no (G x Z4)-invariant bilinear:
      - pair i<j with R_j = conj(R_i): forbidden iff q_i + q_j = 0 mod 4
      - single real member: bilinear carries 2q = 2 mod 4: never invariant (q odd)."""
    n = len(members_q)
    for i in range(n):
        mi, qi = members_q[i]
        for j in range(i + 1, n):
            mj, qj = members_q[j]
            if mj == conj_label(mi):
                if (qi + qj) % 4 == 0:
                    return False
    return True

def strong_chirality_ok(members):
    """the generation suite predicate: no member's conjugate is a member; no real member."""
    n = len(members)
    for i in range(n):
        if is_real_label(members[i]):
            return False
        for j in range(i + 1, n):
            if members[j] == conj_label(members[i]):
                return False
    return True
