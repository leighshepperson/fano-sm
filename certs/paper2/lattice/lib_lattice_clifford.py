#!/usr/bin/env python3
"""unit the Clifford unit shared exact machinery (fresh code; no investigation 1/paper-cert imports).

Contents:
  * exact linear algebra over Q (fractions.Fraction): det, rref, nullspace,
    signature of a symmetric matrix by congruence diagonalisation;
  * the Salem field L = Q[t]/(f), f = t^4 - t^3 - 3t^2 - t + 1, with
    sigma : lambda -> lambda^{-1} (the nontrivial element of Gal(L/F0)),
    exact traces, and gamma* = (13 - 5z)/21, z = lambda + lambda^{-1};
  * the STEP-0 choice-free Gram
        C_ij = Tr_{L/Q}(gamma* . lam^{i-1} . sigma(lam^{j-1}));
  * the Clifford Z-order Cl(Z^4, q), q(x) = x^T C x / 2, built by
    normal-ordering multiplication on the 2^4 = 16 monomials e_S;
    even part C0 spanned by the 8 even monomials; reversal (the canonical
    involution on C0); grade involution;
  * centre of C0 x Q via the 64x8 commutant system; integral centre
    Z(C0 x Q) intersect C0(L) with an explicit saturation certificate
    (gcd of all 2x2 minors of the basis matrix = 1  <=>  the exhibited
    rank-2 sublattice of Z^8 is saturated, i.e. equals the HNF-intersection);
  * spin-lift solver  gamma e_i = (M e_i) gamma  on the 16-dim algebra;
  * Cartan-Dieudonne reflection factorisation with the isotropic-pivot
    fallback documented in the code.

All arithmetic is exact (fractions.Fraction / python ints); floats never
appear.  sympy is used only for minimal-polynomial displays in the step
scripts, never here.
"""
from fractions import Fraction
from itertools import combinations
from math import gcd

F = Fraction

# =====================================================================
# exact linear algebra over Q
# =====================================================================

def mat(rows):
    return [[F(x) for x in row] for row in rows]


def eye(n):
    return [[F(1) if i == j else F(0) for j in range(n)] for i in range(n)]


def mat_mul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum((A[i][k] * B[k][j] for k in range(m)), F(0))
             for j in range(p)] for i in range(n)]


def mat_vec(A, v):
    return [sum((A[i][k] * v[k] for k in range(len(v))), F(0))
            for i in range(len(A))]


def transpose(A):
    return [list(col) for col in zip(*A)]


def mat_eq(A, B):
    return all(A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A[0])))


def mat_add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_scal(c, A):
    return [[F(c) * A[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def det(Ain):
    A = [row[:] for row in Ain]
    n = len(A)
    d = F(1)
    for k in range(n):
        piv = None
        for i in range(k, n):
            if A[i][k] != 0:
                piv = i
                break
        if piv is None:
            return F(0)
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            d = -d
        d *= A[k][k]
        inv = F(1) / A[k][k]
        for i in range(k + 1, n):
            if A[i][k] != 0:
                f = A[i][k] * inv
                for j in range(k, n):
                    A[i][j] -= f * A[k][j]
    return d


def rref(Ain):
    A = [row[:] for row in Ain]
    m, n = len(A), len(A[0])
    piv_cols = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = F(1) / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[r][j] for j in range(n)]
        piv_cols.append(c)
        r += 1
        if r == m:
            break
    return A, piv_cols


def nullspace(A):
    """Basis (list of Fraction vectors) of {x : A x = 0}."""
    R, piv = rref(A)
    n = len(A[0])
    free = [j for j in range(n) if j not in piv]
    basis = []
    for j in free:
        v = [F(0)] * n
        v[j] = F(1)
        for r, c in enumerate(piv):
            v[c] = -R[r][j]
        basis.append(v)
    return basis


def solve_lin(A, b):
    """One solution of A x = b, or None."""
    m, n = len(A), len(A[0])
    Aug = [A[i][:] + [F(b[i])] for i in range(m)]
    R, piv = rref(Aug)
    if n in piv:                       # pivot in augmented column
        return None
    x = [F(0)] * n
    for r, c in enumerate(piv):
        x[c] = R[r][n]
    return x


def signature_sym(Ain):
    """(n_plus, n_minus, n_zero) of a symmetric rational matrix, by exact
    congruence diagonalisation."""
    A = [row[:] for row in Ain]
    n = len(A)
    pos = neg = zer = 0
    for k in range(n):
        if A[k][k] == 0:
            swapped = False
            for l in range(k + 1, n):
                if A[l][l] != 0:
                    A[k], A[l] = A[l], A[k]
                    for row in A:
                        row[k], row[l] = row[l], row[k]
                    swapped = True
                    break
            if not swapped:
                found = False
                for l in range(k + 1, n):
                    if A[k][l] != 0:
                        # row_k += row_l ; col_k += col_l  (diag becomes 2A[k][l])
                        for j in range(n):
                            A[k][j] += A[l][j]
                        for i in range(n):
                            A[i][k] += A[i][l]
                        found = True
                        break
                if not found:
                    zer += 1
                    continue
        p = A[k][k]
        if p > 0:
            pos += 1
        else:
            neg += 1
        for i in range(k + 1, n):
            if A[i][k] != 0:
                f = A[i][k] / p
                for j in range(n):
                    A[i][j] -= f * A[k][j]
        for j in range(k + 1, n):
            if A[k][j] != 0:
                f = A[k][j] / p
                for i in range(n):
                    A[i][j] -= f * A[i][k]
    return pos, neg, zer


def is_integer_mat(A):
    return all(x.denominator == 1 for row in A for x in row)


def clear_denoms_vec(v):
    """Scale a rational vector to a primitive integer vector."""
    from functools import reduce
    L = 1
    for x in v:
        L = L * x.denominator // gcd(L, x.denominator)
    w = [int(x * L) for x in v]
    g = 0
    for x in w:
        g = gcd(g, abs(x))
    if g > 1:
        w = [x // g for x in w]
    return w


def squarefree_part(r):
    """Squarefree part (with sign) of a nonzero rational: class in Q*/Q*^2."""
    num = r.numerator * r.denominator          # same square class as r
    sign = -1 if num < 0 else 1
    num = abs(num)
    out = 1
    d = 2
    while d * d <= num:
        cnt = 0
        while num % d == 0:
            num //= d
            cnt += 1
        if cnt % 2:
            out *= d
        d += 1
    out *= num
    return sign * out


# =====================================================================
# the Salem field L = Q[t]/(f)
# =====================================================================

# f(t) = t^4 - t^3 - 3 t^2 - t + 1   =>   t^4 = t^3 + 3 t^2 + t - 1
F_COEFFS = (1, -1, -3, -1, 1)         # t^4  t^3  t^2  t  1


class SalemField:
    """L = Q(lambda), f(lambda) = 0.  Elements = 4-tuples of Fractions in
    the power basis (1, lam, lam^2, lam^3)."""

    def __init__(self):
        self.one = (F(1), F(0), F(0), F(0))
        self.lam = (F(0), F(1), F(0), F(0))
        self.lam_inv = self.inv(self.lam)
        # z = lam + lam^{-1}
        self.z = self.add(self.lam, self.lam_inv)
        # gamma* = (13 - 5z)/21
        self.gamma_star = self.smul(F(1, 21),
                                    self.sub(self.const(13), self.smul(5, self.z)))

    # ---- basic ops ----
    def const(self, c):
        return (F(c), F(0), F(0), F(0))

    def add(self, a, b):
        return tuple(a[i] + b[i] for i in range(4))

    def sub(self, a, b):
        return tuple(a[i] - b[i] for i in range(4))

    def smul(self, c, a):
        return tuple(F(c) * a[i] for i in range(4))

    def mul(self, a, b):
        prod = [F(0)] * 7
        for i in range(4):
            if a[i] == 0:
                continue
            for j in range(4):
                if b[j] == 0:
                    continue
                prod[i + j] += a[i] * b[j]
        # reduce with t^4 = t^3 + 3t^2 + t - 1
        for k in range(6, 3, -1):
            c = prod[k]
            if c != 0:
                prod[k] = F(0)
                prod[k - 1] += c
                prod[k - 2] += 3 * c
                prod[k - 3] += c
                prod[k - 4] -= c
        return tuple(prod[:4])

    def mult_matrix(self, a):
        """Matrix of x -> a*x in the power basis (columns = images)."""
        cols = []
        b = (self.one, self.lam,
             self.mul(self.lam, self.lam),
             self.mul(self.lam, self.mul(self.lam, self.lam)))
        for e in b:
            cols.append(list(self.mul(a, e)))
        return [[cols[j][i] for j in range(4)] for i in range(4)]

    def inv(self, a):
        M = self.mult_matrix(a)
        x = solve_lin(M, [F(1), F(0), F(0), F(0)])
        if x is None:
            raise ZeroDivisionError
        return tuple(x)

    def trace(self, a):
        M = self.mult_matrix(a)
        return sum(M[i][i] for i in range(4))

    def sigma(self, a):
        """Galois involution of L/F0: lambda -> lambda^{-1}."""
        li = self.lam_inv
        out = (a[0], F(0), F(0), F(0))
        p = self.one
        for k in range(1, 4):
            p = self.mul(p, li)
            out = self.add(out, self.smul(a[k], p))
        return out

    def power(self, a, k):
        out = self.one
        if k < 0:
            a = self.inv(a)
            k = -k
        for _ in range(k):
            out = self.mul(out, a)
        return out


def toeplitz_gram():
    """STEP-0 Gram: C_ij = Tr_{L/Q}(gamma* lam^{i-1} sigma(lam^{j-1}))."""
    K = SalemField()
    C = [[None] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            x = K.mul(K.gamma_star,
                      K.mul(K.power(K.lam, i), K.sigma(K.power(K.lam, j))))
            C[i][j] = K.trace(x)
    return K, C


def companion_M():
    """Companion matrix of f = multiplication by lambda in the power basis."""
    K = SalemField()
    return K.mult_matrix(K.lam)


def attachment_cartans():
    """The paper/investigation 1 registered Grams: J*C*J, C = affine-A2 + pendant at
    node i (i = 0,1,2), J = diag(1,-1,1,1).  Reconstructed inline (6 lines,
    fresh code), not imported."""
    out = []
    for i in range(3):
        C = [[2, -1, -1, 0], [-1, 2, -1, 0], [-1, -1, 2, 0], [0, 0, 0, 2]]
        C[i][3] = -1
        C[3][i] = -1
        J = [1, -1, 1, 1]
        out.append(mat([[J[a] * C[a][b] * J[b] for b in range(4)] for a in range(4)]))
    return out


# =====================================================================
# Clifford Z-order by normal-ordering multiplication
# =====================================================================

class CliffordOrder:
    """Cl(Z^n, q) for an even Gram C (bilinear b(e_i,e_j) = C_ij,
    q(x) = x^T C x / 2, so e_i^2 = C_ii/2 and e_i e_j + e_j e_i = C_ij).
    Basis: normal-ordered monomials e_S, S subset of {0..n-1} (sorted).
    Elements: dict {tuple(S): Fraction}."""

    def __init__(self, C):
        self.n = len(C)
        self.C = [[F(x) for x in row] for row in C]
        for i in range(self.n):
            assert self.C[i][i].denominator == 1 and int(self.C[i][i]) % 2 == 0, \
                "lattice must be even"
        self.monos = []
        for k in range(self.n + 1):
            self.monos.extend(combinations(range(self.n), k))
        self.index = {m: i for i, m in enumerate(self.monos)}
        self.dim = len(self.monos)
        self.even_monos = [m for m in self.monos if len(m) % 2 == 0]
        self._table = {}

    # ---- normal ordering ----
    def _reduce(self, seq, coeff, out):
        k = 0
        while k < len(seq) - 1:
            a, b = seq[k], seq[k + 1]
            if a == b:
                self._reduce(seq[:k] + seq[k + 2:],
                             coeff * self.C[a][a] / 2, out)
                return
            if a > b:
                # e_a e_b = C_ab - e_b e_a
                self._reduce(seq[:k] + seq[k + 2:],
                             coeff * self.C[a][b], out)
                self._reduce(seq[:k] + (b, a) + seq[k + 2:],
                             -coeff, out)
                return
            k += 1
        out[seq] = out.get(seq, F(0)) + coeff

    def mono_mul(self, S, T):
        key = (S, T)
        if key not in self._table:
            out = {}
            self._reduce(S + T, F(1), out)
            self._table[key] = {m: c for m, c in out.items() if c != 0}
        return self._table[key]

    # ---- element ops ----
    def zero(self):
        return {}

    def one(self):
        return {(): F(1)}

    def scal(self, c):
        return {(): F(c)} if c != 0 else {}

    def vector(self, v):
        return {(i,): F(v[i]) for i in range(self.n) if v[i] != 0}

    def add(self, x, y):
        out = dict(x)
        for m, c in y.items():
            out[m] = out.get(m, F(0)) + c
        return {m: c for m, c in out.items() if c != 0}

    def sub(self, x, y):
        return self.add(x, {m: -c for m, c in y.items()})

    def smul(self, c, x):
        c = F(c)
        return {m: c * v for m, v in x.items() if c * v != 0}

    def mul(self, x, y):
        out = {}
        for S, cx in x.items():
            for T, cy in y.items():
                for m, c in self.mono_mul(S, T).items():
                    out[m] = out.get(m, F(0)) + cx * cy * c
        return {m: c for m, c in out.items() if c != 0}

    def rev(self, x):
        """Reversal anti-automorphism (identity on vectors)."""
        out = {}
        for S, c in x.items():
            tmp = {}
            self._reduce(tuple(reversed(S)), c, tmp)
            for m, cc in tmp.items():
                out[m] = out.get(m, F(0)) + cc
        return {m: c for m, c in out.items() if c != 0}

    def grade_inv(self, x):
        return {m: (c if len(m) % 2 == 0 else -c) for m, c in x.items()}

    def coords(self, x, monos=None):
        monos = monos if monos is not None else self.monos
        assert all(m in monos for m in x), "element outside requested span"
        idx = {m: i for i, m in enumerate(monos)}
        v = [F(0)] * len(monos)
        for m, c in x.items():
            v[idx[m]] = c
        return v

    def from_coords(self, v, monos=None):
        monos = monos if monos is not None else self.monos
        return {monos[i]: F(v[i]) for i in range(len(monos)) if v[i] != 0}

    def is_scalar(self, x):
        return all(m == () for m in x)

    def is_even(self, x):
        return all(len(m) % 2 == 0 for m in x)

    def q(self, v):
        return sum(F(v[i]) * self.C[i][j] * F(v[j])
                   for i in range(self.n) for j in range(self.n)) / 2

    def b(self, u, v):
        return sum(F(u[i]) * self.C[i][j] * F(v[j])
                   for i in range(self.n) for j in range(self.n))


# =====================================================================
# centre of C0 and the integral centre
# =====================================================================

def centre_of_C0(cl):
    """Returns dict with the Q-centre of C0 and the integral centre data.

    Method (as registered):
      * 64x8 commutant system: for each of the 8 even basis monomials g,
        the 8x8 block of x -> g x - x g on C0; stacked; exact nullspace.
      * traceless generator w (regular-representation trace on C0);
        w^2 must be a negative rational scalar r with -3r a square, i.e.
        the rational centre generator has minimal polynomial u^2 + 3 after
        rational rescaling.
      * integral centre = span_Q{1, w} intersect Z^8 (monomial coords of the
        C0 Z-order).  Since 1 = e_emptyset is the 0-th coordinate vector,
        the intersection is Z.1 + Z.u2 with u2 = (w' - w'_0 . 1)/g,
        w' = primitive integer multiple of w, g = gcd(w'_1..w'_7);
        saturation is certified by gcd of all 2x2 minors of the basis
        matrix = 1 (equivalently SNF invariants (1,1): HNF-intersection).
      * multiplication: u2^2 = alpha.1 + beta.u2 with alpha,beta in Z;
        disc of the centre order = beta^2 + 4 alpha.
    """
    E = cl.even_monos
    idx = {m: i for i, m in enumerate(E)}
    ne = len(E)                                     # 8

    def block(g):
        """matrix of x -> g x - x g on span(E)."""
        rows = [[F(0)] * ne for _ in range(ne)]
        ge = {g: F(1)}
        for j, T in enumerate(E):
            xe = {T: F(1)}
            comm = cl.sub(cl.mul(ge, xe), cl.mul(xe, ge))
            assert cl.is_even(comm)
            for m, c in comm.items():
                rows[idx[m]][j] = c
        return rows

    big = []
    for g in E:
        big.extend(block(g))                        # 64 x 8

    ns = nullspace(big)
    out = {"centre_dim": len(ns)}
    if len(ns) != 2:
        return out

    # traceless generator via the regular representation on C0
    def reg_trace(x):
        tr = F(0)
        for T in E:
            prod = cl.mul(x, {T: F(1)})
            tr += prod.get(T, F(0))
        return tr

    cands = [cl.from_coords(v, E) for v in ns]
    # w = a candidate made traceless and independent of 1
    w = None
    for x in cands:
        xt = cl.sub(x, cl.smul(reg_trace(x) / ne, cl.one()))
        if xt:
            w = xt
            break
    out["traceless_found"] = w is not None
    if w is None:
        return out
    # scale to primitive integer vector
    wv = clear_denoms_vec(cl.coords(w, E))
    w = cl.from_coords(wv, E)
    w2 = cl.mul(w, w)
    out["w_sq_scalar"] = cl.is_scalar(w2)
    r = w2.get((), F(0))
    out["w_sq_value"] = r
    out["rational_minpoly_u2_plus_3"] = (r < 0 and squarefree_part(-3 / r) == 1)

    # ---- integral centre: span_Q{1,w} \cap Z^8 ----
    w0 = wv[0]
    rest = wv[1:]
    g = 0
    for x in rest:
        g = gcd(g, abs(x))
    out["w_nonscalar"] = g != 0
    if g == 0:
        return out
    # u2 = (w - w0*1)/g: coordinate 0 becomes 0, the rest wv[i]/g (integral
    # since g = gcd of those coordinates).  Z.1 + Z.u2 = span_Q{1,w} \cap Z^8:
    # x = p.1 + q.w integral forces q in (1/g)Z (denominator must divide every
    # w_i, i>=1) and then x = m.1 + k.u2 with m = x_0 in Z.
    u2 = [0] + [x // g for x in rest]
    one_v = [1] + [0] * (ne - 1)
    # saturation certificate: gcd of all 2x2 minors of the 2x8 basis matrix
    B2 = [one_v, u2]
    mg = 0
    for c1, c2 in combinations(range(ne), 2):
        minor = B2[0][c1] * B2[1][c2] - B2[0][c2] * B2[1][c1]
        mg = gcd(mg, abs(minor))
    out["saturation_gcd_minors"] = mg
    out["saturated"] = (mg == 1)

    u2el = cl.from_coords(u2, E)
    out["u2"] = u2
    # centrality of u2 (it is w/g shifted by a scalar; check anyway)
    out["u2_central"] = all(
        not cl.sub(cl.mul(u2el, {T: F(1)}), cl.mul({T: F(1)}, u2el))
        for T in E)
    u2sq = cl.mul(u2el, u2el)
    # solve u2^2 = alpha 1 + beta u2
    A = [[F(one_v[i]), F(u2[i])] for i in range(ne)]
    bvec = cl.coords(u2sq, E)
    sol = solve_lin(A, bvec)
    out["u2sq_in_order"] = sol is not None and all(x.denominator == 1 for x in sol)
    if sol is None:
        return out
    alpha, beta = sol
    out["alpha"], out["beta"] = alpha, beta
    out["disc"] = beta * beta + 4 * alpha           # disc of Z[u2] = the centre order
    # explicit omega with omega^2 - omega + 1 = 0 (=> centre contains zeta_6).
    # Deterministic: if disc = beta^2 + 4 alpha = -3 then beta is odd and
    # omega = u2 + (1-beta)/2 . 1 has omega^2 - omega + 1 = alpha + (beta^2-1)/4
    # + 1 = (4 alpha + beta^2 + 3)/4 = 0.  Verified in-algebra below.
    omega = None
    if out["disc"] == -3:
        mm = (1 - beta) / 2
        if mm.denominator == 1:
            cand = cl.add(cl.scal(mm), u2el)
            val = cl.add(cl.sub(cl.mul(cand, cand), cand), cl.one())
            if not val:
                omega = (mm, F(1), cand)
    out["omega_zeta6_witness"] = omega
    out["maximal_Zzeta3"] = (out["disc"] == -3) and (omega is not None)
    return out


# =====================================================================
# spin lift and reflection factorisation
# =====================================================================

def spin_lift(cl, M):
    """Solve gamma e_i = (M e_i) gamma on the 16-dim algebra.
    Returns dict with kernel dimension, a primitive-integer gamma,
    N(gamma) = gamma rev(gamma), and its square class."""
    n, monos = cl.n, cl.monos
    idx = cl.index
    Mcols = [[M[i][j] for i in range(n)] for j in range(n)]  # columns of M

    def left_mult_matrix(x):
        rows = [[F(0)] * cl.dim for _ in range(cl.dim)]
        for j, T in enumerate(monos):
            prod = cl.mul(x, {T: F(1)})
            for m, c in prod.items():
                rows[idx[m]][j] = c
        return rows

    def right_mult_matrix(x):
        rows = [[F(0)] * cl.dim for _ in range(cl.dim)]
        for j, T in enumerate(monos):
            prod = cl.mul({T: F(1)}, x)
            for m, c in prod.items():
                rows[idx[m]][j] = c
        return rows

    big = []
    for i in range(n):
        ei = cl.vector([1 if k == i else 0 for k in range(n)])
        Mei = cl.vector(Mcols[i])
        R = right_mult_matrix(ei)
        Lm = left_mult_matrix(Mei)
        for r in range(cl.dim):
            big.append([R[r][c] - Lm[r][c] for c in range(cl.dim)])
    ns = nullspace(big)
    out = {"kernel_dim": len(ns)}
    if len(ns) != 1:
        return out
    gv = clear_denoms_vec(ns[0])
    gamma = cl.from_coords(gv)
    out["gamma"] = gamma
    out["gamma_even"] = cl.is_even(gamma)
    Ng = cl.mul(gamma, cl.rev(gamma))
    out["N_scalar"] = cl.is_scalar(Ng)
    nu = Ng.get((), F(0))
    out["N_value"] = nu
    out["spinor_class"] = squarefree_part(nu) if nu != 0 else None
    return out


def reflection_matrix(C, v):
    """tau_v as a matrix: x -> x - (b(x,v)/q(v)) v."""
    n = len(C)
    Cv = [sum(C[i][j] * F(v[j]) for j in range(n)) for i in range(n)]
    qv = sum(F(v[i]) * Cv[i] for i in range(n)) / 2
    T = eye(n)
    for i in range(n):
        for j in range(n):
            T[i][j] -= F(v[i]) * Cv[j] / qv
    return T


def cartan_dieudonne(C, M, pool_range=2):
    """Factor M in O(C) as a product of reflections tau_v (returned vectors
    in application order: M = tau_{v_1} ... tau_{v_k}).

    Isotropic-pivot fallback: if q(Au - u) = 0 for the chosen pivot u
    (with q(u) != 0), then q(Au + u) = 4q(u) - q(Au - u) = 4q(u) != 0 and
    tau_u tau_{Au+u} maps Au -> u; two reflections are appended instead of
    one.  This is the standard constructive Cartan-Dieudonne step.
    """
    n = len(C)

    def q(v):
        return sum(F(v[i]) * C[i][j] * F(v[j])
                   for i in range(n) for j in range(n)) / 2

    from itertools import product as iproduct
    pool = [list(v) for v in iproduct(range(-pool_range, pool_range + 1), repeat=n)
            if any(v)]
    A = [row[:] for row in M]
    vs = []            # reflections R with R_k ... R_1 M = A_current
    for _ in range(2 * n + 2):
        if mat_eq(A, eye(n)):
            break
        stepped = False
        # prefer a pivot with anisotropic difference that enlarges fix space
        for u in pool:
            Au = mat_vec(A, [F(x) for x in u])
            d = [Au[i] - u[i] for i in range(n)]
            if all(x == 0 for x in d):
                continue
            if q(d) != 0:
                T = reflection_matrix(C, d)
                A2 = mat_mul(T, A)
                # only accept if progress (fix space grows)
                fix_old = len(nullspace([[A[i][j] - (1 if i == j else 0)
                                          for j in range(n)] for i in range(n)]))
                fix_new = len(nullspace([[A2[i][j] - (1 if i == j else 0)
                                          for j in range(n)] for i in range(n)]))
                if fix_new > fix_old:
                    A = A2
                    vs.append(d)
                    stepped = True
                    break
        if stepped:
            continue
        # isotropic-pivot fallback
        for u in pool:
            if q([F(x) for x in u]) == 0:
                continue
            Au = mat_vec(A, [F(x) for x in u])
            d = [Au[i] - u[i] for i in range(n)]
            if all(x == 0 for x in d):
                continue
            if q(d) == 0:
                s = [Au[i] + u[i] for i in range(n)]
                assert q(s) != 0
                T1 = reflection_matrix(C, s)     # tau_s(Au) = -u
                T2 = reflection_matrix(C, [F(x) for x in u])  # tau_u(-u) = u
                A = mat_mul(T2, mat_mul(T1, A))
                vs.append(s)
                vs.append(list(u))
                stepped = True
                break
        if not stepped:
            raise RuntimeError("Cartan-Dieudonne got stuck")
    # M = tau_{v_1}...tau_{v_k} with v in reverse order of application:
    # (T_k ... T_1) M = I  =>  M = T_1^{-1} ... T_k^{-1} = T_1 ... T_k? No:
    # M = (T_k...T_1)^{-1} = T_1 T_2 ... T_k  (each T is an involution).
    vs_in_order = vs                      # M = tau_{vs[0]} tau_{vs[1]} ...
    # verify
    P = eye(n)
    for v in vs_in_order:
        P = mat_mul(P, reflection_matrix(C, v))
    ok = mat_eq(P, M)
    spin = F(1)
    for v in vs_in_order:
        spin *= q([F(x) for x in v])
    return vs_in_order, ok, squarefree_part(spin)


# =====================================================================
# misc
# =====================================================================

def random_sl4(seed, nops=12):
    """Deterministic pseudorandom SL_4(Z) matrix from elementary ops."""
    import random as _r
    rng = _r.Random(seed)
    S = eye(4)
    for _ in range(nops):
        i = rng.randrange(4)
        j = rng.randrange(4)
        while j == i:
            j = rng.randrange(4)
        c = rng.choice([-1, 1])
        E = eye(4)
        E[i][j] = F(c)
        S = mat_mul(S, E)
    return S
